import * as O from './orbit.js';

const $ = (id) => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const KM = O.AU_KM, CHI3 = 14.156; // chi^2_3 at 99.73%

const st = { key: 'apophis', scale: 1, N: 500, k: 0, useParams: true, plane: 'AC', equal: false, comp: 0,
  la: 0, beta: 2, kappa: 0, sqrt: 'chol', rho: 0.7 };
const JUMPS = {
  apophis: [['start', 2459215.5], ['before 2029 flyby', 2462228], ['after flyby', 2462244], ['end', Infinity]],
  '2024yr4': [['start', 0], ['before 2032 Moon pass', 2463580], ['after', 2463604], ['end', Infinity]],
  '2008jl3': [['start', 0], ['1 year', 2454955], ['2 years', 2455320], ['end', Infinity]],
};
let data = null, eph = null, tOut = [], model = null; // main-thread copy for tables and Earth positions
let R = { stm: null, ut: null, mc: null }, S = {}; // raw results and derived statistics
let reqId = 0, fast = null, slow = null;

// ------------------------------------------------------------------ helpers
function el(tag, attrs = {}, text) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  return e;
}
function niceStep(span, target = 6) {
  const raw = span / target, p = 10 ** Math.floor(Math.log10(raw)), m = raw / p;
  return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p;
}
function fkm(v) { // compact km label
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e9) return +(v / 1e9).toPrecision(3) + 'G';
  if (a >= 1e6) return +(v / 1e6).toPrecision(3) + 'M';
  if (a >= 1e3) return +(v / 1e3).toPrecision(3) + 'k';
  if (a >= 1) return +v.toPrecision(3) + '';
  return +v.toPrecision(2) + '';
}
function fsig(v) { // km, three significant figures, readable
  if (!Number.isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a >= 1e5) return v.toExponential(2).replace('e+', '×10^').replace(/\^(\d+)/, (_, d) => sup(d));
  if (a >= 100) return Math.round(v).toLocaleString('en-US');
  if (a >= 1) return v.toPrecision(3);
  if (a >= 1e-3) return v.toPrecision(2);
  return v.toExponential(1);
}
const sup = (d) => String(d).replace(/[0-9-]/g, (c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'['0123456789'.indexOf(c)] || '⁻');
const fexp = (v, d = 2) => { if (!Number.isFinite(v)) return '—'; if (v === 0) return '0'; const [m, e] = v.toExponential(d).split('e'); return `${m}×10${sup(+e)}`; };
const swatch = (kind, color, text) => `<span><i class="sw ${kind}" style="border-color:${color};color:${color}"></i>${text}</span>`;
function jdToDate(jd) { return new Date((jd - 2440587.5) * 864e5); }
function fdate(jd) { const d = jdToDate(jd); return d.toISOString().slice(0, 10); }
function table(head, rows, cls = 'est') {
  return `<div class="tblwrap"><table class="${cls}"><thead><tr>${head.map((h) => `<th>${h}</th>`).join('')}</tr></thead><tbody>${rows.map((r) =>
    `<tr class="${r.cls || ''}">${r.c.map((c) => `<td>${c}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
}
const tip = $('tip');
function showTip(ev, html) { tip.innerHTML = html; tip.style.display = 'block'; const x = Math.min(ev.clientX + 14, innerWidth - tip.offsetWidth - 8); tip.style.left = x + 'px'; tip.style.top = (ev.clientY + 14) + 'px'; }
function hideTip() { tip.style.display = 'none'; }

// 3x3 helpers
const sub3 = (P) => [0, 1, 2].map((i) => [0, 1, 2].map((j) => P[i][j]));
function rot(Rm, P) { return O.matmul(O.matmul(Rm, P), O.transpose(Rm)); }
function inv3(P) { return O.spdInverse(P); }

// ------------------------------------------------------------------ workers
function startWorkers() {
  if (!fast) { fast = new Worker('worker.js', { type: 'module' }); fast.onmessage = onFast; }
  if (slow) slow.terminate();
  slow = new Worker('worker.js', { type: 'module' }); slow.onmessage = onSlow;
}
function setup() {
  const id = ++reqId;
  R = { stm: null, ut: null, mc: null }; S = {};
  startWorkers();
  const msg = { type: 'setup', key: st.key, useParams: st.useParams, scale: st.scale };
  fast.postMessage({ ...msg, id, stm: true });
  fast.postMessage({ type: 'ut', id, ...utParams() });
  slow.postMessage({ ...msg, id, stm: false });
  slow.postMessage({ type: 'mc', id, N: st.N, seed: 11 });
  status(0);
}
const utParams = () => ({ alpha: 10 ** st.la, beta: st.beta, kappa: st.kappa, sqrt: st.sqrt });
function rerunUT() { fast.postMessage({ type: 'ut', id: reqId, ...utParams() }); }
function onFast(ev) {
  const m = ev.data;
  if (m.id !== reqId) return;
  if (m.type === 'error') { console.error(m.message); return; }
  if (m.type === 'stm') { R.stm = m; deriveSTM(); deriveUT(); deriveMC(); }
  if (m.type === 'ut') { R.ut = m; deriveUT(); deriveMC(); }
  renderAll();
}
function onSlow(ev) {
  const m = ev.data;
  if (m.id !== reqId) return;
  if (m.type === 'error') { console.error(m.message); $('gStatus').textContent = 'error'; return; }
  if (m.type === 'progress') { status(m.f); return; }
  if (m.type === 'mc') { R.mc = m; status(1); deriveMC(); renderAll(); }
}
function status(f) {
  $('gStatus').innerHTML = f >= 1 ? 'done' : `<span class="prog"><i style="width:${(f * 100).toFixed(0)}%"></i></span>${(f * 100).toFixed(0)}%`;
}

// ------------------------------------------------------------------ statistics
// For each output epoch: nominal state, ACN rotation, position covariance of
// each method (XYZ and ACN), and centres in the local ACN frame (km).
function deriveSTM() {
  const { xs, Phis, n } = R.stm, K = tOut.length, s2 = st.scale * st.scale;
  const P0 = model.P0.map((r) => r.map((v) => v * s2));
  S.nom = []; S.rot = []; S.stm = [];
  for (let k = 0; k < K; k++) {
    const x = Array.from(xs.subarray(k * n, k * n + n)), Rk = O.acnBasis(x);
    const Phi = O.phiAt(Phis, k, n), Pr = Phi.slice(0, 3);
    const P = O.matmul(O.matmul(Pr, P0), O.transpose(Pr));
    S.nom.push(x); S.rot.push(Rk);
    S.stm.push({ P, acn: rot(Rk, P), c: [0, 0, 0] });
  }
  S.P0 = P0;
  // agreement with Horizons (linear mapping scales exactly with the initial sigma)
  const rows = data.horizons.rows; let worst = [0, 0, 0];
  for (let k = 0; k < K; k++) for (let i = 0; i < 3; i++) {
    const ours = Math.sqrt(S.stm[k].acn[i][i]), hz = rows[k][13 + i] * st.scale;
    worst[i] = Math.max(worst[i], Math.abs(ours / hz - 1));
  }
  S.hzWorst = worst;
}
function localOf(k, p) { // heliocentric position -> km offsets in ACN of nominal
  const x = S.nom[k], Rk = S.rot[k], d = [p[0] - x[0], p[1] - x[1], p[2] - x[2]];
  return Rk.map((e) => (e[0] * d[0] + e[1] * d[1] + e[2] * d[2]) * KM);
}
function deriveUT() {
  if (!R.ut || !S.nom) return;
  const { X, M, Wm, Wc } = R.ut, n = model.n;
  S.ut = [];
  for (let k = 0; k < tOut.length; k++) {
    const { mu, P } = O.weightedMoments(X, M, n, Wm, Wc, k * M * n);
    const Pp = sub3(P);
    S.ut.push({ mu, P: Pp, acn: rot(S.rot[k], Pp), c: localOf(k, mu) });
  }
}
function deriveMC() {
  if (!R.mc || !S.nom) return;
  const { X, N, hit } = R.mc, n = model.n;
  S.mc = []; S.cov = { stm: [], ut: [], mc: [] };
  for (let k = 0; k < tOut.length; k++) {
    const mask = new Uint8Array(N); let cnt = 0;
    for (let p = 0; p < N; p++) if (hit[p] < 0 || hit[p] > k) { mask[p] = 1; cnt++; }
    const w = new Float64Array(N).fill(1 / cnt);
    const { mu, P } = O.weightedMoments(X, N, n, w, w, k * N * n, mask);
    const Pp = sub3(P).map((r) => r.map((v) => v * cnt / Math.max(cnt - 1, 1)));
    S.mc.push({ mu, P: Pp, acn: rot(S.rot[k], Pp), c: localOf(k, mu), alive: cnt, mask });
    const methods = [['stm', S.nom[k], S.stm[k].P], ['mc', mu, Pp]];
    if (S.ut) methods.push(['ut', S.ut[k].mu, S.ut[k].P]);
    for (const [name, c, Pm] of methods) {
      let Q; try { Q = inv3(Pm); } catch { S.cov[name][k] = NaN; continue; }
      let inside = 0;
      for (let p = 0; p < N; p++) {
        if (!mask[p]) continue;
        const o = k * N * n + p * n, d0 = X[o] - c[0], d1 = X[o + 1] - c[1], d2 = X[o + 2] - c[2];
        const q = d0 * (Q[0][0] * d0 + Q[0][1] * d1 + Q[0][2] * d2) + d1 * (Q[1][0] * d0 + Q[1][1] * d1 + Q[1][2] * d2) + d2 * (Q[2][0] * d0 + Q[2][1] * d1 + Q[2][2] * d2);
        if (q <= CHI3) inside++;
      }
      S.cov[name][k] = inside / cnt;
    }
  }
}

// ------------------------------------------------------------------ section 1
function renderSolution() {
  const sb = data.sbdb, L = sb.labels;
  $('objTitle').textContent = data.name;
  $('objMeta').innerHTML = `${data.blurb} SBDB solution ${sb.orbit_id} (${sb.soln_date}), ${sb.n_obs_used} observations over ${sb.data_arc} days (${sb.first_obs} to ${sb.last_obs}), condition code ${sb.condition_code}. Covariance epoch ${fdate(sb.epoch)} TDB (JD ${sb.epoch}).`;
  const units = { e: '', q: 'au', tp: 'JD TDB', node: '°', peri: '°', i: '°', A1: 'au/d²', A2: 'au/d²', A3: 'au/d²' };
  const sym = { e: 'e', q: 'q', tp: 't<sub>p</sub>', node: 'Ω', peri: 'ω', i: 'i', A1: 'A<sub>1</sub>', A2: 'A<sub>2</sub>', A3: 'A<sub>3</sub>' };
  $('elTable').innerHTML = table(['element', 'value', '1σ', 'units'], L.map((l) => ({
    c: [sym[l] || l, l.startsWith('A') ? fexp(sb.elements[l] ?? sb.nongrav[l] ?? 0) : (+sb.elements[l]).toFixed(l === 'tp' ? 6 : 9),
      fexp(Math.sqrt(sb.cov[L.indexOf(l)][L.indexOf(l)]), 1), units[l] || ''],
  })));
  const n = L.length, sg = L.map((_, i) => Math.sqrt(sb.cov[i][i]));
  const pos = css('--link'), neg = css('--stm');
  let h = '<div class="tblwrap"><table class="mat"><tr><th></th>' + L.map((l) => `<th>${sym[l] || l}</th>`).join('') + '</tr>';
  for (let i = 0; i < n; i++) {
    h += `<tr><th>${sym[L[i]] || L[i]}</th>`;
    for (let j = 0; j < n; j++) {
      const r = sb.cov[i][j] / (sg[i] * sg[j]), a = Math.round(Math.abs(r) * 70);
      h += `<td title="ρ = ${r.toFixed(4)}" style="background:color-mix(in srgb,${r >= 0 ? pos : neg} ${a}%,transparent)">${r.toFixed(2)}</td>`;
    }
    h += '</tr>';
  }
  $('corrTable').innerHTML = h + '</table></div><p class="small cap">Strong correlations (|ρ| near 1) mean the data constrain a combination of elements much better than any single one.</p>';
}
function renderCart() {
  const P = S.P0 || model.P0, nm = ['x', 'y', 'z', 'v<sub>x</sub>', 'v<sub>y</sub>', 'v<sub>z</sub>'];
  const sp = [0, 1, 2].map((i) => Math.sqrt(P[i][i]) * KM), sv = [3, 4, 5].map((i) => Math.sqrt(P[i][i]) * KM / 86400 * 1e6);
  const a = O.posCovACN(P, model.x0);
  $('cartTable').innerHTML = `<div class="small" style="margin-bottom:4px">After \\(P_0 = J P_{\\rm el} J^{\\mathsf T}\\)${st.scale !== 1 ? ` and the ×${st.scale.toLocaleString()} inflation` : ''}: 1σ of the Cartesian state at the epoch</div>` +
    table(['', ...nm.slice(0, 3).map((s) => s + ' (km)'), ...nm.slice(3).map((s) => s + ' (mm/s)'), 'A, C, N (km)'],
      [{ c: ['1σ', ...sp.map(fsig), ...sv.map(fsig), [0, 1, 2].map((i) => fsig(Math.sqrt(a[i][i]) * KM)).join(', ')] }]);
  if (window.renderMathInElement) renderMathInElement($('cartTable'), mathOpts);
}

// ------------------------------------------------------------------ local plot
const PLANES = { AC: [0, 1], AN: [0, 2], CN: [1, 2] }, AXN = ['along-track A', 'cross-track C', 'normal N'];
function ellipsePts(C2, c, ks) { // 2x2 covariance (km^2), centre (km) -> polyline points for k-sigma
  const [a, b, d] = [C2[0][0], C2[0][1], C2[1][1]], tr = (a + d) / 2, det = Math.sqrt(Math.max(((a - d) / 2) ** 2 + b * b, 0));
  const l1 = Math.max(tr + det, 0), l2 = Math.max(tr - det, 0), th = 0.5 * Math.atan2(2 * b, a - d);
  const pts = [];
  for (let i = 0; i <= 96; i++) {
    const t = 2 * Math.PI * i / 96, u = ks * Math.sqrt(l1) * Math.cos(t), v = ks * Math.sqrt(l2) * Math.sin(t);
    pts.push([c[0] + u * Math.cos(th) - v * Math.sin(th), c[1] + u * Math.sin(th) + v * Math.cos(th)]);
  }
  return pts;
}
const cov2 = (acn, [i, j]) => [[acn[i][i] * KM * KM, acn[i][j] * KM * KM], [acn[j][i] * KM * KM, acn[j][j] * KM * KM]];
function pctl(arr, q) { const a = Float64Array.from(arr).sort(); return a[Math.min(a.length - 1, Math.max(0, Math.floor(q * (a.length - 1))))]; }

function localPlot(svg, show) {
  const W = show.W || 760, H = show.H || 420, m = { l: 62, r: 14, t: 14, b: 38 }, k = st.k, pl = PLANES[st.plane];
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
  if (!S.nom) { svg.append(el('text', { x: W / 2, y: H / 2, 'text-anchor': 'middle' }, 'propagating…')); return; }
  const n = model.n;
  // gather MC points in local frame
  let pts = null;
  if (R.mc && S.mc) {
    const { X, N } = R.mc, mask = S.mc[k].mask; pts = [];
    for (let p = 0; p < N; p++) if (mask[p]) { const o = k * N * n + p * n, q = localOf(k, [X[o], X[o + 1], X[o + 2]]); pts.push([q[pl[0]], q[pl[1]]]); }
  }
  const ells = [];
  if (show.stm) for (const ks of [1, 3]) ells.push({ pts: ellipsePts(cov2(S.stm[k].acn, pl), [0, 0], ks), color: css('--stm'), dash: '6 4', w: ks === 1 ? 2 : 1.5 });
  if (show.ut && S.ut) for (const ks of [1, 3]) ells.push({ pts: ellipsePts(cov2(S.ut[k].acn, pl), [S.ut[k].c[pl[0]], S.ut[k].c[pl[1]]], ks), color: css('--ut'), dash: '', w: ks === 1 ? 2 : 1.5 });
  let spts = [];
  if (show.ut && R.ut) {
    const { X, M } = R.ut;
    for (let p = 0; p < M; p++) { const o = k * M * n + p * n, q = localOf(k, [X[o], X[o + 1], X[o + 2]]); spts.push([q[pl[0]], q[pl[1]], p]); }
  }
  // ranges
  const xs = [], ys = [];
  if (pts && pts.length) {
    const px = pts.map((p) => p[0]), py = pts.map((p) => p[1]);
    xs.push(pctl(px, 0.003), pctl(px, 0.997)); ys.push(pctl(py, 0.003), pctl(py, 0.997));
  }
  for (const e of ells) for (const p of e.pts) { xs.push(p[0]); ys.push(p[1]); }
  for (const p of spts) { xs.push(p[0]); ys.push(p[1]); }
  if (!xs.length) for (const ks of [3]) for (const p of ellipsePts(cov2(S.stm[k].acn, pl), [0, 0], ks)) { xs.push(p[0]); ys.push(p[1]); }
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const padx = (x1 - x0) * 0.08 || 1e-6, pady = (y1 - y0) * 0.08 || 1e-6;
  x0 -= padx; x1 += padx; y0 -= pady; y1 += pady;
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  if (st.equal) {
    const sx = (x1 - x0) / pw, sy = (y1 - y0) / ph, s = Math.max(sx, sy);
    const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2; x0 = cx - s * pw / 2; x1 = cx + s * pw / 2; y0 = cy - s * ph / 2; y1 = cy + s * ph / 2;
  }
  const X = (v) => m.l + (v - x0) / (x1 - x0) * pw, Y = (v) => H - m.b - (v - y0) / (y1 - y0) * ph;
  // grid
  const xsStep = niceStep(x1 - x0, 7), ysStep = niceStep(y1 - y0, 5);
  for (let v = Math.ceil(x0 / xsStep) * xsStep; v <= x1; v += xsStep) { svg.append(el('line', { x1: X(v), x2: X(v), y1: m.t, y2: H - m.b, class: 'tick' })); svg.append(el('text', { x: X(v), y: H - m.b + 15, 'text-anchor': 'middle' }, fkm(v))); }
  for (let v = Math.ceil(y0 / ysStep) * ysStep; v <= y1; v += ysStep) { svg.append(el('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'tick' })); svg.append(el('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, fkm(v))); }
  svg.append(el('text', { x: m.l + pw / 2, y: H - 6, 'text-anchor': 'middle' }, AXN[pl[0]] + ' offset (km)'));
  svg.append(el('text', { x: 13, y: m.t + ph / 2, transform: `rotate(-90 13 ${m.t + ph / 2})`, 'text-anchor': 'middle' }, AXN[pl[1]] + ' (km)'));
  const cid = svg.id + 'clip', defs = el('defs'), cp = el('clipPath', { id: cid });
  cp.append(el('rect', { x: m.l, y: m.t, width: pw, height: ph })); defs.append(cp); svg.append(defs);
  const g = el('g', { 'clip-path': `url(#${cid})` }); svg.append(g);
  // cloud as one path of round dots
  if (pts) {
    let d = ''; for (const p of pts) d += `M${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}h0`;
    g.append(el('path', { d, stroke: css('--mc'), 'stroke-width': pts.length > 1000 ? 2.6 : 3.4, 'stroke-linecap': 'round', opacity: show.stm || show.ut ? 0.45 : 0.7 }));
  }
  for (const e of ells) g.append(el('polyline', { points: e.pts.map((p) => `${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join(' '), fill: 'none', stroke: e.color, 'stroke-width': e.w, 'stroke-dasharray': e.dash }));
  for (const p of spts) {
    const s = 5, x = X(p[0]), y = Y(p[1]);
    const dg = el('path', { d: `M${x},${y - s}L${x + s},${y}L${x},${y + s}L${x - s},${y}Z`, fill: css('--ut'), stroke: css('--stage'), 'stroke-width': 1.5 });
    dg.append(el('title', {}, `sigma point ${p[2]}  W(m) = ${R.ut.Wm[p[2]].toPrecision(3)}, W(c) = ${R.ut.Wc[p[2]].toPrecision(3)}`));
    g.append(dg);
  }
  // nominal and MC mean
  g.append(el('path', { d: `M${X(0) - 6},${Y(0)}h12M${X(0)},${Y(0) - 6}v12`, stroke: css('--ink'), 'stroke-width': 1.5 }));
  if (S.mc && (show.mean || show.stm || show.ut)) { const c = S.mc[k].c; g.append(el('circle', { cx: X(c[pl[0]]), cy: Y(c[pl[1]]), r: 4.5, fill: 'none', stroke: css('--ink'), 'stroke-width': 1.5 })); }
  if (show.ut && S.ut) { const c = S.ut[k].c; g.append(el('path', { d: `M${X(c[pl[0]]) - 5},${Y(c[pl[1]]) - 5}l10,10m0,-10l-10,10`, stroke: css('--ut'), 'stroke-width': 2 })); }
  svg.append(el('rect', { x: m.l, y: m.t, width: pw, height: ph, fill: 'none', class: 'axis' }));
  if (!pts) svg.append(el('text', { x: W - m.r - 8, y: m.t + 16, 'text-anchor': 'end' }, 'Monte Carlo running…'));
  else if (R.mc.N - S.mc[k].alive) svg.append(el('text', { x: W - m.r - 8, y: m.t + 16, 'text-anchor': 'end', class: 'val' }, `${R.mc.N - S.mc[k].alive} samples impacted`));
}

// ------------------------------------------------------------------ orbit view
function orbitPlot() {
  const svg = $('pOrbit'), W = 420, H = 420, m = 16, k = st.k;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
  if (!S.nom) return;
  // extent from the nominal path and Earth's orbit
  let R0 = 1.1;
  for (const x of S.nom) R0 = Math.max(R0, Math.hypot(x[0], x[1]) * 1.08);
  const X = (v) => W / 2 + v / R0 * (W / 2 - m), Y = (v) => H / 2 - v / R0 * (H / 2 - m);
  const t0 = tOut[k];
  // Earth orbit: one year centred on the epoch
  let d = '';
  for (let i = 0; i <= 120; i++) { const p = eph.at(t0 - 182 + 365.25 * i / 120), e = 3 * eph.iEarth; d += (i ? 'L' : 'M') + X(p[e]).toFixed(1) + ',' + Y(p[e + 1]).toFixed(1); }
  svg.append(el('path', { d, fill: 'none', stroke: css('--earth'), 'stroke-width': 1.5 }));
  d = '';
  S.nom.forEach((x, i) => { d += (i ? 'L' : 'M') + X(x[0]).toFixed(1) + ',' + Y(x[1]).toFixed(1); });
  svg.append(el('path', { d, fill: 'none', stroke: css('--muted'), 'stroke-width': 1, 'stroke-dasharray': '3 3', opacity: 0.7 }));
  for (const r of [1, 2, 3, 4, 5].filter((r) => r < R0)) {
    svg.append(el('circle', { cx: X(0), cy: Y(0), r: X(r) - X(0), fill: 'none', class: 'tick' }));
    svg.append(el('text', { x: X(0) + 3, y: Y(r) - 3 }, r + ' au'));
  }
  svg.append(el('circle', { cx: X(0), cy: Y(0), r: 5, fill: '#f2b705' }));
  const pe = eph.at(t0), e = 3 * eph.iEarth;
  svg.append(el('circle', { cx: X(pe[e]), cy: Y(pe[e + 1]), r: 4.5, fill: css('--earth'), stroke: css('--stage'), 'stroke-width': 1.5 }));
  if (R.mc && S.mc) {
    const { X: XX, N } = R.mc, n = model.n, mask = S.mc[k].mask; d = '';
    for (let p = 0; p < N; p++) if (mask[p]) { const o = k * N * n + p * n; d += `M${X(XX[o]).toFixed(1)},${Y(XX[o + 1]).toFixed(1)}h0`; }
    svg.append(el('path', { d, stroke: css('--mc'), 'stroke-width': 3, 'stroke-linecap': 'round', opacity: 0.6 }));
  }
  const x = S.nom[k];
  svg.append(el('path', { d: `M${X(x[0]) - 6},${Y(x[1])}h12M${X(x[0])},${Y(x[1]) - 6}v12`, stroke: css('--ink'), 'stroke-width': 1.5 }));
  svg.append(el('text', { x: 8, y: H - 8 }, fdate(t0)));
}

// ------------------------------------------------------------------ STM tables
function renderPhi() {
  if (!R.stm) return;
  const n = model.n, Phi = O.phiAt(R.stm.Phis, st.k, n);
  const nm = ['x', 'y', 'z', 'v<sub>x</sub>', 'v<sub>y</sub>', 'v<sub>z</sub>', ...model.paramNames.map((p) => p.replace(/(\d)/, '<sub>$1</sub>'))];
  let mx = 0; for (const r of Phi) for (const v of r) if (v) mx = Math.max(mx, Math.log10(Math.abs(v)));
  const ink = css('--ink');
  let h = '<div class="tblwrap"><table class="mat"><tr><th></th>' + nm.map((s) => `<th>∂/∂${s}<sub>0</sub></th>`).join('') + '</tr>';
  Phi.forEach((r, i) => {
    h += `<tr><th>${nm[i]}</th>` + r.map((v) => {
      const a = v ? Math.max(0, Math.min(1, (Math.log10(Math.abs(v)) - mx + 8) / 8)) : 0;
      return `<td title="${v.toExponential(6)}" style="background:color-mix(in srgb,${ink} ${Math.round(a * 28)}%,transparent)">${v === 0 ? '0' : Math.abs(v) >= 0.01 && Math.abs(v) < 1000 ? v.toPrecision(3) : v.toExponential(0)}</td>`;
    }).join('') + '</tr>';
  });
  $('phiTable').innerHTML = h + '</table></div><p class="small cap">Units au, au/day (and au/d² for A<sub>1</sub>, A<sub>2</sub>). Shading follows log |Φ<sub>ij</sub>|. At the epoch Φ = I. Position-from-velocity terms grow roughly linearly with time, which is the along-track stretching.</p>';
  $('phiCap').innerHTML = `Φ(t, t₀) at ${fdate(tOut[st.k])}, ${((tOut[st.k] - tOut[0]) / 365.25).toFixed(2)} years after the epoch`;
}
function renderHz() {
  if (!S.stm) return;
  const k = st.k, row = data.horizons.rows[k], s = st.scale;
  const sg = (P) => [0, 1, 2].map((i) => fsig(Math.sqrt(P[i][i]) * KM));
  const rows = [{ c: [s === 1 ? 'Horizons' : `Horizons × ${s.toLocaleString()}`, ...[13, 14, 15].map((i) => fsig(row[i] * s * KM))] },
    { c: ['STM (this page)', ...sg(S.stm[k].acn)] }];
  if (S.ut) rows.push({ c: ['sigma points', ...sg(S.ut[k].acn)] });
  if (S.mc) rows.push({ c: [`Monte Carlo (N = ${S.mc[k].alive})`, ...sg(S.mc[k].acn)] });
  $('hzTable').innerHTML = table(['', 'σ<sub>A</sub>', 'σ<sub>C</sub>', 'σ<sub>N</sub>'], rows);
  $('hzNote').textContent = s === 1 ? '' : 'Horizons only publishes the as-published covariance. A linear mapping scales exactly with the initial σ, so its numbers are multiplied by the same factor.';
  const w = S.hzWorst;
  $('hzAgree').textContent = `Over all ${tOut.length} epochs from ${fdate(tOut[0])} to ${fdate(tOut[tOut.length - 1])}, this page’s STM σ differs from Horizons by at most ${w.map((v) => (v * 100).toFixed(v < 0.001 ? 3 : 2) + '%').join(' / ')} (A / C / N).`;
}

// ------------------------------------------------------------------ UT weights
function renderWeights() {
  const n = model.n, w = O.utWeights(n, 10 ** st.la, st.beta, st.kappa);
  $('oA').textContent = (10 ** st.la).toPrecision(2); $('oB').textContent = st.beta.toFixed(1); $('oKap').textContent = st.kappa.toFixed(1);
  const bad = (v) => v < 0 ? `<b style="color:var(--stm)">${v.toPrecision(4)}</b>` : v.toPrecision(4);
  const sumW = Array.from(w.Wm).reduce((a, b) => a + b, 0);
  $('wTable').innerHTML = table(['n', 'points 2n+1', 'λ', 'spread γ = √(n+λ) (σ)', 'W<sub>0</sub><sup>(m)</sup>', 'W<sub>0</sub><sup>(c)</sup>', 'W<sub>i</sub> (each)', 'Σ W<sup>(m)</sup>', 'E[z⁴] = n+λ (Gaussian: 3)'],
    [{ c: [n, 2 * n + 1, w.lam.toPrecision(4), w.gamma.toPrecision(3), bad(w.Wm[0]), bad(w.Wc[0]), w.Wm[1].toPrecision(4), sumW.toFixed(6), (n + w.lam).toPrecision(4)] }]);
  renderToy();
  $('wNote').textContent = n > 6 ? `This solution also estimates ${model.paramNames.join(' and ')}, so the state has n = ${n} entries and the transform uses ${2 * n + 1} points.` : '';
}


// ------------------------------------------------------------------ 2-D toy
function renderToy() {
  const w = O.utWeights(2, 10 ** st.la, st.beta, st.kappa), g = w.gamma;
  $('oRho').textContent = st.rho.toFixed(2);
  const sx = 1, sy = 0.6, P = [[sx * sx, st.rho * sx * sy], [st.rho * sx * sy, sy * sy]];
  const sets = { chol: O.matrixSqrt(P, 'chol'), sym: O.matrixSqrt(P, 'sym') };
  const S = sets[st.sqrt], other = sets[st.sqrt === 'chol' ? 'sym' : 'chol'];
  const ut = css('--ut'), ink = css('--ink'), mut = css('--muted');
  const pts = (M) => [[0, 0], [g * M[0][0], g * M[1][0]], [g * M[0][1], g * M[1][1]], [-g * M[0][0], -g * M[1][0]], [-g * M[0][1], -g * M[1][1]]];
  const panel = (svg, R, draw) => {
    const W = 360, H = 300, m = 14;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
    const sc = Math.min(W - 2 * m, H - 2 * m) / (2 * R), X = (v) => W / 2 + v * sc, Y = (v) => H / 2 - v * sc;
    svg.append(el('line', { x1: m, x2: W - m, y1: Y(0), y2: Y(0), class: 'tick' }), el('line', { x1: X(0), x2: X(0), y1: m, y2: H - m, class: 'tick' }));
    draw(X, Y, sc);
  };
  const dia = (svg, x, y, fill, lab) => {
    const s5 = 6; svg.append(el('path', { d: `M${x},${y - s5}L${x + s5},${y}L${x},${y + s5}L${x - s5},${y}Z`, fill: fill || css('--stage'), stroke: fill ? css('--stage') : mut, 'stroke-width': 1.5 }));
    if (lab) svg.append(el('text', { x: x + 8, y: y - 7, class: 'val' }, lab));
  };
  const labs = ['0', '+1', '+2', '−1', '−2'];
  if (!(g > 0)) { for (const id of ['pZ', 'pX']) { const v = $(id); v.setAttribute('viewBox', '0 0 360 300'); v.replaceChildren(el('text', { x: 180, y: 150, 'text-anchor': 'middle' }, 'n + λ ≤ 0 for n = 2: no real spread')); } return; }
  const Rz = Math.max(g, 1) * 1.3;
  panel($('pZ'), Rz, (X, Y, sc) => {
    const svg = $('pZ');
    svg.append(el('circle', { cx: X(0), cy: Y(0), r: sc, fill: 'none', stroke: mut, 'stroke-width': 1.5 }));
    svg.append(el('circle', { cx: X(0), cy: Y(0), r: g * sc, fill: 'none', stroke: ut, 'stroke-width': 1.5, 'stroke-dasharray': '5 4' }));
    pts([[1, 0], [0, 1]]).forEach((p, i) => dia(svg, X(p[0]), Y(p[1]), ut, labs[i]));
    svg.append(el('text', { x: 8, y: 16 }, `z-space, γ = ${g.toFixed(2)}`));
  });
  // state space: isotropic scale covering the gamma-sigma ellipse
  const ell = (k) => ellipsePts(P, [0, 0], k);
  const big = ell(Math.max(g, 1)), Rx = Math.max(...big.map((p) => Math.max(Math.abs(p[0]), Math.abs(p[1] * 300 / 360)))) * 1.15;
  panel($('pX'), Rx, (X, Y) => {
    const svg = $('pX'), poly = (pp, st2) => svg.append(el('polyline', { points: pp.map((p) => `${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join(' '), fill: 'none', ...st2 }));
    poly(ell(1), { stroke: mut, 'stroke-width': 1.5 });
    poly(ell(g), { stroke: ut, 'stroke-width': 1.5, 'stroke-dasharray': '5 4' });
    pts(other).slice(1).forEach((p) => dia(svg, X(p[0]), Y(p[1]), null));
    for (const j of [0, 1]) {
      const x2 = X(S[0][j]), y2 = Y(S[1][j]), ang = Math.atan2(y2 - Y(0), x2 - X(0)), h = 7;
      svg.append(el('line', { x1: X(0), y1: Y(0), x2, y2, stroke: ink, 'stroke-width': 1.5 }));
      svg.append(el('path', { d: `M${x2},${y2}L${x2 - h * Math.cos(ang - 0.4)},${y2 - h * Math.sin(ang - 0.4)}L${x2 - h * Math.cos(ang + 0.4)},${y2 - h * Math.sin(ang + 0.4)}Z`, fill: ink }));
      const mx = (X(0) + x2) / 2, my = (Y(0) + y2) / 2; svg.append(el('text', { x: mx + 11 * Math.sin(ang), y: my - 11 * Math.cos(ang) + 4, 'text-anchor': 'middle', class: 'val' }, `s${j + 1}`));
    }
    pts(S).forEach((p, i) => dia(svg, X(p[0]), Y(p[1]), ut, labs[i]));
    svg.append(el('text', { x: 8, y: 16 }, `x-space, ${st.sqrt === 'chol' ? 'Cholesky L' : 'symmetric root'}`));
  });
  $('lToy').innerHTML = swatch('dia', ut, `sigma points (${st.sqrt === 'chol' ? 'Cholesky' : 'symmetric'})`) + `<span><i class="sw dia" style="color:${css('--stage')};outline:1.5px solid ${mut};outline-offset:-1px"></i>${st.sqrt === 'chol' ? 'symmetric' : 'Cholesky'} root, for comparison</span>`
    + swatch('line', mut, '1σ') + swatch('dash', ut, 'γσ') + `<span class="small">Labels: +i is x̄ + γ s<sub>i</sub>, −i is x̄ − γ s<sub>i</sub>. Both sets have identical mean and covariance.</span>`;
}

// ------------------------------------------------------------------ time series
function seriesPlot(svg, kind) {
  const W = 500, H = 300, m = { l: 52, r: 12, t: 12, b: 30 }, K = tOut.length, c = st.comp;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
  if (!S.stm) return;
  const series = [];
  const sgm = (arr) => arr.map((o) => Math.sqrt(o.acn[c][c]) * KM);
  if (kind === 'sig') {
    if (S.mc) series.push({ name: 'Monte Carlo', v: sgm(S.mc), color: css('--mc'), w: 4, op: 0.55 });
    series.push({ name: 'STM', v: sgm(S.stm), color: css('--stm'), dash: '6 4', w: 2 });
    if (S.ut) series.push({ name: 'sigma points', v: sgm(S.ut), color: css('--ut'), w: 2 });
    series.push({ name: st.scale === 1 ? 'Horizons' : 'Horizons × s', v: data.horizons.rows.map((r) => r[13 + c] * st.scale * KM), color: css('--hz'), dots: true });
  } else {
    if (S.cov) {
      series.push({ name: 'Gaussian fit to the Monte Carlo', v: S.cov.mc.map((v) => v * 100), color: css('--mc'), w: 4, op: 0.55 });
      series.push({ name: 'STM', v: S.cov.stm.map((v) => v * 100), color: css('--stm'), dash: '6 4', w: 2 });
      if (S.ut && S.cov.ut.length) series.push({ name: 'sigma points', v: S.cov.ut.map((v) => v * 100), color: css('--ut'), w: 2 });
    }
  }
  const tx0 = tOut[0], tx1 = tOut[K - 1];
  const X = (t) => m.l + (t - tx0) / (tx1 - tx0) * (W - m.l - m.r);
  let y0, y1, Y;
  if (kind === 'sig') {
    const all = series.flatMap((s) => s.v).filter((v) => v > 0 && Number.isFinite(v));
    y0 = Math.floor(Math.log10(Math.min(...all))); y1 = Math.ceil(Math.log10(Math.max(...all)));
    if (y1 === y0) y1++;
    Y = (v) => H - m.b - (Math.log10(Math.max(v, 10 ** y0)) - y0) / (y1 - y0) * (H - m.t - m.b);
    const stp = Math.ceil((y1 - y0) / 6);
    for (let e = y0; e <= y1; e += stp) { svg.append(el('line', { x1: m.l, x2: W - m.r, y1: Y(10 ** e), y2: Y(10 ** e), class: 'tick' })); svg.append(el('text', { x: m.l - 6, y: Y(10 ** e) + 4, 'text-anchor': 'end' }, fkm(10 ** e))); }
  } else {
    y0 = 0; y1 = 100; Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    for (const v of [0, 25, 50, 75, 100]) { svg.append(el('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'tick' })); svg.append(el('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, v + '%')); }
    svg.append(el('line', { x1: m.l, x2: W - m.r, y1: Y(99.73), y2: Y(99.73), stroke: css('--ink'), 'stroke-width': 1, 'stroke-dasharray': '2 3' }));
    svg.append(el('text', { x: m.l + 4, y: Y(99.73) + 13, class: 'val' }, 'ideal 99.73%'));
    if (!S.cov) svg.append(el('text', { x: (W + m.l) / 2, y: H / 2, 'text-anchor': 'middle' }, 'waiting for the Monte Carlo…'));
  }
  // year ticks
  const ya = jdToDate(tx0).getUTCFullYear(), yb = jdToDate(tx1).getUTCFullYear(), ystep = Math.max(1, Math.ceil((yb - ya) / 6));
  for (let y = ya + 1; y <= yb; y += ystep) { const t = Date.UTC(y, 0, 1) / 864e5 + 2440587.5; svg.append(el('line', { x1: X(t), x2: X(t), y1: H - m.b, y2: H - m.b + 4, class: 'axis' })); svg.append(el('text', { x: X(t), y: H - m.b + 16, 'text-anchor': 'middle' }, y)); }
  svg.append(el('line', { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, class: 'axis' }));
  // series
  for (const s of series) {
    if (s.dots) {
      let d = ''; for (let k = 0; k < K; k += 6) d += `M${X(tOut[k]) + 3.2},${Y(s.v[k])}a3.2,3.2 0 1,0 -6.4,0a3.2,3.2 0 1,0 6.4,0`;
      svg.append(el('path', { d, fill: css('--stage'), stroke: s.color, 'stroke-width': 1.3 }));
    } else {
      let d = '', pen = false;
      for (let k = 0; k < K; k++) { const v = s.v[k]; if (!Number.isFinite(v)) { pen = false; continue; } d += (pen ? 'L' : 'M') + X(tOut[k]).toFixed(1) + ',' + Y(v).toFixed(1); pen = true; }
      svg.append(el('path', { d, fill: 'none', stroke: s.color, 'stroke-width': s.w, 'stroke-dasharray': s.dash || '', opacity: s.op || 1, 'stroke-linejoin': 'round' }));
    }
  }
  // cursor
  svg.append(el('line', { x1: X(tOut[st.k]), x2: X(tOut[st.k]), y1: m.t, y2: H - m.b, stroke: css('--ink'), 'stroke-width': 1, opacity: 0.5 }));
  // hover / click target
  const hit = el('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'transparent', style: 'cursor:crosshair' });
  const kAt = (ev) => { const b = svg.getBoundingClientRect(), fx = (ev.clientX - b.left) / b.width * W; let best = 0; for (let k = 0; k < K; k++) if (Math.abs(X(tOut[k]) - fx) < Math.abs(X(tOut[best]) - fx)) best = k; return best; };
  hit.addEventListener('mousemove', (ev) => {
    const k = kAt(ev), unit = kind === 'sig' ? ' km' : '%';
    showTip(ev, `<b>${fdate(tOut[k])}</b><br>` + series.map((s) => `${swatch(s.dots ? 'ring' : s.dash ? 'dash' : 'line', s.color, '')}${s.name}: ${kind === 'sig' ? fsig(s.v[k]) : Number.isFinite(s.v[k]) ? s.v[k].toFixed(1) : '—'}${unit}`).join('<br>'));
  });
  hit.addEventListener('mouseleave', hideTip);
  hit.addEventListener('click', (ev) => setK(kAt(ev)));
  svg.append(hit);
}

function renderSummary() {
  seriesPlot($('pSig'), 'sig'); seriesPlot($('pCov'), 'cov');
  $('lSum').innerHTML = swatch('line', css('--mc'), 'Monte Carlo') + swatch('dash', css('--stm'), 'STM') + swatch('line', css('--ut'), 'sigma points') + swatch('ring', css('--hz'), st.scale === 1 ? 'Horizons' : 'Horizons × s')
    + '<span class="small">Click a chart to move the epoch.</span>';
  const k = st.k;
  if (S.cov && S.mc) {
    const off = (c) => Math.hypot(...[0, 1, 2].map((i) => c[i] - S.mc[k].c[i]));
    const row = (name, cov, c) => ({ c: [name, Number.isFinite(cov) ? (cov * 100).toFixed(1) + '%' : '—', fsig(off(c))] });
    $('sumTable').innerHTML = `<div class="small" style="margin:8px 0 4px">At ${fdate(tOut[k])}: share of samples inside each 3σ ellipsoid, and how far each method’s centre sits from the Monte Carlo mean</div>` +
      table(['method', 'inside 3σ', 'centre offset (km)'], [row('STM (centre = nominal)', S.cov.stm[k], [0, 0, 0]), ...(S.ut ? [row('sigma points', S.cov.ut[k], S.ut[k].c)] : []), { cls: 'ref', c: ['Gaussian fit to the Monte Carlo', (S.cov.mc[k] * 100).toFixed(1) + '%', '0'] }]);
  } else $('sumTable').innerHTML = '';
}

// ------------------------------------------------------------------ SPK packaging
function naifBase() { return 50000000; }
function kernelText() {
  const n = model.n, w = R.ut ? R.ut : O.utWeights(n, 10 ** st.la, st.beta, st.kappa), M = 2 * n + 1, tag = data.key.toUpperCase();
  const ids = Array.from({ length: M }, (_, i) => naifBase() + i), names = ids.map((_, i) => `'${tag}_SP${String(i).padStart(2, '0')}'`);
  const f = (v) => (+v).toExponential(15).replace('e', 'D');
  const lines = [
    `Sigma-point (unscented transform) ensemble for ${data.name}`,
    `Source orbit: JPL SBDB solution ${data.sbdb.orbit_id} (${data.sbdb.soln_date}), covariance epoch JD ${data.sbdb.epoch} TDB`,
    `${st.scale !== 1 ? `Initial covariance inflated by sigma x ${st.scale}.\n` : ''}State: ${['x', 'y', 'z', 'vx', 'vy', 'vz', ...model.paramNames].join(', ')}  (n = ${n}, ${M} points)`,
    `Point 0 is the mean; points 1..${n} are mean + sqrt(n+lambda) L(:,i); points ${n + 1}..${2 * n} are mean - sqrt(n+lambda) L(:,i).`,
    `Recombine: mean = sum Wm(i) X(i);  P = sum Wc(i) (X(i)-mean)(X(i)-mean)^T`,
    ``, `\\begindata`, ``,
    `   NAIF_BODY_NAME += ( ${names.join(',\n                       ')} )`,
    `   NAIF_BODY_CODE += ( ${ids.join(',\n                       ')} )`, ``,
    `   SIGMA_POINT_BODIES  = ( ${ids.join(', ')} )`,
    `   SIGMA_POINT_WM      = ( ${Array.from(w.Wm, f).join(',\n                           ')} )`,
    `   SIGMA_POINT_WC      = ( ${Array.from(w.Wc, f).join(',\n                           ')} )`,
    `   SIGMA_POINT_ALPHA   = ${f(10 ** st.la)}`, `   SIGMA_POINT_BETA    = ${f(st.beta)}`, `   SIGMA_POINT_KAPPA   = ${f(st.kappa)}`, `   SIGMA_POINT_SQRT    = '${st.sqrt === 'sym' ? 'SYMMETRIC_CORRELATION' : 'CHOLESKY_LOWER'}'`,
    `   SIGMA_POINT_N       = ${n}`, `   SIGMA_POINT_FRAME   = 'ECLIPJ2000'`, `   SIGMA_POINT_CENTER  = 10`,
    `   SIGMA_POINT_EPOCH   = @${fdate(data.sbdb.epoch)}T00:00:00`, ``, `\\begintext`, ``];
  return lines.join('\n');
}
function download(name, text) {
  const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([text], { type: 'text/plain' })); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
function stmCSV() {
  const n = model.n, nm = ['x', 'y', 'z', 'vx', 'vy', 'vz', ...model.paramNames];
  let s = `# State transition matrix Phi(t, t0) for ${data.name}, heliocentric ECLIPJ2000, units au, au/day${model.paramNames.length ? ', au/day^2' : ''}\n# t0 = JD ${tOut[0]} TDB.  P(t) = Phi P0 Phi^T.\n# P0 (row-major${st.scale !== 1 ? `, inflated by sigma x ${st.scale}` : ''}):\n`;
  for (const r of S.P0) s += '# ' + r.map((v) => v.toExponential(15)).join(',') + '\n';
  s += 'jd_tdb,' + nm.flatMap((a) => nm.map((b) => `d${a}/d${b}0`)).join(',') + '\n';
  for (let k = 0; k < tOut.length; k++) s += tOut[k] + ',' + Array.from(R.stm.Phis.subarray(k * n * n, (k + 1) * n * n), (v) => v.toExponential(15)).join(',') + '\n';
  return s;
}
function sigmaCSV() {
  const { X, M } = R.ut, n = model.n;
  let s = `# Sigma-point states for ${data.name}: heliocentric ECLIPJ2000, km and km/s, TDB. NAIF IDs ${naifBase()}..${naifBase() + M - 1}\nnaif_id,point,jd_tdb,x,y,z,vx,vy,vz\n`;
  for (let p = 0; p < M; p++) for (let k = 0; k < tOut.length; k++) {
    const o = k * M * n + p * n;
    s += `${naifBase() + p},${p},${tOut[k]},` + [0, 1, 2].map((i) => (X[o + i] * KM).toFixed(6)).join(',') + ',' + [3, 4, 5].map((i) => (X[o + i] * KM / 86400).toFixed(9)).join(',') + '\n';
  }
  return s;
}

// ------------------------------------------------------------------ render
function renderLegends() {
  const mc = swatch('dot', css('--mc'), `Monte Carlo samples${R.mc ? ` (N = ${R.mc.N})` : ''}`), nom = '<span>✛ nominal trajectory</span>', mean = '<span>○ Monte Carlo mean</span>';
  $('lMC').innerHTML = mc + nom + mean;
  $('lSTM').innerHTML = mc + swatch('dash', css('--stm'), 'STM 1σ and 3σ') + nom + mean;
  $('lUT').innerHTML = mc + swatch('dia', css('--ut'), `${2 * model.n + 1} sigma points`) + swatch('line', css('--ut'), 'sigma-point 1σ and 3σ') + `<span><b style="color:${css('--ut')}">✕</b> sigma-point mean</span>` + nom + mean;
  const y = ((tOut[st.k] - tOut[0]) / 365.25).toFixed(2);
  $('capMC').textContent = `Offsets from the nominal trajectory at ${fdate(tOut[st.k])} (${y} yr after the epoch).${st.equal ? '' : ' Axes are scaled independently. Tick “equal axis scales” to see the true shape.'}`;
}
function renderEpoch() {
  $('oK').textContent = `${fdate(tOut[st.k])}  (+${((tOut[st.k] - tOut[0]) / 365.25).toFixed(2)} yr)`;
  orbitPlot();
  localPlot($('pMC'), { mean: true, W: 600, H: 500 });
  localPlot($('pSTM'), { stm: true });
  localPlot($('pUT'), { ut: true });
  renderPhi(); renderHz(); renderSummary(); renderLegends();
}
function renderAll() {
  renderWeights(); renderCart(); renderEpoch();
  $('tkPreview').textContent = R.ut ? kernelText() : 'waiting for the sigma points…';
}
function setK(k) { st.k = Math.max(0, Math.min(tOut.length - 1, k)); $('gK').value = st.k; renderEpoch(); }

// ------------------------------------------------------------------ load / controls
async function loadObject(kpos) {
  data = await (await fetch(`data/${st.key}.json`)).json();
  model = O.makeModel(data, st.useParams); eph = model.eph; tOut = data.horizons.rows.map((r) => r[0]);
  $('gK').max = tOut.length - 1;
  st.k = kpos === 1 ? tOut.length - 1 : kpos > 1 ? kpos : 0; $('gK').value = st.k;
  $('gParamsWrap').style.display = model.allParamNames.length ? '' : 'none';
  $('uK').min = -(model.n - 0.5); if (st.kappa < -(model.n - 0.5)) st.kappa = 0;
  $('gJumps').innerHTML = JUMPS[st.key].map(([lab, t], i) => `<button class="jump" data-i="${i}">${lab}</button> `).join('');
  $('gJumps').querySelectorAll('button').forEach((b) => b.onclick = () => {
    const t = JUMPS[st.key][+b.dataset.i][1]; let best = 0;
    for (let k = 0; k < tOut.length; k++) if (Math.abs(tOut[k] - t) < Math.abs(tOut[best] - t)) best = k;
    setK(t === Infinity ? tOut.length - 1 : best);
  });
  $('dataStamp').textContent = `${data.name}: SBDB solution ${data.sbdb.orbit_id}, Horizons source ${data.horizons.source}, fetched ${data.fetched}.`;
  renderSolution();
  setup();
  renderAll();
}
$('gObj').onchange = () => { st.key = $('gObj').value; loadObject(0); };
$('gScale').onchange = () => { st.scale = +$('gScale').value; setup(); renderAll(); };
$('gN').onchange = () => { st.N = +$('gN').value; setup(); renderAll(); };
$('gParams').onchange = () => { st.useParams = $('gParams').checked; model = O.makeModel(data, st.useParams); eph = model.eph; $('uK').min = -(model.n - 0.5); setup(); renderAll(); };
$('gK').oninput = () => setK(+$('gK').value);
let playing = null;
$('gPlay').onclick = () => {
  if (playing) { clearInterval(playing); playing = null; $('gPlay').textContent = '▶ play'; return; }
  if (st.k >= tOut.length - 1) setK(0);
  $('gPlay').textContent = '❚❚ pause';
  playing = setInterval(() => { if (st.k >= tOut.length - 1) { $('gPlay').click(); return; } setK(st.k + 1); }, 90);
};
document.querySelectorAll('input[name=plane]').forEach((r) => r.onchange = () => { st.plane = r.value; renderEpoch(); });
document.querySelectorAll('input[name=comp]').forEach((r) => r.onchange = () => { st.comp = +r.value; renderSummary(); });
$('equal').onchange = () => { st.equal = $('equal').checked; renderEpoch(); };
let utTimer = null;
const utChange = () => { st.la = +$('uA').value; st.beta = +$('uB').value; st.kappa = +$('uK').value; renderWeights(); clearTimeout(utTimer); utTimer = setTimeout(rerunUT, 150); };
['uA', 'uB', 'uK'].forEach((id) => $(id).oninput = utChange);
document.querySelectorAll('input[name=sqrt]').forEach((r) => r.onchange = () => { st.sqrt = r.value; renderToy(); rerunUT(); });
$('tRho').oninput = () => { st.rho = +$('tRho').value; renderToy(); };
$('uReset').onclick = () => { $('uA').value = 0; $('uB').value = 2; $('uK').value = 0; utChange(); };
$('dlSTM').onclick = () => R.stm && download(`${data.key}_stm.csv`, stmCSV());
$('dlSig').onclick = () => R.ut && download(`${data.key}_sigma_points.csv`, sigmaCSV());
$('dlTK').onclick = () => R.ut && download(`${data.key}_sigma_points.tk`, kernelText());
document.querySelectorAll('[data-preset]').forEach((a) => a.onclick = (ev) => {
  ev.preventDefault();
  const [key, scale, kpos] = a.dataset.preset.split(',');
  st.scale = +scale; $('gScale').value = scale;
  if (key !== st.key) { st.key = key; $('gObj').value = key; loadObject(+kpos); }
  else { setK(+kpos === 1 ? tOut.length - 1 : +kpos > 1 ? +kpos : 0); setup(); renderAll(); }
  $('global').scrollIntoView({ behavior: 'smooth', block: 'nearest' });
});

const mathOpts = { delimiters: [{ left: '$$', right: '$$', display: true }, { left: '\\(', right: '\\)', display: false }], throwOnError: false };
function renderMath() { renderMathInElement(document.body, mathOpts); }
if (window.renderMathInElement) renderMath(); else addEventListener('load', renderMath);
loadObject(0);
