import DATA from './data.js';

const $ = (id) => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const el = (tag, attrs = {}, text) => { const e = document.createElementNS(NS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (text != null) e.textContent = text; return e; };
const f = (v, d = 2) => (Number.isFinite(v) ? v.toFixed(d) : '—');
const sci = (v, d = 2) => (Number.isFinite(v) ? v.toExponential(d) : '—');
const sgn = (v, d = 1) => (v >= 0 ? '+' : '−') + Math.abs(v).toFixed(d);
const ARC = Math.PI / 180 / 3600, DEG = 180 / Math.PI;
const swatch = (kind, color, text) => `<span><i class="sw ${kind}" style="border-color:${color};color:${color}"></i>${text}</span>`;
const sup = (v) => { const [m, e] = v.toExponential(1).split('e'); return `${m}×10<sup>${parseInt(e)}</sup>`; };

// ---------------------------------------------------------------- data decoding
function dec(s, T) { const b = atob(s), u = new Uint8Array(b.length); for (let i = 0; i < b.length; i++) u[i] = b.charCodeAt(i); return new T(u.buffer); }
const CASES = {};
for (const n of ['4', '7']) {
  const D = DATA.cases[n]; const N = D.N;
  const C = { n, D, N, m: D.m, rho: D.rho, rhod: D.rhod, ci: D.ci, tf: D.tf };
  C.lgrms = dec(D.grid.lgrms, Int16Array); C.flags = dec(D.grid.flags, Uint8Array); C.lgdf = dec(D.grid.lgdf, Int16Array);
  C.tF = dec(D.grid.tf, Int16Array); C.lgds = dec(D.grid.lgds, Int16Array);
  C.nu = dec(D.coarse.nu, Int16Array); C.dA = dec(D.coarse.dA, Int16Array); C.trk = dec(D.coarse.trk, Int16Array); C.dist = dec(D.coarse.dist, Int16Array);
  C.att = attributable(D);
  CASES[n] = C;
}

// ---------------------------------------------------------------- attributable (weighted straight-line fit, as in section 2)
function wrap(a) { return ((a + Math.PI) % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI) - Math.PI; }
function attributable(D) {
  const o = D.obs, N = o.utc.length;
  const a = o.ra.map((v) => v / DEG), d = o.dec.map((v) => v / DEG);
  const aref = a[0], dref = d[0], cd = Math.cos(dref);
  const tau = o.tau_min;                                   // minutes since the mean epoch
  const x = a.map((v) => wrap(v - aref) * cd / ARC), y = d.map((v) => (v - dref) / ARC);   // arcsec
  let S0 = 0, S1 = 0, S2 = 0;
  for (let k = 0; k < N; k++) { const w = 1 / o.sigma[k] ** 2; S0 += w; S1 += w * tau[k]; S2 += w * tau[k] ** 2; }
  const det = S0 * S2 - S1 * S1, G = [[S2 / det, -S1 / det], [-S1 / det, S0 / det]];     // (M^T W M)^-1
  const fit = (v) => { let b0 = 0, b1 = 0; for (let k = 0; k < N; k++) { const w = 1 / o.sigma[k] ** 2; b0 += w * v[k]; b1 += w * tau[k] * v[k]; } return [G[0][0] * b0 + G[0][1] * b1, G[1][0] * b0 + G[1][1] * b1]; };
  const [x0, xd] = fit(x), [y0, yd] = fit(y);
  const rx = x.map((v, k) => v - x0 - xd * tau[k]), ry = y.map((v, k) => v - y0 - yd * tau[k]);
  let chi2 = 0; for (let k = 0; k < N; k++) chi2 += (rx[k] ** 2 + ry[k] ** 2) / o.sigma[k] ** 2;
  return { N, a, d, aref, dref, cd, tau, x, y, x0, xd, y0, yd, rx, ry, chi2, dof: 2 * N - 4, G,
    alpha: (aref + x0 * ARC / cd) * DEG, delta: (dref + y0 * ARC) * DEG,
    adot: xd / cd, ddot: yd };                              // arcsec/min
}

// ---------------------------------------------------------------- SVG chart helper
function niceStep(span, target = 6) { const raw = span / target, p = 10 ** Math.floor(Math.log10(raw)), m = raw / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p; }
function chart(svg, o) {
  const W = o.W || 760, H = o.H || 300, m = Object.assign({ l: 56, r: 14, t: 14, b: 40 }, o.m || {});
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.innerHTML = '';
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  const lx = (v) => (o.xlog ? (Math.log10(v) - Math.log10(o.xr[0])) / (Math.log10(o.xr[1]) - Math.log10(o.xr[0])) : (v - o.xr[0]) / (o.xr[1] - o.xr[0]));
  const ly = (v) => (o.ylog ? (Math.log10(v) - Math.log10(o.yr[0])) / (Math.log10(o.yr[1]) - Math.log10(o.yr[0])) : (v - o.yr[0]) / (o.yr[1] - o.yr[0]));
  const X = (v) => m.l + lx(v) * pw, Y = (v) => m.t + (1 - ly(v)) * ph;
  const g = el('g'); svg.appendChild(g);
  const ticks = (r, log, step) => {
    const t = [];
    if (log) { for (let e = Math.ceil(Math.log10(r[0]) - 1e-9); e <= Math.floor(Math.log10(r[1]) + 1e-9); e++) t.push(10 ** e); }
    else { const s = step || niceStep(r[1] - r[0]); for (let v = Math.ceil(r[0] / s - 1e-9) * s; v <= r[1] + 1e-9; v += s) t.push(Math.abs(v) < s * 1e-9 ? 0 : v); }
    return t;
  };
  for (const v of ticks(o.xr, o.xlog, o.xstep)) { g.appendChild(el('line', { x1: X(v), x2: X(v), y1: m.t, y2: m.t + ph, class: 'tick' })); g.appendChild(el('text', { x: X(v), y: H - m.b + 15, 'text-anchor': 'middle' }, o.xlog ? '1e' + Math.round(Math.log10(v)) : String(+v.toPrecision(6)))); }
  for (const v of ticks(o.yr, o.ylog, o.ystep)) { g.appendChild(el('line', { x1: m.l, x2: m.l + pw, y1: Y(v), y2: Y(v), class: 'tick' })); g.appendChild(el('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, o.ylog ? '1e' + Math.round(Math.log10(v)) : String(+v.toPrecision(6)))); }
  g.appendChild(el('rect', { x: m.l, y: m.t, width: pw, height: ph, fill: 'none', class: 'axis' }));
  if (o.xl) g.appendChild(el('text', { x: m.l + pw / 2, y: H - 5, 'text-anchor': 'middle' }, o.xl));
  if (o.yl) g.appendChild(el('text', { transform: `translate(14 ${m.t + ph / 2}) rotate(-90)`, 'text-anchor': 'middle' }, o.yl));
  const clip = 'clip' + Math.random().toString(36).slice(2); const cp = el('clipPath', { id: clip }); cp.appendChild(el('rect', { x: m.l, y: m.t, width: pw, height: ph })); svg.appendChild(cp);
  const gd = el('g', { 'clip-path': `url(#${clip})` }); svg.appendChild(gd);
  const api = { X, Y, W, H, m, pw, ph, g, gd,
    line(pts, attrs = {}) { const p = pts.filter((q) => Number.isFinite(q[0]) && Number.isFinite(q[1])); if (!p.length) return; gd.appendChild(el('path', Object.assign({ d: 'M' + p.map((q) => `${X(q[0]).toFixed(1)},${Y(q[1]).toFixed(1)}`).join('L'), fill: 'none', 'stroke-width': 1.6 }, attrs))); },
    dots(pts, r, attrs = {}) { for (const q of pts) gd.appendChild(el('circle', Object.assign({ cx: X(q[0]), cy: Y(q[1]), r }, attrs))); },
    bars(pts, half, attrs = {}) { for (const q of pts) gd.appendChild(el('line', Object.assign({ x1: X(q[0]), x2: X(q[0]), y1: Y(q[1] - half), y2: Y(q[1] + half), 'stroke-width': 1.3 }, attrs))); },
    text(x, y, s, attrs = {}) { const t = el('text', Object.assign({ x: X(x), y: Y(y) }, attrs), s); gd.appendChild(t); return t; },
  };
  return api;
}

// ---------------------------------------------------------------- polynomial fit helper (weighted, small)
function polyfit(t, v, sig, deg) {
  const n = t.length, p = deg + 1, A = Array.from({ length: p }, () => new Array(p).fill(0)), b = new Array(p).fill(0);
  for (let k = 0; k < n; k++) { const w = 1 / sig[k] ** 2; for (let i = 0; i < p; i++) { b[i] += w * v[k] * t[k] ** i; for (let j = 0; j < p; j++) A[i][j] += w * t[k] ** (i + j); } }
  const Ai = inv(A); const c = Ai.map((row) => row.reduce((s, a, j) => s + a * b[j], 0));
  return { c, cov: Ai };
}
function inv(A) {
  const n = A.length, M = A.map((r, i) => [...r, ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
  for (let i = 0; i < n; i++) { let p = i; for (let r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r; [M[i], M[p]] = [M[p], M[i]]; const d = M[i][i]; for (let j = 0; j < 2 * n; j++) M[i][j] /= d; for (let r = 0; r < n; r++) if (r !== i) { const q = M[r][i]; for (let j = 0; j < 2 * n; j++) M[r][j] -= q * M[i][j]; } }
  return M.map((r) => r.slice(n));
}

// ---------------------------------------------------------------- global state
const st = { n: '4', a: 0, b: 0, crit: 'fwd' };
const demoIdx = (C, m) => [Math.max(0, Math.min(49, Math.round((m.i - 1) / 4))), Math.max(0, Math.min(49, Math.round((m.j - 1) / 4)))];
{ const [a, b] = demoIdx(CASES['4'], CASES['4'].D.demo.models[0]); st.a = a; st.b = b; }
const C0 = () => CASES[st.n];
const sel = () => { const C = C0(); const i = C.ci[st.a], j = C.ci[st.b]; return { C, i, j, rho: C.rho[i], rhod: C.rhod[j], idx: i * 200 + j, cidx: st.a * 50 + st.b }; };
const rmsAt = (C, idx) => (C.lgrms[idx] === -32768 ? NaN : 10 ** (C.lgrms[idx] / 1000));

// ---------------------------------------------------------------- viridis
const VIR = [[68, 1, 84], [72, 40, 120], [62, 74, 137], [49, 104, 142], [38, 130, 142], [31, 158, 137], [53, 183, 121], [110, 206, 88], [181, 222, 43], [253, 231, 37]];
function viridis(t) { t = Math.max(0, Math.min(1, t)) * (VIR.length - 1); const i = Math.min(VIR.length - 2, Math.floor(t)), u = t - i; return VIR[i].map((v, k) => v + (VIR[i + 1][k] - v) * u); }

// ---------------------------------------------------------------- 1. observation table, sky path, time series
function renderObs() {
  const D = CASES['7'].D.obs;
  let h = '<table class="est"><tr><th class="l">#</th><th class="l">UTC</th><th>RA [deg]</th><th>Dec [deg]</th><th class="l">stn</th><th>σ [″]</th><th class="l">tracklet</th><th>t − t₁ [min]</th><th class="l">used in</th></tr>';
  D.utc.forEach((u, k) => { h += `<tr><td class="l">${k + 1}</td><td class="l">${u.replace('T', ' ').slice(0, 23)}</td><td>${D.ra[k].toFixed(5)}</td><td>${D.dec[k].toFixed(5)}</td><td class="l">${D.stn[k]}</td><td>${D.sigma[k].toFixed(2)}</td><td class="l">${k < 4 ? '1 (' + D.trk[k].slice(-3) + ')' : '2 (' + D.trk[k].slice(-3) + ')'}</td><td>${D.tmin[k].toFixed(2)}</td><td class="l">${k < 4 ? 'both cases' : 'two tracklets only'}</td></tr>`; });
  $('obsTable').innerHTML = h + '</table>';
  const A = CASES['7'].att, cd = A.cd, col = (k) => (k < 4 ? css('--c-t1') : css('--c-t2'));
  const px = A.x.map((v) => v / 60), py = A.y.map((v) => v / 60);       // arcmin from first obs
  const c = chart($('cPath'), { H: 190, xr: [-11.5, 1], yr: [-1.2, 1.2], xl: 'Δα cos δ from the first observation [arcmin]', yl: 'Δδ [arcmin]', xstep: 2, ystep: 0.5, m: { l: 56, r: 14, t: 10, b: 38 } });
  px.forEach((x, k) => c.dots([[x, py[k]]], 5, { fill: col(k), stroke: css('--panel'), 'stroke-width': 1 }));
  c.line(px.map((x, k) => [x, py[k]]), { stroke: css('--muted'), 'stroke-dasharray': '3 3', 'stroke-width': 1 });
  $('lPath').innerHTML = swatch('box', css('--c-t1'), 'first tracklet (obs 1–4)') + swatch('box', css('--c-t2'), 'second tracklet (obs 5–7)');
  // alpha(t), delta(t)
  const t = D.tmin, F = CASES;
  for (const [id, key, lab, fitkey] of [['cRA', 'ra', 'RA α [deg]', 'x'], ['cDec', 'dec', 'Dec δ [deg]', 'y']]) {
    const v = D[key], lo = Math.min(...v), hi = Math.max(...v), pad = (hi - lo) * 0.18;
    const ch = chart($(id), { W: 440, H: 270, xr: [-5, 105], yr: [lo - pad, hi + pad], xl: 'minutes since first observation', yl: lab, xstep: 20, m: { l: 62, r: 14, t: 10, b: 38 } });
    for (const n of ['4', '7']) {
      const at = F[n].att, tg = [-4, 104], tau0 = F[n].D.obs.tmin[0] - F[n].D.obs.tau_min[0];
      const pts = tg.map((tm) => { const ta = tm - tau0; return fitkey === 'x' ? [tm, at.alpha + (at.xd * ta / at.cd) * ARC * DEG] : [tm, at.delta + at.yd * ta * ARC * DEG]; });
      ch.line(pts, { stroke: n === '4' ? css('--c-t1') : css('--c-t2'), 'stroke-dasharray': n === '4' ? '0' : '6 4' });
    }
    v.forEach((y, k) => ch.dots([[t[k], y]], 4.5, { fill: col(k), stroke: css('--panel'), 'stroke-width': 1 }));
  }
  $('lTime').innerHTML = swatch('', css('--c-t1'), 'straight-line fit, first 4 obs') + swatch('dash', css('--c-t2'), 'straight-line fit, all 7 obs');
}

// ---------------------------------------------------------------- 2. attributable tables and residuals
function renderAttr() {
  let html = '';
  for (const n of ['4', '7']) {
    const C = CASES[n], A = C.att, G = A.G, s0 = Math.sqrt(G[0][0]), s1 = Math.sqrt(G[1][1]);
    const dd = (v) => v.toFixed(5), conv = (v) => v * 1440 / 3600;   // arcsec/min -> deg/day
    html += `<div class="card"><h3>${n === '4' ? 'One tracklet' : 'Two tracklets'} (N = ${A.N})</h3><table class="est">
      <tr><td class="l">epoch t₀ (mean obs time, UTC)</td><td>${C.D.t0_utc.replace('T', ' ').slice(0, 19)}</td></tr>
      <tr><td class="l">α</td><td>${A.alpha.toFixed(6)}° ± ${f(s0 / A.cd, 3)}″</td></tr>
      <tr><td class="l">δ</td><td>${A.delta.toFixed(6)}° ± ${f(s0, 3)}″</td></tr>
      <tr><td class="l">α̇</td><td>${dd(conv(A.adot))} °/d = ${f(A.adot, 3)} ″/min ± ${dd(conv(s1 / A.cd))} °/d</td></tr>
      <tr><td class="l">δ̇</td><td>${dd(conv(A.ddot))} °/d = ${f(A.ddot, 3)} ″/min ± ${dd(conv(s1))} °/d</td></tr>
      <tr><td class="l">correlation of position with rate</td><td>0 (epoch at the mean time, equal weights)</td></tr>
      <tr><td class="l">leftover degrees of freedom 2N − 4</td><td>${A.dof}</td></tr>
      <tr class="hl"><td class="l">χ² of the straight line</td><td>${f(A.chi2, 1)} (expected ≈ ${A.dof})</td></tr></table></div>`;
  }
  $('attrTables').innerHTML = html;
  for (const n of ['4', '7']) {
    const A = CASES[n].att, t = A.tau.map((v, k) => CASES[n].D.obs.tmin[k]);
    const all = [...A.rx, ...A.ry]; const lim = Math.max(1.5, Math.ceil(Math.max(...all.map(Math.abs)) + 1));
    const c = chart($('cRes' + n), { W: 440, H: 260, xr: [-5, CASES[n].D.span_min + 5], yr: [-lim, lim], xl: 'minutes since first observation', yl: 'residual from the line [arcsec]', xstep: n === '4' ? 10 : 20, ystep: lim > 6 ? 2 : 1, m: { l: 52, r: 12, t: 10, b: 38 } });
    c.line([[-5, 0], [1e3, 0]], { stroke: css('--muted'), 'stroke-width': 0.8 });
    t.forEach((tm, k) => { c.bars([[tm - 0.5, A.rx[k]]], 0.5, { stroke: css('--c-mean') }); c.dots([[tm - 0.5, A.rx[k]]], 4, { fill: css('--c-mean') }); c.bars([[tm + 0.5, A.ry[k]]], 0.5, { stroke: css('--c-w') }); c.dots([[tm + 0.5, A.ry[k]]], 4, { fill: css('--c-w') }); });
  }
  $('lRes').innerHTML = swatch('box', css('--c-mean'), 'α cos δ residual') + swatch('box', css('--c-w'), 'δ residual') + '<span>(bars: ±σ = 0.5″)</span>';
}

// ---------------------------------------------------------------- 3. admissible region (closed form) vs numerical contour
function adm(C, rho) {
  const D = C.D.admiss, A = C.att;
  const a = A.alpha / DEG, d = A.delta / DEG, dd = A.ddot * ARC * 1440;   // rad/d
  const cdl = Math.cos(d), sdl = Math.sin(d), ca = Math.cos(a), sa = Math.sin(a);
  const n = [cdl * ca, cdl * sa, sdl], ea = [-sa, ca, 0], ed = [-sdl * ca, -sdl * sa, cdl];
  const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  const vrel = D.v_obs.map((v, k) => v - D.v_sun[k]);
  const adc = A.xd * ARC * 1440;                                  // = alpha_dot cos(delta_ref) in rad/d
  const out = [];
  for (const r of rho) {
    const w = ea.map((e, k) => r * (adc * e + dd * ed[k])), rr = D.r_obs.map((v, k) => v + r * n[k] - D.r_sun[k]);
    const b = dot(n, vrel), vw = vrel.map((v, k) => v + w[k]), c = dot(vw, vw) - 2 * D.GMsun / Math.sqrt(dot(rr, rr)), disc = b * b - c;
    out.push(disc >= 0 ? [-b - Math.sqrt(disc), -b + Math.sqrt(disc)] : [NaN, NaN]);
  }
  return out;
}
function renderAdm() {
  const C = C0(), rho = [];
  for (let k = 0; k <= 400; k++) rho.push(10 ** (-3 + (k / 400) * Math.log10(0.7 / 1e-3)));
  const roots = adm(C, rho);
  const c = chart($('cAdm'), { H: 330, xlog: true, xr: [1e-3, 0.7], yr: [-0.02, 0.03], xl: 'topocentric range ρ [au]', yl: 'range rate ρ̇ [au/d]', ystep: 0.01 });
  const lo = [], hi = [];
  rho.forEach((r, k) => { if (Number.isFinite(roots[k][0])) { lo.push([r, roots[k][0]]); hi.push([r, roots[k][1]]); } });
  const poly = [...lo, ...hi.slice().reverse()];
  c.gd.appendChild(el('path', { d: 'M' + poly.map((q) => `${c.X(q[0])},${c.Y(q[1])}`).join('L') + 'Z', fill: css('--c-adm'), opacity: 0.16 }));
  c.line(lo, { stroke: css('--ink'), 'stroke-dasharray': '6 4' }); c.line(hi, { stroke: css('--ink'), 'stroke-dasharray': '6 4' });
  for (const l of C.D.contours.E0) c.line(l.map((p) => [10 ** p[0], p[1]]), { stroke: css('--c-imp'), 'stroke-width': 1 });
  c.text(0.012, 0.0, 'bound to the Sun (E < 0)', { 'text-anchor': 'start', fill: css('--c-adm'), 'font-weight': 600 });
  c.text(2e-3, 0.0265, 'unbound', { fill: css('--muted') }); c.text(2e-3, -0.0165, 'unbound', { fill: css('--muted') });
  $('lAdm').innerHTML = swatch('dash', css('--ink'), 'closed-form ρ̇± (observed attributable)') + swatch('', css('--c-imp'), 'numerical E = 0 from the grid of fits');
  $('admDev').textContent = Math.max(CASES['4'].D.admiss.max_dev, CASES['7'].D.admiss.max_dev).toExponential(1);
}

// ---------------------------------------------------------------- map view
const MW = 620, MH = 560, MM = { l: 62, r: 14, t: 12, b: 46 };
class MapView {
  constructor(wrap, ro, fixedN) {
    this.wrap = wrap; this.ro = ro; this.fixedN = fixedN;
    wrap.style.aspectRatio = `${MW}/${MH}`; wrap.innerHTML = '';
    this.cv = document.createElement('canvas'); this.cv.width = 200; this.cv.height = 200; this.cv.className = 'map';
    Object.assign(this.cv.style, { position: 'absolute', left: (MM.l / MW * 100) + '%', top: (MM.t / MH * 100) + '%', width: ((MW - MM.l - MM.r) / MW * 100) + '%', height: ((MH - MM.t - MM.b) / MH * 100) + '%', imageRendering: 'auto', border: '0' });
    this.svg = el('svg', { viewBox: `0 0 ${MW} ${MH}`, class: 'chart' }); this.svg.style.cssText = 'position:absolute;left:0;top:0;width:100%;height:100%;background:none;border:0;pointer-events:none';
    this.hit = document.createElement('div'); Object.assign(this.hit.style, { position: 'absolute', left: this.cv.style.left, top: this.cv.style.top, width: this.cv.style.width, height: this.cv.style.height, cursor: 'crosshair', touchAction: 'none' });
    wrap.append(this.cv, this.svg, this.hit);
    this.hit.addEventListener('pointermove', (e) => this.hover(e));
    this.hit.addEventListener('pointerleave', () => { this.ro.innerHTML = this.n() === st.n ? this.selReadout() : ''; });
    this.hit.addEventListener('click', (e) => { const [i, j] = this.ij(e); st.n = this.n(); st.a = Math.max(0, Math.min(49, Math.round((i - 1) / 4))); st.b = Math.max(0, Math.min(49, Math.round((j - 1) / 4))); update(); });
  }
  n() { return this.fixedN || st.n; }
  ij(e) { const r = this.hit.getBoundingClientRect(); const u = Math.max(0, Math.min(1, (e.clientX - r.left) / r.width)), v = Math.max(0, Math.min(1, (e.clientY - r.top) / r.height)); return [Math.round(u * 199), Math.round((1 - v) * 199)]; }
  hover(e) { const C = CASES[this.n()], [i, j] = this.ij(e); this.ro.innerHTML = readout(C, i, j, 'hover'); }
  selReadout() { const s = sel(); return readout(s.C, s.i, s.j, 'selected'); }
  draw() {
    const C = CASES[this.n()], ctx = this.cv.getContext('2d'), img = ctx.createImageData(200, 200);
    const mix = (c, t, a) => c.map((v, k) => v * (1 - a) + t[k] * a);
    const bit = st.crit === 'fwd' ? 2 : 4;
    for (let i = 0; i < 200; i++) for (let j = 0; j < 200; j++) {
      const idx = i * 200 + j, fl = C.flags[idx]; let c;
      if (!(fl & 8)) c = [200, 200, 205];
      else { const v = C.lgrms[idx] / 1000; c = viridis(1 - (v + 1) / 3.5); if (!(fl & 1)) c = mix(c, [128, 128, 135], 0.4); if (fl & bit) c = mix(c, [214, 51, 108], 0.3); }
      const p = ((199 - j) * 200 + i) * 4; img.data[p] = c[0]; img.data[p + 1] = c[1]; img.data[p + 2] = c[2]; img.data[p + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
    const svg = this.svg; svg.innerHTML = '';
    const pw = MW - MM.l - MM.r, ph = MH - MM.t - MM.b, lg0 = -3, lg1 = Math.log10(0.7), r0 = -0.02, r1 = 0.03;
    const X = (lg) => MM.l + (lg - lg0) / (lg1 - lg0) * pw, Y = (rd) => MM.t + (1 - (rd - r0) / (r1 - r0)) * ph;
    const g = el('g'); svg.appendChild(g);
    for (let e = -3; e <= -1; e++) { g.appendChild(el('text', { x: X(e), y: MH - MM.b + 15, 'text-anchor': 'middle' }, '1e' + e)); g.appendChild(el('line', { x1: X(e), x2: X(e), y1: MM.t + ph, y2: MM.t + ph + 4, class: 'axis' })); }
    for (let v = -0.02; v <= 0.0301; v += 0.01) { g.appendChild(el('text', { x: MM.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, (+v.toFixed(3)).toString())); g.appendChild(el('line', { x1: MM.l - 4, x2: MM.l, y1: Y(v), y2: Y(v), class: 'axis' })); }
    g.appendChild(el('rect', { x: MM.l, y: MM.t, width: pw, height: ph, fill: 'none', class: 'axis' }));
    g.appendChild(el('text', { x: MM.l + pw / 2, y: MH - 6, 'text-anchor': 'middle' }, 'topocentric range ρ [au]'));
    g.appendChild(el('text', { transform: `translate(14 ${MM.t + ph / 2}) rotate(-90)`, 'text-anchor': 'middle' }, 'range rate ρ̇ [au/d]'));
    const path = (pts) => 'M' + pts.map((p) => `${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join('L');
    for (const [lev, lines] of Object.entries(C.D.contours.rms)) {
      let best = null; for (const l of lines) { g.appendChild(el('path', { d: path(l), fill: 'none', stroke: css('--ink'), 'stroke-width': 0.9, opacity: 0.85 })); if (!best || l.length > best.length) best = l; }
      if (best && best.length > 12) { const p = best[Math.floor(best.length * 0.5)]; const t = el('text', { x: X(p[0]), y: Y(p[1]) + 3, 'text-anchor': 'middle', 'font-size': 10, fill: css('--ink'), stroke: 'white', 'stroke-width': 2.5, 'paint-order': 'stroke' }, lev); g.appendChild(t); }
    }
    for (const l of C.D.contours.E0) g.appendChild(el('path', { d: path(l), fill: 'none', stroke: '#000', 'stroke-width': 1.5, 'stroke-dasharray': '6 4' }));
    for (const l of C.D.contours[st.crit === 'fwd' ? 'imp_fwd' : 'imp_sym']) g.appendChild(el('path', { d: path(l), fill: 'none', stroke: css('--c-imp'), 'stroke-width': 2, 'stroke-dasharray': '8 3 2 3' }));
    this.X = X; this.Y = Y; this.marker = el('g'); svg.appendChild(this.marker); this.mark();
  }
  mark() {
    this.marker.innerHTML = ''; const C = CASES[this.n()];
    if (this.n() !== st.n) { this.ro.innerHTML = ''; return; }
    const s = sel(); const x = this.X(Math.log10(s.rho)), y = this.Y(s.rhod);
    this.marker.appendChild(el('circle', { cx: x, cy: y, r: 7, fill: 'none', stroke: '#fff', 'stroke-width': 3 }));
    this.marker.appendChild(el('circle', { cx: x, cy: y, r: 7, fill: 'none', stroke: '#000', 'stroke-width': 1.5 }));
    this.ro.innerHTML = this.selReadout();
  }
}
function readout(C, i, j, kind) {
  const idx = i * 200 + j, fl = C.flags[idx], rms = rmsAt(C, idx);
  const dF = 10 ** (C.lgdf[idx] / 1000), dS = 10 ** (C.lgds[idx] / 1000), tF = C.tF[idx] / 10;
  const tUTC = new Date(Date.parse(C.D.t0_utc + 'Z') + (tF - 24 * C.rho[i] / DATA.const.c) * 3600e3).toISOString().slice(5, 16).replace('T', ' ');
  const verdict = (b) => (b ? '<b style="color:var(--c-imp)">impact</b>' : 'miss');
  return `${kind}: ρ = ${C.rho[i].toPrecision(3)} au, ρ̇ = ${C.rhod[j].toFixed(4)} au/d · RMS √(Q/m) = ${Number.isFinite(rms) ? rms.toFixed(2) : 'not converged'} (√Q = ${Number.isFinite(rms) ? (rms * Math.sqrt(C.m)).toFixed(2) : '—'}) · ${fl & 1 ? 'bound to the Sun' : 'unbound'}<br>`
    + `closest approach forward 2 d: ${dF.toFixed(0)} km at +${tF.toFixed(1)} h = ${tUTC} UTC (${verdict(fl & 2)}) · within ±4 d: ${dS.toFixed(0)} km (${verdict(fl & 4)})`;
}

// ---------------------------------------------------------------- 4. worked example
function renderWorked() {
  const { C, rho, rhod, cidx, i, j } = sel(), A = C.att, o = C.D.obs, N = C.N;
  let h = '<table class="est"><tr><th class="l">k</th><th>τ [min]</th><th>α obs [deg]</th><th>α computed [deg]</th><th>δ obs [deg]</th><th>δ computed [deg]</th><th>ν<sub>x</sub> [″]</th><th>ν<sub>y</sub> [″]</th><th>(ν<sub>x</sub>²+ν<sub>y</sub>²)/σ²</th></tr>';
  let Q = 0;
  for (let k = 0; k < N; k++) {
    const nx = C.nu[cidx * 2 * N + 2 * k] / 100, ny = C.nu[cidx * 2 * N + 2 * k + 1] / 100, q = (nx * nx + ny * ny) / o.sigma[k] ** 2; Q += q;
    h += `<tr><td class="l">${k + 1}</td><td>${o.tau_min[k].toFixed(1)}</td><td>${o.ra[k].toFixed(5)}</td><td>${(o.ra[k] - nx / 3600 / Math.cos(A.d[k])).toFixed(5)}</td><td>${o.dec[k].toFixed(5)}</td><td>${(o.dec[k] - ny / 3600).toFixed(5)}</td><td>${sgn(nx, 2)}</td><td>${sgn(ny, 2)}</td><td>${q.toFixed(2)}</td></tr>`;
  }
  $('worked').innerHTML = h + `<tr class="hl"><td class="l" colspan="8">Q = Σ over all observations</td><td>${Q.toFixed(2)}</td></tr></table>`;
  const dA = C.dA.slice(cidx * 4, cidx * 4 + 4).map((v, k) => v / (k < 2 ? 100 : 1000));
  $('workedSum').innerHTML = `at ρ = ${rho.toPrecision(3)} au, ρ̇ = ${rhod.toFixed(4)} au/d: Q = ${Q.toFixed(2)} (grid value ${(rmsAt(C, i * 200 + j) ** 2 * C.m).toFixed(2)}), m = ${C.m}, √(Q/m) = ${Math.sqrt(Q / C.m).toFixed(3)}.<br>`
    + `The fit moved the attributable from the observed straight line by Δ(α cos δ) = ${sgn(dA[0], 2)}″, Δδ = ${sgn(dA[1], 2)}″, Δ(α̇ cos δ) = ${sgn(dA[2], 3)}″/min, Δδ̇ = ${sgn(dA[3], 3)}″/min.`;
}

// ---------------------------------------------------------------- 5. Jacobian, curvature at selection, valley charts, time series
function renderJac() {
  const C = C0(), B = C.D.gn.B, N = C.N, o = C.D.obs;
  let h = '<table class="est"><tr><th class="l">row</th><th>∂ν/∂α</th><th>∂ν/∂δ</th><th>∂ν/∂α̇ [per ″/min]</th><th>∂ν/∂δ̇ [per ″/min]</th><th class="l">expected shape</th></tr>';
  for (let k = 0; k < N; k++) for (let c = 0; c < 2; c++) { const r = B[2 * k + c]; h += `<tr><td class="l">${c ? 'y' : 'x'}<sub>${k + 1}</sub></td>${r.map((v) => `<td>${v.toFixed(3)}</td>`).join('')}<td class="l">${c ? '−1 at δ, −τ at δ̇' : '−cos δ at α, −τ cos δ at α̇'}, τ = ${o.tau_min[k].toFixed(1)}</td></tr>`; }
  $('jacTable').innerHTML = h + '</table><p class="small" style="margin:8px 0 0">Rows alternate x (the RA offset) and y (Dec), one pair per observation. Each coordinate depends on its own position and rate only, through 1 and −τ: the fit can shift and tilt each track, nothing more.</p>';
}
function curvature(C, cidx) {
  const A = C.att, N = C.N, o = C.D.obs, th = A.tau.map((v) => v / 60);
  const sig = o.sigma, xo = A.rx.map((v, k) => v), yo = A.ry.map((v, k) => v);   // residual from the observed line (arcsec)
  // data curvature: quadratic fit to the raw offsets (c2 unaffected by the line)
  const fx = polyfit(th, A.x, sig, 2), fy = polyfit(th, A.y, sig, 2), s = Math.sqrt(fx.cov[2][2]);
  const mx = A.x.map((v, k) => v - C.nu[cidx * 2 * N + 2 * k] / 100), my = A.y.map((v, k) => v - C.nu[cidx * 2 * N + 2 * k + 1] / 100);
  const gx = polyfit(th, mx, sig, 2), gy = polyfit(th, my, sig, 2);
  return { data: [fx.c[2], fy.c[2]], sig: s, model: [gx.c[2], gy.c[2]], zeroQ: (fx.c[2] ** 2 + fy.c[2] ** 2) / fx.cov[2][2] };
}
function analyticCurv(C, rho, rhod) {
  const A = C.att, CONV = 206265 / 576 * 0.5, comp = C.D.comp, bi = comp.best_ij[0];
  const kx = comp.best.x.A1 * C.rho[bi], ky = comp.best.y.A1 * C.rho[bi];
  const adc = A.xd * ARC * 1440, dd = A.ddot * ARC * 1440;                      // rad/d
  return { A1: [kx / rho, ky / rho], B: [-2 * rhod * adc / rho * CONV, -2 * rhod * dd / rho * CONV] };
}
function renderSelCurv() {
  const { C, rho, rhod, cidx } = sel(), A = C.att, N = C.N, o = C.D.obs, tf = C.tf, K = tf.length;
  const tau0 = o.tmin[0] - o.tau_min[0];
  const tr = (c) => Array.from({ length: K }, (_, k) => C.trk[cidx * 2 * K + c * K + k] / 100);
  const X = tr(0), Y = tr(1);
  const lim = (v, r) => { const m = Math.max(...v.map(Math.abs), ...r.map(Math.abs)) + 1.2; return Math.min(m, 40); };
  for (const [id, trk, res, lab, col] of [['cTrkX', X, A.rx, 'α cos δ offset [″]', css('--c-mean')], ['cTrkY', Y, A.ry, 'δ offset [″]', css('--c-w')]]) {
    const L = lim(trk, res);
    const ch = chart($(id), { W: 440, H: 270, xr: [-5, o.tmin[N - 1] + 6], yr: [-L, L], xl: 'minutes since first observation', yl: lab, xstep: N === 4 ? 10 : 20, ystep: L > 12 ? 5 : L > 5 ? 2 : 1 });
    ch.line([[-5, 0], [1e3, 0]], { stroke: css('--muted'), 'stroke-width': 0.8 });
    ch.line(tf.map((t, k) => [t, trk[k]]), { stroke: col, 'stroke-width': 2.2 });
    o.tmin.forEach((t, k) => { ch.bars([[t, res[k]]], o.sigma[k], { stroke: css('--ink') }); ch.dots([[t, res[k]]], 4.5, { fill: css('--panel'), stroke: css('--ink'), 'stroke-width': 1.6 }); });
  }
  $('lTrk').innerHTML = swatch('', css('--c-mean'), 'model, α cos δ') + swatch('', css('--c-w'), 'model, δ') + swatch('box', css('--ink'), 'observations (±σ)') + '<span>each model re-fits its own attributable, so only curvature differs</span>';
  const cu = curvature(C, cidx), an = analyticCurv(C, rho, rhod);
  const row = (lab, ax) => `<tr><td class="l">${lab}</td><td>${sgn(cu.data[ax], 1)} ± ${cu.sig.toFixed(1)}</td><td>${sgn(an.A1[ax], 1)}</td><td>${sgn(an.B[ax], 1)}</td><td>${sgn(an.A1[ax] + an.B[ax], 1)}</td><td>${sgn(cu.model[ax], 1)}</td><td>${sgn((cu.model[ax] - cu.data[ax]) / cu.sig, 1)}σ</td></tr>`;
  $('curvTable').innerHTML = `<table class="est"><tr><th class="l">curvature c₂ [″/h²]</th><th>data</th><th>A: Earth rotation</th><th>B: −2ρ̇ṅ/ρ</th><th>A + B (analytic, at t₀)</th><th>model track (fit)</th><th>(model − data)/σ</th></tr>${row('x = α cos δ', 0)}${row('y = δ', 1)}</table>`
    + `<p class="small" style="margin:8px 0 0">A is evaluated as k/ρ with k from the best fit, B from the observed attributable rates; “model track” fits a quadratic to the model’s own residuals at the observation times. (Straight line, ρ → ∞: Δχ² from curvature alone = ${cu.zeroQ.toFixed(1)}.) The analytic value is for the epoch t₀; the fitted one averages over the arc, so they differ when the curvature drifts (strongest for two tracklets).</p>`;
}
function renderValley() {
  const C = C0(), comp = C.D.comp, rr = comp.rr;
  for (const [id, ax, lab] of [['cValX', 'x', 'α cos δ curvature at t₀ [″/h²]'], ['cValY', 'y', 'δ curvature at t₀ [″/h²]']]) {
    const v = comp.vals[ax], dc = comp.data_curv[ax === 'x' ? 0 : 1], s = comp.sig_curv;
    const all = [...v.A, ...v.B, ...v.total, dc]; const lo = Math.min(...all), hi = Math.max(...all);
    const c = chart($(id), { W: 440, H: 280, xlog: true, xr: [1e-3, 0.1], yr: [Math.min(lo, dc - 4 * s) - 2, Math.max(hi, dc + 4 * s) + 2], xl: 'ρ [au]', yl: lab });
    c.gd.appendChild(el('rect', { x: c.m.l, width: c.pw, y: c.Y(dc + s), height: c.Y(dc - s) - c.Y(dc + s), fill: css('--muted'), opacity: 0.25 }));
    c.line(rr.map((r, k) => [r, v.A1[k]]), { stroke: css('--c-t1'), 'stroke-dasharray': '2 3' });
    c.line(rr.map((r, k) => [r, v.A[k]]), { stroke: css('--c-t1') });
    c.line(rr.map((r, k) => [r, v.B[k]]), { stroke: css('--c-mean') });
    c.line(rr.map((r, k) => [r, v.total[k]]), { stroke: css('--ink'), 'stroke-width': 2.6 });
  }
  $('lVal').innerHTML = swatch('box', css('--muted'), 'data ±1σ') + swatch('dot', css('--c-t1'), 'A1: Earth rotation') + swatch('', css('--c-t1'), 'A: observer minus object') + swatch('', css('--c-mean'), 'B: −2ρ̇ṅ/ρ') + swatch('', css('--ink'), 'A + B (+ tiny geometry term)');
  const ts = comp;
  for (const [id, ax, num] of [['cTsX', 'x', ts.xdd], ['cTsY', 'y', ts.ydd]]) {
    const s = ts.ser[ax]; const all = [...num, ...s.A, ...s.B, ...s.total]; const lo = Math.min(...all), hi = Math.max(...all), p = (hi - lo) * 0.08 + 0.5;
    const c = chart($(id), { W: 440, H: 270, xr: [-4, C.D.span_min + 4], yr: [lo - p, hi + p], xl: 'minutes since first observation', yl: (ax === 'x' ? 'α cos δ' : 'δ') + ' curvature ½·d²/dt² [″/h²]', xstep: C.N === 4 ? 10 : 20 });
    c.line(ts.tc.map((t, k) => [t, num[k]]), { stroke: css('--muted'), 'stroke-width': 6, opacity: 0.45 });
    c.line(ts.t_an.map((t, k) => [t, s.A[k]]), { stroke: css('--c-t1') });
    c.line(ts.t_an.map((t, k) => [t, s.B[k]]), { stroke: css('--c-mean') });
    c.dots(ts.t_an.map((t, k) => [t, s.total[k]]), 4.2, { fill: css('--ink') });
  }
  $('lTs').innerHTML = swatch('', css('--muted'), 'numerical second derivative of the predicted track') + swatch('box', css('--ink'), 'analytic A + B + G') + swatch('', css('--c-t1'), 'A') + swatch('', css('--c-mean'), 'B') + `<span>${C.N === 4 ? 'one tracklet' : 'two tracklets'}; ρ = ${C.rho[comp.best_ij[0]].toPrecision(3)} au, ρ̇ = ${C.rhod[comp.best_ij[1]].toFixed(4)} au/d</span>`;
}

// ---------------------------------------------------------------- 6. Gauss-Newton trace
function renderGN() {
  let h = '';
  for (const n of ['4', '7']) {
    const C = CASES[n], gn = C.D.gn, best = C.D.demo.models[0];
    h += `<p class="small" style="margin:8px 0 2px"><b>${n === '4' ? 'One tracklet' : 'Two tracklets'}</b>, ρ = ${best.rho.toPrecision(3)} au, ρ̇ = ${best.rhod.toFixed(4)} au/d (start: observed straight-line attributable)</p><table class="est"><tr><th class="l">iteration</th><th>Q before step</th><th>step length (σ units)</th><th>Δ(α cos δ) [″]</th><th>Δδ [″]</th><th>Δ(α̇ cos δ) [″/min]</th><th>Δδ̇ [″/min]</th></tr>`;
    for (const r of gn.log) h += `<tr><td class="l">${r.it}</td><td>${r.Q.toFixed(3)}</td><td>${sci(r.step, 1)}</td><td>${sgn(r.dA[0], 3)}</td><td>${sgn(r.dA[1], 3)}</td><td>${sgn(r.dA[2], 4)}</td><td>${sgn(r.dA[3], 4)}</td></tr>`;
    h += `<tr class="hl"><td class="l" colspan="2">converged Q = ${gn.Qfinal.toFixed(3)}</td><td colspan="5" class="l">1σ of the fitted attributable: α cos δ ±${gn.sigA[0].toFixed(2)}″, δ ±${gn.sigA[1].toFixed(2)}″, rates ±${gn.sigA[2].toFixed(3)}, ±${gn.sigA[3].toFixed(3)} ″/min</td></tr></table>`;
  }
  $('gnTable').innerHTML = h;
}

// ---------------------------------------------------------------- 7. distance chart, probabilities
function renderDist() {
  const { C, rho, rhod, cidx, i, j } = sel(), idx = i * 200 + j;
  const d = Array.from({ length: 81 }, (_, k) => 10 ** (C.dist[cidx * 81 + k] / 1000));
  const t = Array.from({ length: 81 }, (_, k) => (k - 40) * 2.4);     // hours from the epoch (0.1 d steps)
  const c = chart($('cDist'), { H: 300, xr: [-96, 96], yr: [1e3, 3e7], ylog: true, xl: 'hours from the epoch (negative = before)', yl: 'geocentric distance [km]', xstep: 24 });
  c.gd.appendChild(el('rect', { x: c.m.l, width: c.pw, y: c.Y(6378), height: c.Y(1e3) - c.Y(6378), fill: css('--c-imp'), opacity: 0.18 }));
  c.line([[-96, 6378], [96, 6378]], { stroke: css('--c-imp'), 'stroke-dasharray': '6 3' });
  c.line([[-96, 384400], [96, 384400]], { stroke: css('--muted'), 'stroke-dasharray': '2 4', 'stroke-width': 1 });
  c.text(-94, 7000, 'Earth radius 6378 km', { fill: css('--c-imp') }); c.text(-94, 420000, 'Moon distance', { fill: css('--muted') });
  const dF = 10 ** (C.lgdf[idx] / 1000), tF = C.tF[idx] / 10;
  const curve = t.map((x, k) => [x, d[k]]); if (tF > 0 && tF < 96) { curve.push([tF, dF]); curve.sort((p, q) => p[0] - q[0]); }
  c.line(curve, { stroke: css('--ink'), 'stroke-width': 2 });
  c.dots([[tF, dF]], 5, { fill: css('--c-imp'), stroke: '#fff', 'stroke-width': 1.5 });
  $('lDist').innerHTML = swatch('', css('--ink'), 'orbit of the selected fit (sampled every 2.4 h, plus the exact closest approach)') + swatch('box', css('--c-imp'), 'closest approach forward 2 d (exact)');
  $('roDist').innerHTML = readout(C, i, j, 'selected') + '<br>The curve is sampled every 2.4 h, coarser than a close pass; the dip is drawn down to the exact closest approach (marker).';
}
function renderProb() {
  const P = { 4: CASES['4'].D.prob, 7: CASES['7'].D.prob }, paper = DATA.paper;
  const r = (v) => (v < 0.1 ? sup(v) : v.toFixed(3));
  $('probTable').innerHTML = `<table class="est"><tr><th class="l">data</th><th>σ = 0.5″, forward 2 d</th><th>σ = 0.5″, ±4 d</th><th>σ = 1.0″, forward 2 d</th><th>σ = 1.0″, ±4 d</th><th>paper</th></tr>`
    + `<tr><td class="l">1 tracklet (4 obs)</td><td>${r(P[4].fwd_default)}</td><td>${r(P[4].sym_default)}</td><td>${r(P[4].fwd_1)}</td><td>${r(P[4].sym_1)}</td><td>${sup(paper.P4)}</td></tr>`
    + `<tr><td class="l">2 tracklets (7 obs)</td><td>${r(P[7].fwd_default)}</td><td>${r(P[7].sym_default)}</td><td>${r(P[7].fwd_1)}</td><td>${r(P[7].sym_1)}</td><td>${paper.P7.toFixed(1)}</td></tr></table>`;
}

// ---------------------------------------------------------------- legends and wiring
function legendMap() {
  const bar = '<canvas id="cb" width="160" height="12" style="vertical-align:middle;border:1px solid var(--line)"></canvas>';
  $('lMap').innerHTML = `<span>RMS √(Q/m): 0.1 ${bar} 300 (log)</span>` + swatch('', css('--ink'), 'contours 0.5, 1, 2, 3, 5, 10') + swatch('dash', '#000', 'E = 0') + swatch('dash', css('--c-imp'), 'impact boundary (selected criterion)') + '<span>grey tint = unbound, pink tint = impacting, light grey = not converged</span>';
  const cv = $('cb'), ctx = cv.getContext('2d'); for (let x = 0; x < 160; x++) { const c = viridis(1 - x / 159); ctx.fillStyle = `rgb(${c.map(Math.round)})`; ctx.fillRect(x, 0, 1, 12); }
}
const maps = [];
function update() {
  $('sA').value = st.a; $('sB').value = st.b;
  const s = sel(); $('oA').textContent = s.rho.toPrecision(3); $('oB').textContent = s.rhod.toFixed(4);
  for (const b of document.querySelectorAll('#segN button')) b.classList.toggle('on', b.dataset.n === st.n);
  for (const b of document.querySelectorAll('#segC button')) b.classList.toggle('on', b.dataset.c === st.crit);
  $('mainTitle').textContent = `Normalized RMS in the (ρ, ρ̇) plane: ${st.n === '4' ? 'one tracklet' : 'two tracklets'}`;
  for (const m of maps) m.draw();
  renderAdm(); renderWorked(); renderJac(); renderSelCurv(); renderValley(); renderDist();
}
function init() {
  renderObs(); renderAttr(); renderGN(); renderProb(); legendMap();
  maps.push(new MapView($('mapMain'), $('roMain')), new MapView($('mapA'), $('roA'), '4'), new MapView($('mapB'), $('roB'), '7'));
  for (const b of document.querySelectorAll('#segN button')) b.addEventListener('click', () => { st.n = b.dataset.n; update(); });
  for (const b of document.querySelectorAll('#segC button')) b.addEventListener('click', () => { st.crit = b.dataset.c; update(); });
  $('sA').addEventListener('input', (e) => { st.a = +e.target.value; update(); });
  $('sB').addEventListener('input', (e) => { st.b = +e.target.value; update(); });
  const pr = $('presets');
  CASES['7'].D.demo.models.forEach((m, k) => { const bt = document.createElement('button'); bt.textContent = m.name; bt.addEventListener('click', () => { const C = C0(), mm = C.D.demo.models[k]; [st.a, st.b] = demoIdx(C, mm); update(); }); pr.appendChild(bt); });
  update();
  if (window.renderMathInElement) renderMath(); else addEventListener('load', renderMath);
}
function renderMath() { renderMathInElement(document.body, { delimiters: [{ left: '$$', right: '$$', display: true }, { left: '\\(', right: '\\)', display: false }], throwOnError: false }); }
init();
