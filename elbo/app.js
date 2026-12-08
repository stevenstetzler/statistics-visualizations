import * as E from './elbo.js';

const $ = (id) => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const fmt = (v, d = 2) => (Number.isFinite(v) ? v.toFixed(d) : '—');
const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const el = (tag, attrs = {}, text) => {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  return e;
};
const swatch = (kind, color, text) => `<span><i class="sw ${kind}" style="border-color:${color};color:${color}"></i>${text}</span>`;
function niceStep(span, target = 6) {
  const raw = span / target, p = 10 ** Math.floor(Math.log10(raw)), m = raw / p;
  return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p;
}

const START = { mu: 0.8, s: 0 };
const st = {
  target: 'skew',
  mu: START.mu, s: START.s,
  trace: [], path: [[START.mu, START.s]],
  opt: null, optSteps: 0,
  mc: false, S: 10, seed: 1,
  mix: { K: 3, opt: null, x: null, steps: 0, results: {} },
};
let T = E.prepare(st.target);
let land = null;

// ---------- generic frame / plotting ----------
function frame(svg, o) {
  const W = o.W || 760, H = o.H || 300, m = Object.assign({ l: 48, r: 14, t: 16, b: 36 }, o.m);
  const X = (v) => m.l + (v - o.x0) / (o.x1 - o.x0) * (W - m.l - m.r);
  const Y = (v) => H - m.b - (v - o.y0) / (o.y1 - o.y0) * (H - m.t - m.b);
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.replaceChildren();
  const ys = niceStep(o.y1 - o.y0, 5);
  for (let v = Math.ceil(o.y0 / ys) * ys; v <= o.y1 + 1e-9; v += ys) {
    svg.append(el('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'tick' }));
    svg.append(el('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, +v.toFixed(6)));
  }
  const xt = o.xticks || (() => { const xs = niceStep(o.x1 - o.x0, 8), a = []; for (let v = Math.ceil(o.x0 / xs) * xs; v <= o.x1 + 1e-9; v += xs) a.push([v, +v.toFixed(6)]); return a; })();
  for (const [v, lab] of xt) {
    svg.append(el('line', { x1: X(v), x2: X(v), y1: H - m.b, y2: H - m.b + 4, class: 'axis' }));
    svg.append(el('text', { x: X(v), y: H - m.b + 17, 'text-anchor': 'middle' }, lab));
  }
  svg.append(el('line', { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, class: 'axis' }));
  if (o.xlabel) svg.append(el('text', { x: (m.l + W - m.r) / 2, y: H - 4, 'text-anchor': 'middle' }, o.xlabel));
  if (o.ylabel) svg.append(el('text', { x: 12, y: (m.t + H - m.b) / 2, transform: `rotate(-90 12 ${(m.t + H - m.b) / 2})`, 'text-anchor': 'middle' }, o.ylabel));
  return { X, Y, m, W, H };
}
function path(F, xs, ys, { stride = 4, color, w = 2, dash, fill, op = 1, fillOp = 0.15, clipY } = {}) {
  let d = '', first = null, last = null;
  for (let i = 0; i < xs.length; i += stride) {
    const px = F.X(xs[i]), py = F.Y(ys[i]);
    d += (d ? 'L' : 'M') + px.toFixed(1) + ',' + py.toFixed(1);
    if (first == null) first = px; last = px;
  }
  const g = el('g');
  if (fill) g.append(el('path', { d: d + `L${last},${F.Y(0)}L${first},${F.Y(0)}Z`, fill: color, opacity: fillOp, stroke: 'none' }));
  g.append(el('path', { d, fill: 'none', stroke: color, 'stroke-width': w, 'stroke-dasharray': dash || null, opacity: op, 'stroke-linejoin': 'round' }));
  return g;
}
const vline = (F, x, color, dash, label, anchor = 'start') => {
  const g = el('g');
  g.append(el('line', { x1: F.X(x), x2: F.X(x), y1: F.m.t, y2: F.H - F.m.b, stroke: color, 'stroke-width': 1.5, 'stroke-dasharray': dash || null }));
  if (label) g.append(el('text', { x: F.X(x) + (anchor === 'start' ? 4 : -4), y: F.m.t + 10, 'text-anchor': anchor, fill: color, style: `fill:${color}` }, label));
  return g;
};

// ---------- state helpers ----------
const gaussX = () => E.gaussParams(st.mu, st.s);
const curEval = () => E.evaluate(T, E.logq(gaussX(), 1));
const gaussPdf = (mu, s) => Float64Array.from(E.GRID, (z) => Math.exp(-0.5 * ((z - mu) / Math.exp(s)) ** 2 - s - 0.5 * Math.log(2 * Math.PI)));
const XD = [-7, 7];

function stopOpt() { st.opt = null; $('bOpt').textContent = '▶ Optimize'; }
function clearHistory() { st.trace = []; st.path = [[st.mu, st.s]]; }

// ---------- section 1 ----------
function draw1() {
  const r = curEval();
  const q = Float64Array.from(E.logq(gaussX(), 1), Math.exp);
  const ymax = Math.max(...T.p, ...q, ...T.pt) * 1.12;
  const F = frame($('c1'), { x0: XD[0], x1: XD[1], y0: 0, y1: ymax, xlabel: 'latent z', ylabel: 'density' });
  const svg = $('c1');
  svg.append(path(F, E.GRID, T.p, { color: css('--c-p'), fill: true, fillOp: 0.16, w: 1.5 }));
  svg.append(path(F, E.GRID, T.pt, { color: css('--c-p'), dash: '2 3', w: 1.8 }));
  svg.append(path(F, E.GRID, q, { color: css('--c-q'), fill: true, fillOp: 0.16, w: 2.6 }));
  if (st.mc) {
    const { zs } = E.mcElbo(T, st.mu, st.s, epsArr().slice(0, st.S));
    zs.forEach((z, i) => { if (z > XD[0] && z < XD[1]) svg.append(el('circle', { cx: F.X(z), cy: F.H - F.m.b - 7 - (i % 4) * 6, r: 3, fill: css('--c-fit'), opacity: 0.75 })); });
  }
  $('l1').innerHTML = swatch('p', css('--c-p'), 'posterior p(z|x) = p(x,z) / p(x)') + swatch('dot', css('--c-p'), 'p(x,z)  (all we can evaluate)') + swatch('q', css('--c-q'), 'q(z)') + (st.mc ? `<span><i class="sw box" style="color:${css('--c-fit')}"></i>samples z<sub>s</sub></span>` : '');
  $('oMu').textContent = fmt(st.mu); $('oSg').textContent = fmt(Math.exp(st.s));
  $('sMu').value = st.mu; $('sSg').value = Math.exp(st.s);
  drawTable(r); drawBound(r); drawTrace(); drawSlice(); drawHeatOverlay();
}
function epsArr() {
  if (!st._eps || st._epsSeed !== st.seed) { const g = E.rng(st.seed); st._eps = Float64Array.from({ length: 200 }, g); st._epsSeed = st.seed; }
  return st._eps;
}
function drawTable(r) {
  const mc = st.mc ? E.mcElbo(T, st.mu, st.s, epsArr().slice(0, st.S)).est : null;
  const row = (cls, a, b, c = '') => `<tr class="${cls}"><td>${a}</td><td class="num">${b}</td><td class="k">${c}</td></tr>`;
  $('tab1').innerHTML = `<thead><tr><th>quantity</th><th>value</th><th></th></tr></thead><tbody>` +
    row('', 'fit&nbsp; E<sub>q</sub>[log p(x,z)]', fmt(r.fit, 3), '') +
    row('', '+ entropy&nbsp; H[q]', fmt(r.ent, 3), '') +
    row('tot', '= ELBO', fmt(r.elbo, 3), '') +
    (mc != null ? row('ref', `&nbsp;&nbsp;sampled ELBO (S=${st.S})`, fmt(mc, 3), `err ${(mc - r.elbo >= 0 ? '+' : '') + fmt(mc - r.elbo, 3)}`) : '') +
    row('gap', '+ gap&nbsp; KL(q ‖ p(z|x))', fmt(r.kl, 3), '') +
    row('tot', '= log p(x)', fmt(T.logZ, 3), 'fixed') + `</tbody>`;
  $('co1').innerHTML = `<p><b>Check it:</b> ${fmt(r.elbo, 3)} + ${fmt(r.kl, 3)} = ${fmt(r.elbo + r.kl, 3)} = log p(x) for <em>every</em> choice of μ and σ. ${T.note}</p>`;
}
function drawBound(r) {
  const svg = $('bound'), W = 400, H = 110, lo = T.logZ - 7, hi = T.logZ + 0.8;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
  const X = (v) => 14 + (Math.max(lo, Math.min(hi, v)) - lo) / (hi - lo) * (W - 28);
  const y = 66;
  svg.append(el('line', { x1: 14, x2: W - 14, y1: y, y2: y, class: 'axis' }));
  svg.append(el('rect', { x: X(r.elbo), y: y - 9, width: Math.max(1, X(T.logZ) - X(r.elbo)), height: 18, fill: css('--c-kl'), opacity: 0.25 }));
  svg.append(el('line', { x1: X(T.logZ), x2: X(T.logZ), y1: y - 26, y2: y + 26, stroke: css('--c-p'), 'stroke-width': 2 }));
  svg.append(el('text', { x: X(T.logZ) - 4, y: y - 30, 'text-anchor': 'end', class: 'val' }, `log p(x) = ${fmt(T.logZ)}`));
  svg.append(el('circle', { cx: X(r.elbo), cy: y, r: 6, fill: css('--c-elbo') }));
  const left = r.elbo < lo;
  svg.append(el('text', { x: X(r.elbo), y: y + 28, 'text-anchor': X(r.elbo) < 60 ? 'start' : X(r.elbo) > W - 70 ? 'end' : 'middle', style: `fill:${css('--c-elbo')}` }, `ELBO = ${fmt(r.elbo)}${left ? ' (off scale)' : ''}`));
  const mid = (X(r.elbo) + X(T.logZ)) / 2;
  if (X(T.logZ) - X(r.elbo) > 40) svg.append(el('text', { x: mid, y: y - 13, 'text-anchor': 'middle', style: `fill:${css('--c-kl')}` }, `gap ${fmt(r.kl)}`));
  svg.append(el('text', { x: 14, y: H - 4 }, '← worse'));
}
function drawTrace() {
  const svg = $('trace'), tr = st.trace;
  const n = Math.max(60, tr.length);
  const lo = Math.min(...(tr.length ? tr : [T.logZ - 2]), T.logZ - 1.2) - 0.1, hi = T.logZ + 0.25;
  const F = frame(svg, { x0: 0, x1: n, y0: lo, y1: hi, H: 220, xlabel: 'optimization step', ylabel: 'ELBO', m: { l: 52 } });
  svg.append(el('line', { x1: F.m.l, x2: F.W - F.m.r, y1: F.Y(T.logZ), y2: F.Y(T.logZ), stroke: css('--c-p'), 'stroke-width': 1.6, 'stroke-dasharray': '6 4' }));
  svg.append(el('text', { x: F.W - F.m.r - 4, y: F.Y(T.logZ) - 5, 'text-anchor': 'end' }, 'log p(x) (ceiling)'));
  if (tr.length) {
    svg.append(path(F, tr.map((_, i) => i), tr, { stride: 1, color: css('--c-elbo'), w: 2.4 }));
  } else svg.append(el('text', { x: F.W / 2, y: F.H / 2, 'text-anchor': 'middle' }, 'Press “Optimize” to run gradient ascent on the ELBO.'));
}

// ---------- section 2 ----------
function drawSlice() {
  const rows = E.sliceSigma(T, st.mu, 80);
  const all = rows.flatMap((r) => [r.fit, r.ent, r.elbo]);
  const y0 = Math.max(Math.min(...all), T.logZ - 9) - 0.2, y1 = Math.max(...all, T.logZ) + 0.4;
  const ticks = [0.1, 0.2, 0.5, 1, 2, 4].map((v) => [Math.log(v), v]);
  const F = frame($('slice'), { x0: E.S_MIN, x1: E.S_MAX, y0, y1, xticks: ticks, xlabel: 'σ of q  (log scale)', ylabel: 'nats', H: 280 });
  const svg = $('slice'), xs = rows.map((r) => r.s);
  svg.append(el('line', { x1: F.m.l, x2: F.W - F.m.r, y1: F.Y(T.logZ), y2: F.Y(T.logZ), stroke: css('--c-p'), 'stroke-width': 1.4, 'stroke-dasharray': '6 4' }));
  svg.append(el('text', { x: F.W - F.m.r - 4, y: F.Y(T.logZ) - 5, 'text-anchor': 'end' }, 'log p(x)'));
  svg.append(path(F, xs, rows.map((r) => Math.max(r.fit, y0 - 1)), { stride: 1, color: css('--c-fit'), w: 2 }));
  svg.append(path(F, xs, rows.map((r) => r.ent), { stride: 1, color: css('--c-ent'), w: 2 }));
  svg.append(path(F, xs, rows.map((r) => r.elbo), { stride: 1, color: css('--c-elbo'), w: 3 }));
  const best = rows.reduce((a, b) => (b.elbo > a.elbo ? b : a));
  svg.append(el('circle', { cx: F.X(best.s), cy: F.Y(best.elbo), r: 5, fill: css('--c-elbo') }));
  svg.append(el('text', { x: F.X(best.s) + 8, y: F.Y(best.elbo) + 18, style: `fill:${css('--c-elbo')}` }, `best σ ≈ ${fmt(best.sigma)}`));
  svg.append(vline(F, st.s, css('--c-q'), '4 3', `current σ = ${fmt(Math.exp(st.s))}`));
  $('l2').innerHTML = swatch('', css('--c-fit'), 'fit  E<sub>q</sub>[log p(x,z)]') + swatch('', css('--c-ent'), 'entropy  H[q]') + swatch('', css('--c-elbo'), 'ELBO = fit + entropy') + swatch('dash', css('--c-p'), 'log p(x)');
}

// ---------- section 3 ----------
const RAMP = [[0, [20, 12, 56]], [0.25, [88, 28, 135]], [0.5, [190, 55, 110]], [0.75, [250, 140, 60]], [1, [252, 240, 170]]];
function ramp(t) {
  t = Math.max(0, Math.min(1, t));
  for (let i = 1; i < RAMP.length; i++) if (t <= RAMP[i][0]) { const [a, ca] = RAMP[i - 1], [b, cb] = RAMP[i], u = (t - a) / (b - a); return ca.map((c, k) => Math.round(c + (cb[k] - c) * u)); }
  return RAMP[RAMP.length - 1][1];
}
const HM = { l: 52, r: 12, t: 12, b: 38, W: 800, H: 400 };
const hx = (mu) => HM.l + (mu - -5) / 10 * (HM.W - HM.l - HM.r);
const hy = (s) => HM.H - HM.b - (s - E.S_MIN) / (E.S_MAX - E.S_MIN) * (HM.H - HM.t - HM.b);
let heatBase = null;
function drawHeat() {
  land = E.landscape(T);
  const { nx, ny, z } = land, lo = T.logZ - 4, hi = T.logZ;
  const off = document.createElement('canvas'); off.width = nx; off.height = ny;
  const octx = off.getContext('2d'), img = octx.createImageData(nx, ny);
  let best = -Infinity, bi = 0, bj = 0;
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const v = z[j * nx + i]; if (v > best) { best = v; bi = i; bj = j; }
    const c = ramp((v - lo) / (hi - lo)), o = ((ny - 1 - j) * nx + i) * 4;
    img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  heatBase = { off, bestMu: land.mlo + (land.mhi - land.mlo) * bi / (nx - 1), bestS: E.S_MIN + (E.S_MAX - E.S_MIN) * bj / (ny - 1), best };
  drawHeatOverlay();
}
function drawHeatOverlay() {
  if (!heatBase) return;
  const cv = $('heat'), c = cv.getContext('2d');
  c.clearRect(0, 0, HM.W, HM.H);
  c.fillStyle = css('--stage'); c.fillRect(0, 0, HM.W, HM.H);
  c.imageSmoothingEnabled = true;
  c.drawImage(heatBase.off, HM.l, HM.t, HM.W - HM.l - HM.r, HM.H - HM.t - HM.b);
  const ink = css('--muted');
  c.fillStyle = ink; c.strokeStyle = ink; c.font = '12px system-ui,sans-serif'; c.lineWidth = 1;
  c.textAlign = 'center';
  for (let m = -5; m <= 5; m += 1) { c.beginPath(); c.moveTo(hx(m), HM.H - HM.b); c.lineTo(hx(m), HM.H - HM.b + 4); c.stroke(); c.fillText(m, hx(m), HM.H - HM.b + 17); }
  c.fillText('μ', (HM.l + HM.W - HM.r) / 2, HM.H - 6);
  c.textAlign = 'right';
  for (const v of [0.1, 0.2, 0.5, 1, 2, 4]) { const y = hy(Math.log(v)); c.beginPath(); c.moveTo(HM.l - 4, y); c.lineTo(HM.l, y); c.stroke(); c.fillText(v, HM.l - 7, y + 4); }
  c.save(); c.translate(12, (HM.t + HM.H - HM.b) / 2); c.rotate(-Math.PI / 2); c.textAlign = 'center'; c.fillText('σ  (log scale)', 0, 0); c.restore();
  // best point on grid
  c.strokeStyle = '#fff'; c.lineWidth = 2; const bx = hx(heatBase.bestMu), by = hy(heatBase.bestS);
  c.beginPath(); c.moveTo(bx - 6, by); c.lineTo(bx + 6, by); c.moveTo(bx, by - 6); c.lineTo(bx, by + 6); c.stroke();
  // path
  if (st.path.length > 1) {
    c.lineWidth = 3.5; c.strokeStyle = 'rgba(0,0,0,.55)'; c.beginPath();
    st.path.forEach(([m, s], i) => (i ? c.lineTo(hx(m), hy(s)) : c.moveTo(hx(m), hy(s)))); c.stroke();
    c.lineWidth = 1.8; c.strokeStyle = '#fff'; c.beginPath();
    st.path.forEach(([m, s], i) => (i ? c.lineTo(hx(m), hy(s)) : c.moveTo(hx(m), hy(s)))); c.stroke();
  }
  const p0 = st.path[0];
  if (p0 && st.path.length > 1) { c.fillStyle = '#fff'; c.strokeStyle = '#000'; c.lineWidth = 1.5; c.beginPath(); c.arc(hx(p0[0]), hy(p0[1]), 4, 0, 7); c.fill(); c.stroke(); }
  c.fillStyle = css('--c-q'); c.strokeStyle = '#fff'; c.lineWidth = 2.5;
  c.beginPath(); c.arc(hx(st.mu), hy(st.s), 7, 0, 7); c.fill(); c.stroke();
  $('l3').innerHTML = `<span><i class="sw box" style="width:70px;height:10px;background:linear-gradient(90deg,${[0, .25, .5, .75, 1].map((t) => `rgb(${ramp(t)})`).join(',')})"></i> ELBO from ≤ log p(x) − 4 (dark) to log p(x) (bright)</span>` +
    `<span><b style="color:var(--c-q)">●</b> current q</span><span>＋ best on this grid: μ=${fmt(heatBase.bestMu)}, σ=${fmt(Math.exp(heatBase.bestS))}, ELBO=${fmt(heatBase.best, 3)}</span><span>○—white path: gradient ascent</span>`;
}
$('heat').addEventListener('click', (ev) => {
  const r = $('heat').getBoundingClientRect(), px = (ev.clientX - r.left) / r.width * HM.W, py = (ev.clientY - r.top) / r.height * HM.H;
  const mu = -5 + (px - HM.l) / (HM.W - HM.l - HM.r) * 10, s = E.S_MIN + (HM.H - HM.b - py) / (HM.H - HM.t - HM.b) * (E.S_MAX - E.S_MIN);
  if (mu < -5 || mu > 5 || s < E.S_MIN || s > E.S_MAX) return;
  stopOpt(); st.mu = mu; st.s = s; clearHistory(); draw1();
});

// ---------- section 4 ----------
let dirCache = null;
function computeDir() {
  const o = E.adam((x) => E.elboOf(T, x, 1), E.gaussParams(START.mu, START.s), 1, { lr: 0.08, free: [true, true, false] });
  for (let i = 0; i < 300; i++) o.step();
  const rev = { mu: o.x[0], s: o.x[1] };
  const fw = { mu: T.mean, s: Math.max(E.S_MIN, Math.min(E.S_MAX, Math.log(T.sd))) };
  const ev = (g) => E.evaluate(T, E.logq(E.gaussParams(g.mu, g.s), 1));
  dirCache = { key: st.target, rev, fw, er: ev(rev), ef: ev(fw) };
}
function drawDir() {
  if (!dirCache || dirCache.key !== st.target) computeDir();
  const { rev, fw, er, ef } = dirCache;
  const qr = gaussPdf(rev.mu, rev.s), qf = gaussPdf(fw.mu, fw.s);
  const F = frame($('dir'), { x0: XD[0], x1: XD[1], y0: 0, y1: Math.max(...T.p, ...qr, ...qf) * 1.1, xlabel: 'latent z', ylabel: 'density' });
  const svg = $('dir');
  svg.append(path(F, E.GRID, T.p, { color: css('--c-p'), fill: true, fillOp: 0.2, w: 1.5 }));
  svg.append(path(F, E.GRID, qr, { color: css('--c-q'), w: 2.6 }));
  svg.append(path(F, E.GRID, qf, { color: css('--c-fwd'), w: 2.6, dash: '7 4' }));
  $('l4').innerHTML = swatch('p', css('--c-p'), 'posterior') + swatch('q', css('--c-q'), 'minimizes KL(q‖p)  (max ELBO)') + swatch('dash', css('--c-fwd'), 'minimizes KL(p‖q)  (moment matching)');
  const row = (name, col, g, e) => `<tr><td><b style="color:${col}">${name}</b></td><td>${fmt(g.mu)}</td><td>${fmt(Math.exp(g.s))}</td><td>${fmt(e.elbo, 3)}</td><td>${fmt(e.kl, 3)}</td><td>${fmt(e.klFwd, 3)}</td></tr>`;
  $('tab4').innerHTML = `<thead><tr><th>fit</th><th>μ</th><th>σ</th><th>ELBO</th><th>KL(q‖p)</th><th>KL(p‖q)</th></tr></thead><tbody>` +
    row('reverse KL', css('--c-q'), rev, er) + row('forward KL', css('--c-fwd'), fw, ef) + `</tbody>`;
}

// ---------- section 5 ----------
function initMix() {
  const K = st.mix.K, x = new Float64Array(3 * K);
  for (let k = 0; k < K; k++) { x[k] = K === 1 ? 0 : -3 + 6 * k / (K - 1); x[K + k] = 0; x[2 * K + k] = 0; }
  st.mix.x = x; st.mix.opt = null; st.mix.steps = 0; $('bOptK').textContent = '▶ Optimize mixture';
}
function drawMix() {
  const { K, x } = st.mix, lq = E.logq(x, K), q = Float64Array.from(lq, Math.exp), r = E.evaluate(T, lq);
  const w = new Float64Array(K); { const a = Array.from(x.slice(2 * K)), lz = E.logsumexp(a); a.forEach((v, k) => (w[k] = Math.exp(v - lz))); }
  const comps = Array.from({ length: K }, (_, k) => gaussPdf(x[k], x[K + k]).map((v) => v * w[k]));
  const F = frame($('mix'), { x0: XD[0], x1: XD[1], y0: 0, y1: Math.max(...T.p, ...q) * 1.12, xlabel: 'latent z', ylabel: 'density' });
  const svg = $('mix');
  svg.append(path(F, E.GRID, T.p, { color: css('--c-p'), fill: true, fillOp: 0.2, w: 1.5 }));
  comps.forEach((c) => svg.append(path(F, E.GRID, c, { color: css('--c-ent'), w: 1.4, dash: '4 3', op: 0.9 })));
  svg.append(path(F, E.GRID, q, { color: css('--c-q'), w: 2.8 }));
  $('l5').innerHTML = swatch('p', css('--c-p'), 'posterior') + swatch('q', css('--c-q'), `q(z), K = ${K}`) + swatch('dash', css('--c-ent'), 'weighted components');
  $('kInfo').textContent = `step ${st.mix.steps} · ELBO ${fmt(r.elbo, 3)} · gap ${fmt(r.kl, 3)}`;
  const res = st.mix.results;
  $('tab5').innerHTML = `<thead><tr><th>components K</th>${[1, 2, 3, 4].map((k) => `<th>${k}</th>`).join('')}</tr></thead><tbody>` +
    `<tr><td>final gap KL(q‖p)</td>${[1, 2, 3, 4].map((k) => `<td class="${res[k] != null && res[k] < 0.005 ? '' : ''}">${res[k] != null ? fmt(res[k], 3) : '—'}</td>`).join('')}</tr></tbody>`;
}
function finishMix() {
  const { K, x } = st.mix; st.mix.results[K] = E.evaluate(T, E.logq(x, K)).kl; st.mix.opt = null; $('bOptK').textContent = '▶ Optimize mixture'; drawMix();
}

// ---------- animation loop ----------
function tick() {
  if (st.opt) {
    for (let i = 0; i < 2; i++) {
      const v = st.opt.step(); st.optSteps++;
      st.trace.push(v); st.mu = st.opt.x[0]; st.s = st.opt.x[1]; st.path.push([st.mu, st.s]);
      const n = st.trace.length;
      if (st.optSteps >= 400 || (n > 30 && Math.abs(st.trace[n - 1] - st.trace[n - 25]) < 1e-9)) { stopOpt(); break; }
    }
    draw1();
  }
  const M = st.mix;
  if (M.opt) {
    for (let i = 0; i < 4; i++) { M.opt.step(); M.steps++; }
    drawMix();
    if (M.steps >= (M.K === 1 ? 200 : 500)) finishMix();
  }
  requestAnimationFrame(tick);
}

// ---------- events ----------
function setTarget(key) {
  stopOpt(); st.mix.opt = null; st.target = key; T = E.prepare(key);
  st.mu = START.mu; st.s = START.s; clearHistory(); st.mix.results = {}; initMix(); dirCache = null;
  $('tNote').textContent = T.note;
  drawHeat(); draw1(); drawMix(); drawDir();
}
$('gT').innerHTML = Object.entries(E.TARGETS).map(([k, v]) => `<option value="${k}">${v.name}</option>`).join('');
$('gT').value = st.target;
$('gT').addEventListener('change', (e) => setTarget(e.target.value));
$('sMu').addEventListener('input', (e) => { stopOpt(); st.mu = +e.target.value; clearHistory(); draw1(); });
$('sSg').addEventListener('input', (e) => { stopOpt(); st.s = Math.log(+e.target.value); clearHistory(); draw1(); });
$('bOpt').addEventListener('click', () => {
  if (st.opt) { stopOpt(); return; }
  st.opt = E.adam((x) => E.elboOf(T, x, 1), gaussX(), 1, { lr: 0.05, free: [true, true, false] }); st.optSteps = 0;
  clearHistory(); st.trace.push(curEval().elbo); $('bOpt').textContent = '■ Stop';
});
$('bReset').addEventListener('click', () => { stopOpt(); st.mu = START.mu; st.s = START.s; clearHistory(); draw1(); });
$('cMC').addEventListener('change', (e) => { st.mc = e.target.checked; $('mcCtl').hidden = !st.mc; $('mcNote').hidden = !st.mc; $('oS').textContent = st.S; draw1(); });
$('sS').addEventListener('input', (e) => { st.S = +e.target.value; $('oS').textContent = st.S; draw1(); });
$('bRes').addEventListener('click', () => { st.seed++; draw1(); });
$('selK').addEventListener('change', (e) => { st.mix.K = +e.target.value; initMix(); drawMix(); });
$('bOptK').addEventListener('click', () => {
  const M = st.mix;
  if (M.opt) { finishMix(); return; }
  initMix();
  M.opt = E.adam((x) => E.elboOf(T, x, M.K), M.x, M.K, { lr: 0.08 }); M.x = M.opt.x; $('bOptK').textContent = '■ Stop';
});
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { draw1(); drawMix(); drawDir(); drawHeatOverlay(); });

// ---------- start ----------
$('tNote').textContent = T.note;
$('oS').textContent = st.S;
initMix();
drawHeat(); draw1(); drawMix(); drawDir();
requestAnimationFrame(tick);
function renderMath() {
  renderMathInElement(document.body, { delimiters: [{ left: '$$', right: '$$', display: true }, { left: '\\(', right: '\\)', display: false }], throwOnError: false });
}
if (window.renderMathInElement) renderMath(); else addEventListener('load', renderMath);
