import * as M from './metrics.js';

const $ = (id) => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const D = M.DEG;
const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fmt = (v, d = 3) => (Number.isFinite(v) ? v.toFixed(d) : '—');
function el(tag, attrs = {}, text) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  return e;
}
const kindOf = (m) => (m.key === 'rho3' || m.key === 'rho4' || m.key === 'rho5') ? 'metric on classes' : m.metric ? 'metric' : 'not a metric';
// Orbits in the UI are kept in degrees; convert for the metric functions.
const rad = (o) => ({ q: o.q, e: o.e, i: o.i * D, w: o.w * D, O: o.O * D });

// ---------------------------------------------------------------- playground
const PRESETS = {
  quad_bc: [{ q: 0.622, e: 0.795, i: 65.82, w: 13.28, O: 98.56 }, { q: 0.615, e: 0.798, i: 65.03, w: 15.55, O: 97.78 }],
  quad_now: [{ q: 0.12, e: 0.96, i: 58.31, w: 14.76, O: 94.32 }, { q: 1.19, e: 0.62, i: 70.88, w: 171.35, O: 282.96 }],
  encke_bc: [{ q: 0.27, e: 0.875, i: 3.16, w: 210.47, O: 276.59 }, { q: 0.26, e: 0.885, i: 3.26, w: 208.12, O: 279.46 }],
  encke_now: [{ q: 0.34, e: 0.848, i: 11.70, w: 334.56, O: 186.50 }, { q: 0.31, e: 0.862, i: 4.18, w: 205.15, O: 317.31 }],
  circ: [{ q: 1.0, e: 0.01, i: 5, w: 0, O: 40 }, { q: 1.05, e: 0.02, i: 6, w: 180, O: 45 }],
  anti: [{ q: 1.0, e: 0.3, i: 20, w: 60, O: 30 }, { q: 1.0, e: 0.3, i: 160, w: 60, O: 210 }],
};
const ELS = [
  { k: 'q', label: 'q (au)', min: 0.05, max: 3, step: 0.005, d: 3 },
  { k: 'e', label: 'e', min: 0, max: 0.99, step: 0.001, d: 3 },
  { k: 'i', label: 'i (°)', min: 0, max: 180, step: 0.01, d: 2 },
  { k: 'w', label: 'ω (°)', min: 0, max: 360, step: 0.01, d: 2 },
  { k: 'O', label: 'Ω (°)', min: 0, max: 360, step: 0.01, d: 2 },
];
const st = { A: { ...PRESETS.quad_bc[0] }, B: { ...PRESETS.quad_bc[1] }, az: -60 * D, el: 28 * D, vec: false, earth: true };
const inputs = { A: {}, B: {} };

function buildSliders() {
  const box = $('sliders');
  for (const s of ELS) {
    const row = document.createElement('div');
    row.className = 'elrow';
    row.innerHTML = `<b>${s.label}</b>`;
    for (const who of ['A', 'B']) {
      const cell = document.createElement('div');
      cell.className = 'cell ' + who.toLowerCase();
      const inp = Object.assign(document.createElement('input'), { type: 'range', min: s.min, max: s.max, step: s.step });
      inp.setAttribute('aria-label', `Orbit ${who} ${s.label}`);
      const out = document.createElement('output');
      inp.addEventListener('input', () => { st[who][s.k] = +inp.value; out.textContent = (+inp.value).toFixed(s.d); drawPlay(); });
      cell.append(inp, out);
      row.append(cell);
      inputs[who][s.k] = { inp, out, d: s.d };
    }
    box.append(row);
  }
}
function syncSliders() {
  for (const who of ['A', 'B']) for (const k in inputs[who]) {
    const { inp, out, d } = inputs[who][k];
    inp.value = st[who][k]; out.textContent = (+st[who][k]).toFixed(d);
  }
}

// Simple orthographic camera: rotate about the ecliptic pole by az, then tilt by el.
function project(p) {
  const ca = Math.cos(st.az), sa = Math.sin(st.az), ce = Math.cos(st.el), se = Math.sin(st.el);
  const x1 = p[0] * ca + p[1] * sa, y1 = -p[0] * sa + p[1] * ca;
  return [x1, -(y1 * se + p[2] * ce)];
}

function drawOrbit(svg, pts, X, Y, color, width = 2) {
  // Above the reference plane: solid. Below: dashed and faded.
  let seg = [], up = null;
  const flush = () => {
    if (seg.length > 1) svg.append(el('polyline', {
      points: seg.map((p) => `${X(p[0])},${Y(p[1])}`).join(' '), fill: 'none', stroke: color, 'stroke-width': width,
      'stroke-dasharray': up ? '' : '5 4', opacity: up ? 1 : 0.55, 'stroke-linejoin': 'round',
    }));
  };
  for (const p of pts) {
    const u = p[2] >= -1e-9, q = project(p);
    if (up !== null && u !== up) { seg.push(q); flush(); seg = [q]; } else seg.push(q);
    up = u;
  }
  flush();
}
function arrow(svg, x1, y1, x2, y2, color, label) {
  const dx = x2 - x1, dy = y2 - y1, L = Math.hypot(dx, dy);
  if (L < 2) return;
  const ux = dx / L, uy = dy / L, h = Math.min(9, L * 0.4);
  svg.append(el('line', { x1, y1, x2, y2, stroke: color, 'stroke-width': 2.2 }));
  svg.append(el('path', { d: `M${x2},${y2} L${x2 - h * ux + h * 0.45 * uy},${y2 - h * uy - h * 0.45 * ux} L${x2 - h * ux - h * 0.45 * uy},${y2 - h * uy + h * 0.45 * ux} Z`, fill: color }));
  if (label) svg.append(el('text', { x: x2 + 6 * ux + 3, y: y2 + 6 * uy + 4, class: 'val', style: `fill:${color};font-weight:600` }, label));
}

function drawView() {
  const svg = $('view'), W = 560, H = 440;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.replaceChildren();
  const a = rad(st.A), b = rad(st.B);
  const pa = M.orbitPoints(a), pb = M.orbitPoints(b);
  // Fit the bounding box of everything drawn (orbits, Sun, Earth's orbit) into the view.
  const box = [[0, 0, 0], ...pa, ...pb];
  // u, v arrows share one scale, set so the longest is 60% of the largest orbit radius.
  const ea = M.embed(a), eb = M.embed(b);
  const ext = Math.max(...[...pa, ...pb].map((p) => Math.hypot(...p)), st.earth ? 1 : 0.3);
  const vk = 0.6 * ext / Math.max(...[ea.u, ea.v, eb.u, eb.v].map((v) => Math.hypot(...v)), 1e-9);
  if (st.vec) for (const v of [ea.u, ea.v, eb.u, eb.v]) box.push(v.map((x) => x * vk));
  if (st.earth) for (let k = 0; k < 16; k++) box.push([Math.cos(k * Math.PI / 8), Math.sin(k * Math.PI / 8), 0]);
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const p of box) { const q = project(p); x0 = Math.min(x0, q[0]); x1 = Math.max(x1, q[0]); y0 = Math.min(y0, q[1]); y1 = Math.max(y1, q[1]); }
  const s = Math.min((W - 40) / Math.max(x1 - x0, 1e-3), (H - 40) / Math.max(y1 - y0, 1e-3));
  const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, R = Math.max(x1 - x0, y1 - y0) / 2;
  const X = (x) => W / 2 + (x - cx) * s, Y = (y) => H / 2 + (y - cy) * s;
  // reference plane: Earth's orbit and the equinox direction
  if (st.earth) {
    const ring = [];
    for (let k = 0; k <= 120; k++) { const t = 2 * Math.PI * k / 120; ring.push(project([Math.cos(t), Math.sin(t), 0])); }
    svg.append(el('polyline', { points: ring.map((p) => `${X(p[0])},${Y(p[1])}`).join(' '), fill: 'none', stroke: css('--earth'), 'stroke-width': 1, 'stroke-dasharray': '3 4' }));
  }
  const g0 = project([0, 0, 0]), gx = project([Math.min(R, 1.6) * 0.9, 0, 0]), gz = project([0, 0, Math.min(R, 1.6) * 0.45]);
  arrow(svg, X(g0[0]), Y(g0[1]), X(gx[0]), Y(gx[1]), css('--earth'), 'γ');
  svg.append(el('line', { x1: X(g0[0]), y1: Y(g0[1]), x2: X(gz[0]), y2: Y(gz[1]), stroke: css('--earth'), 'stroke-width': 1, 'stroke-dasharray': '1 3' }));
  drawOrbit(svg, pa, X, Y, css('--oa'));
  drawOrbit(svg, pb, X, Y, css('--ob'));
  for (const [o, c] of [[a, css('--oa')], [b, css('--ob')]]) {
    const ph = M.pHat(o), q = project(ph.map((v) => v * o.q));
    svg.append(el('circle', { cx: X(q[0]), cy: Y(q[1]), r: 4, fill: c, stroke: css('--stage'), 'stroke-width': 1.5 }));
  }
  svg.append(el('circle', { cx: X(g0[0]), cy: Y(g0[1]), r: 6, fill: css('--sun') }));
  if (st.vec) {
    const k = vk;
    for (const [e, c, n] of [[ea, css('--oa'), 'A'], [eb, css('--ob'), 'B']]) {
      const pu = project(e.u.map((v) => v * k)), pv = project(e.v.map((v) => v * k));
      arrow(svg, X(g0[0]), Y(g0[1]), X(pu[0]), Y(pu[1]), c, 'u' + n);
      arrow(svg, X(g0[0]), Y(g0[1]), X(pv[0]), Y(pv[1]), c, 'v' + n);
    }
  }
  svg.append(el('text', { x: 10, y: H - 10 }, 'drag to rotate'));
  // legend + rho2 decomposition
  let lg = `<span><i class="sw" style="border-color:${css('--oa')}"></i>orbit A</span><span><i class="sw" style="border-color:${css('--ob')}"></i>orbit B</span>`
    + `<span><i class="sw dash" style="border-color:${css('--muted')}"></i>below the reference plane</span><span>● pericentre</span>`;
  if (st.vec) {
    const du = ea.u.reduce((s2, v, j) => s2 + (v - eb.u[j]) ** 2, 0), dv = ea.v.reduce((s2, v, j) => s2 + (v - eb.v[j]) ** 2, 0);
    const tot = du + dv || 1;
    lg += `<div style="flex-basis:100%;margin-top:4px">ϱ₂² = |Δu|² + |Δv|² = ${fmt(du, 4)} + ${fmt(dv, 4)} = ${fmt(du + dv, 4)}
      <div style="display:flex;height:9px;border-radius:4px;overflow:hidden;margin-top:3px;max-width:420px">
      <div style="width:${100 * du / tot}%;background:${css('--c-r1')}"></div><div style="width:${100 * dv / tot}%;background:${css('--c-r3')}"></div></div>
      <span class="small"><span style="color:${css('--c-r1')}">■</span> u part: orbit planes and sizes &nbsp; <span style="color:${css('--c-r3')}">■</span> v part: shapes and pericentre directions. Arrows are drawn to a common scale.</span></div>`;
  }
  $('lview').innerHTML = lg;
}

// Bar position on a log scale from 0.005 to 5.
const LOGPOS = (v) => (Number.isFinite(v) && v > 0 ? Math.min(1, Math.max(0.01, (Math.log10(v) + 2.301) / 3)) : 0);
function drawTable() {
  const a = rad(st.A), b = rad(st.B);
  const rows = M.METRICS.map((m) => {
    const v = m.f(a, b), w = LOGPOS(v);
    const c = css(m.color);
    return `<tr><td><b style="color:${c}">${m.name}</b> <span class="kind">${kindOf(m)}</span></td><td>${fmt(v)}</td>
      <td class="barcell"><div style="position:relative;height:10px">
        <div class="mbar" style="width:${100 * w}%;color:${c}"></div>
        <div style="position:absolute;left:${100 * LOGPOS(0.2)}%;top:-3px;bottom:-3px;border-left:1px dashed ${css('--muted')}"></div></div></td>
      <td class="${v <= 0.2 ? '' : 'ok'}">${v <= 0.2 ? 'similar' : v > 1 ? '&gt; 1' : 'not similar'}</td></tr>`;
  });
  $('tab').innerHTML = `<tr><th>measure</th><th>value</th><th title="log scale from 0.005 to 5">log scale, ┆ = 0.2</th><th>D ≤ 0.2?</th></tr>` + rows.join('');
}
function drawPlay() { drawView(); drawTable(); }

function setupView() {
  const svg = $('view');
  let drag = null;
  svg.addEventListener('pointerdown', (e) => { drag = { x: e.clientX, y: e.clientY, az: st.az, el: st.el }; svg.setPointerCapture(e.pointerId); });
  svg.addEventListener('pointermove', (e) => {
    if (!drag) return;
    st.az = drag.az - (e.clientX - drag.x) * 0.01;
    st.el = Math.max(-Math.PI / 2, Math.min(Math.PI / 2, drag.el + (e.clientY - drag.y) * 0.01));
    drawView();
  });
  const end = () => { drag = null; };
  svg.addEventListener('pointerup', end); svg.addEventListener('pointercancel', end);
  $('preset').addEventListener('change', (e) => { const [A, B] = PRESETS[e.target.value]; st.A = { ...A }; st.B = { ...B }; syncSliders(); drawPlay(); });
  $('showVec').addEventListener('change', (e) => { st.vec = e.target.checked; drawView(); });
  $('showE').checked = st.earth;
  $('showE').addEventListener('change', (e) => { st.earth = e.target.checked; drawView(); });
}

// ---------------------------------------------------------------- 3a: triangle inequality
const TRI0 = { e1: 0.05, e2: 0.1, e3: 0.5, l2: 90, l3: 180, q: 1 };
const tri = { ...TRI0 };
const TRI_CTL = [
  { k: 'e1', label: 'e₁', min: 0, max: 0.9, step: 0.005, d: 3 },
  { k: 'e2', label: 'e₂', min: 0, max: 0.9, step: 0.005, d: 3 },
  { k: 'e3', label: 'e₃', min: 0, max: 0.9, step: 0.005, d: 3 },
  { k: 'l2', label: 'ϖ₂ (°)', min: 0, max: 360, step: 1, d: 0 },
  { k: 'l3', label: 'ϖ₃ (°)', min: 0, max: 360, step: 1, d: 0 },
  { k: 'q', label: 'q (au)', min: 0.2, max: 3, step: 0.05, d: 2 },
];
const triIn = {};
function buildTri() {
  const box = $('triCtl');
  for (const s of TRI_CTL) {
    const span = document.createElement('span');
    span.className = 't';
    span.innerHTML = `<span class="lab">${s.label}</span>`;
    const inp = Object.assign(document.createElement('input'), { type: 'range', min: s.min, max: s.max, step: s.step, value: tri[s.k] });
    inp.setAttribute('aria-label', s.label);
    inp.style.width = '110px';
    const out = document.createElement('output');
    inp.addEventListener('input', () => { tri[s.k] = +inp.value; drawTri(); });
    span.append(inp, out);
    box.append(span);
    triIn[s.k] = { inp, out, d: s.d };
  }
  $('triReset').addEventListener('click', () => { Object.assign(tri, TRI0); drawTri(); });
}
function drawTri() {
  for (const k in triIn) { triIn[k].inp.value = tri[k]; triIn[k].out.textContent = (+tri[k]).toFixed(triIn[k].d); }
  $('triQ').textContent = tri.q.toFixed(2);
  const E = [[tri.e1, 0], [tri.e2, tri.l2], [tri.e3, tri.l3]].map(([e, l]) => ({ q: tri.q, e, i: 0, w: l * D, O: 0 }));
  const cols = [css('--oa'), css('--ob'), css('--oc')];
  // orbits, top-down
  {
    const svg = $('triView'), W = 420, H = 340;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
    const P = E.map((o) => M.orbitPoints(o, 200));
    let R = 0.1;
    for (const ps of P) for (const p of ps) R = Math.max(R, Math.abs(p[0]), Math.abs(p[1]));
    const s = (Math.min(W, H) / 2 - 16) / R, X = (x) => W / 2 + x * s, Y = (y) => H / 2 - y * s;
    P.forEach((ps, j) => {
      svg.append(el('polyline', { points: ps.map((p) => `${X(p[0])},${Y(p[1])}`).join(' '), fill: 'none', stroke: cols[j], 'stroke-width': 2 }));
      const ph = M.pHat(E[j]);
      svg.append(el('circle', { cx: X(ph[0] * tri.q), cy: Y(ph[1] * tri.q), r: 4, fill: cols[j] }));
      svg.append(el('text', { x: X(ph[0] * tri.q * 1.0) + 7, y: Y(ph[1] * tri.q) - 6, class: 'val', style: `fill:${cols[j]};font-weight:600` }, String(j + 1)));
    });
    svg.append(el('circle', { cx: X(0), cy: Y(0), r: 5, fill: css('--sun') }));
    svg.append(el('text', { x: 8, y: H - 8 }, 'top-down view, dots mark the pericentres'));
  }
  // bars
  {
    const svg = $('triBars'), W = 420, rowH = 44, m = { l: 46, r: 10, t: 16 }, H = m.t + rowH * M.METRICS.length + 6;
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
    svg.append(el('text', { x: m.l, y: 11 }, 'bars: d(1,2) then d(2,3) stacked; dark tick: d(1,3)'));
    M.METRICS.forEach((mm, r) => {
      const d12 = mm.f(E[0], E[1]), d23 = mm.f(E[1], E[2]), d13 = mm.f(E[0], E[2]);
      const top = Math.max(d12 + d23, d13, 1e-9) * 1.04;
      const X = (v) => m.l + v / top * (W - m.l - m.r), y = m.t + r * rowH + 6;
      const bad = d13 > d12 + d23 + 1e-12;
      const c = css(mm.color);
      svg.append(el('text', { x: 4, y: y + 12, class: 'val', style: `fill:${c};font-weight:600;font-size:12px` }, mm.name));
      svg.append(el('rect', { x: X(0), y, width: X(d12) - X(0), height: 16, fill: c, opacity: 0.9, rx: 2 }));
      svg.append(el('rect', { x: X(d12), y, width: X(d12 + d23) - X(d12), height: 16, fill: c, opacity: 0.45, rx: 2 }));
      svg.append(el('line', { x1: X(d13), x2: X(d13), y1: y - 4, y2: y + 20, stroke: bad ? css('--bad') : css('--ink'), 'stroke-width': 3 }));
      svg.append(el('text', { x: m.l, y: y + 32, style: bad ? `fill:${css('--bad')};font-weight:600` : '' },
        `d(1,2)+d(2,3) = ${fmt(d12 + d23, 4)}  ${bad ? '<' : '≥'}  d(1,3) = ${fmt(d13, 4)}${bad ? '   ✗ violated' : ''}`));
    });
  }
}

// ---------------------------------------------------------------- 3b: circular orbits
const circ = { e: 0.002, i: 3 };
function drawCirc() {
  $('cE').value = circ.e; $('ocE').textContent = circ.e.toFixed(3);
  $('cI').value = circ.i; $('ocI').textContent = circ.i.toFixed(1) + '°';
  const B = { q: 1, e: 0.3, i: 5 * D, w: 0, O: 0 };
  const n = 181, ws = Array.from({ length: n }, (_, k) => 360 * k / (n - 1));
  const series = M.METRICS.map((m) => ws.map((w) => m.f({ q: 1, e: circ.e, i: circ.i * D, w: w * D, O: 0 }, B)));
  const svg = $('circ'), W = 860, H = 300, mg = { l: 56, r: 14, t: 14, b: 34 };
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.replaceChildren();
  // Plot each curve minus its mean, so the variation with omega is what shows.
  const dev = series.map((s) => { const mu = s.reduce((x, y) => x + y, 0) / s.length; return s.map((v) => v - mu); });
  const ymax = Math.max(0.02, ...dev.flat().map(Math.abs)) * 1.12;
  const X = (w) => mg.l + w / 360 * (W - mg.l - mg.r), Y = (v) => mg.t + (ymax - v) / (2 * ymax) * (H - mg.t - mg.b);
  const ys = ymax > 0.2 ? 0.05 : ymax > 0.08 ? 0.02 : 0.01;
  for (let v = -Math.floor(ymax / ys) * ys; v <= ymax; v += ys) { svg.append(el('line', { x1: mg.l, x2: W - mg.r, y1: Y(v), y2: Y(v), class: Math.abs(v) < 1e-9 ? 'axis' : 'tick' })); svg.append(el('text', { x: mg.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, (v >= 0 ? '+' : '') + v.toFixed(2))); }
  svg.append(el('text', { x: 12, y: (mg.t + H - mg.b) / 2, transform: `rotate(-90 12 ${(mg.t + H - mg.b) / 2})`, 'text-anchor': 'middle' }, 'change'));
  for (let w = 0; w <= 360; w += 45) svg.append(el('text', { x: X(w), y: H - mg.b + 16, 'text-anchor': 'middle' }, w + '°'));
  svg.append(el('text', { x: (W + mg.l) / 2, y: H - 4, 'text-anchor': 'middle' }, 'argument of pericentre ω of the near-circular orbit A'));
  let lg = '';
  M.METRICS.forEach((m, j) => {
    const c = css(m.color), s = series[j];
    svg.append(el('polyline', { points: dev[j].map((v, k) => `${X(ws[k])},${Y(v)}`).join(' '), fill: 'none', stroke: c, 'stroke-width': 2 }));
    const swing = Math.max(...s) - Math.min(...s);
    lg += `<span><i class="sw" style="border-color:${c}"></i>${m.name}: swing ${fmt(swing, 3)}</span>`;
  });
  $('lcirc').innerHTML = lg;
}

// ---------------------------------------------------------------- 6: Monte Carlo
const POP_DESC = {
  neo: 'Each orbit independently: q uniform in 0.1–1.3 au, e uniform in 0–0.95, i uniform in 0–40°, ω and Ω uniform.',
  cluster: 'A random parent orbit as above, and three relatives scattered around it: q by ±spread (relative), e by ±spread, i by ±spread/2 rad, ω and Ω by ±4·spread rad.',
  flat: 'All three orbits in one plane, same q (uniform in 0.5–1.5 au), e uniform in 0–0.5, pericentres uniform in direction.',
};
function runMC() {
  const pop = document.querySelector('input[name=pop]:checked').value;
  const n = +$('mcN').value, spread = +$('mcS').value;
  $('mcDesc').textContent = POP_DESC[pop];
  const t0 = performance.now();
  const rows = M.METRICS.map((m) => {
    const r = M.triangleRate(m.f, pop, n, 12345, spread);
    const c = css(m.color);
    return `<tr><td><b style="color:${c}">${m.name}</b> <span class="kind">${kindOf(m)}</span></td>
      <td class="${r.rate > 0 ? 'bad' : 'ok'}">${(100 * r.rate).toFixed(r.rate > 0 && r.rate < 0.001 ? 3 : 2)}%</td>
      <td class="${r.rate > 0 ? '' : 'ok'}">${r.rate > 0 ? (100 * r.worst).toFixed(1) + '%' : '—'}</td></tr>`;
  });
  $('mcTab').innerHTML = `<tr><th>measure</th><th>triples violating</th><th>worst excess / perimeter</th></tr>` + rows.join('');
  $('mcInfo').textContent = `${n.toLocaleString()} triples, ${((performance.now() - t0) / 1000).toFixed(2)} s`;
}
function setupMC() {
  const upd = () => { $('omcS').textContent = (+$('mcS').value).toFixed(2); };
  $('mcS').addEventListener('input', upd); upd();
  $('mcGo').addEventListener('click', runMC);
  document.querySelectorAll('input[name=pop]').forEach((r) => r.addEventListener('change', runMC));
  $('mcN').addEventListener('change', runMC);
  $('mcS').addEventListener('change', runMC);
}

// ---------------------------------------------------------------- init
buildSliders(); syncSliders(); setupView(); drawPlay();
buildTri(); drawTri();
$('cE').addEventListener('input', (e) => { circ.e = +e.target.value; drawCirc(); });
$('cI').addEventListener('input', (e) => { circ.i = +e.target.value; drawCirc(); });
drawCirc();
setupMC(); runMC();
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { drawPlay(); drawTri(); drawCirc(); runMC(); });

if (window.renderMathInElement) renderMath(); else addEventListener('load', renderMath);
function renderMath() {
  renderMathInElement(document.body, { delimiters: [{ left: '$$', right: '$$', display: true }, { left: '\\(', right: '\\)', display: false }], throwOnError: false });
}
