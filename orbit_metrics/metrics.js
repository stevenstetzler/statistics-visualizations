// Orbit-similarity functions from Kholshevnikov, Kokhirova, Babadzhanov & Khamroev (2016),
// MNRAS 462, 2275 (no DOM). Angles in radians, distances in au, L = 1 au throughout.
// An orbit is {q, e, i, w, O}: perihelion distance, eccentricity, inclination,
// argument of pericentre, longitude of ascending node.

const { sin, cos, sqrt, asin, acos, abs, PI } = Math;
export const DEG = PI / 180;
const clamp = (x, a = -1, b = 1) => Math.min(b, Math.max(a, x));
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

export const semiLatus = (o) => o.q * (1 + o.e);

// Unit vector along the angular momentum K.
export function hHat(o) {
  return [sin(o.i) * sin(o.O), -sin(o.i) * cos(o.O), cos(o.i)];
}
// Unit vector from the Sun toward pericentre (direction of the Laplace-Runge-Lenz vector).
export function pHat(o) {
  const cw = cos(o.w), sw = sin(o.w), cO = cos(o.O), sO = sin(o.O), ci = cos(o.i);
  return [cw * cO - ci * sw * sO, cw * sO + ci * sw * cO, sin(o.i) * sw];
}
// Unit vector in the orbit plane, 90 degrees ahead of pericentre in the direction of motion.
export function qHat(o) {
  const h = hHat(o), p = pHat(o);
  return [h[1] * p[2] - h[2] * p[1], h[2] * p[0] - h[0] * p[2], h[0] * p[1] - h[1] * p[0]];
}

// Mutual inclination I and angle P between pericentre directions, eqs (2) and (8).
export const cosI = (a, b) => clamp(dot(hHat(a), hHat(b)));
export const cosP = (a, b) => clamp(dot(pHat(a), pHat(b)));

// Normalize an angle difference to (-2pi, 2pi) as the paper assumes (both angles in [0, 2pi)).
const wrap2pi = (x) => ((x % (2 * PI)) + 2 * PI) % (2 * PI);

// Southworth & Hawkins D1 (D_SH), eqs (1)-(3).
export function dSH(a, b) {
  const sinHalfI2 = sin((a.i - b.i) / 2) ** 2 + sin(a.i) * sin(b.i) * sin((wrap2pi(a.O) - wrap2pi(b.O)) / 2) ** 2;
  const D = wrap2pi(a.O) - wrap2pi(b.O);
  const cosHalfI = sqrt(Math.max(0, 1 - sinHalfI2));
  const xi = cosHalfI > 1e-12 ? clamp(cos((a.i + b.i) / 2) * sin(D / 2) / cosHalfI) : 0;
  const Pi = a.w - b.w + (abs(D) > PI ? -1 : 1) * 2 * asin(xi);
  return sqrt((a.q - b.q) ** 2 + 4 * sinHalfI2 + (a.e - b.e) ** 2 + (a.e + b.e) ** 2 * sin(Pi / 2) ** 2);
}

// Drummond D3 (D_D) in the paper's form, eq (7): I and P in radians.
export function dD(a, b) {
  const I = acos(cosI(a, b)), P = acos(cosP(a, b));
  const de = a.e + b.e > 0 ? (a.e - b.e) / (a.e + b.e) : NaN; // undefined for two circular orbits
  return sqrt(((a.q - b.q) / (a.q + b.q)) ** 2 + de ** 2 + I ** 2 + ((a.e + b.e) / 2) ** 2 * P ** 2);
}

// rho1, eq (10)-(11): Euclidean distance of (K / (kappa sqrt L), e-vector).
export function rho1(a, b) {
  const pa = semiLatus(a), pb = semiLatus(b);
  return sqrt(Math.max(0, pa + pb - 2 * sqrt(pa * pb) * cosI(a, b)
    + a.e ** 2 + b.e ** 2 - 2 * a.e * b.e * cosP(a, b)));
}

// The R^6 embedding of eqs (12)-(13): u = sqrt(p) hHat, v = e sqrt(p) pHat.
export function embed(o) {
  const s = sqrt(semiLatus(o)), h = hHat(o), p = pHat(o);
  return { u: h.map((x) => s * x), v: p.map((x) => o.e * s * x) };
}

// rho2, eqs (14)-(15).
export function rho2sq(a, b) {
  const pa = semiLatus(a), pb = semiLatus(b);
  return Math.max(0, (1 + a.e ** 2) * pa + (1 + b.e ** 2) * pb
    - 2 * sqrt(pa * pb) * (cosI(a, b) + a.e * b.e * cosP(a, b)));
}
export const rho2 = (a, b) => sqrt(rho2sq(a, b));

// rho3 = min over the nodes of rho2, eqs (16)-(17). rho2^2 = A0 + A1 cos(Delta) + A2 sin(Delta),
// so sample it at three node offsets and take the analytic minimum.
export function rho3(a, b) {
  const at = (d) => rho2sq({ ...a, O: b.O + d }, b);
  const f0 = at(0), fpi = at(PI), fh = at(PI / 2);
  const A0 = (f0 + fpi) / 2, A1 = (f0 - fpi) / 2, A2 = fh - A0;
  return sqrt(Math.max(0, A0 - sqrt(A1 * A1 + A2 * A2)));
}

// rho4 = min over the pericentre arguments, eq (20).
export function rho4(a, b) {
  const pa = semiLatus(a), pb = semiLatus(b);
  return sqrt(Math.max(0, (1 + a.e ** 2) * pa + (1 + b.e ** 2) * pb - 2 * sqrt(pa * pb) * (a.e * b.e + cosI(a, b))));
}

// rho5 = min over nodes and pericentres, eq (22).
export function rho5(a, b) {
  const pa = semiLatus(a), pb = semiLatus(b);
  return sqrt(Math.max(0, (1 + a.e ** 2) * pa + (1 + b.e ** 2) * pb - 2 * sqrt(pa * pb) * (a.e * b.e + cos(a.i - b.i))));
}

export const METRICS = [
  { key: 'dSH', name: 'D_SH', tex: 'D_{SH}', f: dSH, metric: false, color: '--c-sh' },
  { key: 'dD', name: 'D_D', tex: 'D_{D}', f: dD, metric: false, color: '--c-d' },
  { key: 'rho1', name: 'ρ₁', tex: '\\varrho_1', f: rho1, metric: true, color: '--c-r1' },
  { key: 'rho2', name: 'ρ₂', tex: '\\varrho_2', f: rho2, metric: true, color: '--c-r2' },
  { key: 'rho3', name: 'ρ₃', tex: '\\varrho_3', f: rho3, metric: null, color: '--c-r3' },
  { key: 'rho4', name: 'ρ₄', tex: '\\varrho_4', f: rho4, metric: null, color: '--c-r4' },
  { key: 'rho5', name: 'ρ₅', tex: '\\varrho_5', f: rho5, metric: true, color: '--c-r5' },
];

// Points along the orbit in 3D (au), by true anomaly; hyperbolic orbits are cut at r = rmax.
export function orbitPoints(o, n = 240, rmax = 8) {
  const p = semiLatus(o), P = pHat(o), Q = qHat(o), pts = [];
  const fmax = o.e < 1 ? PI : Math.min(acos(clamp((p / rmax - 1) / o.e)), PI);
  for (let k = 0; k <= n; k++) {
    const f = -fmax + 2 * fmax * k / n, r = Math.min(rmax, p / (1 + o.e * cos(f)));
    const x = r * cos(f), y = r * sin(f);
    pts.push([x * P[0] + y * Q[0], x * P[1] + y * Q[1], x * P[2] + y * Q[2]]);
  }
  return pts;
}

// ---------- random orbits for the triangle-inequality experiment ----------
export function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const U = (rng, a, b) => a + (b - a) * rng();

// Populations: 'neo' broad near-Earth-like; 'cluster' three orbits scattered around a common parent;
// 'flat' coplanar near-circular orbits (the regime where the paper's counterexample lives).
export function randomTriple(rng, pop, spread = 0.15) {
  if (pop === 'neo') {
    const one = () => ({ q: U(rng, 0.1, 1.3), e: U(rng, 0, 0.95), i: U(rng, 0, 40) * DEG, w: U(rng, 0, 2 * PI), O: U(rng, 0, 2 * PI) });
    return [one(), one(), one()];
  }
  if (pop === 'flat') {
    const q = U(rng, 0.5, 1.5);
    const one = () => ({ q, e: U(rng, 0, 0.5), i: 0, w: U(rng, 0, 2 * PI), O: 0 });
    return [one(), one(), one()];
  }
  const c = { q: U(rng, 0.1, 1.3), e: U(rng, 0.05, 0.9), i: U(rng, 0, 40) * DEG, w: U(rng, 0, 2 * PI), O: U(rng, 0, 2 * PI) };
  const one = () => ({
    q: Math.max(0.02, c.q * (1 + spread * U(rng, -1, 1))),
    e: clamp(c.e + spread * U(rng, -1, 1), 0, 0.99),
    i: clamp(c.i + spread * 0.5 * U(rng, -1, 1), 0, PI),
    w: c.w + spread * 4 * U(rng, -1, 1),
    O: c.O + spread * 4 * U(rng, -1, 1),
  });
  return [one(), one(), one()];
}

// Fraction of triples (all three orderings checked) that violate d(a,c) <= d(a,b) + d(b,c).
export function triangleRate(f, pop, n, seed, spread) {
  const rng = mulberry32(seed);
  let bad = 0, worst = 0, worstTriple = null;
  for (let k = 0; k < n; k++) {
    const t = randomTriple(rng, pop, spread);
    const d01 = f(t[0], t[1]), d12 = f(t[1], t[2]), d02 = f(t[0], t[2]);
    const ex = Math.max(d02 - d01 - d12, d01 - d02 - d12, d12 - d01 - d02);
    const tot = d01 + d12 + d02;
    if (ex > 1e-9 * Math.max(1e-6, tot)) { // ignore round-off when a distance is ~0
      bad++;
      const rel = ex / tot;
      if (rel > worst) { worst = rel; worstTriple = t; }
    }
  }
  return { rate: bad / n, worst, worstTriple };
}
