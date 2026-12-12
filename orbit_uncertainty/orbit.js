// Orbit propagation, covariance mapping and the unscented transform.
// Pure functions, no DOM: used by the page's worker and by tools/check.mjs.
//
// Frame: heliocentric ecliptic J2000. Units: au, days (TDB).
// Force model: Sun (with 1PN relativity), Mercury, Venus, Earth, Moon,
// Mars, Jupiter, Saturn, Uranus, Neptune as point masses at positions
// interpolated from Horizons tables, plus the Marsden-style
// non-gravitational acceleration (A1 radial, A2 transverse) when the
// orbit solution estimates it.

const KM3S2 = 86400 ** 2 / 149597870.7 ** 3; // km^3/s^2 -> au^3/d^2
export const GM_SUN = 1.32712440041279419e11 * KM3S2;
export const AU_KM = 149597870.7;
const C_AUD = 299792.458 * 86400 / AU_KM;
const GMS = {
  mercury: 22031.868551, venus: 324858.592, earth: 398600.435507, moon: 4902.800118,
  mars: 42828.375816, jupiter: 126712764.1, saturn: 37940584.8418, uranus: 5794556.4, neptune: 6836527.10058,
};
const RADII = { earth: 6378.137 / AU_KM, moon: 1737.4 / AU_KM };
export const BODY_NAMES = Object.keys(GMS);

// ---------------------------------------------------------------- ephemeris
export class Ephemeris {
  constructor(bodies) {
    this.b = BODY_NAMES.map((n) => ({ name: n, gm: GMS[n] * KM3S2, t0: bodies[n].t0, h: bodies[n].step,
      xyz: Float64Array.from(bodies[n].xyz), r: RADII[n] || 0 }));
    this.nb = this.b.length;
    this.iMoon = BODY_NAMES.indexOf('moon'); this.iEarth = BODY_NAMES.indexOf('earth');
    this.pos = new Float64Array(3 * this.nb);
    this.tCached = NaN;
    // steps never straddle these nodes (all tables start at the same epoch);
    // 2 days halves the cost of the 1-day Earth/Moon grid for ~1 km after
    // Apophis's 2029 flyby (tools/check.mjs)
    this.grid = [this.b[0].t0, 2];
  }
  // heliocentric positions of all bodies at t -> this.pos
  at(t) {
    if (t === this.tCached) return this.pos;
    const p = this.pos, w = new Float64Array(8);
    for (let j = 0; j < this.nb; j++) {
      const B = this.b[j], s = (t - B.t0) / B.h;
      const i0 = Math.min(Math.max(Math.floor(s) - 3, 0), B.xyz.length / 3 - 8), u = s - i0;
      // 8-point Lagrange weights on nodes 0..7
      for (let k = 0; k < 8; k++) {
        let num = 1, den = 1;
        for (let m = 0; m < 8; m++) if (m !== k) { num *= u - m; den *= k - m; }
        w[k] = num / den;
      }
      let x = 0, y = 0, z = 0;
      for (let k = 0; k < 8; k++) { const o = 3 * (i0 + k); x += w[k] * B.xyz[o]; y += w[k] * B.xyz[o + 1]; z += w[k] * B.xyz[o + 2]; }
      p[3 * j] = x; p[3 * j + 1] = y; p[3 * j + 2] = z;
    }
    const m = 3 * this.iMoon, e = 3 * this.iEarth; // moon table is geocentric
    p[m] += p[e]; p[m + 1] += p[e + 1]; p[m + 2] += p[e + 2];
    this.tCached = t;
    return p;
  }
}

// ---------------------------------------------------------------- elements
// SBDB elements: e, q (au), tp (JD TDB), node, peri, i (deg); epoch t (JD TDB)
export function elementsToState(el, t) {
  const [e, q, tp, OM, w, inc] = el, d2r = Math.PI / 180;
  const a = q / (1 - e), n = Math.sqrt(GM_SUN / a ** 3);
  let M = n * (t - tp); M = ((M % (2 * Math.PI)) + 3 * Math.PI) % (2 * Math.PI) - Math.PI;
  let E = e < 0.8 ? M : Math.PI * Math.sign(M || 1);
  for (let k = 0; k < 60; k++) { const dE = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E)); E -= dE; if (Math.abs(dE) < 1e-15) break; }
  const cE = Math.cos(E), sE = Math.sin(E), b = a * Math.sqrt(1 - e * e);
  const xp = a * (cE - e), yp = b * sE, Edot = n / (1 - e * cE), vxp = -a * sE * Edot, vyp = b * cE * Edot;
  const cO = Math.cos(OM * d2r), sO = Math.sin(OM * d2r), cw = Math.cos(w * d2r), sw = Math.sin(w * d2r), ci = Math.cos(inc * d2r), si = Math.sin(inc * d2r);
  const P = [cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si];
  const Q = [-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si];
  return [0, 1, 2].map((k) => xp * P[k] + yp * Q[k]).concat([0, 1, 2].map((k) => vxp * P[k] + vyp * Q[k]));
}
// d(state)/d(elements), central differences
export function elementsJacobian(el, t) {
  const h = [1e-8, 1e-8, 1e-5, 1e-6, 1e-6, 1e-6];
  const J = zeros(6, 6);
  for (let j = 0; j < 6; j++) {
    const a = el.slice(), b = el.slice(); a[j] += h[j]; b[j] -= h[j];
    const sa = elementsToState(a, t), sb = elementsToState(b, t);
    for (let i = 0; i < 6; i++) J[i][j] = (sa[i] - sb[i]) / (2 * h[j]);
  }
  return J;
}

// ---------------------------------------------------------------- model
// sol: the SBDB block saved in data/*.json.  useParams: put the estimated
// non-grav parameters into the state (n = 6 + k) or hold them fixed.
export function makeModel(data, useParams = true) {
  const sb = data.sbdb, L = sb.labels;
  const el = L.slice(0, 6).map((k) => sb.elements[k]);
  const ng = sb.nongrav || {};
  const pnames = L.slice(6).filter((k) => k === 'A1' || k === 'A2' || k === 'A3');
  const used = useParams ? pnames : [];
  const n = 6 + used.length;
  const x6 = elementsToState(el, sb.epoch);
  const J6 = elementsJacobian(el, sb.epoch);
  const idx = [0, 1, 2, 3, 4, 5, ...used.map((p) => L.indexOf(p))];
  const Pel = idx.map((i) => idx.map((j) => sb.cov[i][j]));
  const J = zeros(n, n);
  for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) J[i][j] = J6[i][j];
  for (let i = 6; i < n; i++) J[i][i] = 1;
  const P0 = matmul(matmul(J, Pel), transpose(J));
  const x0 = x6.concat(used.map((p) => ng[p] || 0));
  const fixed = { A1: ng.A1 || 0, A2: ng.A2 || 0, A3: ng.A3 || 0 };
  const ngm = { aln: ng.ALN ?? 1, nm: ng.NM ?? 2, nn: ng.NN ?? 0, nk: ng.NK ?? 0, r0: ng.R0 ?? 1,
    on: pnames.length > 0 };
  return { n, t0: sb.epoch, x0, P0, Pel, J, elements: el, paramNames: used, allParamNames: pnames,
    fixed, ngm, eph: new Ephemeris(data.bodies) };
}

const pIndex = (model, name) => { const k = model.paramNames.indexOf(name); return k < 0 ? -1 : 6 + k; };

// accelerations for a block of states; X is flat (N x n); A out flat (N x 3)
// returns the minimum dynamical time scale over the block (for the step size)
function accel(model, t, X, N, A, alive) {
  const { n, eph, ngm } = model, P = eph.at(t), nb = eph.nb, B = eph.b;
  let ix = 0, iy = 0, iz = 0; // indirect term (Sun is accelerated by planets)
  for (let j = 0; j < nb; j++) {
    const x = P[3 * j], y = P[3 * j + 1], z = P[3 * j + 2], r3 = (x * x + y * y + z * z) ** 1.5;
    ix += B[j].gm * x / r3; iy += B[j].gm * y / r3; iz += B[j].gm * z / r3;
  }
  const kA1 = pIndex(model, 'A1'), kA2 = pIndex(model, 'A2'), kA3 = pIndex(model, 'A3');
  let tau = Infinity;
  for (let p = 0; p < N; p++) {
    if (alive && !alive[p]) { A[3 * p] = A[3 * p + 1] = A[3 * p + 2] = 0; continue; }
    const o = p * n, x = X[o], y = X[o + 1], z = X[o + 2], vx = X[o + 3], vy = X[o + 4], vz = X[o + 5];
    const r2 = x * x + y * y + z * z, r = Math.sqrt(r2), r3 = r2 * r, v2 = vx * vx + vy * vy + vz * vz;
    // Sun + 1PN
    const gmr3 = GM_SUN / r3, rv = x * vx + y * vy + z * vz, gr = GM_SUN / (C_AUD * C_AUD * r3);
    const c1 = 4 * GM_SUN / r - v2;
    let ax = -gmr3 * x + gr * (c1 * x + 4 * rv * vx) - ix;
    let ay = -gmr3 * y + gr * (c1 * y + 4 * rv * vy) - iy;
    let az = -gmr3 * z + gr * (c1 * z + 4 * rv * vz) - iz;
    const ts = Math.sqrt(r3 / GM_SUN); if (ts < tau) tau = ts;
    for (let j = 0; j < nb; j++) {
      const dx = P[3 * j] - x, dy = P[3 * j + 1] - y, dz = P[3 * j + 2] - z;
      const d2 = dx * dx + dy * dy + dz * dz, d = Math.sqrt(d2), dd = d > B[j].r ? d2 : B[j].r * B[j].r, f = B[j].gm / (dd * d);
      ax += f * dx; ay += f * dy; az += f * dz;
      if (d < 0.2) { const tj = Math.min(Math.sqrt(d2 * d / B[j].gm), 3 * d / Math.sqrt(v2)); if (tj < tau) tau = tj; }
    }
    if (ngm.on) {
      const A1 = kA1 >= 0 ? X[o + kA1] : model.fixed.A1, A2 = kA2 >= 0 ? X[o + kA2] : model.fixed.A2, A3 = kA3 >= 0 ? X[o + kA3] : model.fixed.A3;
      const s = r / ngm.r0, g = ngm.nm === 2 && ngm.nk === 0 ? ngm.aln / (s * s) : ngm.aln * s ** -ngm.nm * (1 + s ** ngm.nn) ** -ngm.nk;
      const hx = y * vz - z * vy, hy = z * vx - x * vz, hz = x * vy - y * vx, h = Math.hypot(hx, hy, hz);
      const nx = hx / h, ny = hy / h, nz = hz / h, rx = x / r, ry = y / r, rz = z / r;
      const tx = ny * rz - nz * ry, ty = nz * rx - nx * rz, tz = nx * ry - ny * rx;
      ax += g * (A1 * rx + A2 * tx + A3 * nx); ay += g * (A1 * ry + A2 * ty + A3 * ny); az += g * (A1 * rz + A2 * tz + A3 * nz);
    }
    A[3 * p] = ax; A[3 * p + 1] = ay; A[3 * p + 2] = az;
  }
  return tau;
}

// Jacobian blocks for the variational equations at state x (length n):
// G = d(accel)/d(r) (3x3, gravity gradient of Sun and planets),
// K = d(accel)/d(params) (3 x k, non-grav direction vectors times g(r)).
// Velocity- and GR-dependent partials are negligible here and omitted.
function partials(model, t, x) {
  const { eph, ngm } = model, P = eph.at(t), nb = eph.nb, B = eph.b;
  const G = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  const add = (gm, dx, dy, dz) => {
    const d2 = dx * dx + dy * dy + dz * dz, d = Math.sqrt(d2), d3 = d2 * d, d5 = d3 * d2, D = [dx, dy, dz];
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) G[i][j] += gm * (3 * D[i] * D[j] / d5 - (i === j ? 1 / d3 : 0));
  };
  add(GM_SUN, x[0], x[1], x[2]);
  for (let j = 0; j < nb; j++) add(B[j].gm, x[0] - P[3 * j], x[1] - P[3 * j + 1], x[2] - P[3 * j + 2]);
  const K = [];
  if (model.paramNames.length) {
    const [rx0, ry0, rz0, vx, vy, vz] = x, r = Math.hypot(rx0, ry0, rz0), s = r / ngm.r0;
    const g = ngm.aln * s ** -ngm.nm * (1 + s ** ngm.nn) ** -ngm.nk;
    const hx = ry0 * vz - rz0 * vy, hy = rz0 * vx - rx0 * vz, hz = rx0 * vy - ry0 * vx, h = Math.hypot(hx, hy, hz);
    const nh = [hx / h, hy / h, hz / h], rh = [rx0 / r, ry0 / r, rz0 / r];
    const th = [nh[1] * rh[2] - nh[2] * rh[1], nh[2] * rh[0] - nh[0] * rh[2], nh[0] * rh[1] - nh[1] * rh[0]];
    for (const p of model.paramNames) K.push((p === 'A1' ? rh : p === 'A2' ? th : nh).map((u) => g * u));
  }
  return { G, K };
}

// ---------------------------------------------------------------- integrator
// Runge-Kutta-Fehlberg 7(8): 8th-order solution, 13 stages.
const RK = (() => {
  const c = [0, 2 / 27, 1 / 9, 1 / 6, 5 / 12, 1 / 2, 5 / 6, 1 / 6, 2 / 3, 1 / 3, 1, 0, 1];
  const a = [[], [2 / 27], [1 / 36, 1 / 12], [1 / 24, 0, 1 / 8], [5 / 12, 0, -25 / 16, 25 / 16],
    [1 / 20, 0, 0, 1 / 4, 1 / 5], [-25 / 108, 0, 0, 125 / 108, -65 / 27, 125 / 54],
    [31 / 300, 0, 0, 0, 61 / 225, -2 / 9, 13 / 900], [2, 0, 0, -53 / 6, 704 / 45, -107 / 9, 67 / 90, 3],
    [-91 / 108, 0, 0, 23 / 108, -976 / 135, 311 / 54, -19 / 60, 17 / 6, -1 / 12],
    [2383 / 4100, 0, 0, -341 / 164, 4496 / 1025, -301 / 82, 2133 / 4100, 45 / 82, 45 / 164, 18 / 41],
    [3 / 205, 0, 0, 0, 0, -6 / 41, -3 / 205, -3 / 41, 3 / 41, 6 / 41, 0],
    [-1777 / 4100, 0, 0, -341 / 164, 4496 / 1025, -289 / 82, 2193 / 4100, 51 / 82, 33 / 164, 12 / 41, 0, 1]];
  const b = [0, 0, 0, 0, 0, 34 / 105, 9 / 35, 9 / 35, 9 / 280, 9 / 280, 0, 41 / 840, 41 / 840];
  return { c, a, b, s: 13 };
})();

// Generic lock-step integration of a flat state block Y (N x m) where
// deriv(t, Y, dY) fills dY and returns a time scale.  The step is eta*tau,
// at most hmax, and lands exactly on each output time.  onOut(k, Y) is
// called at every output time (including k = 0 at tOut[0]).
function integrate(tOut, Y, deriv, { eta = 0.08, hmax = 6, onOut, onProgress, check, grid } = {}) {
  // grid = [t_node, spacing]: steps never straddle an ephemeris node, so the
  // interpolated planet positions are smooth within every step and the
  // integrator keeps its full order
  // time is carried relative to tOut[0]: absolute JDs (~2.46e6) would lose
  // ~1e-10 d per step to rounding, which accumulates into ~10 m along-track
  const m = Y.length, K = Array.from({ length: RK.s }, () => new Float64Array(m)), Ys = new Float64Array(m);
  const T0 = tOut[0], S = tOut.map((t) => t - T0);
  let s = 0;
  onOut(0, Y);
  let tau = deriv(T0, Y, K[0]);
  for (let k = 1; k < S.length; k++) {
    const dir = Math.sign(S[k] - s) || 1;
    while (s !== S[k]) {
      // next stop: the output time or the next ephemeris node, whichever is nearer
      let stop = S[k];
      if (grid) {
        const g0 = grid[0] - T0, gh = grid[1], q = (s - g0) / gh;
        const nb = g0 + gh * (dir > 0 ? Math.floor(q + 1e-9) + 1 : Math.ceil(q - 1e-9) - 1);
        if (Math.abs(nb - s) < Math.abs(stop - s)) stop = nb;
      }
      const lim = Math.abs(stop - s);
      let h = Math.min(hmax, eta * tau), land = false;
      if (h >= lim * 0.999) { h = lim; land = true; } else if (lim - h < 0.5 * h) h = lim / 2;
      h *= dir;
      for (let st = 1; st < RK.s; st++) {
        const as = RK.a[st];
        Ys.set(Y);
        for (let q = 0; q < st; q++) { const c = as[q] * h; if (c) { const Kq = K[q]; for (let i = 0; i < m; i++) Ys[i] += c * Kq[i]; } }
        deriv(T0 + (s + RK.c[st] * h), Ys, K[st]);
      }
      for (let st = 0; st < RK.s; st++) { const c = RK.b[st] * h; if (c) { const Ks = K[st]; for (let i = 0; i < m; i++) Y[i] += c * Ks[i]; } }
      s = land ? stop : s + h;
      if (check) check(T0 + s, Y);
      tau = deriv(T0 + s, Y, K[0]);
    }
    onOut(k, Y);
    if (onProgress) onProgress(k / (S.length - 1));
  }
}

// Propagate N states (flat N x n) through the full nonlinear model.
// Returns { X: Float64Array(nOut*N*n), hit: Int16Array(N) } where hit[p] is
// the output index after which particle p impacted Earth or Moon (-1 if none).
export function propagateEnsemble(model, tOut, X0, N, opts = {}) {
  const n = model.n, Y = Float64Array.from(X0), A = new Float64Array(3 * N), alive = new Uint8Array(N).fill(1);
  const hit = new Int16Array(N).fill(-1), out = new Float64Array(tOut.length * N * n);
  let kcur = 0;
  const deriv = (t, Yi, dY) => {
    const tau = accel(model, t, Yi, N, A, alive);
    for (let p = 0; p < N; p++) {
      const o = p * n;
      dY[o] = Yi[o + 3]; dY[o + 1] = Yi[o + 4]; dY[o + 2] = Yi[o + 5];
      dY[o + 3] = A[3 * p]; dY[o + 4] = A[3 * p + 1]; dY[o + 5] = A[3 * p + 2];
      for (let i = 6; i < n; i++) dY[o + i] = 0;
      if (!alive[p]) for (let i = 0; i < 6; i++) dY[o + i] = 0;
    }
    return tau;
  };
  const eph = model.eph;
  const check = (t) => {
    const P = eph.at(t);
    for (let p = 0; p < N; p++) {
      if (!alive[p]) continue;
      for (const j of [eph.iEarth, eph.iMoon]) {
        const o = p * n, d = Math.hypot(Y[o] - P[3 * j], Y[o + 1] - P[3 * j + 1], Y[o + 2] - P[3 * j + 2]);
        if (d < eph.b[j].r) { alive[p] = 0; hit[p] = kcur; }
      }
    }
  };
  integrate(tOut, Y, deriv, { grid: model.eph.grid, ...opts, check, onOut: (k, Yk) => { kcur = k; out.set(Yk, k * N * n); } });
  return { X: out, hit, N, n };
}

// Nominal trajectory plus the state transition matrix Phi(t, t0), from the
// variational equations dPhi/dt = A(t) Phi, Phi(t0) = I.
export function propagateSTM(model, tOut, x0 = model.x0, opts = {}) {
  const n = model.n, m = n + n * n, Y = new Float64Array(m), A = new Float64Array(3);
  Y.set(x0); for (let i = 0; i < n; i++) Y[n + i * n + i] = 1;
  const xs = new Float64Array(tOut.length * n), Phis = new Float64Array(tOut.length * n * n);
  const deriv = (t, Yi, dY) => {
    const tau = accel(model, t, Yi, 1, A);
    dY[0] = Yi[3]; dY[1] = Yi[4]; dY[2] = Yi[5]; dY[3] = A[0]; dY[4] = A[1]; dY[5] = A[2];
    for (let i = 6; i < n; i++) dY[i] = 0;
    const { G, K } = partials(model, t, Yi);
    // A = [[0, I, 0], [G, 0, K], [0, 0, 0]];  dPhi = A Phi   (Phi row-major at offset n)
    for (let j = 0; j < n; j++) {
      for (let i = 0; i < 3; i++) dY[n + i * n + j] = Yi[n + (i + 3) * n + j];
      for (let i = 0; i < 3; i++) {
        let s = G[i][0] * Yi[n + j] + G[i][1] * Yi[n + n + j] + G[i][2] * Yi[n + 2 * n + j];
        for (let q = 0; q < K.length; q++) s += K[q][i] * Yi[n + (6 + q) * n + j];
        dY[n + (i + 3) * n + j] = s;
      }
      for (let i = 6; i < n; i++) dY[n + i * n + j] = 0;
    }
    return tau;
  };
  integrate(tOut, Y, deriv, { grid: model.eph.grid, ...opts, onOut: (k, Yk) => { xs.set(Yk.subarray(0, n), k * n); Phis.set(Yk.subarray(n), k * n * n); } });
  return { xs, Phis, n };
}

// ---------------------------------------------------------------- unscented
export function utWeights(n, alpha, beta, kappa) {
  const lam = alpha * alpha * (n + kappa) - n, c = n + lam;
  const Wm = new Float64Array(2 * n + 1).fill(1 / (2 * c)), Wc = Wm.slice();
  Wm[0] = lam / c; Wc[0] = lam / c + (1 - alpha * alpha + beta);
  return { lam, c, Wm, Wc, gamma: Math.sqrt(c) };
}
// Matrix square roots S with S S^T = P.  Any such S gives sigma points
// with exactly the right mean and covariance; they differ in the
// directions the points probe.
//   'chol': lower Cholesky factor L. Column 1 lies along state component 1
//           (and whatever correlates with it), column 2 along what is left
//           of component 2, and so on; depends on the ordering of the state.
//   'sym' : symmetric root of the correlation matrix, rescaled:
//           S = D R^(1/2) with D = diag(sigma), R = D^-1 P D^-1.  Does not
//           depend on the ordering, and (unlike P^(1/2) itself) not on the
//           units of each component either.
export function matrixSqrt(P, kind = 'chol') {
  if (kind !== 'sym') return cholesky(P);
  const n = P.length, d = P.map((r, i) => Math.sqrt(r[i]));
  const Rm = P.map((r, i) => r.map((v, j) => v / (d[i] * d[j])));
  const { values, vectors: V } = symEigen(Rm);
  const S = zeros(n, n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    let t = 0; for (let k = 0; k < n; k++) t += V[i][k] * Math.sqrt(Math.max(values[k], 0)) * V[j][k];
    S[i][j] = d[i] * t;
  }
  return S;
}
// eigen-decomposition of a small symmetric matrix (cyclic Jacobi)
export function symEigen(A0) {
  const n = A0.length, A = A0.map((r) => r.slice()), V = zeros(n, n);
  for (let i = 0; i < n; i++) V[i][i] = 1;
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-30) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(A[p][q]) < 1e-300) continue;
      const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
      const c = 1 / Math.sqrt(t * t + 1), sn = t * c;
      for (let k = 0; k < n; k++) { const a = A[k][p], b = A[k][q]; A[k][p] = c * a - sn * b; A[k][q] = sn * a + c * b; }
      for (let k = 0; k < n; k++) { const a = A[p][k], b = A[q][k]; A[p][k] = c * a - sn * b; A[q][k] = sn * a + c * b; }
      for (let k = 0; k < n; k++) { const a = V[k][p], b = V[k][q]; V[k][p] = c * a - sn * b; V[k][q] = sn * a + c * b; }
    }
  }
  return { values: A.map((r, i) => r[i]), vectors: V };
}
// sigma points as a flat (2n+1) x n array: mean, mean + gamma S_i, mean - gamma S_i
export function sigmaPoints(x, P, w, kind = 'chol') {
  const n = x.length, L = matrixSqrt(P, kind), S = new Float64Array((2 * n + 1) * n);
  for (let i = 0; i < n; i++) S[i] = x[i];
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    S[(1 + j) * n + i] = x[i] + w.gamma * L[i][j];
    S[(1 + n + j) * n + i] = x[i] - w.gamma * L[i][j];
  }
  return S;
}
// weighted mean and covariance of a flat block of M points (offset in a bigger array)
export function weightedMoments(Y, M, n, Wm, Wc, off = 0, mask) {
  const mu = new Float64Array(n), P = zeros(n, n);
  for (let p = 0; p < M; p++) { if (mask && !mask[p]) continue; for (let i = 0; i < n; i++) mu[i] += Wm[p] * Y[off + p * n + i]; }
  const d = new Float64Array(n);
  for (let p = 0; p < M; p++) {
    if (mask && !mask[p]) continue;
    for (let i = 0; i < n; i++) d[i] = Y[off + p * n + i] - mu[i];
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) P[i][j] += Wc[p] * d[i] * d[j];
  }
  for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) P[j][i] = P[i][j];
  return { mu, P };
}

// ---------------------------------------------------------------- linear algebra
export function zeros(r, c) { return Array.from({ length: r }, () => new Array(c).fill(0)); }
export function transpose(A) { return A[0].map((_, j) => A.map((r) => r[j])); }
export function matmul(A, B) {
  const r = A.length, c = B[0].length, k = B.length, C = zeros(r, c);
  for (let i = 0; i < r; i++) for (let j = 0; j < c; j++) { let s = 0; for (let q = 0; q < k; q++) s += A[i][q] * B[q][j]; C[i][j] = s; }
  return C;
}
export function cholesky(P) {
  const n = P.length, L = zeros(n, n);
  for (let j = 0; j < n; j++) {
    let s = P[j][j];
    for (let k = 0; k < j; k++) s -= L[j][k] * L[j][k];
    L[j][j] = Math.sqrt(Math.max(s, 0));
    for (let i = j + 1; i < n; i++) {
      let t = P[i][j];
      for (let k = 0; k < j; k++) t -= L[i][k] * L[j][k];
      L[i][j] = L[j][j] > 0 ? t / L[j][j] : 0;
    }
  }
  return L;
}
// inverse of a symmetric positive-definite matrix (via Cholesky), scaled for conditioning
export function spdInverse(P) {
  const n = P.length, s = P.map((r, i) => Math.sqrt(Math.abs(r[i])) || 1);
  const Q = P.map((r, i) => r.map((v, j) => v / (s[i] * s[j])));
  const L = cholesky(Q), Li = zeros(n, n);
  for (let i = 0; i < n; i++) {
    Li[i][i] = 1 / L[i][i];
    for (let j = 0; j < i; j++) { let t = 0; for (let k = j; k < i; k++) t -= L[i][k] * Li[k][j]; Li[i][j] = t / L[i][i]; }
  }
  const Qi = matmul(transpose(Li), Li);
  return Qi.map((r, i) => r.map((v, j) => v / (s[i] * s[j])));
}
export function phiAt(Phis, k, n) {
  const M = zeros(n, n), o = k * n * n;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) M[i][j] = Phis[o + i * n + j];
  return M;
}
// ACN basis (Horizons convention) for a heliocentric state:
// A along velocity, N = r x v normal, C = N x A
export function acnBasis(x) {
  const v = [x[3], x[4], x[5]], vn = Math.hypot(...v), A = v.map((u) => u / vn);
  const h = [x[1] * x[5] - x[2] * x[4], x[2] * x[3] - x[0] * x[5], x[0] * x[4] - x[1] * x[3]], hn = Math.hypot(...h);
  const N = h.map((u) => u / hn), C = [N[1] * A[2] - N[2] * A[1], N[2] * A[0] - N[0] * A[2], N[0] * A[1] - N[1] * A[0]];
  return [A, C, N];
}
// position covariance (3x3) rotated into ACN
export function posCovACN(P, x) {
  const R = acnBasis(x), Pp = [0, 1, 2].map((i) => [0, 1, 2].map((j) => P[i][j]));
  return matmul(matmul(R, Pp), transpose(R));
}
// standard-normal draws (seeded, mulberry32 + Box-Muller)
export function rng(seed) {
  let a = seed >>> 0, spare = null;
  const u = () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  return () => {
    if (spare !== null) { const s = spare; spare = null; return s; }
    let x, y, r; do { x = 2 * u() - 1; y = 2 * u() - 1; r = x * x + y * y; } while (r >= 1 || r === 0);
    const f = Math.sqrt(-2 * Math.log(r) / r); spare = y * f; return x * f;
  };
}
export function sampleGaussian(x, P, N, seed = 1) {
  const n = x.length, L = cholesky(P), g = rng(seed), X = new Float64Array(N * n), z = new Float64Array(n);
  for (let p = 0; p < N; p++) {
    for (let i = 0; i < n; i++) z[i] = g();
    for (let i = 0; i < n; i++) { let s = x[i]; for (let j = 0; j <= i; j++) s += L[i][j] * z[j]; X[p * n + i] = s; }
  }
  return X;
}
