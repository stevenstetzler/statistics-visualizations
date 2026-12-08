// Numerics for the ELBO page. Everything is 1-D and done by quadrature on a fixed grid,
// so the identity  log p(x) = ELBO(q) + KL(q || p(z|x))  holds to rounding error.

export const ZMIN = -8, ZMAX = 8, N = 1601;
export const DZ = (ZMAX - ZMIN) / (N - 1);
export const GRID = Float64Array.from({ length: N }, (_, i) => ZMIN + i * DZ);
const LOG2PI = Math.log(2 * Math.PI);

export function logsumexp(a) {
  let m = -Infinity;
  for (let i = 0; i < a.length; i++) if (a[i] > m) m = a[i];
  if (!Number.isFinite(m)) return m;
  let s = 0;
  for (let i = 0; i < a.length; i++) s += Math.exp(a[i] - m);
  return m + Math.log(s);
}

// ---------- targets: log p(x, z) as a function of z, up to the hidden constant `c` ----------
const lse2 = (a, b) => { const m = Math.max(a, b); return m + Math.log(Math.exp(a - m) + Math.exp(b - m)); };
const lnorm = (z, m, s) => -0.5 * ((z - m) / s) ** 2 - Math.log(s) - 0.5 * LOG2PI;

export const TARGETS = {
  near: {
    name: 'Nearly Gaussian',
    note: 'A Gaussian is in the family, so the gap can reach zero.',
    logp: (z) => lnorm(z, 1, 1.1) - 1.6,
  },
  skew: {
    name: 'Skewed (long right tail)',
    note: 'One mode, but not symmetric: no Gaussian matches it.',
    logp: (z) => { const u = 1.3 * z; return -(u + Math.exp(-u)) - 1.0; },
  },
  bimodal: {
    name: 'Bimodal',
    note: 'Two well-separated modes; a single Gaussian must choose.',
    logp: (z) => lse2(lnorm(z, -2.2, 0.6), lnorm(z, 2.2, 0.6)) - Math.log(2) - 1.5,
  },
  heavy: {
    name: 'Heavy-tailed (Student t, ν=3)',
    note: 'Polynomial tails; the best Gaussian is too thin-tailed.',
    logp: (z) => -2 * Math.log(1 + ((z - 0.5) ** 2) / 3) - 1.2,
  },
};

const cache = {};
export function prepare(key) {
  if (cache[key]) return cache[key];
  const T = TARGETS[key];
  const logpt = Float64Array.from(GRID, T.logp);                // log p(x,z)
  const logZ = logsumexp(logpt) + Math.log(DZ);                 // log p(x)
  const p = Float64Array.from(logpt, (v) => Math.exp(v - logZ)); // posterior density
  const pt = Float64Array.from(logpt, Math.exp);                // unnormalised density p(x,z)
  let mean = 0, m2 = 0;
  for (let i = 0; i < N; i++) { mean += GRID[i] * p[i] * DZ; }
  for (let i = 0; i < N; i++) { m2 += (GRID[i] - mean) ** 2 * p[i] * DZ; }
  return (cache[key] = { key, ...T, logpt, logZ, p, pt, mean, sd: Math.sqrt(m2) });
}

// ---------- the variational family: a mixture of K Gaussians ----------
// parameter vector layout: [m_0..m_{K-1}, s_0..s_{K-1}, a_0..a_{K-1}]   (s = log sigma, a = logit weight)
export const S_MIN = Math.log(0.1), S_MAX = Math.log(4);

export function logq(x, K) {
  const out = new Float64Array(N);
  const la = new Float64Array(K);
  let lz = -Infinity;
  { const a = x.slice(2 * K, 3 * K); lz = logsumexp(a); for (let k = 0; k < K; k++) la[k] = a[k] - lz; }
  const tmp = new Float64Array(K);
  for (let i = 0; i < N; i++) {
    for (let k = 0; k < K; k++) tmp[k] = la[k] + lnorm(GRID[i], x[k], Math.exp(x[K + k]));
    out[i] = logsumexp(tmp);
  }
  const norm = logsumexp(out) + Math.log(DZ);   // keep q exactly normalised on the grid
  for (let i = 0; i < N; i++) out[i] -= norm;
  return out;
}

export function gaussParams(mu, s) { return [mu, s, 0]; }

// ---------- quantities ----------
export function evaluate(T, lq) {
  let fit = 0, ent = 0, fwd = 0;
  for (let i = 0; i < N; i++) {
    const q = Math.exp(lq[i]);
    fit += q * T.logpt[i];
    ent -= q * lq[i];
    fwd += T.p[i] * (Math.log(Math.max(T.p[i], 1e-300)) - lq[i]);
  }
  fit *= DZ; ent *= DZ; fwd *= DZ;
  const elbo = fit + ent;
  return { fit, ent, elbo, kl: T.logZ - elbo, klFwd: fwd };
}

export const elboOf = (T, x, K) => evaluate(T, logq(x, K)).elbo;

// ---------- Adam ascent with central-difference gradients ----------
export function clampParams(x, K) {
  for (let k = 0; k < K; k++) {
    x[k] = Math.max(-7, Math.min(7, x[k]));
    x[K + k] = Math.max(S_MIN, Math.min(S_MAX, x[K + k]));
    x[2 * K + k] = Math.max(-6, Math.min(6, x[2 * K + k]));
  }
  return x;
}

export function adam(f, x0, K, { lr = 0.08, free = null } = {}) {
  const x = Float64Array.from(x0), n = x.length;
  const m = new Float64Array(n), v = new Float64Array(n);
  let t = 0;
  const b1 = 0.9, b2 = 0.999, h = 1e-4;
  const mask = free || Array.from({ length: n }, () => true);
  return {
    x,
    step() {
      t++;
      for (let i = 0; i < n; i++) {
        if (!mask[i]) continue;
        const o = x[i];
        x[i] = o + h; const fp = f(x);
        x[i] = o - h; const fm = f(x);
        x[i] = o;
        const g = (fp - fm) / (2 * h);
        m[i] = b1 * m[i] + (1 - b1) * g;
        v[i] = b2 * v[i] + (1 - b2) * g * g;
        x[i] += lr * (m[i] / (1 - b1 ** t)) / (Math.sqrt(v[i] / (1 - b2 ** t)) + 1e-8);
      }
      clampParams(x, K);
      return f(x);
    },
  };
}

// ---------- Monte-Carlo ELBO with the reparameterisation z = mu + sigma * eps ----------
export function rng(seed) {
  let a = seed >>> 0;
  const u = () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  return () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u());
}
export function mcElbo(T, mu, s, eps) {
  const sig = Math.exp(s);
  let acc = 0;
  const zs = new Float64Array(eps.length);
  for (let i = 0; i < eps.length; i++) {
    const z = mu + sig * eps[i];
    zs[i] = z;
    acc += T.logp(z) - lnorm(z, mu, sig);
  }
  return { est: acc / eps.length, zs };
}

// ---------- slices / landscape ----------
export function sliceSigma(T, mu, nS = 90) {
  const rows = [];
  for (let j = 0; j < nS; j++) {
    const s = S_MIN + (S_MAX - S_MIN) * j / (nS - 1);
    rows.push({ s, sigma: Math.exp(s), ...evaluate(T, logq(gaussParams(mu, s), 1)) });
  }
  return rows;
}
// single-pass ELBO for one Gaussian (renormalised on the grid), used for the landscape heat-map
export function elboGauss(T, mu, s) {
  const sig = Math.exp(s), c = -s - 0.5 * LOG2PI;
  let zq = 0, acc = 0;
  for (let i = 0; i < N; i++) {
    const l = -0.5 * ((GRID[i] - mu) / sig) ** 2 + c, q = Math.exp(l);
    zq += q; acc += q * (T.logpt[i] - l);
  }
  zq *= DZ; acc *= DZ;
  return acc / zq + Math.log(zq);
}
export function landscape(T, nx = 100, ny = 56, mlo = -5, mhi = 5) {
  const z = new Float64Array(nx * ny);
  for (let j = 0; j < ny; j++) {
    const s = S_MIN + (S_MAX - S_MIN) * j / (ny - 1);
    for (let i = 0; i < nx; i++) z[j * nx + i] = elboGauss(T, mlo + (mhi - mlo) * i / (nx - 1), s);
  }
  return { nx, ny, mlo, mhi, z };
}
