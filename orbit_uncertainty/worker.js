// Propagation worker. Two instances run: one for the nominal + STM and the
// sigma points (fast), one for the Monte Carlo ensemble (slow, restarted
// whenever the settings change).
import * as O from './orbit.js';

const cache = {};
let model = null, tOut = null, P0 = null;

async function load(key) {
  if (!cache[key]) cache[key] = await (await fetch(`data/${key}.json`)).json();
  return cache[key];
}

// messages are handled strictly in order ('setup' awaits a fetch)
let chain = Promise.resolve();
self.onmessage = (ev) => { chain = chain.then(() => handle(ev.data)); };

async function handle(m) {
  try {
    if (m.type === 'setup') {
      const data = await load(m.key);
      model = O.makeModel(data, m.useParams);
      tOut = data.horizons.rows.map((r) => r[0]);
      P0 = model.P0.map((r) => r.map((v) => v * m.scale * m.scale));
      if (m.stm) {
        const s = O.propagateSTM(model, tOut);
        self.postMessage({ id: m.id, type: 'stm', xs: s.xs, Phis: s.Phis, n: s.n }, [s.xs.buffer, s.Phis.buffer]);
      } else self.postMessage({ id: m.id, type: 'ready' });
    } else if (m.type === 'ut') {
      const w = O.utWeights(model.n, m.alpha, m.beta, m.kappa), S = O.sigmaPoints(model.x0, P0, w, m.sqrt);
      const M = 2 * model.n + 1, e = O.propagateEnsemble(model, tOut, S, M);
      self.postMessage({ id: m.id, type: 'ut', X: e.X, M, Wm: w.Wm, Wc: w.Wc, lam: w.lam, gamma: w.gamma, hit: e.hit }, [e.X.buffer]);
    } else if (m.type === 'mc') {
      const X0 = O.sampleGaussian(model.x0, P0, m.N, m.seed);
      let last = 0;
      const e = O.propagateEnsemble(model, tOut, X0, m.N, {
        onProgress: (f) => { const now = Date.now(); if (now - last > 120) { last = now; self.postMessage({ id: m.id, type: 'progress', f }); } },
      });
      self.postMessage({ id: m.id, type: 'mc', X: e.X, N: m.N, hit: e.hit }, [e.X.buffer]);
    }
  } catch (err) {
    self.postMessage({ id: m.id, type: 'error', message: String(err && err.stack || err) });
  }
}
