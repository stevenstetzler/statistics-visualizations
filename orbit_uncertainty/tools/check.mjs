// Validate orbit.js against JPL Horizons: nominal positions and the
// linearly mapped 1-sigma uncertainties.   node tools/check.mjs [eta]
import fs from 'fs';
import * as O from '../orbit.js';
const eta = +(process.argv[2] || 0.06);
for (const key of ['apophis', '2024yr4', '2008jl3']) {
  const data = JSON.parse(fs.readFileSync(new URL(`../data/${key}.json`, import.meta.url)));
  const m = O.makeModel(data, true), rows = data.horizons.rows, tOut = rows.map((r) => r[0]);
  const x0h = rows[0].slice(1, 7);
  const d0 = Math.hypot(m.x0[0] - x0h[0], m.x0[1] - x0h[1], m.x0[2] - x0h[2]) * O.AU_KM;
  let t1 = performance.now();
  const s = O.propagateSTM(m, tOut, m.x0, { eta });
  const ms = performance.now() - t1;
  console.log(`\n== ${data.name}  n=${m.n}  epoch-conversion diff ${d0.toExponential(2)} km  STM run ${ms.toFixed(0)} ms`);
  console.log('date        |dr| km     sigA ours/Hz      sigC ours/Hz     sigN ours/Hz');
  const n = m.n;
  for (let k = 0; k < rows.length; k += 20) {
    const x = Array.from(s.xs.subarray(k * n, k * n + n)), r = rows[k];
    const dr = Math.hypot(x[0] - r[1], x[1] - r[2], x[2] - r[3]) * O.AU_KM;
    const Phi = O.phiAt(s.Phis, k, n), P = O.matmul(O.matmul(Phi, m.P0), O.transpose(Phi));
    const Pa = O.posCovACN(P, x), sa = Math.sqrt(Pa[0][0]) * O.AU_KM, sc = Math.sqrt(Pa[1][1]) * O.AU_KM, sn = Math.sqrt(Pa[2][2]) * O.AU_KM;
    const f = (a, b) => `${a.toExponential(2)}/${(b * O.AU_KM).toExponential(2)}`;
    console.log(new Date((r[0] - 2440587.5) * 864e5).toISOString().slice(0, 10), dr.toExponential(2).padStart(9), f(sa, r[13]).padStart(18), f(sc, r[14]).padStart(18), f(sn, r[15]).padStart(18));
  }
  t1 = performance.now();
  const N = 500, X0 = O.sampleGaussian(m.x0, m.P0, N, 7);
  const e = O.propagateEnsemble(m, tOut, X0, N, { eta });
  console.log(`MC N=${N}: ${(performance.now() - t1).toFixed(0)} ms, impacts ${Array.from(e.hit).filter((h) => h >= 0).length}`);
}
