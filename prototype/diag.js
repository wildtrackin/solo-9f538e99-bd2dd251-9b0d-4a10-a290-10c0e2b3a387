// diagnose CG at large dt
'use strict';
const S = require('./solver');
const CN = require('./cn');

const g = S.build(64);
const b = S.forcing(g, 8, 6);
let c = new Float64Array(g.N);
for (const dt of [0.02, 0.05, 0.1]) {
  c = new Float64Array(g.N);
  let maxRes = 0, maxIter = 0;
  const t0 = performance.now();
  for (let s = 0; s < Math.round(5 / dt); s++) {
    const r = CN.cnStep(g, dt, c, 8, 6);
    maxRes = Math.max(maxRes, r.info.res); maxIter = Math.max(maxIter, r.info.iter);
    c = r.cNew;
  }
  const eq = S.equilibrium(g, 8, 6);
  const nm = S.norms(g, c, eq.c);
  console.log(`dt=${dt}: maxCgRes=${maxRes.toExponential(2)} maxIter=${maxIter} final norm max=${nm.max.toFixed(4)} time=${(performance.now() - t0).toFixed(0)}ms`);
}
