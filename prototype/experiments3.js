// convergence check: n=64/128, harmonic vs arithmetic face D
'use strict';
const S = require('./solver');
const CN = require('./cn');

function buildVariant(n, faceMode) {
  const h = 1 / n, N = n * n;
  const Dcell = new Float64Array(N);
  const lo = n / 4, hi = 3 * n / 4;
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++)
    Dcell[j * n + i] = (i >= lo && i < hi && j >= lo && j < hi) ? 0.04 : 1;
  const fx = new Float64Array(N), fy = new Float64Array(N);
  const face = faceMode === 'arith' ? (a, b) => (a + b) / 2 : (a, b) => 2 * a * b / (a + b);
  for (let j = 0; j < n; j++) for (let i = 1; i < n; i++) fx[j * n + i] = face(Dcell[j * n + i], Dcell[j * n + i - 1]);
  for (let j = 1; j < n; j++) for (let i = 0; i < n; i++) fy[j * n + i] = face(Dcell[j * n + i], Dcell[(j - 1) * n + i]);
  return { n, h, N, Dcell, fx, fy, kappa: 4 };
}

for (const faceMode of ['harm', 'arith']) {
  for (const n of [64, 128]) {
    const t0 = Date.now();
    const g = buildVariant(n, faceMode);
    const eq86 = S.equilibrium(g, 8, 6);
    const eq12 = S.equilibrium(g, 1, 2);
    const r1 = CN.changeover(g, new Float64Array(g.N), eq86.c, 8, 6, 0.05, 5, 0.01);
    const r2 = CN.changeover(g, eq86.c, eq12.c, 1, 2, 0.05, 5, 0.01);
    const pf = CN.preflush(g, eq86.c, 1.2, 0.01);
    const r3 = CN.changeover(g, pf.c, eq12.c, 1, 2, 0.05, 5, 0.01);
    const ms = Date.now() - t0;
    console.log(`[${faceMode}] n=${n} (${ms}ms): S1 ${r1.tau.toFixed(4)}/${r1.W.toFixed(4)}  S2 ${r2.tau.toFixed(4)}/${r2.W.toFixed(4)}  pf ${pf.W.toFixed(4)}  S3 ${r3.tau.toFixed(4)}/${r3.W.toFixed(4)}  total ${(r1.W + pf.W + r3.W).toFixed(4)}`);
  }
}
