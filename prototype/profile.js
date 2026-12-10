// performance profiling at n=64
'use strict';
const S = require('./solver');
const CN = require('./cn');

const n = 64, dt = 0.01;
const g = S.build(n);
let t0 = performance.now();
const eq86 = S.equilibrium(g, 8, 6);
const eq12 = S.equilibrium(g, 1, 2);
console.log('equilibrium cg iters:', eq86.info.iter, eq12.info.iter, 'time', (performance.now() - t0).toFixed(0), 'ms');

// profile one CN step CG iters
const c = new Float64Array(g.N);
let totalIters = 0, steps = 0;
t0 = performance.now();
for (let s = 0; s < 205; s++) {
  const r = CN.cnStep(g, dt, c, 8, 6);
  Object.setPrototypeOf(r, null);
  totalIters += r.info.iter; steps++;
  c.set(r.cNew);
}
console.log('205 CN steps: total cg iters', totalIters, 'avg', (totalIters / steps).toFixed(1), 'time', (performance.now() - t0).toFixed(0), 'ms');

// memory estimate
const bytes = g.N * 8;
console.log('N =', g.N, 'one field =', bytes, 'bytes; ~8 arrays =', (8 * bytes / 1048576).toFixed(1), 'MiB');

// full scenario timing with changeover
t0 = performance.now();
const r1 = CN.changeover(g, new Float64Array(g.N), eq86.c, 8, 6, 0.05, 5, dt);
console.log('changeover full time', (performance.now() - t0).toFixed(0), 'ms ->', r1.tau.toFixed(3), r1.W.toFixed(3));
