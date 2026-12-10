// dt sweep: accuracy vs runtime; warm-start with linear extrapolation
'use strict';
const S = require('./solver');
const CN = require('./cn');

function changeoverExtrap(g, c0, ceq, u1, u2, eps, T, dt, useExtrap) {
  let c = Float64Array.from(c0);
  const M0 = S.mass(g, c);
  let W = 0, netIn = 0, tau = 0;
  let nm = S.norms(g, c, ceq);
  if (nm.max <= eps) return { tau: 0, reached: true, W: 0, c, massErr: 0 };
  const steps = Math.round(T / dt);
  let qoPrev = S.outflowRate(g, c), qiPrev = S.inflowRate(g, c, u1, u2);
  let cOld = null;
  let crossed = false;
  for (let s = 1; s <= steps && !crossed; s++) {
    let guess;
    if (useExtrap && cOld) { guess = c.map((v, k) => 2 * v - cOld[k]); }
    const r = stepWithGuess(g, dt, c, u1, u2, guess || c);
    const cNew = r.cNew;
    const qoNew = S.outflowRate(g, cNew), qiNew = S.inflowRate(g, cNew, u1, u2);
    const nmNew = S.norms(g, cNew, ceq);
    if (nmNew.max <= eps) {
      let lo = 0, hi = dt, cAt = cNew;
      for (let it = 0; it < 40; it++) {
        const mid = (lo + hi) / 2;
        const rr = stepWithGuess(g, mid, c, u1, u2, c);
        const nmm = S.norms(g, rr.cNew, ceq);
        if (nmm.max <= eps) { hi = mid; cAt = rr.cNew; } else lo = mid;
      }
      const qoAt = S.outflowRate(g, cAt), qiAt = S.inflowRate(g, cAt, u1, u2);
      W += (qoPrev + qoAt) / 2 * hi; netIn += (qiPrev + qiAt) / 2 * hi;
      c = cAt; tau += hi; crossed = true;
    } else {
      W += (qoPrev + qoNew) / 2 * dt; netIn += (qiPrev + qiNew) / 2 * dt;
      cOld = c; c = cNew; qoPrev = qoNew; qiPrev = qiNew; tau += dt;
    }
  }
  const M1 = S.mass(g, c);
  return { tau, reached: crossed, W, c, massErr: Math.abs((M1 - M0) - (netIn - W)) };
}

function stepWithGuess(g, dt, c, u1, u2, guess) {
  const b = S.forcing(g, u1, u2);
  const tmp = new Float64Array(g.N), rhs = new Float64Array(g.N);
  CN.applyIP(g, dt / 2, c, tmp);
  for (let k = 0; k < g.N; k++) rhs[k] = tmp[k] + dt * b[k];
  const cNew = Float64Array.from(guess);
  const info = CN.cgGen(CN.applyIM, g, dt / 2, rhs, cNew, 1e-11, 800);
  return { cNew, info };
}

const g = S.build(64);
const eq86 = S.equilibrium(g, 8, 6);
const eq12 = S.equilibrium(g, 1, 2);
for (const dt of [0.01, 0.02, 0.05, 0.1]) {
  for (const ex of [false, true]) {
    const t0 = performance.now();
    const r1 = changeoverExtrap(g, new Float64Array(g.N), eq86.c, 8, 6, 0.05, 5, dt, ex);
    const r2 = changeoverExtrap(g, eq86.c, eq12.c, 1, 2, 0.05, 5, dt, ex);
    const ms = performance.now() - t0;
    console.log(`dt=${dt} extrap=${ex} (${ms.toFixed(0)}ms): S1 ${r1.tau.toFixed(4)}/${r1.W.toFixed(4)}  S2 ${r2.tau.toFixed(4)}/${r2.W.toFixed(4)} massErr ${r1.massErr.toExponential(1)}`);
  }
}
