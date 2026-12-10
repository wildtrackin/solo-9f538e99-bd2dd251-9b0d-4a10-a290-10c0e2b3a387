// Reproduce reference scenarios from the spec.
'use strict';
const S = require('./solver');

function fmt(x, d = 4) { return x.toFixed(d); }

// steady-state mass-balance check
function steadyCheck(g, ceq, u1, u2) {
  const qi = S.inflowRate(g, ceq, u1, u2);
  const qo = S.outflowRate(g, ceq);
  return { qi, qo, diff: Math.abs(qi - qo) };
}

// evolve c from initial state under (u1,u2) until norm <= eps; earliest tau* in [0,5]
// returns {tau, reached, Wacc, normAt, massErr}
function changeover(g, c0, ceq, u1, u2, eps, T = 5, dt = 0.01, normName = 'max') {
  const c = Float64Array.from(c0);
  const M0 = S.mass(g, c);
  let Wacc = 0, cumNetIn = 0;
  const qi0 = S.inflowRate(g, c, u1, u2);
  let tau = 0;
  // check t=0
  let nm = S.norms(g, c, ceq);
  if (nm[normName] <= eps) return { tau: 0, reached: true, Wacc: 0, norm0: nm, c, massErr: 0 };
  const steps = Math.round(T / dt);
  let lastInfo;
  for (let s = 1; s <= steps; s++) {
    const qiBefore = S.inflowRate(g, c, u1, u2);
    lastInfo = S.step(g, dt, c, u1, u2);
    const qoAfter = S.outflowRate(g, c);
    // right-rule accumulation of outflow and net inflow
    Wacc += qoAfter * dt;
    cumNetIn += qiBefore * dt;
    tau = s * dt;
    nm = S.norms(g, c, ceq);
    if (nm[normName] <= eps) break;
  }
  const M1 = S.mass(g, c);
  // mass balance: M1-M0 = cumNetIn - Wacc  (transient check <=1e-7)
  const massErr = Math.abs((M1 - M0) - (cumNetIn - Wacc));
  return { tau, reached: nm[normName] <= eps, Wacc, normAt: nm, c, massErr, cgIter: lastInfo && lastInfo.iter };
}

// pre-flush: u=0, evolve T duration, report W and final c
function preflush(g, c0, T, dt = 0.01) {
  const c = Float64Array.from(c0);
  const M0 = S.mass(g, c);
  let Wacc = 0, cumNetIn = 0;
  const steps = Math.round(T / dt);
  for (let s = 1; s <= steps; s++) {
    const qiBefore = S.inflowRate(g, c, 0, 0); // all <=0 -> u=0
    S.step(g, dt, c, 0, 0);
    const qoAfter = S.outflowRate(g, c);
    Wacc += qoAfter * dt;
    cumNetIn += qiBefore * dt;
  }
  const M1 = S.mass(g, c);
  const massErr = Math.abs((M1 - M0) - (cumNetIn - Wacc));
  return { c, Wacc, massErr };
}

function run(n, normName, dt) {
  console.log(`\n===== n=${n} grid (h=${1 / n}), norm=${normName}, dt=${dt} =====`);
  const g = S.build(n);

  // equilibria
  const eq86 = S.equilibrium(g, 8, 6);
  const eq12 = S.equilibrium(g, 1, 2);
  const eq00 = S.equilibrium(g, 0, 0);
  const chkA = steadyCheck(g, eq86.c, 8, 6);
  const chkB = steadyCheck(g, eq12.c, 1, 2);
  const chk0 = steadyCheck(g, eq00.c, 0, 0);
  console.log('steady |qin-qout| (8,6):', fmt(chkA.diff, 2), ' (1,2):', fmt(chkB.diff, 2), ' (0,0):', fmt(chk0.diff, 2));
  console.log('cg iters eq:', eq86.info.iter, eq12.info.iter);

  // Scenario 1: empty cut to (8,6) from zero field
  let c0 = new Float64Array(g.N);
  let r1 = changeover(g, c0, eq86.c, 8, 6, 0.05, 5, dt, normName);
  console.log(`S1 empty->(8,6): tau*=${fmt(r1.tau)} W=${fmt(r1.Wacc)} reached=${r1.reached} massErr=${fmt(r1.massErr, 3)} norms=`, r1.normAt);

  // Scenario 2: field at (8,6) eq, cut to (1,2)
  let r2 = changeover(g, eq86.c, eq12.c, 1, 2, 0.05, 5, dt, normName);
  console.log(`S2 (8,6)->(1,2): tau*=${fmt(r2.tau)} W=${fmt(r2.Wacc)} reached=${r2.reached} massErr=${fmt(r2.massErr, 3)} norms=`, r2.normAt);

  // Scenario 3: preflush 1.2 from (8,6) eq, then cut to (1,2)
  let pf = preflush(g, eq86.c, 1.2, dt);
  console.log(`preflush 1.2: W=${fmt(pf.Wacc)} massErr=${fmt(pf.massErr, 3)}`);
  let r3 = changeover(g, pf.c, eq12.c, 1, 2, 0.05, 5, dt, normName);
  console.log(`S3 after pf ->(1,2): tau*=${fmt(r3.tau)} W=${fmt(r3.Wacc)} reached=${r3.reached} massErr=${fmt(r3.massErr, 3)} norms=`, r3.normAt);
  console.log(`TOTAL W = ${fmt(pf.Wacc + r3.Wacc)} (target 7.30 ±0.03)`);
  return { r1, r2, r3, pf };
}

for (const n of [32, 64]) {
  for (const normName of ['max', 'l2', 'rms']) {
    run(n, normName, 0.01);
  }
}
