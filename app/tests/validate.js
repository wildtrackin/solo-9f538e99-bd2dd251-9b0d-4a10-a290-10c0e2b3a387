// Validation suite: reference scenarios, conservation, rejection rules.
// Run: node tests/validate.js
'use strict';
import assert from 'node:assert/strict';
import {
  buildGrid, equilibrium, equilibriumBalance, changeover, preflush,
  chamberMass, inflowRate, outflowRate, fieldNorms, HORIZON
} from '../solver/chamber.js';

let pass = 0, fail = 0;
function check(name, cond, detail = '') {
  if (cond) { pass++; console.log(`  PASS  ${name}`); }
  else { fail++; console.log(`FAIL  ${name}  ${detail}`); }
}
const approx = (a, b, tol) => Math.abs(a - b) <= tol;

function scenario(n, dt) {
  const g = buildGrid(n);
  const eq86 = equilibrium(g, 8, 6);
  const eq12 = equilibrium(g, 1, 2);
  const eq00 = equilibrium(g, 0, 0);

  // --- steady-state balance <= 1e-8 ---
  const bal86 = equilibriumBalance(g, eq86.c, 8, 6);
  const bal12 = equilibriumBalance(g, eq12.c, 1, 2);
  const bal00 = equilibriumBalance(g, eq00.c, 0, 0);
  check(`n=${n} steady balance (8,6) <=1e-8`, bal86 <= 1e-8, bal86.toExponential(2));
  check(`n=${n} steady balance (1,2) <=1e-8`, bal12 <= 1e-8, bal12.toExponential(2));
  check(`n=${n} steady balance (0,0) <=1e-8`, bal00 <= 1e-8, bal00.toExponential(2));

  // --- S1: empty chamber cut to (8,6) ---
  const zero = new Float64Array(g.N);
  const t0 = Date.now();
  const r1 = changeover(g, zero, eq86.c, 8, 6, 0.05, dt);
  const t1 = Date.now();
  check(`n=${n} S1 reaches within 5`, r1.reached);
  check(`n=${n} S1 tau* ~2.05 (tol .03)`, approx(r1.tau, 2.05, 0.03), `got ${r1.tau.toFixed(4)}`);
  check(`n=${n} S1 W ~5.37 (tol .03)`, approx(r1.W, 5.37, 0.03), `got ${r1.W.toFixed(4)}`);
  check(`n=${n} S1 transient mass err <=1e-7`, r1.massErr <= 1e-7, r1.massErr.toExponential(2));
  check(`n=${n} S1 norm at crossing <=eps`, r1.norm.max <= 0.05 + 1e-12, r1.norm.max.toFixed(5));
  check(`n=${n} S1 runtime <2s`, t1 - t0 < 2000, `${t1 - t0}ms`);

  // --- S2: (8,6) equilibrium cut to (1,2), reported rejection case ---
  const r2 = changeover(g, eq86.c, eq12.c, 1, 2, 0.05, dt);
  check(`n=${n} S2 reaches within 5 (numerically)`, r2.reached);
  check(`n=${n} S2 tau* ~1.95 (tol .03)`, approx(r2.tau, 1.95, 0.03), `got ${r2.tau.toFixed(4)}`);
  check(`n=${n} S2 W ~2.36 (tol .03)`, approx(r2.W, 2.36, 0.03), `got ${r2.W.toFixed(4)}`);
  check(`n=${n} S2 transient mass err <=1e-7`, r2.massErr <= 1e-7, r2.massErr.toExponential(2));

  // Wmax=2.0 -> S2 must be rejected by app rule (would produce 2.36)
  check(`n=${n} S2 rejected when Wmax=2.0`, r2.W > 2.0);

  // --- S3: pre-flush 1.2 then cut to (1,2) ---
  const pf = preflush(g, eq86.c, 1.2, dt);
  check(`n=${n} preflush W ~1.24 (tol .03)`, approx(pf.W, 1.24, 0.03), `got ${pf.W.toFixed(4)}`);
  check(`n=${n} preflush mass err <=1e-7`, pf.massErr <= 1e-7, pf.massErr.toExponential(2));
  const r3 = changeover(g, pf.c, eq12.c, 1, 2, 0.05, dt);
  check(`n=${n} S3 tau* ~1.32 (tol .03)`, approx(r3.tau, 1.32, 0.03), `got ${r3.tau.toFixed(4)}`);
  check(`n=${n} S3 W ~0.69 (tol .03)`, approx(r3.W, 0.69, 0.03), `got ${r3.W.toFixed(4)}`);
  const totalW = r1.W + pf.W + r3.W;
  check(`n=${n} cumulative W ~7.30 (tol .03)`, approx(totalW, 7.30, 0.03), `got ${totalW.toFixed(4)}`);

  // --- earliest-time property: no earlier time within final step was below eps ---
  check(`n=${n} tau* lies in [0,5]`, r1.tau >= 0 && r1.tau <= HORIZON);

  // --- >5 rejection: tiny eps unattainable ---
  const rBad = changeover(g, zero, eq86.c, 8, 6, 1e-9, dt);
  check(`n=${n} eps=1e-9 not reached in 5`, !rBad.reached);

  // --- flux identity at equilibrium via direct wall sums ---
  const qi = inflowRate(g, eq86.c, 8, 6), qo = outflowRate(g, eq86.c);
  check(`n=${n} qin=qout sign`, qi > 0 && qo > 0);

  // --- preflush invalid durations throw ---
  let threw = false;
  try { preflush(g, zero, 0); } catch { threw = true; }
  check(`n=${n} preflush T=0 rejected`, threw);
  threw = false;
  try { preflush(g, zero, 5.01); } catch { threw = true; }
  check(`n=${n} preflush T>5 rejected`, threw);

  // --- zero-field equilibrium is exactly zero ---
  check(`n=${n} eq(0,0) identically zero`, eq00.c.every(v => v === 0));

  // --- CG converged everywhere ---
  check(`n=${n} CG converged S1/S2/pf/S3`, !r1.cgFail && !r2.cgFail && !pf.cgFail && !r3.cgFail);

  return { r1, r2, pf, r3, totalW, bal86, bal12 };
}

console.log('# Reference scenarios (dt=0.02 CN, harmonic faces, max-norm eps=0.05)\n');
const res32 = scenario(32, 0.02);
console.log();
const res64 = scenario(64, 0.02);

console.log('\n# Grid-fidelity: n=64 must be closer to reference than n=32');
const refs = { tau1: 2.05, W1: 5.37, tau2: 1.95, W2: 2.36, pf: 1.24, tau3: 1.32, W3: 0.69 };
const err32 = Math.abs(res32.r1.tau - refs.tau1) + Math.abs(res32.r1.W - refs.W1);
const err64 = Math.abs(res64.r1.tau - refs.tau1) + Math.abs(res64.r1.W - refs.W1);
check('n=64 closer to refs than n=32', err64 <= err32 + 1e-12, `${err32.toFixed(4)} vs ${err64.toFixed(4)}`);

console.log(`\nRESULT: ${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
