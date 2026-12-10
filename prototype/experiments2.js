// CN solver with precise crossing detection
'use strict';
const S = require('./solver');

// Crank-Nicolson step: (I - .5 dt A) c_new = (I + .5 dt A) c_old + dt b
function applyIP(g, s, x, out) { // (I + s*A)
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const k = j * n + i;
    let sumD = 0, off = 0;
    if (i > 0) { const d = fx[k]; sumD += d; off += d * x[k - 1]; }
    if (i < n - 1) { const d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
    if (j > 0) { const d = fy[k]; sumD += d; off += d * x[k - n]; }
    if (j < n - 1) { const d = fy[k + n]; sumD += d; off += d * x[k + n]; }
    let diag = sumD / h2;
    if (i === 0) diag += kappa / h;
    if (i === n - 1) diag += 4 / h;
    out[k] = x[k] - s * (diag * x[k] - off / h2);
  };
}
function applyIM(g, s, x, out) { // (I - s*A), SPD
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const k = j * n + i;
    let sumD = 0, off = 0;
    if (i > 0) { const d = fx[k]; sumD += d; off += d * x[k - 1]; }
    if (i < n - 1) { const d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
    if (j > 0) { const d = fy[k]; sumD += d; off += d * x[k - n]; }
    if (j < n - 1) { const d = fy[k + n]; sumD += d; off += d * x[k + n]; }
    let diag = sumD / h2;
    if (i === 0) diag += kappa / h;
    if (i === n - 1) diag += 4 / h;
    out[k] = x[k] + s * (diag * x[k] - off / h2);
  };
}
function cgGen(apply, g, s, rhs, x, tol, maxIter) {
  const N = g.N;
  const r = new Float64Array(N), p = new Float64Array(N), Ap = new Float64Array(N);
  apply(g, s, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0; for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs); let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * (r0 + 1e-30); iter++) {
    apply(g, s, p, Ap);
    let pAp = 0; for (let k = 0; k < N; k++) pAp += p[k] * Ap[k];
    const alpha = rs / pAp;
    for (let k = 0; k < N; k++) { x[k] += alpha * p[k]; r[k] -= alpha * Ap[k]; }
    let rsNew = 0; for (let k = 0; k < N; k++) rsNew += r[k] * r[k];
    const beta = rsNew / rs;
    for (let k = 0; k < N; k++) p[k] = r[k] + beta * p[k];
    rs = rsNew; res = Math.sqrt(rs);
  }
  return { iter, res: r0 === 0 ? 0 : res / r0 };
}

function cnStep(g, dt, c, u1, u2) {
  const b = S.forcing(g, u1, u2);
  const tmp = new Float64Array(g.N), rhs = new Float64Array(g.N);
  applyIP(g, dt / 2, c, tmp);
  for (let k = 0; k < g.N; k++) rhs[k] = tmp[k] + dt * b[k];
  const cNew = Float64Array.from(c);
  const info = cgGen(applyIM, g, dt / 2, rhs, cNew, 1e-12, 800);
  return { cNew, info };
}

// evolve from c0 under (u1,u2); stop at earliest tau in [0,T] with maxnorm<=eps.
// Returns precise tau via bisection inside the crossing step.
function changeover(g, c0, ceq, u1, u2, eps, T, dt) {
  let c = Float64Array.from(c0);
  const M0 = S.mass(g, c);
  let W = 0, netIn = 0, tau = 0;
  let nm = S.norms(g, c, ceq);
  if (nm.max <= eps) return { tau: 0, reached: true, W: 0, c, massErr: 0, norm: nm };
  const steps = Math.round(T / dt);
  let qoPrev = S.outflowRate(g, c), qiPrev = S.inflowRate(g, c, u1, u2);
  let crossed = false;
  for (let s = 1; s <= steps && !crossed; s++) {
    const { cNew } = cnStep(g, dt, c, u1, u2);
    const qoNew = S.outflowRate(g, cNew), qiNew = S.inflowRate(g, cNew, u1, u2);
    const nmNew = S.norms(g, cNew, ceq);
    if (nmNew.max <= eps) {
      // bisection within (0,dt] from state c
      let lo = 0, hi = dt;
      let cAt = cNew, qoAt = qoNew, qiAt = qiNew, nmAt = nmNew;
      for (let it = 0; it < 40; it++) {
        const mid = (lo + hi) / 2;
        const r = cnStep(g, mid, c, u1, u2);
        const nmm = S.norms(g, r.cNew, ceq);
        if (nmm.max <= eps) { hi = mid; cAt = r.cNew; nmAt = nmm; }
        else lo = mid;
      }
      const dtStar = hi;
      qoAt = S.outflowRate(g, cAt); qiAt = S.inflowRate(g, cAt, u1, u2);
      W += (qoPrev + qoAt) / 2 * dtStar;
      netIn += (qiPrev + qiAt) / 2 * dtStar;
      c = cAt; tau += dtStar; nm = nmAt; crossed = true;
    } else {
      W += (qoPrev + qoNew) / 2 * dt;
      netIn += (qiPrev + qiNew) / 2 * dt;
      c = cNew; qoPrev = qoNew; qiPrev = qiNew; tau += dt; nm = nmNew;
    }
  }
  const M1 = S.mass(g, c);
  const massErr = Math.abs((M1 - M0) - (netIn - W));
  return { tau, reached: crossed, W, c, massErr, norm: nm };
}

function preflush(g, c0, T, dt) {
  let c = Float64Array.from(c0);
  const M0 = S.mass(g, c);
  let W = 0, netIn = 0;
  let qoPrev = S.outflowRate(g, c), qiPrev = S.inflowRate(g, c, 0, 0);
  const steps = Math.round(T / dt);
  for (let s = 1; s <= steps; s++) {
    const { cNew } = cnStep(g, dt, c, 0, 0);
    const qoNew = S.outflowRate(g, cNew), qiNew = S.inflowRate(g, cNew, 0, 0);
    W += (qoPrev + qoNew) / 2 * dt;
    netIn += (qiPrev + qiNew) / 2 * dt;
    c = cNew; qoPrev = qoNew; qiPrev = qiNew;
  }
  const M1 = S.mass(g, c);
  return { c, W, massErr: Math.abs((M1 - M0) - (netIn - W)) };
}

for (const n of [32, 64]) {
  for (const dt of [0.02, 0.01, 0.005]) {
    console.log(`\n===== n=${n}, dt=${dt}, CN + bisection, max-norm eps=0.05 =====`);
    const g = S.build(n);
    const eq86 = S.equilibrium(g, 8, 6);
    const eq12 = S.equilibrium(g, 1, 2);
    const c0 = new Float64Array(g.N);
    const r1 = changeover(g, c0, eq86.c, 8, 6, 0.05, 5, dt);
    console.log(`S1 empty->(8,6): tau*=${r1.tau.toFixed(4)} W=${r1.W.toFixed(4)} reached=${r1.reached} massErr=${r1.massErr.toExponential(2)}`);
    const r2 = changeover(g, eq86.c, eq12.c, 1, 2, 0.05, 5, dt);
    console.log(`S2 (8,6)->(1,2): tau*=${r2.tau.toFixed(4)} W=${r2.W.toFixed(4)} reached=${r2.reached} massErr=${r2.massErr.toExponential(2)}`);
    const pf = preflush(g, eq86.c, 1.2, dt);
    const r3 = changeover(g, pf.c, eq12.c, 1, 2, 0.05, 5, dt);
    console.log(`preflush W=${pf.W.toFixed(4)} (massErr ${pf.massErr.toExponential(2)}); S3 tau*=${r3.tau.toFixed(4)} W=${r3.W.toFixed(4)} massErr=${r3.massErr.toExponential(2)}`);
    console.log(`cumulative W = ${(r1.W + pf.W + r3.W).toFixed(4)}  (targets: 2.05/5.37, 1.95/2.36, 1.24, 1.32/0.69, total 7.30±0.03)`);
  }
}
