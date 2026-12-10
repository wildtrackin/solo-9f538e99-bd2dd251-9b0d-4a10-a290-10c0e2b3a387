// Jacobi-preconditioned CG test
'use strict';
const S = require('./solver');

function diagM(g, s) { // diagonal of (I - s*A), constant in time
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h, d = new Float64Array(N);
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const k = j * n + i;
    let sumD = 0;
    if (i > 0) sumD += fx[k];
    if (i < n - 1) sumD += fx[k + 1];
    if (j > 0) sumD += fy[k];
    if (j < n - 1) sumD += fy[k + n];
    let diag = sumD / h2;
    if (i === 0) diag += kappa / h;
    if (i === n - 1) diag += 4 / h;
    d[k] = 1 + s * diag;
  }
  return d;
}
function applyIM(g, s, x, out) {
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
function pcg(g, s, Minv, rhs, x, tol, maxIter) {
  const N = g.N;
  const r = new Float64Array(N), z = new Float64Array(N), p = new Float64Array(N), Ap = new Float64Array(N);
  applyIM(g, s, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; z[k] = Minv[k] * r[k]; p[k] = z[k]; }
  let rz = 0; for (let k = 0; k < N; k++) rz += r[k] * z[k];
  const r0 = Math.sqrt(rz); let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * (r0 + 1e-30); iter++) {
    applyIM(g, s, p, Ap);
    let pAp = 0; for (let k = 0; k < N; k++) pAp += p[k] * Ap[k];
    const alpha = rz / pAp;
    for (let k = 0; k < N; k++) { x[k] += alpha * p[k]; r[k] -= alpha * Ap[k]; }
    for (let k = 0; k < N; k++) z[k] = Minv[k] * r[k];
    let rzNew = 0; for (let k = 0; k < N; k++) rzNew += r[k] * z[k];
    const beta = rzNew / rz;
    for (let k = 0; k < N; k++) p[k] = z[k] + beta * p[k];
    rz = rzNew; res = Math.sqrt(rz);
  }
  return { iter, res: r0 === 0 ? 0 : res / r0 };
}
function cgPlain(g, s, rhs, x, tol, maxIter) {
  const N = g.N;
  const r = new Float64Array(N), p = new Float64Array(N), Ap = new Float64Array(N);
  applyIM(g, s, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0; for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs); let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * (r0 + 1e-30); iter++) {
    applyIM(g, s, p, Ap);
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

const g = S.build(64), dt = 0.01, s = dt / 2;
const Minv = diagM(g, s).map(v => 1 / v);
const b = S.forcing(g, 8, 6);
// simulate warm-started sequence, compare iters & time
for (const [name, fn] of [['plain-CG', (rhs, x) => cgPlain(g, s, rhs, x, 1e-11, 800)],
                          ['jacobi-PCG', (rhs, x) => pcg(g, s, Minv, rhs, x, 1e-11, 800)]]) {
  let c = new Float64Array(g.N);
  const CN = require('./cn');
  let total = 0, t0 = performance.now();
  for (let st = 0; st < 205; st++) {
    const tmp = new Float64Array(g.N), rhs = new Float64Array(g.N);
    CN.applyIP(g, s, c, tmp);
    for (let k = 0; k < g.N; k++) rhs[k] = tmp[k] + dt * b[k];
    const info = fn(rhs, c);
    total += info.iter;
  }
  console.log(name, 'iters', total, 'time', (performance.now() - t0).toFixed(0), 'ms');
}
