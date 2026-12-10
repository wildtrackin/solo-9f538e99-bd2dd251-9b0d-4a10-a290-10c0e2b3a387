// FV diffusion-reaction chamber solver prototype (node, no deps)
// Domain [0,1]^2, core [1/4,3/4]^2 with D=0.04, outside D=1.
// Left Robin: -D c_x = 4*(u(y)-c), u=u1 (y<0.5) / u2 (else)
// Right Robin: -D c_x = 4c ; top/bottom zero flux.
// Cell-centered finite volumes, harmonic face D, implicit Euler, matrix-free CG.

'use strict';

function build(n) {
  const h = 1 / n;
  const N = n * n;
  const Dcell = new Float64Array(N);
  const lo = n / 4, hi = 3 * n / 4; // core cell indices [lo, hi)
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      Dcell[j * n + i] = (i >= lo && i < hi && j >= lo && j < hi) ? 0.04 : 1;
    }
  }
  // face diffusivities: fx between i-1 and i (i=1..n-1); fy between j-1 and j
  const fx = new Float64Array(N); // index of right cell
  const fy = new Float64Array(N);
  const harm = (a, b) => 2 * a * b / (a + b);
  for (let j = 0; j < n; j++) {
    for (let i = 1; i < n; i++) {
      fx[j * n + i] = harm(Dcell[j * n + i], Dcell[j * n + i - 1]);
    }
  }
  for (let j = 1; j < n; j++) {
    for (let i = 0; i < n; i++) {
      fy[j * n + i] = harm(Dcell[j * n + i], Dcell[(j - 1) * n + i]);
    }
  }
  return { n, h, N, Dcell, fx, fy, kappa: 4 };
}

// boundary forcing vector b for dc/dt = A c + b given u1,u2
function forcing(g, u1, u2) {
  const { n, h, kappa, N } = g;
  const b = new Float64Array(N);
  for (let j = 0; j < n; j++) {
    const yc = (j + 0.5) * h;
    b[j * n] = kappa * (yc < 0.5 ? u1 : u2) / h;
  }
  return b;
}

// (I - dt*A) x = r ; A symmetric negative semidefinite
function applyM(g, dt, x, out) {
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const k = j * n + i;
      let sumD = 0, off = 0;
      if (i > 0) { const d = fx[k]; sumD += d; off += d * x[k - 1]; }
      if (i < n - 1) { const d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
      if (j > 0) { const d = fy[k]; sumD += d; off += d * x[k - n]; }
      if (j < n - 1) { const d = fy[k + n]; sumD += d; off += d * x[k + n]; }
      let diag = sumD / h2;
      if (i === 0) diag += kappa / h;
      if (i === n - 1) diag += 4 / h;
      out[k] = x[k] + dt * (diag * x[k] - off / h2);
    }
  }
}

function cg(g, dt, rhs, x, tol, maxIter) {
  const N = g.N;
  const r = new Float64Array(N);
  const p = new Float64Array(N);
  const Ap = new Float64Array(N);
  applyM(g, dt, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0;
  for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs);
  if (r0 === 0) return { iter: 0, res: 0 };
  let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * r0; iter++) {
    applyM(g, dt, p, Ap);
    let pAp = 0;
    for (let k = 0; k < N; k++) pAp += p[k] * Ap[k];
    const alpha = rs / pAp;
    for (let k = 0; k < N; k++) { x[k] += alpha * p[k]; r[k] -= alpha * Ap[k]; }
    let rsNew = 0;
    for (let k = 0; k < N; k++) rsNew += r[k] * r[k];
    const beta = rsNew / rs;
    for (let k = 0; k < N; k++) p[k] = r[k] + beta * p[k];
    rs = rsNew;
    res = Math.sqrt(rs);
  }
  return { iter, res: res / r0 };
}

// steady state: -A c = b  => use M with dt=1? No: solve (I - A)c = c+b? Simpler:
// fake-time implicit Euler to steady state, or CG on -A directly.
function applyNegA(g, x, out) {
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const k = j * n + i;
      let sumD = 0, off = 0;
      if (i > 0) { const d = fx[k]; sumD += d; off += d * x[k - 1]; }
      if (i < n - 1) { const d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
      if (j > 0) { const d = fy[k]; sumD += d; off += d * x[k - n]; }
      if (j < n - 1) { const d = fy[k + n]; sumD += d; off += d * x[k + n]; }
      let diag = sumD / h2;
      if (i === 0) diag += kappa / h;
      if (i === n - 1) diag += 4 / h;
      out[k] = diag * x[k] - off / h2;
    }
  }
}

function cgSPD(apply, g, rhs, x, tol, maxIter) {
  const N = g.N;
  const r = new Float64Array(N);
  const p = new Float64Array(N);
  const Ap = new Float64Array(N);
  apply(g, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0;
  for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs);
  let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * (r0 + 1e-30); iter++) {
    apply(g, p, Ap);
    let pAp = 0;
    for (let k = 0; k < N; k++) pAp += p[k] * Ap[k];
    const alpha = rs / pAp;
    for (let k = 0; k < N; k++) { x[k] += alpha * p[k]; r[k] -= alpha * Ap[k]; }
    let rsNew = 0;
    for (let k = 0; k < N; k++) rsNew += r[k] * r[k];
    const beta = rsNew / rs;
    for (let k = 0; k < N; k++) p[k] = r[k] + beta * p[k];
    rs = rsNew;
    res = Math.sqrt(rs);
  }
  return { iter, res: r0 === 0 ? 0 : res / r0 };
}

function equilibrium(g, u1, u2) {
  const b = forcing(g, u1, u2);
  const c = new Float64Array(g.N);
  const info = cgSPD(applyNegA, g, b, c, 1e-12, 20000);
  return { c, info };
}

// diagnostics
function mass(g, c) {
  const a = g.h * g.h;
  let m = 0;
  for (let k = 0; k < g.N; k++) m += c[k];
  return m * a;
}
function inflowRate(g, c, u1, u2) {
  const { n, h, kappa } = g;
  let q = 0;
  for (let j = 0; j < n; j++) {
    const yc = (j + 0.5) * h;
    const u = yc < 0.5 ? u1 : u2;
    q += kappa * (u - c[j * n]);
  }
  return q * h;
}
function outflowRate(g, c) {
  const { n, h } = g;
  let q = 0;
  for (let j = 0; j < n; j++) q += 4 * c[j * n + n - 1];
  return q * h;
}
function norms(g, c, ceq) {
  let l2 = 0, mx = 0;
  for (let k = 0; k < g.N; k++) {
    const e = Math.abs(c[k] - ceq[k]);
    l2 += e * e;
    if (e > mx) mx = e;
  }
  return { l2: g.h * Math.sqrt(l2), max: mx, rms: Math.sqrt(l2 / g.N) };
}

// one implicit Euler step (mutates c). Returns CG info.
function step(g, dt, c, u1, u2) {
  const b = forcing(g, u1, u2);
  const rhs = new Float64Array(g.N);
  for (let k = 0; k < g.N; k++) rhs[k] = c[k] + dt * b[k];
  return cg(g, dt, rhs, c, 1e-11, 500);
}

module.exports = { build, equilibrium, step, mass, inflowRate, outflowRate, norms, forcing };
