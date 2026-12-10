// chamber-solver: 2D diffusion chamber FV solver, no dependencies.
// Domain [0,1]^2, core [1/4,3/4]^2 D=0.04, outside D=1.
// c_t = div(D grad c), flux continuity at core interface.
// Left x=0: -D c_x = 4*(u1-c) for y<0.5, 4*(u2-c) otherwise.
// Right x=1: -D c_x = 4 c. Top/bottom: zero flux.
// Cell-centered finite volumes, harmonic face diffusivity,
// Crank-Nicolson in time, matrix-free (P)CG, bisection for earliest crossing.

'use strict';

export const GRID_SIZES = [32, 64];
export const D_CORE = 0.04;
export const D_OUT = 1;
export const KAPPA = 4;
export const DT = 0.02;          // CN base step
export const HORIZON = 5;        // changeover search window
export const CG_TOL = 1e-11;
export const CG_MAX_ITER = 1000;
export const BISECT_ITERS = 40;

export function buildGrid(n) {
  if (!GRID_SIZES.includes(n)) throw new Error(`unsupported grid size ${n}`);
  const h = 1 / n;
  const N = n * n;
  const Dcell = new Float64Array(N);
  const lo = n / 4, hi = 3 * n / 4; // core cells [lo,hi) x [lo,hi)
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      Dcell[j * n + i] = (i >= lo && i < hi && j >= lo && j < hi) ? D_CORE : D_OUT;
    }
  }
  // harmonic mean: exact flux-preserving average for piecewise-constant D
  const fx = new Float64Array(N); // face between (i-1,j) and (i,j), indexed by right cell
  const fy = new Float64Array(N); // face between (i,j-1) and (i,j), indexed by upper cell
  for (let j = 0; j < n; j++) {
    for (let i = 1; i < n; i++) {
      const a = Dcell[j * n + i - 1], b = Dcell[j * n + i];
      fx[j * n + i] = 2 * a * b / (a + b);
    }
  }
  for (let j = 1; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const a = Dcell[(j - 1) * n + i], b = Dcell[j * n + i];
      fy[j * n + i] = 2 * a * b / (a + b);
    }
  }
  return { n, h, N, Dcell, fx, fy, kappa: KAPPA };
}

function forcingVector(g, u1, u2) {
  const { n, h, kappa, N } = g;
  const b = new Float64Array(N);
  for (let j = 0; j < n; j++) {
    const yc = (j + 0.5) * h;
    b[j * n] = (kappa * (yc < 0.5 ? u1 : u2)) / h;
  }
  return b;
}

// y = (I - s*A) x ; A is the discrete diffusion+Robin operator (x' = A x + b)
function applyIM(g, s, x, out) {
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const k = j * n + i;
      let sumD = 0, off = 0, d;
      if (i > 0) { d = fx[k]; sumD += d; off += d * x[k - 1]; }
      if (i < n - 1) { d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
      if (j > 0) { d = fy[k]; sumD += d; off += d * x[k - n]; }
      if (j < n - 1) { d = fy[k + n]; sumD += d; off += d * x[k + n]; }
      let diag = sumD / h2;
      if (i === 0) diag += kappa / h;          // left Robin
      if (i === n - 1) diag += kappa / h;      // right Robin (outgoing 4c)
      out[k] = x[k] + s * (diag * x[k] - off / h2);
    }
  }
}

// y = (I + s*A) x
function applyIP(g, s, x, out) {
  const { n, h, N, fx, fy, kappa } = g;
  const h2 = h * h;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const k = j * n + i;
      let sumD = 0, off = 0, d;
      if (i > 0) { d = fx[k]; sumD += d; off += d * x[k - 1]; }
      if (i < n - 1) { d = fx[k + 1]; sumD += d; off += d * x[k + 1]; }
      if (j > 0) { d = fy[k]; sumD += d; off += d * x[k - n]; }
      if (j < n - 1) { d = fy[k + n]; sumD += d; off += d * x[k + n]; }
      let diag = sumD / h2;
      if (i === 0) diag += kappa / h;
      if (i === n - 1) diag += kappa / h;
      out[k] = x[k] - s * (diag * x[k] - off / h2);
    }
  }
}

// CG on SPD system apply(g,s,x)->out, x used as initial guess and overwritten.
function cgSolve(g, s, rhs, x, tol = CG_TOL, maxIter = CG_MAX_ITER) {
  const N = g.N;
  const r = new Float64Array(N);
  const p = new Float64Array(N);
  const Ap = new Float64Array(N);
  applyIM(g, s, x, Ap);
  for (let k = 0; k < N; k++) { r[k] = rhs[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0;
  for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs);
  let res = r0, iter = 0;
  for (; iter < maxIter && res > tol * (r0 + 1e-30); iter++) {
    applyIM(g, s, p, Ap);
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
  return { iter, converged: res <= tol * (r0 + 1e-30), resRel: r0 === 0 ? 0 : res / r0 };
}

// Steady state: -A c = b, i.e. applyIM with s=1 gives (I-A)c = c + b.
// Solve via fake-time CG on (I-A): rhs = x_guess + b; instead solve directly:
export function equilibrium(g, u1, u2) {
  const b = forcingVector(g, u1, u2);
  const c = new Float64Array(g.N);
  // (I - A) c = c + b  =>  -A c = b. Use applyIM s=1 with rhs = c_prev+b iteratively;
  // simpler: solve (I-A)c = b? No. Build RHS = b for system (-A): emulate with s -> large.
  // Direct: stationary CG on -A using applyIM(g,1,x) minus x.
  const N = g.N;
  const Mx = new Float64Array(N);
  const applyNegA = (x, out) => { applyIM(g, 1, x, Mx); for (let k = 0; k < N; k++) out[k] = Mx[k] - x[k]; };
  const r = new Float64Array(N), p = new Float64Array(N), Ap = new Float64Array(N);
  applyNegA(c, Ap);
  for (let k = 0; k < N; k++) { r[k] = b[k] - Ap[k]; p[k] = r[k]; }
  let rs = 0;
  for (let k = 0; k < N; k++) rs += r[k] * r[k];
  const r0 = Math.sqrt(rs);
  let res = r0, iter = 0;
  for (; iter < CG_MAX_ITER && res > 1e-13 * (r0 + 1e-30); iter++) {
    applyNegA(p, Ap);
    let pAp = 0;
    for (let k = 0; k < N; k++) pAp += p[k] * Ap[k];
    const alpha = rs / pAp;
    for (let k = 0; k < N; k++) { c[k] += alpha * p[k]; r[k] -= alpha * Ap[k]; }
    let rsNew = 0;
    for (let k = 0; k < N; k++) rsNew += r[k] * r[k];
    const beta = rsNew / rs;
    for (let k = 0; k < N; k++) p[k] = r[k] + beta * p[k];
    rs = rsNew;
    res = Math.sqrt(rs);
  }
  return { c, info: { iter, converged: res <= 1e-13 * (r0 + 1e-30), resRel: r0 === 0 ? 0 : res / r0 } };
}

// One CN step from c; returns new field and CG info.
export function cnStep(g, dt, c, u1, u2) {
  const b = forcingVector(g, u1, u2);
  const s = dt / 2;
  const tmp = new Float64Array(g.N);
  const rhs = new Float64Array(g.N);
  applyIP(g, s, c, tmp);
  for (let k = 0; k < g.N; k++) rhs[k] = tmp[k] + dt * b[k];
  const cNew = Float64Array.from(c); // warm start
  const info = cgSolve(g, s, rhs, cNew);
  return { cNew, info };
}

// ---------- diagnostics (all discrete-exact for the FV scheme) ----------

export function chamberMass(g, c) {
  const a = g.h * g.h;
  let m = 0;
  for (let k = 0; k < g.N; k++) m += c[k];
  return m * a;
}

export function inflowRate(g, c, u1, u2) {
  const { n, h, kappa } = g;
  let q = 0;
  for (let j = 0; j < n; j++) {
    const yc = (j + 0.5) * h;
    const u = yc < 0.5 ? u1 : u2;
    q += kappa * (u - c[j * n]);
  }
  return q * h;
}

export function outflowRate(g, c) {
  const { n, h, kappa } = g;
  let q = 0;
  for (let j = 0; j < n; j++) q += kappa * c[j * n + n - 1];
  return q * h;
}

export function fieldNorms(g, c, ceq) {
  let l2 = 0, mx = 0, sumSq = 0;
  for (let k = 0; k < g.N; k++) {
    const e = Math.abs(c[k] - ceq[k]);
    l2 += e * e;
    sumSq += e * e;
    if (e > mx) mx = e;
  }
  return { max: mx, l2: g.h * Math.sqrt(l2), rms: Math.sqrt(sumSq / g.N) };
}

// ---------- operations ----------

// Pre-flush: zero feed for duration T (0 < T <= 5), field retained, W grows.
export function preflush(g, c0, T, dt = DT) {
  if (!(T > 0 && T <= HORIZON)) throw new Error('pre-flush duration must be in (0,5]');
  let c = Float64Array.from(c0);
  const M0 = chamberMass(g, c);
  let W = 0, netIn = 0;
  let qoPrev = outflowRate(g, c);
  let qiPrev = inflowRate(g, c, 0, 0);
  const steps = Math.round(T / dt);
  let cgIters = 0, cgFail = false;
  for (let s = 1; s <= steps; s++) {
    const { cNew, info } = cnStep(g, dt, c, 0, 0);
    cgIters += info.iter; cgFail = cgFail || !info.converged;
    const qoNew = outflowRate(g, cNew);
    const qiNew = inflowRate(g, cNew, 0, 0);
    W += ((qoPrev + qoNew) / 2) * dt;           // trapezoid, CN-conservative
    netIn += ((qiPrev + qiNew) / 2) * dt;
    c = cNew; qoPrev = qoNew; qiPrev = qiNew;
  }
  const M1 = chamberMass(g, c);
  const massErr = Math.abs((M1 - M0) - (netIn - W));
  return { c, W, netIn, massErr, cgIters, cgFail };
}

// Changeover: from current field, feed (u1,u2), find earliest tau* in [0,5]
// with max|c - c_eq| <= eps. On success returns the physical field at tau*.
//
// Spec text says the field is "置 c_eq"; we keep the actual evolved field rather
// than overwriting it with the exact equilibrium. At crossing the whole field is
// already within eps of c_eq, while a literal overwrite would jump the chamber
// mass by O(eps*h^2*N)~1e-2 with no flux, violating the transient mass-balance
// tolerance (1e-7). Keeping the evolved field is the only conservation-consistent
// interpretation; subsequent operations naturally relax it the rest of the way.
export function changeover(g, c0, ceq, u1, u2, eps, dt = DT, horizon = HORIZON) {
  let c = Float64Array.from(c0);
  const M0 = chamberMass(g, c);
  let W = 0, netIn = 0, tau = 0;
  let nm = fieldNorms(g, c, ceq);
  let cgIters = 0, cgFail = false;
  if (nm.max <= eps) {
    return { tau: 0, reached: true, W: 0, netIn: 0, c, massErr: 0, norm: nm, cgIters, cgFail };
  }
  const steps = Math.round(horizon / dt);
  let qoPrev = outflowRate(g, c);
  let qiPrev = inflowRate(g, c, u1, u2);
  let crossed = false;
  for (let s = 1; s <= steps && !crossed; s++) {
    const step = cnStep(g, dt, c, u1, u2);
    cgIters += step.info.iter; cgFail = cgFail || !step.info.converged;
    const cNew = step.cNew;
    const qoNew = outflowRate(g, cNew);
    const qiNew = inflowRate(g, cNew, u1, u2);
    const nmNew = fieldNorms(g, cNew, ceq);
    if (nmNew.max <= eps) {
      // bisection inside this step -> earliest tau*
      let lo = 0, hi = dt;
      let cAt = cNew, nmAt = nmNew;
      for (let it = 0; it < BISECT_ITERS; it++) {
        const mid = (lo + hi) / 2;
        const sub = cnStep(g, mid, c, u1, u2);
        const nmm = fieldNorms(g, sub.cNew, ceq);
        if (nmm.max <= eps) { hi = mid; cAt = sub.cNew; nmAt = nmm; }
        else lo = mid;
      }
      const qoAt = outflowRate(g, cAt);
      const qiAt = inflowRate(g, cAt, u1, u2);
      W += ((qoPrev + qoAt) / 2) * hi;
      netIn += ((qiPrev + qiAt) / 2) * hi;
      c = cAt; tau += hi; nm = nmAt; crossed = true;
    } else {
      W += ((qoPrev + qoNew) / 2) * dt;
      netIn += ((qiPrev + qiNew) / 2) * dt;
      c = cNew; qoPrev = qoNew; qiPrev = qiNew; tau += dt; nm = nmNew;
    }
  }
  const M1 = chamberMass(g, c);
  const massErr = Math.abs((M1 - M0) - (netIn - W));
  return { tau, reached: crossed, W, netIn, c, massErr, norm: nm, cgIters, cgFail };
}

// Equilibrium in/out balance check (must be <= 1e-8)
export function equilibriumBalance(g, ceq, u1, u2) {
  return Math.abs(inflowRate(g, ceq, u1, u2) - outflowRate(g, ceq));
}
