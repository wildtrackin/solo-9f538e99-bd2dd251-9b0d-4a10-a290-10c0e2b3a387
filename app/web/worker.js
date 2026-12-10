// Web worker: runs chamber solver off the UI thread.
'use strict';
import {
  buildGrid, equilibrium, changeover, preflush,
  chamberMass, inflowRate, outflowRate, fieldNorms, equilibriumBalance
} from '../solver/chamber.js';

const grids = new Map();   // n -> grid
const eqCache = new Map(); // key `${n}:${u1}:${u2}` -> {c, balance}

function grid(n) {
  if (!grids.has(n)) grids.set(n, buildGrid(n));
  return grids.get(n);
}
function eqFor(n, u1, u2) {
  const key = `${n}:${u1}:${u2}`;
  let e = eqCache.get(key);
  if (!e) {
    const g = grid(n);
    const r = equilibrium(g, u1, u2);
    e = { c: r.c, info: r.info, balance: equilibriumBalance(g, r.c, u1, u2) };
    eqCache.set(key, e);
  }
  return e;
}

self.onmessage = (ev) => {
  const msg = ev.data;
  try {
    if (msg.type === 'equilibrium') {
      const { n, u1, u2 } = msg;
      const e = eqFor(n, u1, u2);
      self.postMessage({ type: 'equilibrium', reqId: msg.reqId, c: Array.from(e.c), balance: e.balance, cg: e.info });
      return;
    }
    if (msg.type === 'preflush') {
      const { n, T, dt, c0 } = msg;
      const g = grid(n);
      const r = preflush(g, Float64Array.from(c0), T, dt);
      self.postMessage({
        type: 'preflush', reqId: msg.reqId,
        c: Array.from(r.c), W: r.W, massErr: r.massErr, cgFail: r.cgFail
      });
      return;
    }
    if (msg.type === 'changeover') {
      const { n, c0, u1, u2, eps, dt } = msg;
      const g = grid(n);
      const e = eqFor(n, u1, u2);
      const r = changeover(g, Float64Array.from(c0), e.c, u1, u2, eps, dt);
      self.postMessage({
        type: 'changeover', reqId: msg.reqId,
        c: Array.from(r.c), reached: r.reached, tau: r.tau, W: r.W,
        massErr: r.massErr, norm: r.norm, eqBalance: e.balance, cgFail: r.cgFail
      });
      return;
    }
    if (msg.type === 'diagnostics') {
      const { n, c, u1, u2 } = msg;
      const g = grid(n);
      const cf = Float64Array.from(c);
      self.postMessage({
        type: 'diagnostics', reqId: msg.reqId,
        mass: chamberMass(g, cf),
        qin: inflowRate(g, cf, u1, u2),
        qout: outflowRate(g, cf)
      });
      return;
    }
  } catch (err) {
    self.postMessage({ type: 'error', reqId: msg.reqId, message: String(err && err.message || err) });
  }
};
