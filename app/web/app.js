// Main controller: state, persistence, rendering, operations, rejection rules.
'use strict';
import * as Solver from '../solver/chamber.js';

const LS_KEY = 'changer-state-v1';
const MAX_RECIPES = 8;
const DT = Solver.DT;

// ---------- viridis colormap (10-stop interpolation) ----------
const VIRIDIS = [
  [68, 1, 84], [72, 40, 120], [62, 74, 137], [49, 104, 142], [38, 130, 142],
  [31, 158, 137], [53, 183, 121], [109, 205, 89], [180, 222, 44], [253, 231, 37]
];
const LUT = new Uint8Array(256 * 3);
for (let i = 0; i < 256; i++) {
  const t = (i / 255) * (VIRIDIS.length - 1);
  const a = Math.min(VIRIDIS.length - 2, Math.floor(t)), f = t - a;
  for (let ch = 0; ch < 3; ch++) LUT[i * 3 + ch] = Math.round(VIRIDIS[a][ch] + f * (VIRIDIS[a + 1][ch] - VIRIDIS[a][ch]));
}

// ---------- state ----------
let state = freshState();
function freshState() {
  return {
    Wmax: 10, eps: 0.05, grid: 64, view: 'current',
    recipes: [], activeId: null, selectedId: null, editingId: null,
    fieldN: 64, field: null, // Float64Array (rehydrated)
    W: 0, log: []
  };
}
function save() {
  const s = { ...state, field: state.field ? Array.from(state.field) : null };
  try { localStorage.setItem(LS_KEY, JSON.stringify(s)); } catch { /* quota: ignore */ }
}
function load() {
  try {
    const raw = localStorage.getItem(LS_KEY);
    if (!raw) return;
    const s = JSON.parse(raw);
    Object.assign(state, s);
    if (Array.isArray(s.field) && s.field.length === s.fieldN * s.fieldN) {
      state.field = Float64Array.from(s.field);
    } else {
      state.field = new Float64Array(state.fieldN * state.fieldN);
    }
  } catch { /* corrupt storage: start fresh */ }
}

// ---------- worker bus (with synchronous fallback) ----------
let worker = null, useWorker = true;
const pending = new Map();
let reqSeq = 0;
try {
  worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
  worker.onmessage = (ev) => {
    const m = ev.data;
    const p = pending.get(m.reqId);
    if (!p) return;
    pending.delete(m.reqId);
    m.type === 'error' ? p.reject(new Error(m.message)) : p.resolve(m);
  };
  worker.onerror = (e) => {
    useWorker = false;
    for (const p of pending.values()) p.reject(new Error(e.message || 'worker error'));
    pending.clear();
  };
} catch { useWorker = false; }

function rpc(msg) {
  if (useWorker && worker) {
    const reqId = ++reqSeq;
    return new Promise((resolve, reject) => {
      pending.set(reqId, { resolve, reject });
      worker.postMessage({ ...msg, reqId });
    });
  }
  return localRun(msg);
}
async function localRun(msg) {
  const g = Solver.buildGrid(msg.n);
  if (msg.type === 'equilibrium') {
    const e = Solver.equilibrium(g, msg.u1, msg.u2);
    return { c: Array.from(e.c), balance: Solver.equilibriumBalance(g, e.c, msg.u1, msg.u2) };
  }
  if (msg.type === 'preflush') {
    const r = Solver.preflush(g, Float64Array.from(msg.c0), msg.T, msg.dt);
    return { c: Array.from(r.c), W: r.W, massErr: r.massErr, cgFail: r.cgFail };
  }
  if (msg.type === 'changeover') {
    const e = Solver.equilibrium(g, msg.u1, msg.u2);
    const r = Solver.changeover(g, Float64Array.from(msg.c0), e.c, msg.u1, msg.u2, msg.eps, msg.dt);
    return { c: Array.from(r.c), reached: r.reached, tau: r.tau, W: r.W, massErr: r.massErr, norm: r.norm, cgFail: r.cgFail };
  }
  if (msg.type === 'diagnostics') {
    const cf = Float64Array.from(msg.c);
    return { mass: Solver.chamberMass(g, cf), qin: Solver.inflowRate(g, cf, msg.u1, msg.u2), qout: Solver.outflowRate(g, cf) };
  }
  throw new Error('unknown message');
}

// eq fields cached in main thread (for norm + target view)
const eqMemo = new Map();
async function getEq(n, u1, u2) {
  const key = `${n}:${u1}:${u2}`;
  if (!eqMemo.has(key)) {
    const r = await rpc({ type: 'equilibrium', n, u1, u2 });
    eqMemo.set(key, { c: Float64Array.from(r.c), balance: r.balance });
  }
  return eqMemo.get(key);
}

// ---------- DOM ----------
const $ = (id) => document.getElementById(id);
const els = {
  wmax: $('in-wmax'), eps: $('in-eps'), grid: $('in-grid'), view: $('in-view'),
  rtable: $('recipe-table').querySelector('tbody'),
  rname: $('in-rname'), ru1: $('in-ru1'), ru2: $('in-ru2'), addBtn: $('btn-add-recipe'),
  flushT: $('in-flush'), flushBtn: $('btn-flush'),
  target: $('in-target'), changeBtn: $('btn-change'),
  clearWBtn: $('btn-clear-w'), resetBtn: $('btn-reset'),
  canvas: $('field-canvas'), overlay: $('canvas-overlay'),
  colorbar: $('colorbar'), cbrange: $('colorbar-range'),
  stW: $('st-w'), stWmax: $('st-wmax'), stMass: $('st-mass'), stQin: $('st-qin'),
  stQout: $('st-qout'), stNorm: $('st-norm'), stCurrent: $('st-current'), stMassErr: $('st-masserr'),
  log: $('log-box')
};
let busy = false;
function setBusy(on) {
  busy = on;
  els.overlay.classList.toggle('hidden', !on);
  for (const b of [els.addBtn, els.flushBtn, els.changeBtn, els.clearWBtn, els.resetBtn]) b.disabled = on;
}

// ---------- logging ----------
function log(kind, text, detail = '') {
  state.log.unshift({ t: new Date().toLocaleTimeString('zh-CN', { hour12: false }), kind, text, detail });
  if (state.log.length > 100) state.log.length = 100;
  renderLog(); save();
}
function renderLog() {
  els.log.innerHTML = state.log.map(e =>
    `<div class="log-entry"><span class="log-time">[${e.t}]</span> <span class="log-${e.kind}">${escapeHtml(e.text)}</span>` +
    (e.detail ? `<span class="log-detail">${escapeHtml(e.detail)}</span>` : '') + `</div>`).join('');
}
function escapeHtml(s) { return String(s).replace(/[&<>"']/g, ch => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[ch])); }

// ---------- recipes ----------
function recipeById(id) { return state.recipes.find(r => r.id === id) || null; }
function renderRecipes() {
  els.rtable.innerHTML = '';
  state.recipes.forEach((r, idx) => {
    const tr = document.createElement('tr');
    if (r.id === state.activeId) tr.classList.add('active-row');
    if (r.id === state.selectedId) tr.classList.add('selected-row');
    const isActive = r.id === state.activeId;
    tr.innerHTML = `
      <td>${idx + 1}</td>
      <td>${escapeHtml(r.name)}</td>
      <td class="mono">${r.u1.toFixed(2)}</td>
      <td class="mono">${r.u2.toFixed(2)}</td>
      <td>${isActive ? '<span class="tag on">在产</span>' : (r.id === state.selectedId ? '<span class="tag">选中</span>' : '')}</td>
      <td class="row-btns">
        <button class="btn mini" data-act="edit" ${isActive ? 'disabled' : ''}>改</button>
        <button class="btn mini" data-act="del" ${isActive ? 'disabled' : ''}>删</button>
      </td>`;
    tr.querySelector('[data-act=edit]').onclick = () => beginEdit(r.id);
    tr.querySelector('[data-act=del]').onclick = () => deleteRecipe(r.id);
    tr.querySelector('td').onclick = () => { state.selectedId = r.id; syncTargetSelect(); renderRecipes(); save(); };
    els.rtable.appendChild(tr);
  });
  // target dropdown
  const prev = state.selectedId;
  els.target.innerHTML = state.recipes.map(r => `<option value="${r.id}" ${r.id === state.selectedId ? 'selected' : ''}>${escapeHtml(r.name)} (${r.u1}, ${r.u2})</option>`).join('');
  if (state.recipes.length && !state.recipes.some(r => r.id === state.selectedId)) {
    state.selectedId = state.recipes[0].id;
    els.target.value = String(state.selectedId);
  }
  if (prev !== state.selectedId) save();
  els.addBtn.textContent = state.editingId ? '存改' : '添方';
  els.addBtn.disabled = state.recipes.length >= MAX_RECIPES && !state.editingId;
}
function syncTargetSelect() { els.target.value = state.selectedId == null ? '' : String(state.selectedId); }
function readU(v, label) {
  const x = Number(v);
  if (!Number.isFinite(x) || x < 0 || x > 10) throw new Error(`${label} 必须是 [0,10] 内的数`);
  return x;
}
function addOrSaveRecipe() {
  try {
    const u1 = readU(els.ru1.value, 'u1');
    const u2 = readU(els.ru2.value, 'u2');
    const name = els.rname.value.trim() || `方${state.recipes.length + 1}`;
    if (state.editingId) {
      const r = recipeById(state.editingId);
      if (!r || r.id === state.activeId) throw new Error('在产方禁改');
      r.name = name; r.u1 = u1; r.u2 = u2;
      log('ok', `配方已修改：${name}`, `u=(${u1}, ${u2})`);
      state.editingId = null;
    } else {
      if (state.recipes.length >= MAX_RECIPES) throw new Error(`最多 ${MAX_RECIPES} 方`);
      const r = { id: Date.now() + Math.floor(Math.random() * 1000), name, u1, u2 };
      state.recipes.push(r);
      if (state.selectedId == null) state.selectedId = r.id;
      log('ok', `配方已添加：${name}`, `u=(${u1}, ${u2})`);
    }
    els.rname.value = ''; els.ru1.value = ''; els.ru2.value = '';
    renderRecipes(); save(); refreshView();
  } catch (err) { log('err', '配方操作被拒收', err.message); }
}
function beginEdit(id) {
  const r = recipeById(id);
  if (!r || r.id === state.activeId) { log('err', '拒收', '在产方禁改'); return; }
  state.editingId = id;
  els.rname.value = r.name; els.ru1.value = r.u1; els.ru2.value = r.u2;
  renderRecipes();
}
function deleteRecipe(id) {
  const r = recipeById(id);
  if (!r) return;
  if (id === state.activeId) { log('err', '拒收', '在产方禁删'); return; }
  state.recipes = state.recipes.filter(x => x.id !== id);
  if (state.selectedId === id) state.selectedId = state.recipes[0]?.id ?? null;
  if (state.editingId === id) { state.editingId = null; els.rname.value = ''; els.ru1.value = ''; els.ru2.value = ''; }
  log('ok', `配方已删除：${r.name}`);
  renderRecipes(); save(); refreshView();
}

// ---------- parameter validation ----------
function readParams() {
  const Wmax = Number(els.wmax.value), eps = Number(els.eps.value);
  if (!Number.isFinite(Wmax) || Wmax <= 0) throw new Error('Wmax 必须 > 0');
  if (!Number.isFinite(eps) || eps <= 0) throw new Error('ε 必须 > 0');
  return { Wmax, eps };
}

// ---------- operations ----------
async function doPreflush() {
  if (busy) return;
  let T;
  try {
    readParams();
    T = Number(els.flushT.value);
    if (!Number.isFinite(T) || !(T > 0 && T <= 5)) throw new Error('预冲 τ 必须 ∈ (0,5]');
  } catch (err) { log('err', '预冲被拒收（坏参）', err.message); return; }
  const t0 = performance.now();
  setBusy(true);
  try {
    const r = await rpc({ type: 'preflush', n: state.grid, T, dt: DT, c0: Array.from(state.field) });
    if (r.cgFail) throw new Error('求解器未收敛');
    const newW = state.W + r.W;
    if (newW > state.Wmax) {
      log('err', `预冲被拒收：罐满`, `ΔW=${r.W.toFixed(3)} 将致 W=${newW.toFixed(3)} > Wmax=${state.Wmax}，原态保留`);
      return;
    }
    state.field = Float64Array.from(r.c); state.W = newW;
    state.activeId = null;
    log('ok', `预冲 ${T.toFixed(2)} 完成（脱产留场）`,
      `ΔW=${r.W.toFixed(3)}，W=${state.W.toFixed(3)}，守恒误差=${r.massErr.toExponential(1)}，耗时=${(performance.now() - t0).toFixed(0)}ms`);
    save(); renderRecipes(); await refreshView();
  } catch (err) {
    log('err', '预冲失败', err.message);
  } finally { setBusy(false); }
}

async function doChangeover() {
  if (busy) return;
  let eps, target;
  try {
    ({ eps } = readParams());
    target = recipeById(Number(els.target.value));
    if (!target) throw new Error('请先选择换产目标配方');
  } catch (err) { log('err', '换产被拒收（坏参）', err.message); return; }
  const t0 = performance.now();
  setBusy(true);
  try {
    const r = await rpc({
      type: 'changeover', n: state.grid, c0: Array.from(state.field),
      u1: target.u1, u2: target.u2, eps, dt: DT
    });
    if (r.cgFail) throw new Error('求解器未收敛');
    if (!r.reached) {
      log('err', `换产被拒收：超 5 未达标`, `目标 ${target.name} (${target.u1},${target.u2})，ε=${eps}，5 内 max|c−c_eq|=${r.norm.max.toFixed(4)}，原态保留`);
      return;
    }
    const newW = state.W + r.W;
    if (newW > state.Wmax) {
      log('err', `换产被拒收：罐满`, `ΔW=${r.W.toFixed(3)} 将致 W=${newW.toFixed(3)} > Wmax=${state.Wmax}，原态保留`);
      return;
    }
    state.field = Float64Array.from(r.c); state.W = newW; state.activeId = target.id;
    log('ok', `换产合格：${target.name}`,
      `τ*=${r.tau.toFixed(3)}，ΔW=${r.W.toFixed(3)}，W=${state.W.toFixed(3)}，max|c−c_eq|=${r.norm.max.toExponential(1)}，守恒误差=${r.massErr.toExponential(1)}，耗时=${(performance.now() - t0).toFixed(0)}ms`);
    save(); renderRecipes(); await refreshView();
  } catch (err) {
    log('err', '换产失败', err.message);
  } finally { setBusy(false); }
}

function doClearW() {
  if (busy) return;
  const old = state.W; state.W = 0;
  log('ok', '罐已清空', `清 W：${old.toFixed(3)} → 0（浓度场保留）`);
  save(); refreshView();
}
function doReset() {
  if (busy) return;
  state.field = new Float64Array(state.grid * state.grid);
  state.W = 0; state.activeId = null;
  log('warn', '工况复位', 'c=0、W=0；配方与参数保留');
  save(); renderRecipes(); refreshView();
}
async function onGridChange() {
  if (busy) return;
  const n = Number(els.grid.value);
  if (n === state.grid) return;
  state.grid = n; state.fieldN = n;
  state.field = new Float64Array(n * n);
  state.activeId = null;
  log('warn', `网格切换为 ${n}×${n}`, '浓度场已重置为零（W、配方保留）');
  save(); renderRecipes(); await refreshView();
}

// ---------- rendering ----------
const off = document.createElement('canvas');
async function refreshView() {
  const n = state.grid;
  let display = state.field;
  if (state.view === 'target') {
    const t = recipeById(Number(els.target.value));
    if (t) { const e = await getEq(n, t.u1, t.u2); display = e.c; }
  }
  drawField(display, n);
  // stats
  const active = recipeById(state.activeId);
  const dia = await rpc({
    type: 'diagnostics', n, c: Array.from(state.field),
    u1: active ? active.u1 : 0, u2: active ? active.u2 : 0
  });
  els.stW.textContent = state.W.toFixed(3);
  els.stWmax.textContent = state.Wmax.toFixed(3);
  els.stMass.textContent = dia.mass.toFixed(3);
  els.stQin.textContent = dia.qin.toFixed(3);
  els.stQout.textContent = dia.qout.toFixed(3);
  els.stCurrent.textContent = active ? `${active.name} (${active.u1},${active.u2})` : '无（空腔/脱产）';
  if (active) {
    const e = await getEq(n, active.u1, active.u2);
    const nm = Solver.fieldNorms({ n, h: 1 / n, N: n * n }, state.field, e.c);
    els.stNorm.textContent = nm.max.toFixed(4);
    els.stMassErr.textContent = e.balance.toExponential(1);
  } else {
    els.stNorm.textContent = '—';
    els.stMassErr.textContent = '—';
  }
}
function drawField(c, n) {
  off.width = n; off.height = n;
  const octx = off.getContext('2d');
  const img = octx.createImageData(n, n);
  let mn = Infinity, mx = -Infinity;
  for (let k = 0; k < c.length; k++) { if (c[k] < mn) mn = c[k]; if (c[k] > mx) mx = c[k]; }
  const span = mx - mn || 1;
  for (let k = 0; k < c.length; k++) {
    const idx = Math.min(255, Math.max(0, Math.round((c[k] - mn) / span * 255)));
    img.data[k * 4] = LUT[idx * 3];
    img.data[k * 4 + 1] = LUT[idx * 3 + 1];
    img.data[k * 4 + 2] = LUT[idx * 3 + 2]; img.data[k * 4 + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const ctx = els.canvas.getContext('2d');
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off, 0, 0, els.canvas.width, els.canvas.height);
  drawCoreOutline(ctx, n);
  drawColorbar(mn, mx);
}
function drawCoreOutline(ctx, n) {
  const s = els.canvas.width / n;
  ctx.strokeStyle = 'rgba(255,255,255,.85)';
  ctx.lineWidth = 2;
  ctx.setLineDash([7, 5]);
  ctx.strokeRect(n / 4 * s, n / 4 * s, n / 2 * s, n / 2 * s);
  ctx.setLineDash([]);
  ctx.fillStyle = 'rgba(255,255,255,.9)';
  ctx.font = '13px monospace';
  ctx.fillText('芯区 [1/4,3/4]² D=0.04', n / 4 * s + 6, n / 4 * s - 6);
  ctx.fillStyle = 'rgba(255,255,255,.75)';
  ctx.font = '12px monospace';
  ctx.fillText('x=0 进料', 6, 16);
  ctx.fillText('x=1 出料→罐', els.canvas.width - 108, els.canvas.height - 10);
}
function drawColorbar(mn, mx) {
  const w = els.colorbar.width, h = els.colorbar.height;
  const ctx = els.colorbar.getContext('2d');
  const img = ctx.createImageData(w, 1);
  for (let i = 0; i < w; i++) {
    img.data[i * 4] = LUT[Math.round(i / (w - 1) * 255) * 3];
    img.data[i * 4 + 1] = LUT[Math.round(i / (w - 1) * 255) * 3 + 1];
    img.data[i * 4 + 2] = LUT[Math.round(i / (w - 1) * 255) * 3 + 2];
    img.data[i * 4 + 3] = 255;
  }
  const off2 = document.createElement('canvas'); off2.width = w; off2.height = 1;
  off2.getContext('2d').putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off2, 0, 0, w, h);
  els.cbrange.textContent = `${mn.toFixed(2)} ~ ${mx.toFixed(2)}`;
}

// ---------- wire up ----------
function bind() {
  els.addBtn.onclick = addOrSaveRecipe;
  els.flushBtn.onclick = doPreflush;
  els.changeBtn.onclick = doChangeover;
  els.clearWBtn.onclick = doClearW;
  els.resetBtn.onclick = doReset;
  els.grid.onchange = onGridChange;
  els.target.onchange = () => { state.selectedId = Number(els.target.value); renderRecipes(); save(); refreshView(); };
  els.view.onchange = () => { state.view = els.view.value; save(); refreshView(); };
  els.wmax.onchange = () => {
    try { const { Wmax } = readParams(); state.Wmax = Wmax; log('ok', `Wmax 更新为 ${Wmax}`); save(); refreshView(); }
    catch (err) { log('err', 'Wmax 坏参拒收', err.message); els.wmax.value = state.Wmax; }
  };
  els.eps.onchange = () => {
    try { const { eps } = readParams(); state.eps = eps; log('ok', `ε 更新为 ${eps}`); save(); }
    catch (err) { log('err', 'ε 坏参拒收', err.message); els.eps.value = state.eps; }
  };
}

async function init() {
  load();
  els.wmax.value = state.Wmax; els.eps.value = state.eps;
  els.grid.value = String(state.grid); els.view.value = state.view;
  if (!state.field || state.field.length !== state.grid * state.grid) {
    state.field = new Float64Array(state.grid * state.grid);
  }
  bind();
  renderRecipes();
  renderLog();
  await refreshView();
  log('ok', '系统就绪', `网格 ${state.grid}×${state.grid}，dt=${DT}，状态已从本地存储恢复`);
}
init();
