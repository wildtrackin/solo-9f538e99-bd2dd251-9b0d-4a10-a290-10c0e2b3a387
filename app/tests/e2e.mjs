// Browser end-to-end test (optional; needs PLAYWRIGHT_CORE + headless chromium).
// Outputs go to a private temp dir which is cleaned up on success.
// Env:
//   PLAYWRIGHT_CORE  path to playwright-core module entry
//   CHROME_BIN       headless_shell/chrome executable
//   LD_LIBRARY_PATH  must include the extracted chromium libs
'use strict';
import { spawn } from 'node:child_process';
import { mkdtempSync, rmSync, existsSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const appRoot = join(here, '..');
const pwPath = process.env.PLAYWRIGHT_CORE || '/tmp/pw-check/node_modules/playwright-core/index.js';
const chromeBin = process.env.CHROME_BIN ||
  `${process.env.HOME}/.cache/ms-playwright/chromium_headless_shell-1148/chrome-linux/headless_shell`;
if (!existsSync(pwPath)) { console.error('skip: playwright-core not found (set PLAYWRIGHT_CORE)'); process.exit(0); }
if (!existsSync(chromeBin)) { console.error('skip: chrome binary not found (set CHROME_BIN)'); process.exit(0); }

const pwModule = await import(pwPath);
const { chromium } = pwModule.default || pwModule;
const out = mkdtempSync(join(tmpdir(), 'solo-check-'));
const port = 8123;
const server = spawn(process.execPath, [join(appRoot, 'web', 'server.js')], {
  cwd: appRoot, env: { ...process.env, PORT: String(port) }, stdio: 'ignore'
});
await new Promise(r => setTimeout(r, 700));

let failures = 0;
const ok = (name, cond, extra = '') => {
  console.log(`${cond ? '  PASS' : 'FAIL'}  ${name}${extra ? '  ' + extra : ''}`);
  if (!cond) failures++;
};
const sleep = (ms) => new Promise(r => setTimeout(r, ms));

let browser;
try {
  browser = await chromium.launch({
    executablePath: chromeBin, headless: true,
    args: ['--no-sandbox', '--disable-dev-shm-usage']
  });
  const page = await browser.newPage({ viewport: { width: 1500, height: 1100 } });
  page.on('pageerror', e => { console.log('  pageerror:', e.message); failures++; });
  page.on('console', m => { if (m.type() === 'error') console.log('  console.error:', m.text()); });

  // wait for a log entry of a given kind containing text; returns its full entry text
  const waitLog = (kind, text, timeout = 20000) =>
    page.locator(`#log-box .log-entry:has(.log-${kind})`).filter({ hasText: text })
      .first().waitFor({ timeout }).then(() =>
      page.locator(`#log-box .log-entry:has(.log-${kind})`).filter({ hasText: text })
        .first().textContent());
  const detailOf = async (kind, text) =>
    page.locator(`#log-box .log-entry:has(.log-${kind})`).filter({ hasText: text })
      .first().locator('.log-detail').textContent();

  await page.goto(`http://127.0.0.1:${port}/`, { waitUntil: 'networkidle' });
  await page.evaluate(() => localStorage.clear());
  await page.reload({ waitUntil: 'networkidle' });
  await sleep(300);
  ok('page title', (await page.title()).includes('多孔芯腔'));
  ok('canvas rendered', await page.locator('#field-canvas').evaluate(el => el.width === 560));
  await page.screenshot({ path: join(out, '01-initial.png') });

  // parameters: bad values rejected
  await page.fill('#in-eps', '0');
  await page.dispatchEvent('#in-eps', 'change');
  await waitLog('err', 'ε');
  ok('eps=0 rejected', true);
  await page.fill('#in-eps', '0.05');
  await page.dispatchEvent('#in-eps', 'change');

  // recipes: add A=(8,6), B=(1,2)
  async function addRecipe(name, u1, u2) {
    await page.fill('#in-rname', name);
    await page.fill('#in-ru1', String(u1));
    await page.fill('#in-ru2', String(u2));
    await page.click('#btn-add-recipe');
  }
  await addRecipe('A料', 8, 6);
  await addRecipe('B料', 1, 2);
  ok('two recipes listed', await page.locator('#recipe-table tbody tr').count() === 2);

  // u out of range
  await addRecipe('坏', 11, 3);
  await waitLog('err', '拒收');
  ok('u=11 rejected', true);

  // 8-recipe cap: fill 6 more
  for (let i = 0; i < 6; i++) await addRecipe(`R${i}`, i, i + 0.5);
  ok('max 8 recipes', await page.locator('#recipe-table tbody tr').count() === 8);
  ok('add button disabled at cap', await page.locator('#btn-add-recipe').isDisabled());

  // S1: empty chamber cut to A=(8,6)
  await page.selectOption('#in-target', { label: 'A料 (8, 6)' });
  await page.click('#btn-change');
  await waitLog('ok', '换产合格：A料');
  const d1 = await detailOf('ok', '换产合格：A料');
  const tau1 = Number(d1.match(/τ\*=([\d.]+)/)[1]);
  const dW1 = Number(d1.match(/ΔW=([\d.]+)/)[1]);
  ok('S1 changeover accepted', true);
  ok('S1 tau* ~2.05', Math.abs(tau1 - 2.05) <= 0.03, `got ${tau1}`);
  ok('S1 dW ~5.37', Math.abs(dW1 - 5.37) <= 0.03, `got ${dW1}`);
  ok('W stat updated', Number((await page.locator('#st-w').textContent()).trim()) === Math.round(dW1 * 1000) / 1000);
  ok('active recipe marked', await page.locator('tr.active-row .tag.on').count() === 1);
  ok('active recipe edit disabled', await page.locator('tr.active-row [data-act=edit]').isDisabled());
  ok('active recipe delete disabled', await page.locator('tr.active-row [data-act=del]').isDisabled());
  await page.screenshot({ path: join(out, '02-after-s1.png') });

  // Wmax rejection (dry check, state preserved): cap below the pending S2 gain
  await page.fill('#in-wmax', '6');
  await page.dispatchEvent('#in-wmax', 'change');
  await page.selectOption('#in-target', { label: 'B料 (1, 2)' });
  const Wbefore = (await page.locator('#st-w').textContent()).trim();
  await page.click('#btn-change');
  await waitLog('err', '罐满');
  ok('Wmax rejection logged', true);
  ok('state preserved after reject', (await page.locator('#st-w').textContent()).trim() === Wbefore);
  ok('active recipe unchanged', await page.locator('tr.active-row').count() === 1 &&
    (await page.locator('tr.active-row td').nth(1).textContent()) === 'A料');

  // restore Wmax; follow the spec sequence: pre-flush 1.2 (still at eq(8,6))
  await page.fill('#in-wmax', '10');
  await page.dispatchEvent('#in-wmax', 'change');
  await page.fill('#in-flush', '6');
  await page.click('#btn-flush');
  await waitLog('err', '预冲被拒收');
  ok('flush T=6 rejected', true);
  await page.fill('#in-flush', '1.2');
  const massBefore = (await page.locator('#st-mass').textContent()).trim();
  await page.click('#btn-flush');
  await waitLog('ok', '预冲');
  const pf = await detailOf('ok', '预冲');
  const pfW = Number(pf.match(/ΔW=([\d.]+)/)[1]);
  ok('preflush dW ~1.24 from eq(8,6)', Math.abs(pfW - 1.24) <= 0.03, `got ${pfW}`);
  ok('preflush keeps field (mass > 0)', Number((await page.locator('#st-mass').textContent()).trim()) > 0);
  ok('mass changed vs before', (await page.locator('#st-mass').textContent()).trim() !== massBefore);
  ok('active cleared after flush', await page.locator('tr.active-row').count() === 0);

  // then cut to B=(1,2): spec gives tau*=1.32, dW=0.69
  await page.selectOption('#in-target', { label: 'B料 (1, 2)' });
  await page.click('#btn-change');
  await waitLog('ok', '换产合格：B料');
  const d2 = await detailOf('ok', '换产合格：B料');
  const tau2 = Number(d2.match(/τ\*=([\d.]+)/)[1]);
  const dW2 = Number(d2.match(/ΔW=([\d.]+)/)[1]);
  ok('S3 tau* ~1.32', Math.abs(tau2 - 1.32) <= 0.03, `got ${tau2}`);
  ok('S3 dW ~0.69', Math.abs(dW2 - 0.69) <= 0.03, `got ${dW2}`);
  const totalW = Number((await page.locator('#st-w').textContent()).trim());
  ok('cumulative W ~7.30', Math.abs(totalW - 7.30) <= 0.03, `got ${totalW}`);

  // >5 rejection: unattainable eps
  await page.fill('#in-eps', '0.000000001');
  await page.dispatchEvent('#in-eps', 'change');
  await page.selectOption('#in-target', { label: 'A料 (8, 6)' });
  await page.click('#btn-change');
  await waitLog('err', '超 5');
  ok('eps=1e-9 -> over-5 rejection', true);
  await page.fill('#in-eps', '0.05');
  await page.dispatchEvent('#in-eps', 'change');

  // clear W keeps field
  const massKept = (await page.locator('#st-mass').textContent()).trim();
  await page.click('#btn-clear-w');
  await waitLog('ok', '罐已清空');
  ok('clear W -> W=0', (await page.locator('#st-w').textContent()).trim() === '0.000');
  ok('clear W keeps c', (await page.locator('#st-mass').textContent()).trim() === massKept);

  // persistence across reload
  await page.reload({ waitUntil: 'networkidle' });
  await sleep(300);
  ok('recipes persisted', await page.locator('#recipe-table tbody tr').count() === 8);
  ok('W persisted as 0', (await page.locator('#st-w').textContent()).trim() === '0.000');
  ok('field persisted (mass kept)', (await page.locator('#st-mass').textContent()).trim() === massKept);

  // reset
  await page.click('#btn-reset');
  await waitLog('warn', '工况复位');
  ok('reset W=0', (await page.locator('#st-w').textContent()).trim() === '0.000');
  ok('reset mass=0', (await page.locator('#st-mass').textContent()).trim() === '0.000');
  ok('recipes survive reset', await page.locator('#recipe-table tbody tr').count() === 8);
  await page.screenshot({ path: join(out, '03-final.png') });

  // target equilibrium view renders
  await page.selectOption('#in-view', 'target');
  await sleep(500);
  ok('target view switch works', (await page.locator('#colorbar-range').textContent()).includes('~'));

  await browser.close();
} catch (e) {
  failures++;
  console.log('FAIL  e2e exception:', e.message);
} finally {
  server.kill();
  if (browser) await browser.close().catch(() => {});
  if (failures) { console.log('artifacts kept at', out); }
  else rmSync(out, { recursive: true, force: true });
  console.log(`\nE2E RESULT: ${failures ? failures + ' failure(s)' : 'all passed'}`);
  process.exit(failures ? 1 : 0);
}
