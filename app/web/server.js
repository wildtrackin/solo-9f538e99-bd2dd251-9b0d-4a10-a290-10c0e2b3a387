// Minimal zero-dependency static server for the SPA.
// All assets are tiny (<~0.2 MiB total), so they are preloaded once at startup
// and served from cached buffers: no per-request allocation, stable RSS.
'use strict';
import { createServer } from 'node:http';
import { readFile, readdir } from 'node:fs/promises';
import { extname, join, normalize } from 'node:path';
import { fileURLToPath } from 'node:url';
import { dirname } from 'node:path';

const webRoot = dirname(fileURLToPath(import.meta.url));
const root = dirname(webRoot); // serve app/ so /solver and /web are both reachable
const port = Number(process.env.PORT || 8080);
const MIME = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.ico': 'image/x-icon'
};

async function preload(dir, cache) {
  const entries = await readdir(dir, { withFileTypes: true });
  for (const e of entries) {
    const full = join(dir, e.name);
    if (e.isDirectory()) await preload(full, cache);
    else cache.set(normalize(full), await readFile(full));
  }
}
const cache = new Map();
await preload(webRoot, cache);
await (async () => { // solver modules are imported by the browser, not node, but still served
  try { await preload(join(root, 'solver'), cache); } catch { /* optional */ }
})();

createServer((req, res) => {
  let p;
  try {
    p = decodeURIComponent(new URL(req.url, 'http://x').pathname);
    if (p === '/') p = '/web/index.html';
    const file = normalize(join(root, p));
    const data = cache.get(file);
    if (!data || !file.startsWith(root)) { res.writeHead(404); return res.end('404'); }
    res.writeHead(200, { 'Content-Type': MIME[extname(file)] || 'application/octet-stream' });
    res.end(data);
  } catch {
    res.writeHead(404, { 'Content-Type': 'text/plain; charset=utf-8' });
    res.end('404');
  }
}).listen(port, () => console.log(`changer UI on http://0.0.0.0:${port} (${cache.size} assets cached)`));
