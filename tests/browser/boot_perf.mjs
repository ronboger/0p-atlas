// Cold vs warm boot of the atlas: wire bytes per point buffer, first paint, full swap, worker decode,
// WebGL redraws while hovering, lazy view switch, structure viewer refinement, console errors.
import { chromium } from 'playwright';
const [URL, OUT] = [process.argv[2], process.argv[3]];
// persistent profile = real on-disk HTTP cache (the default incognito context caps cache entries at ~10 MB)
import fs from 'fs';
const PROFILE = new globalThis.URL('./profile_boot_perf', import.meta.url).pathname;
fs.rmSync(PROFILE, { recursive: true, force: true });
const ctx = await chromium.launchPersistentContext(PROFILE, { headless: true, viewport: { width: 1600, height: 1000 },
  args: ['--use-angle=vulkan', '--enable-features=Vulkan', '--ignore-gpu-blocklist', '--enable-gpu'] });
const browser = { close: async () => { await ctx.close(); fs.rmSync(PROFILE, { recursive: true, force: true }); } };
await ctx.addInitScript(() => {
  window.__lt = []; window.__ft = []; let last = 0;
  try { new PerformanceObserver((l) => { for (const e of l.getEntries()) window.__lt.push([Math.round(e.startTime), Math.round(e.duration)]); }).observe({ type: 'longtask', buffered: true }); } catch (e) { /* */ }
  const f = (now) => { if (last) window.__ft.push(now - last); last = now; requestAnimationFrame(f); };
  requestAnimationFrame(f);
});
const page = await ctx.newPage();
const errs = [];
page.on('console', (m) => { if (m.type() === 'error' || m.type() === 'warning') errs.push(m.type() + ': ' + m.text()); });
page.on('pageerror', (e) => errs.push('pageerror: ' + e.message));
const cdp = await ctx.newCDPSession(page);
await cdp.send('Network.enable');
const net = new Map();
cdp.on('Network.responseReceived', (e) => { net.set(e.requestId, { url: e.response.url, status: e.response.status, enc: e.response.headers['content-encoding'] || e.response.headers['Content-Encoding'] || '', cache: e.response.fromDiskCache ? 'disk' : (e.response.fromMemoryCache ? 'mem' : '') }); });
cdp.on('Network.requestServedFromCache', (e) => { const r = net.get(e.requestId); if (r) r.cache = r.cache || 'cache'; });
cdp.on('Network.loadingFinished', (e) => { const r = net.get(e.requestId); if (r) r.wire = e.encodedDataLength; });
// dedicated-worker requests are reported on the worker target
const wire = [];
page.on('response', async (r) => { if (/\/api\/points|\/static|\/api\/stats|\/$/.test(r.url())) { try { const s = await r.request().sizes(); wire.push({ url: r.url().replace(URL, '/'), status: r.status(), enc: (await r.allHeaders())['content-encoding'] || '', wire: s.responseBodySize + s.responseHeadersSize, body: s.responseBodySize, fromCache: r.fromServiceWorker() }); } catch (e) { wire.push({ url: r.url(), err: String(e) }); } } });
const loaded = () => page.waitForFunction(() => window.__atlas && window.__atlas.isFull, null, { timeout: 180000 });

async function boot(label) {
  wire.length = 0; net.clear();
  const t0 = Date.now();
  await page.goto(URL, { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__atlas && window.__atlas.n > 0, null, { timeout: 60000 });
  const tFirst = Date.now() - t0;
  await loaded();
  const tFull = Date.now() - t0;
  await page.waitForTimeout(300);
  const timing = await page.evaluate(() => ({ ...window.__atlas.timing, n: window.__atlas.n, sig: window.__atlas.sig }));
  const jank = await page.evaluate(() => { const ft = window.__ft.slice(5).sort((a, b) => a - b);
    return { lt: window.__lt, frames: ft.length, p50: ft[ft.length >> 1], p99: ft[Math.floor(ft.length * 0.99)], max: ft[ft.length - 1] }; });
  console.log(`\n== ${label}: first points on GPU ${tFirst} ms (app timing ${timing.preview.toFixed(0)} ms), all 2,026,453 ${tFull} ms`);
  console.log(`   stats ${timing.stats?.toFixed(0)} ms | preview decode ${timing.previewDecode.toFixed(2)} ms (main) | full decode ${timing.fullDecode.toFixed(1)} ms (worker) | sliced GPU upload wall ${timing.fullUploadWall.toFixed(1)} ms`);
  console.log(`   full_v2 resource timing (worker): ${JSON.stringify(timing.fullTransfer)}`);
  console.log(`   main-thread long tasks (>50 ms) since navigation: ${JSON.stringify(jank.lt)} | rAF frame ms p50 ${jank.p50?.toFixed(1)} p99 ${jank.p99?.toFixed(1)} max ${jank.max?.toFixed(1)} over ${jank.frames} frames`);
  return { tFirst, tFull, timing };
}
function dumpWire(label) {
  const rows = [...net.values()].filter((r) => /api\/points|static|api\/stats|8097\/$/.test(r.url));
  console.log(`   [${label}] network (CDP page target):`);
  for (const r of rows) console.log(`     ${String(r.status).padEnd(4)} ${String(r.wire ?? '?').padStart(10)} B  ${(r.enc || 'identity').padEnd(8)} ${r.cache.padEnd(5)} ${r.url.replace(/^https?:\/\/[^/]+/, '')}`);
  console.log(`   [${label}] playwright responses (incl. worker):`);
  for (const r of wire) console.log(`     ${String(r.status).padEnd(4)} body ${String(r.body).padStart(10)} B  ${(r.enc || 'identity').padEnd(8)} ${r.url}`);
}

const cold = await boot('COLD (empty HTTP cache)');
await page.waitForTimeout(500);
dumpWire('cold');
// --- hover over the starfield: must not trigger the 2M-point WebGL pass
await page.waitForTimeout(3500);                     // let view prefetch (2 s + idle) settle
const g0 = await page.evaluate(() => ({ gl: window.__atlas.glFrames, ov: window.__atlas.ovFrames }));
for (let i = 0; i < 60; i++) { await page.mouse.move(500 + i * 9, 400 + (i % 7) * 13); await page.waitForTimeout(30); }
await page.waitForTimeout(400);
const g1 = await page.evaluate(() => ({ gl: window.__atlas.glFrames, ov: window.__atlas.ovFrames, tip: !document.getElementById('tooltip').classList.contains('hidden') }));
console.log(`\nhover 60 moves: WebGL passes +${g1.gl - g0.gl}, overlay redraws +${g1.ov - g0.ov}, tooltip visible ${g1.tip}`);
// idle: nothing should redraw
const i0 = await page.evaluate(() => ({ gl: window.__atlas.glFrames, ov: window.__atlas.ovFrames }));
await page.mouse.move(5, 995); await page.waitForTimeout(1000);
const i1 = await page.evaluate(() => ({ gl: window.__atlas.glFrames, ov: window.__atlas.ovFrames }));
console.log(`idle 1 s: WebGL passes +${i1.gl - i0.gl}, overlay redraws +${i1.ov - i0.ov}`);
// --- view switches (prefetched by now?) + frame times during the morph
const pre = await page.evaluate(() => [1, 2].map((v) => !document.querySelector(`#views button[data-view="${v}"]`).classList.contains('pending')));
const sw = await page.evaluate(() => new Promise((res) => {
  const t0 = performance.now(); const S = window.__atlas;
  window.dispatchEvent(new KeyboardEvent('keydown', { key: '2' }));
  const ft = []; let last = performance.now();
  const f = (now) => { ft.push(now - last); last = now; if (S.toView === 1 && S.morphT >= 1) { ft.sort((a, b) => a - b); res({ ms: performance.now() - t0, med: ft[ft.length >> 1], p95: ft[Math.floor(ft.length * 0.95)] }); } else requestAnimationFrame(f); };
  requestAnimationFrame(f);
}));
console.log(`view switch -> u2-u3 complete in ${sw.ms.toFixed(0)} ms (morph 1400 ms); frame median ${sw.med.toFixed(1)} ms p95 ${sw.p95.toFixed(1)} ms`);
await page.screenshot({ path: `${OUT}/v2_u23.png` });
await page.keyboard.press('3'); await page.waitForTimeout(2000);
await page.screenshot({ path: `${OUT}/v2_u45.png` });
await page.keyboard.press('1'); await page.waitForTimeout(2000);
await page.screenshot({ path: `${OUT}/v2_sphere.png` });
// --- selection + structure viewer (binary CA first, PDB-exact pLDDT later)
await page.fill('#search', 'D2V409'); await page.waitForTimeout(500); await page.keyboard.press('Enter');
await page.waitForSelector('#detail:not(.hidden)', { timeout: 30000 });
await page.waitForTimeout(1500);
console.log('detail rows', await page.locator('.nbtab tbody tr').count(), '| TM col', await page.locator('.nbtab th').allTextContents());
await page.screenshot({ path: `${OUT}/v2_selected.png` });
const tS = Date.now();
await page.click('#btn-struct');
await page.waitForFunction(() => /pLDDT/.test(document.getElementById('viewer-stats').textContent), null, { timeout: 60000 });
console.log(`structure shown in ${Date.now() - tS} ms: ${(await page.textContent('#viewer-stats')).slice(0, 90)}`);
await page.waitForTimeout(2500);
console.log(`  after refine: ${(await page.textContent('#viewer-stats')).slice(0, 90)} | title: ${(await page.textContent('#viewer-title')).slice(0, 60)}`);
await page.screenshot({ path: `${OUT}/v2_structure.png` });
await page.click('#viewer-close');
const tP = Date.now();
await page.locator('.nbtab .sp').nth(2).click();
await page.waitForFunction(() => /aligned/.test(document.getElementById('viewer-stats').textContent), null, { timeout: 60000 });
console.log(`superpose shown in ${Date.now() - tP} ms: ${(await page.textContent('#viewer-stats')).slice(0, 120)}`);
await page.waitForTimeout(1500);
await page.screenshot({ path: `${OUT}/v2_superpose.png` });
await page.click('#viewer-close');
await page.keyboard.press('t'); await page.waitForTimeout(800);
await page.screenshot({ path: `${OUT}/v2_light.png` });
await page.keyboard.press('t');
// --- warm reload: immutable cache hits
const warm = await boot('WARM reload (same browser cache)');
await page.waitForTimeout(500);
dumpWire('warm');
console.log('\nconsole errors/warnings:', errs.length ? errs : 'none');
await browser.close();
