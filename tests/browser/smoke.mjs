import { chromium } from 'playwright';
const URL = process.argv[2], OUT = process.argv[3];
const browser = await chromium.launch({ args: process.env.GPU ? ['--use-angle=vulkan', '--enable-features=Vulkan', '--ignore-gpu-blocklist', '--enable-gpu'] : ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] });
const page = await browser.newPage({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 1 });
const errs = [];
page.on('console', (m) => { if (m.type() === 'error' || m.type() === 'warning') errs.push(m.type() + ': ' + m.text()); });
page.on('pageerror', (e) => errs.push('pageerror: ' + e.message));
const t0 = Date.now();
await page.goto(URL, { waitUntil: 'domcontentloaded' });
await page.waitForFunction(() => /all 2,026,453 proteins loaded|2,026,453 \/ 2,026,453/.test(document.getElementById('status').textContent), null, { timeout: 240000 });
console.log('full load ms', Date.now() - t0, '|', await page.textContent('#status'));
const info = await page.evaluate(() => { const g = document.getElementById('gl').getContext('webgl2'); return { ext: !!g.getExtension('EXT_color_buffer_float'), renderer: g.getParameter(g.RENDERER) }; });
console.log('gl', JSON.stringify(info));
await page.waitForTimeout(1500);
await page.screenshot({ path: `${OUT}/01_sphere_dark.png` });
// pixel stats from the GL canvas (readPixels after a forced draw is unreliable; use screenshot luminance via canvas2d)
await page.keyboard.press('2'); await page.waitForTimeout(2600);
await page.screenshot({ path: `${OUT}/02_u23_dark.png` });
await page.keyboard.press('3'); await page.waitForTimeout(2600);
await page.screenshot({ path: `${OUT}/03_u45_dark.png` });
await page.keyboard.press('1'); await page.waitForTimeout(2600);
// select a hub via search
await page.fill('#search', 'D2V409'); await page.waitForTimeout(600); await page.keyboard.press('Enter');
await page.waitForSelector('#detail:not(.hidden)', { timeout: 30000 });
await page.waitForTimeout(2500);
await page.screenshot({ path: `${OUT}/04_selected_arcs.png` });
console.log('detail rows', await page.locator('.nbtab tbody tr').count());
// hover tooltip
await page.mouse.move(720, 450); await page.waitForTimeout(800);
console.log('tooltip visible', await page.isVisible('#tooltip'));
// superpose with first neighbour
await page.locator('.nbtab .sp').first().click();
await page.waitForFunction(() => /TM/.test(document.getElementById('viewer-stats').textContent), null, { timeout: 60000 });
await page.waitForTimeout(800);
console.log('superpose stats:', (await page.textContent('#viewer-stats')).slice(0, 160));
await page.screenshot({ path: `${OUT}/05_superpose.png` });
await page.locator('#viewer-color button[data-c="dist"]').click(); await page.waitForTimeout(500);
await page.screenshot({ path: `${OUT}/06_superpose_dist.png` });
await page.click('#viewer-close');
// single structure
await page.click('#btn-struct');
await page.waitForFunction(() => /pLDDT/.test(document.getElementById('viewer-stats').textContent), null, { timeout: 60000 });
await page.waitForTimeout(600);
await page.screenshot({ path: `${OUT}/07_structure.png` });
await page.click('#viewer-close');
// filters, colour modes, spotlight, light theme
await page.locator('#color-modes button[data-mode="1"]').click();
await page.locator('.cl').nth(4).click(); await page.waitForTimeout(1500);
await page.screenshot({ path: `${OUT}/08_length_spotlight.png` });
await page.keyboard.press('Escape');
await page.locator('.cl').nth(4).click();
await page.locator('#color-modes button[data-mode="0"]').click();
await page.keyboard.press('t'); await page.keyboard.press('f'); await page.waitForTimeout(1200);
await page.screenshot({ path: `${OUT}/09_light_drawer_closed.png` });
// zoom in to trigger hub labels
await page.keyboard.press('t');
for (let i = 0; i < 8; i++) { await page.mouse.wheel(0, -300); await page.waitForTimeout(60); }
await page.waitForTimeout(2000);
await page.screenshot({ path: `${OUT}/10_zoom_hubs.png` });
const fps = await page.evaluate(() => document.getElementById('status').textContent);
console.log('status', fps);
console.log('ERRORS', errs.length ? errs.join('\n') : 'none');
await browser.close();
