// Run with node tests/browser/inspect.mjs http://localhost:8000 against a running Atlas.
import assert from 'node:assert/strict';
import { chromium } from 'playwright';

const base = process.argv[2];
assert(base, 'Supply the Atlas URL');
const browser = await chromium.launch({ args: ['--use-gl=angle', '--use-angle=swiftshader',
  '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] });
const page = await browser.newPage({ viewport: { width: 1360, height: 800 }, reducedMotion: 'reduce' });
page.setDefaultTimeout(60000);
const errors = [];
page.on('pageerror', e => errors.push(e.message));
const el = selector => page.locator(selector);
const click = selector => el(selector).click();
const shown = selector => el(selector).waitFor({state: 'visible'});
const contains = (selector, value) => page.waitForFunction(([s, v]) =>
  document.querySelector(s)?.textContent.includes(v), [selector, value]);

try {
  await page.goto(base, {waitUntil:'domcontentloaded'});
  await contains('#hud-count', 'proteins');
  assert.deepEqual(await el('#views button').allTextContents(), ['Fold Map', 'Phylogeny & MSAs']);
  await click('#map-info');
  await shown('#map-guide[open]');
  await page.keyboard.press('Escape');
  await shown('#map-examples');
  await click('#search');
  await shown('#search-results .ex-item:first-of-type');
  await el('#search').fill('Q99ZW2');
  await el('#search').press('Enter'); // Before the debounce has fired.
  await contains('#protein-subtitle', 'Q99ZW2');
  await click('#toggle-arcs');
  assert.equal(await el('#toggle-arcs').getAttribute('aria-pressed'), 'true');
  await click('#toggle-arcs');

  await shown('#small-model canvas');
  await page.waitForFunction(() => !document.querySelector('#model-message').textContent);
  await click('#open-record');
  await shown('#btn-struct');
  await click('#record-back');
  const firstHit = await el('#two-hits button:first-child b').innerText();
  await click('#all-hits');
  await el('#filter-hits').fill(firstHit);
  assert.equal(await el('#hit-list button').count(), 1);
  await el('#filter-hits').press('Escape');
  await shown('#protein-card');
  assert.equal(await el('#hit-picker').isVisible(), false);
  assert.deepEqual(errors, []);
  console.log('Atlas inspection checks passed');
} finally {
  await browser.close();
}
