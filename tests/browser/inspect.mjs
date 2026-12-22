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

  await click('#inspect-pairs');
  await shown('#pair-evidence');
  assert.equal(await el('#target-name').innerText(), firstHit);
  await el('#query-site').fill('404');
  await el('#query-site').press('Enter');
  await contains('#a-val', 'T404');
  const originalPartner = await el('#b-val').textContent();
  await el('#track-a').hover({position:{x:5, y:12}});
  await contains('#pin-state', 'Preview');
  await el('#pair-site').hover();
  await contains('#a-val', 'T404');
  for (const chain of ['#chain-a', '#chain-b']) {
    await click(chain);
    assert.equal(await el(chain).getAttribute('aria-pressed'), 'false');
    await click(chain);
  }
  await click('#next-hit');
  await shown('#pair-evidence');
  await contains('#a-val', 'T404');
  assert.notEqual(await el('#target-name').innerText(), firstHit);
  await click('#prev-hit');
  await shown('#pair-evidence');
  await contains('#a-val', 'T404');
  assert.equal(await el('#b-val').textContent(), originalPartner);
  assert.equal(new URL(page.url()).hash, '#Q99ZW2/pair/' + firstHit + '/404');

  // Use a short protein for the explicit all-neighbor check.
  await el('#search').fill('A0A420E610');
  await el('#search').press('Enter');
  await contains('#open-record .identity', 'A0A420E610');
  await click('#inspect-pairs');
  await shown('#pair-evidence');
  await el('#query-site').fill('42');
  await el('#query-site').press('Enter');
  if (await el('#check-all').isVisible()) await click('#check-all');
  await contains('#site-tip', 'full-chain fits.');
  await click('#browse-hits');
  await shown('#partner-filter');
  const allRows = await el('#hit-list button').count();
  if (await el('#only-partners').isEnabled()) {
    await el('#only-partners').check();
    assert.equal(await el('#hit-list .no-partner').count(), 0);
    assert.ok(await el('#hit-list button').count() <= allRows);
  }
  await click('#close-hits');
  await click('#fit-details summary');
  if (await el('#switch-method').isVisible()) {
    await click('#switch-method');
    await contains('#site-tip', 'stored 0p alignments.');
    await click('#switch-method');
    await contains('#site-tip', 'full-chain fits.');
  }
  await click('#pair-back');

  // Scrolling looks around without changing the pin. Arrow keys move the pin.
  await el('#search').fill('Q99ZW2');
  await el('#search').press('Enter');
  await contains('#open-record .identity', 'Q99ZW2');
  await click('#inspect-family');
  await shown('#family-seqs');
  await el('#residue-search').fill('T404');
  await el('#residue-search').press('Enter');
  await contains('#family-site', 'T404');
  const scroll = el('#family-scroll');
  const originalLeft = await scroll.evaluate(s => s.scrollLeft);
  assert.ok(originalLeft > 0);
  const labelLeft = (await el('#family-rail').boundingBox()).x;
  await scroll.evaluate(s => { s.scrollLeft += 420; });
  assert.ok(Math.abs((await el('#family-rail').boundingBox()).x - labelLeft) < 1);
  assert.equal(await el('#family-site').textContent(), 'T404');
  await click('#family-site');
  await el('#family-seqs').press('ArrowRight');
  assert.match(page.url(), /\/405$/);
  await el('#family-seqs').press('ArrowLeft');
  await click('[data-analysis="profile"]');
  await shown('#family-extra .phylo-hero');
  await page.keyboard.press('Escape');
  assert.equal(await el('#family-extra').isVisible(), false);
  assert.match(page.url(), /\/404$/);
  await click('#back-match');
  await shown('#pair-evidence');
  await contains('#a-val', 'T404');
  assert.deepEqual(errors, []);
  console.log('Atlas inspection checks passed');
} finally {
  await browser.close();
}
