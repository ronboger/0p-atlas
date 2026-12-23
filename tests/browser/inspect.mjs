// Run with node tests/browser/inspect.mjs http://localhost:8000 against a running Atlas.
import assert from 'node:assert/strict';
import { chromium } from 'playwright';

const base = process.argv[2];
assert(base, 'Supply the Atlas URL');
// Software rasterization of the full point cloud can stall the main thread on macOS.
const args = process.platform === 'darwin' ? ['--use-gl=angle','--use-angle=metal'] :
  ['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader','--ignore-gpu-blocklist'];
const browser = await chromium.launch({args});
const page = await browser.newPage({ viewport: { width: 1360, height: 800 }, reducedMotion: 'reduce' });
page.setDefaultTimeout(60000);
const errors = [];
page.on('pageerror', e => errors.push(e.message));
const el = selector => page.locator(selector);
const click = selector => el(selector).click();
const shown = selector => el(selector).waitFor({state: 'visible'});
const contains = (selector, value) => page.waitForFunction(([s, v]) =>
  document.querySelector(s)?.textContent.includes(v), [selector, value], { polling: 100 });

try {
  await page.goto(base, {waitUntil:'domcontentloaded'});
  await contains('#hud-count', 'proteins');
  assert.deepEqual(await el('#views button').allTextContents(), ['Fold Map', 'Phylogeny & MSAs']);
  // Drawer starts open on wide desktop; Escape closes it and reveals map-intro/map-info.
  assert.equal(await el('#drawer-toggle').getAttribute('aria-expanded'), 'true');
  await page.keyboard.press('Escape');
  await shown('#map-examples');
  await click('#map-info');
  await shown('#map-guide[open]');
  await click('#search');
  await shown('#search-results .ex-item:first-of-type');
  await el('#search').fill('Q99ZW2');
  await el('#search').press('Enter'); // Before the debounce has fired.
  await contains('#protein-subtitle', 'Q99ZW2');
  // Selecting a protein preserves an open drawer on desktop.
  assert.equal(await el('#drawer-toggle').getAttribute('aria-expanded'), 'true');
  assert.equal(await el('#toggle-arcs').getAttribute('aria-pressed'), 'true');
  await click('#toggle-arcs');
  assert.equal(await el('#toggle-arcs').getAttribute('aria-pressed'), 'false');
  await click('#toggle-arcs');
  assert.equal(await el('#toggle-arcs').getAttribute('aria-pressed'), 'true');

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
  assert.ok(await el('#pair-bands g').count()>0);
  await click('#sequence-toggle');
  await el('.pair-col.paired').first().waitFor({state:'visible'});
  await el('#sequence-scroll').press('Home');
  assert.ok(await el('.pair-col.marked').count());
  await click('#sequence-toggle');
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
  const response = page.waitForResponse(r => r.url().includes('/api/phylo/neighborhood/Q99ZW2'));
  await click('#inspect-family');
  const neighborhood = await (await response).json();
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
  // An interval uses reference coordinates, including on a gapped neighbor.
  const configured = !!await el('meta[name="atlas-workbench"]').count();
  const checkRangeLink = async (selector, range) => {
    const link = el(selector + ' a');
    assert.equal(await link.count(), Number(configured));
    if (configured) {
      const url = new URL(await link.evaluate(a => a.href));
      assert.deepEqual(Object.fromEntries(url.searchParams), {q:'Q99ZW2',panel:'regions',range});
    }
  };
  await el('#res-1-395').click({modifiers:['Shift']});
  await contains('#clear-interval', '396–404');
  assert.equal(await el('.ref .in-range').count(), 9);
  await checkRangeLink('#interval-link', '396-404');
  await page.keyboard.press('Escape');
  assert.equal(await el('#clear-interval').isVisible(), false);
  assert.equal(await el('#family-site').textContent(), 'T404');
  await el('#residue-search').fill('404-405');
  await el('#residue-search').press('Enter');
  await shown('#find-note');
  assert.equal(await el('#clear-interval').isVisible(), false);
  await el('#residue-search').fill('T404');
  await el('#residue-search').press('Enter');
  await click('[data-analysis="profile"]');
  await shown('#family-extra .phylo-hero');
  await page.keyboard.press('Escape');
  assert.equal(await el('#family-extra').isVisible(), false);
  assert.match(page.url(), /\/404$/);
  const sites = neighborhood.msa_tracks.invisible_sites || [];
  assert.equal(await el('#site-ticks i').count(), sites.length);
  if (sites.length) {
    const next = sites.find(s => s.col > 404) || sites[0];
    await click('#find-feature');
    await contains('#family-site', String(next.col));
    await contains('#site-scores', next.cc.toFixed(2));
    await el('#residue-search').fill('404');
    await el('#residue-search').press('Enter');
  }
  const hits = neighborhood.aligned_seqs.filter(h => !h.is_query);
  const paired = hits.filter(h => h.target_index?.[403] >= 0);
  if (hits.every(h => h.target_index) && paired.length) {
    await el('#residue-search').fill('397–411');
    await el('#residue-search').press('Enter');
    await checkRangeLink('#interval-link', '397-411');
    await click('#compare-site');
    assert.equal(await el('#hit-list button').count(), paired.length);
    const id = await el('#hit-list button b').first().textContent();
    const hit = paired.find(h => h.uniprot === id);
    const request = page.waitForRequest(r => r.url().includes('/api/superpose/Q99ZW2/' + id));
    await el('#hit-list button').first().click();
    assert.deepEqual((await request).postDataJSON().target_index, hit.target_index);
    await shown('#pair-evidence');
    await contains('#b-val', hit.seq[403] + (hit.target_index[403] + 1));
    await contains('#browse-hits', 'of ' + paired.length);
    await contains('#focus-site', '397–411');
    await checkRangeLink('#query-region', '397-411');
    assert.match(page.url(), /\/404:397-411\/msa$/);
    const pinned = await el('#pair-site').innerText();
    await click('#focus-site');
    assert.equal(await el('.trace-window').count(), 2);
    const mapped=hit.target_index.flatMap((k,i)=>i>=396 && i<=410 && k>=0 ? [[i,k]] : []);
    for (const [side,track] of ['#track-a','#track-b'].entries()) {
      assert.ok(await el(track).evaluate(node =>
        getComputedStyle(node).color === getComputedStyle(node.querySelector('.trace-window')).color));
      const path=await el(track+' .trace-window path').getAttribute('d');
      const shown=Array.from(path.matchAll(/M(\d+) 0H(\d+)/g)).flatMap(([,start,end])=>
        Array.from({length:end-start},(_,i)=>Number(start)+i));
      assert.deepEqual(shown,mapped.map(pair=>pair[side]));
    }
    assert.equal(await el('#pair-site').innerText(), pinned);
    await click('#focus-site');
    assert.equal(await el('.trace-window').count(), 0);
    await click('#browse-hits');
    if (await el('#check-distances').isVisible()) await click('#check-distances');
    await contains('#check-progress', 'Cα distances');
    assert.equal(await el('#hit-list .site-distance:visible').count(), paired.length);
    await click('#close-hits');
    await click('#pair-back');
    await shown('#family-seqs');
    assert.ok(page.url().endsWith('/family/' + id + '/404:397-411/msa'));
    await contains('#clear-interval', '397–411');
    await click('#clear-interval');
    assert.ok(page.url().endsWith('/family/' + id + '/404/msa'));
  } else {
    assert.equal(await el('#compare-site').isVisible(), false);
  }
  await click('#back-match');
  await shown('#pair-evidence');
  await contains('#a-val', 'T404');
  // A domain group filters the rows while the pinned reference coordinate remains stable.
  await click('#views [data-view="3"]');
  await shown('#family-seqs');
  const domains = page.waitForResponse(r => r.url().includes('/api/phylo/deep/Q99ZW2'));
  await click('#change-scope');
  const result = await domains;
  if (result.ok()) {
    const data = await result.json();
    if (data.aligned_seqs.length > 1) {
      await shown('#family-tree.region-strips');
      assert.equal(await el('#family-names button').count(), data.aligned_seqs.length - 1);
      await contains('#family-site', 'T404');
      for (const group of data.domain_trees) {
        await click('[data-region="' + group.id + '"]');
        await shown('#family-tree:not(.region-strips) svg');
        const expected = group.members.filter(id => id !== data.query_uniprot);
        assert.deepEqual(new Set(await el('#family-names button b').allTextContents()), new Set(expected));
        assert.equal(await el('#family-site').textContent(), 'T404');
      }
      await click('[data-analysis="deep"]');
      await shown('#phylo-domains-sec');
      assert.equal(await el('.deep-pin').count(), data.aligned_seqs.length - 1);
      await page.keyboard.press('Escape');
    }
  } else {
    await shown('#family-loading button');
  }
  await click('#change-scope');
  await contains('#family-site', 'T404');
  await click('#search');
  await el('#search-results .ex-item').filter({hasText:'Compare W39'}).click();
  await contains('#family-site', 'W39');
  await contains('#clear-interval', '24–54');
  assert.match(page.url(), /#A0A2U1S336\/family\/-\/39:24-54$/);
  if (await el('#compare-site').isVisible()) {
    await click('#compare-site');
    const fits = [], n = await el('#hit-list button').count();
    page.on('response', r => {
      if (r.url().includes('/api/superpose/A0A2U1S336/')) fits.push(r);
    });
    assert.equal(await el('#show-profile').isVisible(), false);
    await click('#check-distances');
    await contains('#check-progress', 'Cα distances');
    if (n >= 2) {
      await click('#show-profile');
      await contains('#clear-profile', n + ' fits at W39');
      const counts = Array(Number(await el('#family-seqs').getAttribute('aria-colcount'))).fill(0);
      for (const fit of fits) {
        const {pairs, pair_dist} = await fit.json();
        pairs.forEach(([i], k) => { if (pair_dist[k] < 5) counts[i]++; });
      }
      const path = await el('#family-overview svg path').getAttribute('d');
      assert.deepEqual(Array.from(path.matchAll(/V(\d+)H/g), m => Number(m[1])), counts);
      const close = counts.slice(23,54).reduce((sum,k) => sum + k, 0);
      await contains('#family-summary', close + '/' + (31 * n));
      assert.equal(await el('#back-match').isVisible(), false);
      await el('#family-names button:not(.outside-fit)').first().click();
      await shown('#pair-evidence');
      await page.goBack();
      await shown('#clear-profile');
      await contains('#family-summary', close + '/' + (31 * n));
      if (await el('#find-feature').isVisible()) {
        await click('#find-feature');
        const length = await el('.msa-line.ref .in-range').count();
        assert.ok(length >= 3);
        assert.equal(await el('.msa-line .in-range.close-pair').count(), length * n);
      }
      const range = await el('#clear-interval').textContent();
      await click('#clear-profile');
      await contains('#overview-label', 'Neighbor coverage');
      assert.equal(await el('#clear-interval').textContent(), range);
      assert.equal(await el('.close-pair').count(), 0);
      assert.equal(fits.length, n, 'Showing a profile must reuse the checked fits');
    }
  }
  assert.deepEqual(errors, []);
  console.log('Atlas inspection checks passed');
} finally {
  await browser.close();
}
