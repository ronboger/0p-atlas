// Run from the repository root. Synthetic chains and stubbed superposition API, real worker and UI.
const { chromium } = require('playwright'),
  fs = require('fs'),
  assert = require('assert/strict');
(async () => {
  const browser = await chromium.launch({
    headless: true,
    args:
      process.platform === 'darwin'
        ? ['--use-gl=angle', '--use-angle=metal']
        : ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'],
  });
  try {
    const page = await browser.newPage({ viewport: { width: 1280, height: 800 } });
    page.setDefaultTimeout(15000);
    const errors = [];
    page.on('pageerror', (e) => errors.push(String(e)));
    page.on('console', (m) => {
      if (m.type() === 'error') console.log(m.text().slice(0, 210));
    });
    await page.route('**/*', (route) => {
      const f = new URL(route.request().url()).pathname.slice(1) || 'static/index.html';
      if (f === 'static/index.html')
        return route.fulfill({
          contentType: 'text/html',
          body: fs
            .readFileSync(f, 'utf8')
            .replace(
              /<script(?! src="\/static\/(?:alignment|correspondence|inspector|ribbon)\.js")[^>]*>[\s\S]*?<\/script>/g,
              '',
            ),
        });
      if (f.startsWith('static/') && fs.existsSync(f)) return route.fulfill({ path: f });
      return route.abort();
    });
    await page.goto('http://localhost/');
    await page.evaluate(async () => {
      const noop = () => {},
        seq = 'ARNDCQEGHILKMFPSTWYV'.repeat(8),
        L = seq.length;
      const ca = Array.from(seq, (_, k) => [
        2.3 * Math.cos(k * 1.7),
        2.3 * Math.sin(k * 1.7),
        1.5 * k,
      ]).flat();
      const a = { uniprot: 'AAAAAA', L, seq, ca, title: 'Query' },
        b = { ...a, uniprot: 'BBBBBB', title: 'Target', score: 1 };
      const api = async (url, opts) => {
        if (url.includes('/ca/')) return a;
        const req = opts?.body ? JSON.parse(opts.body) : {};
        const pairs = (req.target_index || Array.from(seq, (_, i) => (i > 42 && i < 55 ? -1 : i))).flatMap(
          (v, i) => (v < 0 ? [] : [[i, v]]),
        );
        return {
          a,
          b,
          pairs,
          fit_indices: req.fit_indices,
          pair_dist: pairs.map(() => 1),
          query_frame: {
            origin: [0, 0, 0],
            rotation: [
              [1, 0, 0],
              [0, 1, 0],
              [0, 0, 1],
            ],
          },
          seq_identity: 1,
          n_close_5A: pairs.length,
        };
      };
      const inspector = createAtlasInspector({
        $: (id) => document.getElementById(id),
        S: { stats: { region_fit: true } },
        api,
        fmt: String,
        parseNewick: noop,
        leadWithQuery: noop,
        showFamilyAnalysis: noop,
        openSuperpose: noop,
        esc: String,
        workbenchLink: () => '',
        selectProtein: noop,
        syncButtons: noop,
        syncPlotLayout: noop,
        clearHover: noop,
      });
      inspector.select({ ...a, neighbors: [b] });
      await inspector.compare(b.uniprot);
    });
    assert.deepEqual(errors, []);
    await page.locator('#sequence-toggle').click();
    await page.locator('.pair-col').first().waitFor();
    assert.equal(await page.locator('#pair-bands g').count(), 2);
    await page.locator('#pair-bands g').first().click();
    console.log(await page.locator('#pair-site').textContent());
    await page.locator('#sequence-scroll').press('End');
    assert.equal(await page.locator('#query-site').inputValue(), '160');
    await page.locator('#pair-bands g').first().click();
    const $ = (s) => page.locator('#' + s);
    for (const id of ['refit-range', 'realign-range']) {
      await $(id).click();
      await $('restore-fit').waitFor({ state: 'visible' });
      assert.equal(
        await $('fit-name').textContent(),
        id === 'refit-range' ? 'Regional fit' : 'Regional 0p alignment',
      );
      const n = Number(await $('pair-bands').getAttribute('data-pairs'));
      assert.ok(id === 'refit-range' ? n === 148 : n >= 8 && n <= 43);
      await $('restore-fit').click();
      assert.equal(await $('pair-count').textContent(), '148 pairs');
    }
    const r = await $('track-a').boundingBox();
    await page.mouse.move(r.x + 20, r.y + 10);
    await page.mouse.down();
    await page.mouse.move(r.x + 180, r.y + 10, { steps: 6 });
    await page.mouse.up();
    console.log(await $('range-status').textContent());
    assert.match(await $('range-status').textContent(), /Query \d+–\d+/);
    assert.deepEqual(errors, []);
    console.log('Inspector passed');
  } finally {
    await browser.close();
  }
})().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
