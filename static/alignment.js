/* Query-projected neighborhood alignment. One scroller owns the tree and all
 * rows. The tree stays on the left while the browser pans a strip of letters. */
'use strict';
const inspectorSuperkingdoms = [
  ['Unknown', '#64748b'], ['Bacteria', '#4db6ac'], ['Archaea', '#f6ad55'],
  ['Eukaryota', '#9b8afb'], ['Viruses', '#e889b5'],
];
function skMeta({ superkingdom, superkingdom_name, is_human }) {
  const human = Boolean(is_human);
  const [name, color] = inspectorSuperkingdoms[human ? 3 : superkingdom] || inspectorSuperkingdoms[0];
  return { color, name: superkingdom_name || name, human };
}
function skDot({ color, human }) {
  const dot = document.createElement('i');
  dot.className = human ? 'sk-dot is-human' : 'sk-dot';
  dot.setAttribute('aria-hidden', 'true');
  dot.style.setProperty('--sk-color', color);
  return dot;
}

function createNeighborhoodAlignment({ $, parseNewick, leadWithQuery, label, aa, fmt, rangeLink }) {
  const scroller = $('family-scroll'), grid = $('family-seqs'), rail = $('family-rail');
  const ruler = $('query-ruler'), overview = $('family-overview'), site = $('family-site');
  const search = $('residue-search'), note = $('find-note');
  const cellDetail = $('family-cell'), legend = $('family-legend');
  let view, frame, drag;
  const clamp = (i, n) => Math.max(0, Math.min(n - 1, i));
  const cellId = (row, col) => 'res-' + row + '-' + col;

  // Different domains can have incompatible trees. The all-hits view uses
  // exact query coverage instead of inventing one topology for all domains.
  function strips(data, query) {
    const rows = [...data.aligned_seqs];
    const start = row => row.is_query ? -1 : row.target_index.findIndex(k => k >= 0);
    rows.sort((a,b) => start(a) - start(b));
    if (!rows[0]?.is_query || rows[0].uniprot !== query.uniprot ||
        new Set(rows.map(row => row.uniprot)).size !== rows.length) throw Error('Invalid domain rows');
    let path = '';
    for (const [r,row] of rows.entries()) {
      if (row.seq.length !== query.L) throw Error('Invalid domain projection');
      let i = 0;
      while (i < query.L) {
        if (row.seq[i] === '-') { i++; continue; }
        const first = i++;
        while (i < query.L && row.seq[i] !== '-') i++;
        path += 'M' + first + ' ' + (r + .33) + 'H' + i + 'v.34H' + first + 'Z';
      }
    }
    const tree = $('family-tree');
    tree.innerHTML = '<svg role="img" aria-label="Aligned query positions for each hit" viewBox="0 0 ' +
      query.L + ' ' + rows.length + '" preserveAspectRatio="none"><path d="' + path + '"/></svg><i id="strip-pin" hidden></i>';
    tree.title = 'Click a strip to inspect that query position and row';
    tree.onclick = e => {
      const rect = tree.getBoundingClientRect();
      const row = Math.floor((e.clientY - rect.top) * rows.length / rect.height);
      const col = Math.floor((e.clientX - rect.left) * query.L / rect.width);
      view.motif = null;
      grid.querySelectorAll('.motif').forEach(cell => cell.classList.remove('motif'));
      $('motif-count').textContent = '';
      const range = view.interval;
      select(row, col, true, range && col >= range[0] && col <= range[1] ? range : null);
      grid.focus({preventScroll:true});
    };
    return rows;
  }
  function layout(data, query) {
    if (data.query_uniprot !== query.uniprot) throw Error('Unexpected neighborhood');
    const allRegions = data.source === 'deep_3d' && !data.trees?.struct_dist;
    $('family-tree').classList.toggle('region-strips', allRegions);
    $('family-tree').onclick = null;
    $('family-tree').title = '';
    $('family-corner').textContent = allRegions ? 'Query coverage' : 'Structural distance';
    if (allRegions) return strips(data, query);
    const byId = new Map(data.aligned_seqs.map(row => [row.uniprot, row]));
    const tree = parseNewick(data.trees.struct_dist, false);
    leadWithQuery(tree, query.uniprot);
    const lines = [], rows = [], ends = [];
    function walk(node, start) {
      const x = start + (node.length ?? 0);
      let y;
      if (node.children.length) {
        const ys = node.children.map(child => walk(child, x));
        y = (Math.min(...ys) + Math.max(...ys)) / 2;
        lines.push([x, Math.min(...ys), x, Math.max(...ys)]);
      } else {
        const row = byId.get(node.label);
        if (row?.seq?.length !== query.L) throw Error('Invalid alignment row');
        y = rows.length + .5;
        rows.push(row);
        ends.push(x);
      }
      lines.push([start, y, x, y]);
      return y;
    }
    walk(tree.root, 0);
    if (rows[0]?.uniprot !== query.uniprot || rows.length !== data.aligned_seqs.length ||
        new Set(rows).size !== rows.length) throw Error('Mismatch between tree and alignment');
    const xs = lines.flatMap(([x, , z]) => [x, z]), min = Math.min(...xs), max = Math.max(...xs);
    const sx = x => 2 + 192 * (x - min) / (max - min || 1);
    const path = lines.map(([x, y, a, b]) => 'M' + sx(x) + ' ' + y + 'L' + sx(a) + ' ' + b).join('');
    const tips = ends.map((x, i) => 'M' + sx(x) + ' ' + (i + .5) + 'H200').join('');
    $('family-tree').innerHTML = '<svg role="img" aria-label="Structural distance tree" viewBox="0 0 200 ' +
      rows.length + '" preserveAspectRatio="none"><path d="' + path + '"/><path d="' + tips +
      '" stroke-dasharray="2 3" opacity=".5"/></svg>';
    return rows;
  }

  function rowClass(row) {
    if (row === view.rows[0]) return 'ref';
    const outside = view.profile && !view.profile.fits.has(row.uniprot);
    return (row.uniprot === view.hit ? 'current-hit' : '') + (outside ? ' outside-fit' : '');
  }
  function outsideLabel() {
    return 'outside the ' + view.profile.fits.size + ' ' + view.profile.anchor + ' fits';
  }
  function setCellDetail(text, identity = false) {
    cellDetail.textContent = text;
    cellDetail.classList.toggle('row-identity', identity);
  }
  function names() {
    $('family-names').replaceChildren(...view.rows.map((row, r) => {
      const sk = skMeta(row);
      const el = document.createElement(r ? 'button' : 'div');
      el.className = 'family-row ' + rowClass(row);
      el.innerHTML = '<b class="mono"></b><span class="row-desc"></span>';
      el.firstChild.textContent = label(row);
      el.lastChild.textContent = row.title || row.organism || '';
      el.prepend(skDot(sk));
      const outside = el.classList.contains('outside-fit') ? outsideLabel() : '';
      el.title = [row.uniprot, row.title, row.organism, sk.name, outside].filter(Boolean).join(' · ');
      el.onpointerenter = el.onfocus = () => setCellDetail(el.title, true);
      const restoreDetail = () => {
        if (view?.pin != null && view.row) showCell(view.row, view.pin);
        else setCellDetail('');
      };
      el.onblur = restoreDetail;
      el.onpointerleave = () => {
        if (document.activeElement !== el) restoreDetail();
      };
      if (r) {
        el.setAttribute('aria-label', 'Compare ' + label(view.rows[0]) + ' with ' + el.title);
        el.onclick = () => view.compare(row);
      } else {
        el.tabIndex = 0;
      }
      return el;
    }));
  }
  function showLegend(rows) {
    const groups = new Map();
    for (const row of rows) {
      const sk = skMeta(row);
      const name = sk.human ? 'Human' : sk.name;
      if (!groups.has(name)) groups.set(name, { sk, count: 0 });
      groups.get(name).count++;
    }
    const entries = [...groups].sort(([, a], [, b]) => Number(a.sk.human) - Number(b.sk.human));
    legend.replaceChildren(...entries.map(([name, { sk, count }]) => {
      const item = document.createElement('li');
      item.append(skDot(sk), name + ' ' + fmt(count));
      return item;
    }));
    legend.hidden = false;
  }

  // A hit can skip arbitrary target residues. Only the server's original mapping
  // establishes the target position. Older snapshots still show the aligned letter.
  function describe(row, pos) {
    const letter = row.seq[pos];
    const profile = view.profile;
    if (row === view.rows[0]) return aa(row.seq, pos);
    const i = row.target_index?.[pos];
    const name = letter === '-' ? 'gap' :
      Number.isInteger(i) && i >= 0 && i < row.L ? letter + (i + 1) : letter;
    if (profile && !profile.fits.has(row.uniprot)) return name + ' · ' + outsideLabel();
    const distance = profile?.fits.get(row.uniprot)?.[pos];
    return Number.isFinite(distance) ? name + ' · ' + distance.toFixed(2) + ' Å' : name;
  }
  function rangeSummary(output) {
    // Counts refer to the entire selected rectangle. Never shrink its denominator at gaps.
    if (view.counted === view.interval) return;
    const [a,b] = view.counted = view.interval, ref = view.rows[0].seq;
    const width = b - a + 1, fits = view.profile.fits.size;
    let close = 0, gaps = 0, identical = 0;
    for (let i = a; i <= b; i++) close += view.coverage[i];
    for (const row of view.rows.slice(1)) {
      if (!view.profile.fits.has(row.uniprot)) continue;
      for (let i = a; i <= b; i++) {
        if (row.seq[i] === '-') gaps++;
        else if (row.seq[i] === ref[i] && ref[i] !== 'X') identical++;
      }
    }
    const total = width * fits, paired = total - gaps;
    output.textContent = fmt(close) + '/' + fmt(total) + (gaps ? '' : ' pairs') + ' <5 Å' +
      (gaps ? ' · ' + fmt(gaps) + (gaps === 1 ? ' gap' : ' gaps') : '') +
      (paired ? ' · ' + (100 * identical / paired).toFixed(1) + '% identical' : '');
    output.title = width + ' query positions × ' + fits + ' fits at ' + view.profile.anchor +
      '. Gaps stay in the distance total. ' + fmt(identical) + ' of ' + fmt(paired) +
      ' aligned pairs have the same amino acid. X never counts as a match.';
  }
  function summary(col) {
    const output = $('family-summary');
    if (view.profile && view.interval) return rangeSummary(output);
    view.counted = null;
    const counts = new Map();
    let n = 0;
    for (const row of view.rows.slice(1)) {
      if (view.profile && !view.profile.fits.has(row.uniprot)) continue;
      const letter = row.seq[col];
      if (letter === '-') continue;
      counts.set(letter, (counts.get(letter) || 0) + 1);
      n++;
    }
    const distribution = [...counts].sort((a, b) => b[1] - a[1])
      .map(([letter, count]) => count + ' ' + letter);
    const ref = view.rows[0].seq[col];
    const unknown = counts.get('X') || 0, distinct = counts.size - Number(unknown > 0);
    const same = counts.get(ref) || 0;
    output.title = distribution.join(', ');
    const outside = view.span && (col + 1 < view.span[0] || col + 1 > view.span[1]);
    const fits = view.profile?.fits.size, gaps = fits ? fits - n : 0;
    const count = gaps ? view.profile.anchor + ' fits · ' + n + ' of ' + fits + ' paired · ' +
      view.coverage[col] + ' under 5 Å · ' + gaps + (gaps === 1 ? ' gap' : ' gaps') :
      fits ? view.coverage[col] + ' of ' + fits + ' under 5 Å' :
      n + ' of ' + (view.rows.length - 1) + (view.deep ? ' hits aligned' : ' neighbors aligned');
    output.textContent = (outside ? 'Outside ' + view.span.join('–') + ' · ' : '') + count +
      (n && !(gaps && n === 1) && ref !== 'X' ? ' · ' + same + (same === 1 ? ' retains ' : ' retain ') + ref : '') +
      (distinct > 1 ? ' · ' + distinct + ' amino acids' : '') + (unknown ? ' · ' + unknown + ' unknown' : '');
  }
  function showCell(row, col) {
    const item = view.rows[row];
    const lead = aa(view.rows[0].seq, col);
    setCellDetail(row ? lead + ' · ' + item.uniprot + ' ' + describe(item, col) : lead);
  }
  function markRuler() {
    const pin = view.pin;
    ruler.querySelector('.site-tick')?.remove();
    for (const tick of ruler.children) {
      tick.hidden = pin != null && Math.abs(pin - Number(tick.textContent) + 1) < 4;
    }
    if (pin == null) return;
    const tick = document.createElement('b');
    tick.className = 'site-tick';
    tick.style.left = (pin + .5) * view.cw + 'px';
    tick.textContent = aa(view.rows[0].seq, pin);
    if (pin < 2) tick.classList.add('first');
    if (pin >= view.length - 2) tick.classList.add('last');
    ruler.append(tick);
  }
  function markFeatures() {
    const { pin, sites, rows } = view;
    const current = pin == null ? -1 : sites.findIndex(entry => entry.col === pin + 1);
    const next = sites.find(entry => pin == null || entry.col > pin + 1) || sites[0];
    const jump = $('find-feature');
    jump.setAttribute('aria-describedby', view.profile ? 'profile-help' : 'feature-help');
    jump.hidden = true;
    if (view.profile && view.runs.length) {
      const selected = view.runs.findIndex(([a,b]) => a === view.interval?.[0] && b === view.interval?.[1]);
      const run = selected >= 0 ? view.runs[(selected + 1) % view.runs.length] :
        view.runs.find(([a,b]) => b >= pin) || view.runs[0];
      jump.hidden = selected >= 0 && view.runs.length === 1;
      jump.textContent = (selected >= 0 ? 'Next stretch ' : 'Shared stretch ') + run.map(i=>i+1).join('–') + ' →';
      jump.title = 'Select consecutive residues under 5 Å in every checked fit';
      jump.onclick = () => {
        setIntervalSelection(...run,true);
        grid.focus({preventScroll:true});
      };
    } else if (next) {
      jump.hidden = false;
      jump.textContent = current < 0 ? 'Similar 3D sites · ' + sites.length + ' →'
        : 'Next 3D site · ' + (current + 1) + ' of ' + sites.length + ' →';
      jump.title = 'Next site with variable amino acids · ' + aa(rows[0].seq, next.col - 1);
      jump.onclick = () => focusFeature(next);
    }
    const scores = $('site-scores');
    scores.hidden = current < 0;
    if (current >= 0) {
      const s = sites[current];
      scores.textContent = 'Mean 0p similarity ' + s.cc.toFixed(2);
      scores.title = 'Amino acid entropy ' + s.aa_entropy.toFixed(2) + ' bits. Occupancy ' +
        (view.deep ? 'among hits spanning this position is ' : 'including the query is ') +
        (100 * s.occ).toFixed(1) + '%.';
    }
    const inspect = $('compare-site');
    inspect.hidden = !view.inspect || pin == null || !rows.slice(1).some(row => row.target_index[pin] >= 0);
    if (!inspect.hidden) {
      const paired = view.profile && rows.slice(1).filter(row => row.target_index[pin] >= 0);
      const changed = paired && (paired.length !== view.profile.fits.size ||
        paired.some(row => !view.profile.fits.has(row.uniprot)));
      const action = changed ? 'Compare ' + (paired.length > 1 ? 'all ' : '') + paired.length + ' at ' : 'Compare at ';
      inspect.textContent = action + aa(rows[0].seq, pin) + ' →';
      inspect.title = 'See the aligned residues, starting with the lowest sequence identity';
      inspect.onclick = view.inspect;
    }
  }
  function focusFeature(entry) {
    view.motif = null;
    view.lastTerm = search.value = $('motif-count').textContent = '';
    note.hidden = true;
    grid.querySelectorAll('.motif').forEach(cell => cell.classList.remove('motif'));
    select(0, entry.col - 1, true);
    $('family-view').scrollTop = 0;
  }
  // Explicit intervals use inclusive query indices, even on a gapped hit row.
  // The server's one-based group span is a separate navigational hint.
  const clear = $('clear-interval'), go = $('jump-group'), link = $('interval-link');
  function markInterval() {
    const { pin, interval, span, length } = view;
    go.hidden = !span || pin == null || (pin + 1 >= span[0] && pin + 1 <= span[1]);
    if (!go.hidden) go.textContent = 'Show region';
    const bar = $('overview-span');
    const range = interval || (span && span.map(i => i - 1));
    bar.hidden = !range;
    if (range) {
      bar.style.left = 100 * range[0] / length + '%';
      bar.style.width = 100 * (range[1] - range[0] + 1) / length + '%';
      bar.classList.toggle('chosen', !!interval);
    }
    if (interval !== view.announced) {
      if (interval || view.announced) $('interval-status').textContent = interval ?
        'Selected query residues ' + (interval[0]+1) + ' through ' + (interval[1]+1) +
          ', ' + (interval[1]-interval[0]+1) + ' residues.' : 'Selection cleared. Pin kept.';
      view.announced = interval;
    }
    clear.hidden = !interval;
    if (interval) {
      const [a,b] = interval, name = (a + 1) + '–' + (b + 1);
      clear.textContent = name + ' · ' + fmt(b - a + 1) + ' aa ×';
      clear.title = 'Clear selection ' + name + ' and keep the pin';
      clear.setAttribute('aria-label',clear.title);
    }
    if (view.linkRange !== range?.join('-')) {
      view.linkRange = range?.join('-');
      link.innerHTML = range ? rangeLink(view.rows[0].uniprot, range) : '';
      link.hidden = !link.firstChild;
    }
  }
  go.onclick = () => reveal(Math.floor((view.span[0] + view.span[1]) / 2) - 1, true);
  function clearInterval() {
    if (!view?.interval) return false;
    search.value = '';
    note.hidden = true;
    select(view.row, view.pin, false, null, true);
    grid.focus({preventScroll:true});
    return true;
  }
  clear.onclick = clearInterval;
  function mark() {
    const { cursor, pin, row, rows } = view;
    markRuler();
    markFeatures();
    markInterval();
    const stripPin = $('strip-pin');
    if (stripPin) {
      stripPin.hidden = pin == null;
      if (pin != null) stripPin.style.left = 100 * (pin + .5) / view.length + '%';
    }
    const cell = $(cellId(row, cursor));
    if (cell) grid.setAttribute('aria-activedescendant', cell.id);
    else grid.removeAttribute('aria-activedescendant');
    grid.querySelector('[aria-selected=true]')?.removeAttribute('aria-selected');
    if (pin != null) $(cellId(row, pin))?.setAttribute('aria-selected', 'true');
    $('family-names').querySelector('.active-row')?.classList.remove('active-row');
    $('family-names').children[row]?.classList.toggle('active-row', row > 0);
    site.hidden = $('overview-pin').hidden = pin == null;
    if (pin == null) {
      $('family-summary').textContent = 'Click to pin a residue. Shift-click to select a range.';
    } else {
      site.textContent = aa(rows[0].seq, pin);
      $('overview-pin').style.left = 100 * (pin + .5) / view.length + '%';
      summary(pin);
    }
    if (!cellDetail.classList.contains('row-identity')) {
      if (row && pin != null) showCell(row, pin);
      else setCellDetail('');
    }
    for (const col of grid.querySelectorAll('.pinned')) col.classList.remove('pinned');
    if (pin != null) {
      for (let r = 0; r < rows.length; r++) $(cellId(r, pin))?.classList.add('pinned');
    }
  }

  // Only replace offscreen columns as the viewport approaches a buffer edge.
  // The grid owns focus, so resizing and scrolling never replace the focused node.
  function paint(force = false) {
    if (!view || !scroller.clientWidth) return;
    const { length, rows, cw, state } = view;
    const width = scroller.clientWidth - rail.offsetWidth;
    // Keep a visible pin in frame on resize. If the user panned away, respect that.
    if (view.width && width !== view.width && view.pin != null) {
      const x = (view.pin + .5) * cw - scroller.scrollLeft;
      if (x >= 0 && x < view.width && x >= width - cw) {
        scroller.scrollLeft = (view.pin + .5) * cw - width / 2;
      }
    }
    view.width = width;
    const first = scroller.scrollLeft / cw;
    const visible = Math.max(1, width / cw);
    state.left = first;
    state.top = scroller.scrollTop;
    scroller.classList.toggle('scrolled', state.top > 0);
    const windowBox = $('family-window');
    windowBox.style.left = 100 * first / length + '%';
    windowBox.style.width = 100 * Math.min(length - first, visible) / length + '%';
    overview.setAttribute('aria-label', 'Pan alignment. Query positions ' + (Math.floor(first) + 1) +
      ' to ' + Math.min(length, Math.ceil(first + visible)) + ' of ' + fmt(length));
    if (!force && (view.start === 0 || first > view.start + 8) &&
        (view.end === length || first + visible < view.end - 8)) return;
    const pad = Math.max(24, Math.ceil(visible * .7));
    const start = view.start = Math.max(0, Math.floor(first) - pad);
    const end = view.end = Math.min(length, Math.ceil(first + visible) + pad);
    const ticks = document.createDocumentFragment();
    for (let col = start; col < end; col++) {
      if (col && (col + 1) % 10 && col !== length - 1) continue;
      if (col > 0 && col < length - 1 && length - col < 5) continue;
      const t = document.createElement('span');
      t.textContent = col + 1;
      if (col === length - 1) t.className = 'terminal';
      t.style.left = (col + .5) * cw + 'px';
      ticks.append(t);
    }
    ruler.replaceChildren(ticks);
    grid.replaceChildren(...rows.map((row, r) => {
      const line = document.createElement('div');
      line.className = 'msa-line ' + rowClass(row);
      line.setAttribute('role', 'row');
      line.setAttribute('aria-rowindex', r + 1);
      line.setAttribute('aria-label', row.uniprot);
      line.style.marginLeft = start * cw + 'px';
      for (let i = start; i < end; i++) {
        const cell = document.createElement('span');
        cell.id = cellId(r, i);
        cell.setAttribute('role', 'gridcell');
        cell.setAttribute('aria-colindex', i + 1);
        cell.setAttribute('aria-label', row.uniprot + ' ' + describe(row, i) +
          (r ? ', query ' + aa(rows[0].seq, i) : ''));
        cell.textContent = row.seq[i];
        if (r === 0 && view.motif && i >= view.motif[0] && i < view.motif[1]) cell.classList.add('motif');
        if (row.seq[i] === '-') cell.classList.add('gap');
        else if (r && row.seq[i] !== 'X' && row.seq[i] === rows[0].seq[i]) cell.classList.add('same');
        if (view.profile?.fits.get(row.uniprot)?.[i] < 5) cell.classList.add('close-pair');
        if ((r === 0 || view.profile) && view.interval && i >= view.interval[0] && i <= view.interval[1]) cell.classList.add('in-range');
        line.append(cell);
      }
      return line;
    }));
    mark();
  }
  function repaint() {
    if (!frame) frame = requestAnimationFrame(() => { frame = 0; paint(); });
  }
  function reveal(col, center = false) {
    const width = scroller.clientWidth - rail.offsetWidth;
    const x = col * view.cw, left = scroller.scrollLeft;
    if (center) scroller.scrollLeft = x + view.cw / 2 - width / 2;
    else if (x < left) scroller.scrollLeft = x;
    else if (x + view.cw > left + width) scroller.scrollLeft = x + view.cw - width;
    paint();
  }
  function select(row, col, jump = false, interval = null, keepViewport = false) {
    if (!jump && view.motif) {
      view.motif = null;
      grid.querySelectorAll('.motif').forEach(cell => cell.classList.remove('motif'));
      $('motif-count').textContent = '';
    }
    view.row = view.state.row = clamp(row, view.rows.length);
    view.pin = view.cursor = clamp(col, view.length);
    view.state.last = view.pin;
    if (view.interval !== interval) {
      view.interval = interval;
      if (!interval && /^\d+\s*[-–]\s*\d+$/.test(search.value.trim())) search.value = '';
      // Refresh the underline without recreating the grid beneath a pointer.
      const cells = view.profile ? grid.querySelectorAll('[role=gridcell]') : grid.firstChild?.children || [];
      for (const cell of cells) {
        const i = cell.getAttribute('aria-colindex') - 1;
        cell.classList.toggle('in-range', !!interval && i >= interval[0] && i <= interval[1]);
      }
    }
    view.pinSite(view.pin, interval);
    // The anchor may be off screen after panning to choose the far end.
    if (keepViewport) { mark(); return; }
    if (!view.row && jump) scroller.scrollTop = 0;
    reveal(view.pin, jump);
    const cell = $(cellId(view.row, view.pin));
    if (cell) {
      const box = cell.getBoundingClientRect(), panel = scroller.getBoundingClientRect();
      const top = panel.top + ruler.offsetHeight + (view.row ? grid.firstChild.offsetHeight : 0);
      if (box.top < top) scroller.scrollTop -= top - box.top;
      if (box.bottom > panel.top + scroller.clientHeight) scroller.scrollTop += box.bottom - panel.top - scroller.clientHeight;
    }
    mark();
  }

  grid.onkeydown = e => {
    if (!view) return;
    let col = view.cursor, row = view.row;
    const step = e.shiftKey ? 10 : 1;
    if (e.key === 'ArrowLeft') col -= step;
    else if (e.key === 'ArrowRight') col += step;
    else if (e.key === 'ArrowDown') row++;
    else if (e.key === 'ArrowUp') row--;
    else if (e.key === 'Home') col = 0;
    else if (e.key === 'End') col = view.length - 1;
    else if (e.key !== 'Enter' && e.key !== ' ') return;
    e.preventDefault();
    const range = view.interval;
    select(row, col, false, range && col >= range[0] && col <= range[1] ? range : null);
  };
  grid.onpointerdown = e => {
    if (!view || e.button !== 0 || e.pointerType !== 'mouse') return;
    drag = { id:e.pointerId, x:e.clientX, left:scroller.scrollLeft };
  };
  function hover(row, col) {
    if (view.hoverRow === row && view.hoverCol === col) return;
    $('family-names').children[view.hoverRow]?.classList.remove('over');
    $(cellId(0, view.hoverCol))?.classList.remove('over');
    view.hoverRow = row;
    view.hoverCol = col;
    $('family-names').children[row]?.classList.add('over');
    $(cellId(0, col))?.classList.add('over');
    if (row != null) showCell(row, col);
    else if (view.pin != null && view.row) showCell(view.row, view.pin);
    else setCellDetail('');
  }
  grid.onpointermove = e => {
    if (!view) return;
    if (drag && e.buttons === 1 && (drag.moved || Math.abs(e.clientX - drag.x) > 4)) {
      drag.moved = true;
      grid.setPointerCapture(e.pointerId);
      scroller.scrollLeft = drag.left + drag.x - e.clientX;
      return;
    }
    const cell = e.target.closest('[role=gridcell]');
    if (cell) hover(cell.parentElement.getAttribute('aria-rowindex') - 1, cell.getAttribute('aria-colindex') - 1);
  };
  grid.onpointerup = grid.onpointercancel = () => { drag = null; };
  grid.onpointerleave = () => {
    if (view) hover(null, null);
  };
  grid.onclick = e => {
    const cell = e.target.closest('[role=gridcell]');
    if (!view || !cell) return;
    grid.focus({preventScroll:true});
    const col = cell.getAttribute('aria-colindex') - 1;
    if (e.shiftKey && view.pin != null) {
      setIntervalSelection(Math.min(view.pin, col), Math.max(view.pin, col), false);
    } else {
      note.hidden = true;
      const range=view.interval;
      select(cell.parentElement.getAttribute('aria-rowindex') - 1, col, false,
        range && col >= range[0] && col <= range[1] ? range : null);
    }
  };
  scroller.addEventListener('scroll', repaint, {passive:true});
  new ResizeObserver(() => { if (view) paint(true); }).observe(scroller);

  overview.onpointerdown = e => {
    if (!view || e.button !== 0) return;
    overview.setPointerCapture(e.pointerId);
    const width = scroller.clientWidth - rail.offsetWidth;
    const box = overview.getBoundingClientRect();
    const x = (e.clientX - box.left) / box.width * view.length * view.cw;
    // A short click near a feature jumps there. Dragging still pans the strip.
    const offset = s => Math.abs((s.col - .5) * view.cw - x) * box.width / (view.length * view.cw);
    const target = view.sites.reduce((best,s) => offset(s) <= 4 && (!best || offset(s) < offset(best)) ? s : best, null);
    const dx = x - scroller.scrollLeft;
    const anchor = dx >= 0 && dx < width ? dx : width / 2;
    const pan = ev => {
      scroller.scrollLeft = (ev.clientX - box.left) / box.width * view.length * view.cw - anchor;
      paint();
    };
    if (!target) pan(e);
    const tooltip = overview.onpointermove;
    let moved = false;
    overview.onpointermove = ev => {
      if (Math.abs(ev.clientX - e.clientX) > 3) moved = true;
      if (!target || moved) pan(ev);
    };
    overview.onpointerup = () => { if (!moved && target && view) focusFeature(target); };
    overview.onlostpointercapture = () => { overview.onpointermove = tooltip; overview.onpointerup = null; };
  };
  overview.onkeydown = e => {
    if (!view) return;
    const width = scroller.clientWidth - rail.offsetWidth;
    if (e.key === 'ArrowRight') scroller.scrollLeft += width * .8;
    else if (e.key === 'ArrowLeft') scroller.scrollLeft -= width * .8;
    else if (e.key === 'Home') scroller.scrollLeft = 0;
    else if (e.key === 'End') scroller.scrollLeft = scroller.scrollWidth;
    else return;
    e.preventDefault();
  };
  overview.onclick = e => { if (view && e.detail === 0) reveal(view.cursor, true); };
  site.onclick = () => { select(view.row, view.pin, true, view.interval); grid.focus({preventScroll:true}); };

  function setIntervalSelection(a, b, jump) {
    if (a < 0 || b >= view.length || a > b || b - a < 2) {
      note.textContent = 'Enter an ascending range of at least 3 residues between 1 and ' + fmt(view.length) + '.';
      note.hidden = false;
      return;
    }
    note.hidden = true;
    view.motif = null;
    grid.querySelectorAll('.motif').forEach(cell => cell.classList.remove('motif'));
    view.lastTerm = $('motif-count').textContent = '';
    const keep = view.pin != null && view.pin >= a && view.pin <= b;
    const pin = keep ? view.pin : Math.floor((a + b) / 2);
    search.value = (a + 1) + '–' + (b + 1);
    select(keep ? view.row : 0, pin, jump, [a,b], !jump);
    if (jump) search.select();
  }

  search.oninput = () => {
    note.hidden = true;
    $('motif-count').textContent = '';
    if (view) view.lastTerm = '';
  };
  $('find-site').onsubmit = e => {
    e.preventDefault();
    if (!view) return;
    const term = search.value.toUpperCase().replace(/\s+/g, '');
    const range = /^(\d+)[-–](\d+)$/.exec(term);
    if (range) return setIntervalSelection(+range[1] - 1, +range[2] - 1, true);
    const sequence = view.rows[0].seq;
    const numeric = /^([A-Z]?)(\d+)$/.exec(term);
    let pos = -1, message = '';
    if (numeric) {
      pos = Number(numeric[2]) - 1;
      if (pos < 0 || pos >= sequence.length) message = 'Enter a position from 1 to ' + fmt(sequence.length) + '.';
      else if (numeric[1] && numeric[1] !== sequence[pos]) message = 'The query has ' + aa(sequence, pos) + ' here.';
    } else if (/^[A-Z]+$/.test(term)) {
      const start = term === view.lastTerm && view.pin != null ? view.pin + 1 : 0;
      pos = sequence.indexOf(term, start);
      if (pos < 0) pos = sequence.indexOf(term);
      if (pos < 0) message = 'No match in the query sequence.';
      else {
        let n = 0, index = 0;
        for (let i = sequence.indexOf(term); i >= 0; i = sequence.indexOf(term, i + 1)) {
          n++;
          if (i === pos) index = n;
        }
        $('motif-count').textContent = n > 1 ? index + '/' + n : '';
      }
    } else message = 'Enter a position, residue or sequence in the query.';
    note.textContent = message;
    note.hidden = !message;
    if (pos < 0 || pos >= sequence.length || (numeric && message)) {
      view.motif = null;
      grid.querySelectorAll('.motif').forEach(cell => cell.classList.remove('motif'));
      return;
    }
    view.lastTerm = term;
    view.motif = numeric ? null : [pos, pos + term.length];
    select(0, pos, true);
    paint(true);
    search.select();
  };

  function open({ data, query, chain, hit, state, pin, interval, profile, pinSite, compare, inspect }) {
    const rows = layout(data, query);
    if (chain && !/^X+$/.test(chain.seq) && rows[0].seq !== chain.seq) throw Error('The query differs from the structure');
    const length = query.L;
    const cw = 15;
    const sites = profile ? [] : (data.msa_tracks?.invisible_sites || []).filter(s =>
      Number.isInteger(s?.col) && s.col > 0 && s.col <= length &&
      Number.isFinite(s.cc) && Number.isFinite(s.aa_entropy) && Number.isFinite(s.occ)).sort((a, b) => a.col - b.col);
    $('site-ticks').replaceChildren(...sites.map(entry => {
      const tick = document.createElement('i');
      tick.style.left = 100 * (entry.col - .5) / length + '%';
      return tick;
    }));
    view = { rows, length, state, pin, pinSite, compare, inspect, sites, hit, cw, interval, profile, cursor:pin ?? 0, linkRange:null,
      deep:data.source === 'deep_3d', span:data.span,
      row:pin === state.last ? clamp(state.row ?? 0, rows.length) : 0 };
    grid.setAttribute('aria-rowcount', rows.length);
    grid.classList.toggle('distances', !!profile);
    grid.setAttribute('aria-colcount', length);
    scroller.style.setProperty('--members', rows.length);
    scroller.style.setProperty('--track-w', length * cw + 'px');
    scroller.style.setProperty('--cw', cw + 'px');
    search.value = interval ? interval.map(i => i + 1).join('–') : '';
    $('motif-count').textContent = '';
    note.hidden = true;
    names();
    const svg = overview.querySelector('svg');
    const total = profile ? profile.fits.size : rows.length - 1;
    $('clear-profile').hidden = !profile;
    $('overview-label').textContent = profile ? 'Cα under 5 Å' : view.deep ? 'Hit coverage' : 'Neighbor coverage';
    overview.setAttribute('aria-describedby',profile ? 'profile-help' : 'coverage-help');
    overview.classList.toggle('distances',!!profile);
    svg.setAttribute('viewBox', '0 0 ' + length + ' ' + Math.max(1, total));
    const coverage = view.coverage = Array(length).fill(0);
    if (profile) {
      $('clear-profile').textContent = total + ' fits at ' + profile.anchor + ' ×';
      $('clear-profile').title = 'Return to coverage for all rows';
      $('clear-profile').setAttribute('aria-label','Clear the ' + total + ' fits at ' + profile.anchor + ' and show coverage');
      for (const distances of profile.fits.values()) {
        for (let i=0; i<length; i++) if (distances[i]<5) coverage[i]++;
      }
      // A gap has no finite distance, so it always breaks a shared run.
      view.runs = [];
      for (let i=0; i<length;) {
        if (coverage[i]!==total) { i++; continue; }
        const first=i++;
        while (i<length && coverage[i]===total) i++;
        if (i-first>=3) view.runs.push([first,i-1]);
      }
    } else {
      for (const row of rows.slice(1)) {
        for (let i=0; i<length; i++) if (row.seq[i]!=='-') coverage[i]++;
      }
    }
    overview.onpointermove = e => {
      const box = overview.getBoundingClientRect();
      const col = clamp(Math.floor((e.clientX - box.left) / box.width * length), length);
      overview.title = aa(rows[0].seq, col) + ' · ' + coverage[col] + ' of ' + total +
        (profile ? ' under 5 Å' : ' aligned');
    };
    svg.querySelector('path').setAttribute('d', 'M0 0' + coverage.map((n, i) => 'V' + n + 'H' + (i + 1)).join('') + 'V0Z');
    const left = pin === state.last ? state.left ?? 0 : 0;
    scroller.scrollLeft = left * cw;
    scroller.scrollTop = pin === state.last ? state.top ?? 0 : 0;
    if (pin != null && (state.last !== pin || state.left == null)) reveal(pin, true);
    if (pin == null && data.span && state.left == null) reveal(Math.floor((data.span[0] + data.span[1]) / 2) - 1, true);
    state.last = pin;
    paint(true);
    showLegend(rows);
    return rows.length;
  }
  function close() {
    view = null;
    legend.hidden = true;
    legend.replaceChildren();
    setCellDetail('');
    $('interval-status').textContent = '';
    $('clear-profile').hidden = true;
    $('family-tree').onclick = null;
    $('find-feature').hidden = true;
    $('find-feature').onclick = $('compare-site').onclick = null;
    drag = null;
    grid.replaceChildren();
  }
  return { open, close, clearInterval };
}
