/* Selected protein and structural neighbors. Coordinates are zero-based internally.
 * Convert to one-based positions only for display and shareable URLs. */
'use strict';
function createAtlasInspector({ $, S, api, fmt, parseNewick, leadWithQuery, showFamilyAnalysis, openSuperpose,
  esc, workbenchLink, selectProtein, syncButtons, syncPlotLayout, clearHover }) {
  const text = (id, s) => { $(id).textContent = s; };
  const press = (id, on) => $(id).setAttribute('aria-pressed', String(on));
  const bound = (x, n) => Math.max(0,Math.min(n-1,x));
  const aa = (s,i) => i == null || i < 0 ? '—' : s[i]+String(i+1);
  const label = p => p.uniprot === 'Q99ZW2' ? 'SpCas9' : p.uniprot;
  const byId = (q,id) => q.hits.findIndex(h => h.uniprot === id);
  // The optional search app accepts one-based inclusive query ranges. Pass
  // editable bounds only. The user decides whether to start the search.
  function rangeLink(id, [first,last]) {
    if (first < 0 || last - first < 2 || last >= 9999) return '';
    const range = (first+1)+'-'+(last+1);
    return workbenchLink('Search '+range.replace('-','–'),{q:id,panel:'regions',range});
  }
  // The current alignment is a separate, fixed set of residue pairs. Never
  // overwrite the map's ranked hits or mix them with its cached graph paths.
  const collection = ctx => ctx.projected || ctx;
  function alignmentHits(data, query) {
    const ref = data.aligned_seqs.find(row => row.is_query);
    if (!ref || ref.uniprot !== query.uniprot || ref.seq.length !== query.L) return null;
    const hits = [];
    for (const row of data.aligned_seqs) {
      if (row === ref) continue;
      const path = row.target_index;
      if (!Array.isArray(path) || path.length !== query.L || !Number.isInteger(row.L)) return null;
      let n = 0, identical = 0, last = -1;
      for (const [i, k] of path.entries()) {
        if (k === -1 && row.seq[i] === '-') continue;
        if (!Number.isInteger(k) || k <= last || k >= row.L || row.seq[i] === '-') return null;
        last = k; n++;
        if (ref.seq[i] !== 'X' && ref.seq[i] === row.seq[i]) identical++;
      }
      hits.push({...row, n, identity:n ? identical / n : null});
    }
    if (!hits.length) return null;
    hits.sort((a,b) => (a.identity ?? Infinity) - (b.identity ?? Infinity) || b.n - a.n);
    hits.forEach((h,i) => h.rank = i + 1);
    return { hits, mode:data.source==='deep_3d'?'domains':'msa', rank:-1, viewed:false };
  }
  const stage = $('model-stage'), picker = $('hit-picker');
  let q=null, scene=null, sceneError=false, revision=0, drawerWasOpen=null;
  function record(on) {
    $('detail').classList.toggle('record-open',on);
    $('detail').setAttribute('aria-labelledby',on?'detail-title':'protein-name');
    $('record-back').hidden=!on; $('detail').scrollTop=0;
    if (on) $('record-back').focus({preventScroll:true});
  }
  $('open-record').onclick=()=>record(true);
  $('record-back').onclick=()=>{record(false);$('open-record').focus({preventScroll:true});};
  function metadata(p) {
    if (q?.p!==p) return;
    const title=p.title || 'Uncharacterized protein';
    text('protein-name',label(p)==='SpCas9'?'SpCas9':title);
    $('open-record').title=title+' · Protein details and links';
    $('open-record').querySelector('.identity').textContent=p.uniprot+' · '+fmt(p.L)+' aa';
    $('open-record').querySelector('.species').textContent=p.organism || p.gene || '';
    if (!$('two-hits').contains(document.activeElement)) {
      $('two-hits').replaceChildren(...q.hits.slice(0,2).map(hitButton));
    }
    const total = Math.max(q.hits.length, q.totalHits || 0);
    text('all-hits','All '+fmt(total));
    $('all-hits').hidden=!q.hits.length;
    renderHitsSummary();
    $('inspect-pairs').disabled=!q.hits.length;
    $('inspect-family').disabled=S.stats?.phylo_available===false;
    if (picker.open && !$('hit-list').contains(document.activeElement)) displayHits();
    if (S.inspectionPage==='pair') {
      const list=collection(q);
      hitTitle(list.hits[list.rank]);
      updateSteps();
    }
  }
  function sparkSvg(profile, w, h, cutFrac) {
    const pad = 2;
    const pts = profile.map((v, i) => {
      const x = (i / (profile.length - 1)) * w;
      const y = h - pad - Math.max(0, Math.min(1, v)) * (h - 2 * pad);
      return x.toFixed(1) + ',' + y.toFixed(1);
    }).join(' ');
    const y05 = (h - pad - 0.5 * (h - 2 * pad)).toFixed(1);
    const cut = cutFrac != null && cutFrac > 0 && cutFrac < 0.995
      ? `<line x1="${(cutFrac * w).toFixed(1)}" y1="0" x2="${(cutFrac * w).toFixed(1)}" y2="${h}" class="dist-cut"/>`
      : '';
    return `<svg class="dist-svg" viewBox="0 0 ${w} ${h}" preserveAspectRatio="none" aria-hidden="true">`
      + `<line x1="0" y1="${y05}" x2="${w}" y2="${y05}" class="dist-ref"/>`
      + `<polygon points="0,${h} ${pts} ${w},${h}" class="dist-fill"/>`
      + `<polyline points="${pts}" class="dist-line"/>${cut}</svg>`;
  }
  function renderHitsSummary() {
    const el = $('hits-summary');
    if (!q || !q.hits.length) { el.hidden = true; return; }
    const prof = q.p.tm_profile;
    const n05 = q.p.n_tm_ge_05;
    const total = Math.max(q.hits.length, q.totalHits || 0);
    if ((!prof || prof.length < 4) && n05 == null && total <= q.hits.length) { el.hidden = true; return; }
    const left = n05 != null
      ? `${fmt(n05)} same-fold (TM ≥ 0.5)` + (total > q.hits.length ? ` · ${fmt(total)} total` : '')
      : `${fmt(total)} 3D alignments`;
    const mini = prof && prof.length >= 4 ? sparkSvg(prof, 76, 16, null) : '';
    el.innerHTML = `<span>${esc(left)}</span>${mini}`;
    el.title = '3D similarity distribution across all ranked hits · click to browse all matches';
    el.hidden = false;
  }
  function renderHitDistribution() {
    const box = $('hit-distribution');
    if (!q || q.projected) { box.hidden = true; $('hit-more-wrap').hidden = true; return; }
    const prof = q.p.tm_profile;
    const total = Math.max(q.hits.length, q.totalHits || 0);
    const n05 = q.p.n_tm_ge_05;
    if ((!prof || prof.length < 4) && total <= q.hits.length && n05 == null) {
      box.hidden = true;
    } else {
      const shownText = total > q.hits.length
        ? `Showing ${fmt(q.hits.length)} of ${fmt(total)} ranked hits`
        : `${fmt(q.hits.length)} ranked hits`;
      const sameText = n05 != null ? `<span class="dist-same">${fmt(n05)} same-fold (TM ≥ 0.5)</span>` : '';
      const cutFrac = total > q.hits.length ? q.hits.length / total : null;
      const svg = prof && prof.length >= 4
        ? sparkSvg(prof, 480, 36, cutFrac)
          + `<div class="dist-axis mono"><span>#1 · TM ${prof[0].toFixed(2)}</span><span>TM 0.5 threshold</span><span>#${fmt(total)} · TM ${prof[prof.length - 1].toFixed(2)}</span></div>`
        : '';
      box.innerHTML = `<div class="dist-head"><strong>${esc(shownText)}</strong>${sameText}</div>${svg}`;
      box.hidden = false;
    }
    const cap = Math.min(total, q.browseCap || total);
    const wrap = $('hit-more-wrap'), btn = $('load-more-hits');
    if (q.hasMore && q.hits.length < cap) {
      const rem = cap - q.hits.length;
      const step = Math.min(100, rem);
      btn.disabled = !!q.loadingMore;
      btn.textContent = q.loadingMore
        ? 'Loading more structures…'
        : `Load ${fmt(step)} more (${fmt(q.hits.length)} of ${fmt(cap)} loaded)`;
      wrap.hidden = false;
    } else {
      wrap.hidden = true;
    }
  }
  async function loadMoreHits(ctx = q) {
    if (!ctx || ctx.loadingMore || !ctx.hasMore) return false;
    ctx.loadingMore = true;
    renderHitDistribution();
    try {
      const url = `/api/protein/${encodeURIComponent(ctx.p.uniprot)}/neighbors?offset=${ctx.hits.length}&limit=100`;
      const j = await api(url, { signal: ctx.request.signal });
      if (q !== ctx) return false;
      const seen = new Set(ctx.hits.map(h => h.uniprot));
      const added = (j.neighbors || []).filter(h => !seen.has(h.uniprot));
      ctx.hits.push(...added);
      ctx.hasMore = !!j.has_more && added.length > 0;
      if (Number.isFinite(j.total)) ctx.totalHits = j.total;
      if (Number.isFinite(j.browse_cap)) ctx.browseCap = j.browse_cap;
      ctx.loadingMore = false;
      metadata(ctx.p);
      renderHitDistribution();
      if (picker.open && !ctx.projected) {
        const prevScroll = $('hit-list').scrollTop;
        refreshPartnerFilter();
        if (!$('hit-list').contains(document.activeElement)) {
          displayHits();
          $('hit-list').scrollTop = prevScroll;
        }
      }
      // Hydrate missing descriptions for newly loaded hits in the background.
      const missing = added.filter(h => !h.title || !h.organism);
      if (missing.length) {
        for (let i = 0; i < missing.length; i += 40) {
          const chunk = missing.slice(i, i + 40);
          const ids = chunk.map(h => h.dom_id).filter(id => id != null).join(',');
          if (!ids) continue;
          api(`/api/descriptions?ids=${ids}`, { signal: ctx.request.signal }).then(({ items }) => {
            if (q !== ctx || !items) return;
            for (const h of chunk) {
              const e = items[h.uniprot];
              if (!e) continue;
              h.title = h.title || e.title;
              h.organism = h.organism || e.organism;
            }
            if (picker.open && !ctx.projected && !$('hit-list').contains(document.activeElement)) displayHits();
            if (S.inspectionPage === 'pair' && !ctx.projected) hitTitle(ctx.hits[ctx.rank]);
          }).catch(() => {});
        }
      }
      return added.length > 0;
    } catch {
      if (q === ctx) {
        ctx.loadingMore = false;
        renderHitDistribution();
      }
      return false;
    }
  }
  function writeRoute(push=false) {
    if (!q) return;
    const parts=[q.p.uniprot];
    if (S.inspectionPage) {
      const list=S.inspectionPage==='pair' ? collection(q) : q;
      parts.push(S.inspectionPage,list.viewed && list.hits[list.rank] ? list.hits[list.rank].uniprot : '-',q.pin==null?'-':q.pin+1);
      if (q.interval && q.pin!=null) parts[3]+=':'+q.interval.map(i=>i+1).join('-');
      if (q.domain && (S.inspectionPage==='family' || q.projected)) {
        if (S.inspectionPage==='family') parts[2]=q.returnMSA || '-';
        parts.push(q.domain);
      } else if (S.inspectionPage==='family' && q.returnMSA) {
        parts[2]=q.returnMSA;
        parts.push('msa');
      } else if (list.mode!=='full') parts.push(list.mode);
    }
    const hash='#'+parts.join('/');
    // Use a local lookup key, never serialize coordinates or trigger fits from a link.
    const atlasFits=q.profile?.key;
    if (hash!==location.hash || atlasFits!==history.state?.atlasFits) {
      const state={...history.state,atlasFits};
      history[push && hash!==location.hash?'pushState':'replaceState'](state,'',location.pathname+location.search+hash);
    }
  }
  function page(name) {
    cancelRegion();
    if (S.inspectionPage==='family') {
      $('family-help').open=false;
      closeAnalysis();
      alignment.close();
    }
    revision++;
    if (picker.open) picker.close();
    clearHover(); S.previewHit=null; S.inspectionPage=name;
    S.ovDirty=S.dirty=true;
    if (q) { q.preview=null; q.checking=false; q.fit=null; q.focusWindow=false; }
    document.body.classList.toggle('in-inspector',!!name);
    if (name) {
      if (drawerWasOpen === null) drawerWasOpen = !document.body.classList.contains('drawer-closed');
      document.body.classList.add('drawer-closed');
    } else if (drawerWasOpen !== null) {
      document.body.classList.toggle('drawer-closed', !drawerWasOpen);
      drawerWasOpen = null;
    }
    $('pair-view').hidden=name!=='pair';
    $('family-view').hidden=name!=='family';
    $('detail').inert=!!name;
    syncButtons('#views','view',name==='family' || (name==='pair' && q?.projected) ? 3 : 0);
    record(false);
    stage.hidden=!q || name==='family';
    $('model-site').hidden=true;
    if (q && name!=='family') {
      $(name==='pair'?'large-model':'small-model').append(stage);
      scene?.overlay(null); scene?.show(name==='pair'?q.showA:true,false); scene?.point(-1,-1); scene?.resize();
      message();
    }
    syncPlotLayout();
  }
  function message() {
    text('model-message', sceneError ? '3D unavailable. The alignment tracks still work.' :
      q?.chainError ? 'Structure unavailable' : !q?.ca ? 'Loading structure…' :
      S.inspectionPage==='pair' && q.fit && !q.showA && !q.showB ? 'Both structures hidden' : '');
  }
  function map(save=true) {
    const was=S.inspectionPage;
    if (q) q.domain=q.projected=q.returnMSA=q.interval=q.profile=null;
    page('');
    if (save) writeRoute();
    if (q && was) $(was==='pair'?'inspect-pairs':'inspect-family').focus({preventScroll:true});
  }
  function clear() {
    cancelRegion();
    if (q) q.checking=false;
    if (q?.prefetchTimer) clearTimeout(q.prefetchTimer);
    q?.request.abort(); q=null;
    scene?.query(null); page('');
    $('detail').setAttribute('aria-labelledby','detail-title');
  }
  function configureScene(ctx) {
    if (q!==ctx || ctx.rendered || !ctx.ca || sceneError) return;
    try {
      scene ||= createAtlasRibbon(stage,trace);
      scene.query(points(ctx.ca)); ctx.rendered=true;
    } catch (err) { console.error(err); sceneError=true; }
    message();
  }
  function points(chain,frame) {
    if (chain.ca.length!==chain.L*3 || chain.L<2 || chain.seq.length!==chain.L) throw Error('Invalid trace');
    return Array.from({length:chain.L},(_,i)=>{
      const raw=chain.ca.slice(i*3,i*3+3);
      if (!frame) return raw;
      // Invert the very same transform used on the server for this pair.
      const v=raw.map((x,j)=>x-frame.origin[j]), r=frame.rotation;
      return [0,1,2].map(k=>v[0]*r[0][k]+v[1]*r[1][k]+v[2]*r[2][k]);
    });
  }
  const isPlaceholderSeq = seq => typeof seq === 'string' && seq.length > 0 && /^X+$/.test(seq);
  function loadChain(ctx) {
    if (ctx.ca) return Promise.resolve(ctx.ca);
    if (!ctx.chainJob) {
      ctx.chainError = false;
      ctx.chainJob = api('/api/ca/' + encodeURIComponent(ctx.p.uniprot), { signal: ctx.request.signal }).then(ca => {
        if (ca.uniprot !== ctx.p.uniprot || ca.L !== ctx.p.L) throw Error('Query mismatch');
        ctx.ca = ca; ctx.chainError = false; configureScene(ctx); return ca;
      }).catch(err => {
        ctx.chainJob = null;
        if (q === ctx && err?.name !== 'AbortError') { ctx.chainError = true; message(); }
        return null;
      });
    }
    return ctx.chainJob;
  }
  function select(p,route) {
    cancelRegion();
    if (q) q.checking=false;
    if (q?.prefetchTimer) clearTimeout(q.prefetchTimer);
    q?.request.abort(); scene?.query(null);
    const hits = (p.neighbors||[]).slice();
    const ctx=q={p, hits, totalHits:p.total_3d_alignments||hits.length,
      browseCap:p.browse_cap||500, hasMore:!!p.has_more, loadingMore:false,
      rank:0, pin:null, targetOnly:-1, mode:'full',
      showA:true, showB:true, request:new AbortController(), fits:new Map(), maps:new Map(),
      distances:new Map(),
      base:'/api/superpose/'+encodeURIComponent(p.uniprot)+'/', viewed:false};
    $('detail').setAttribute('aria-labelledby','protein-name');
    $('fit-details').open=false; $('query-site').value=''; $('query-site').max=p.L;
    text('query-name',label(p)); text('pair-back','← '+label(p));
    text('query-meta',(p.uniprot==='Q99ZW2'?p.uniprot+' · ':'')+fmt(p.L)+' aa');
    $('pair-back').title=p.title || p.uniprot;
    $('chain-a').querySelector('span').textContent=label(p);
    $('jump-site').querySelector('label').textContent=label(p)+' residue';
    $('switch-method').hidden=!p.graph_paths;
    loadChain(ctx);
    restore(route);
    metadata(p);
    // Warm Hit #1 quietly after the user pauses on a protein card so clicking "Inspect alignments" is instant.
    if (!route && hits.length) {
      ctx.prefetchTimer = setTimeout(() => {
        if (q === ctx && !S.inspectionPage && !ctx.request.signal.aborted && !ctx.fits.has('full/' + hits[0].uniprot)) {
          getFit(ctx, hits[0], 'full').catch(() => {});
        }
      }, 280);
    }
  }

  function restore(route) {
    if (!q) return;
    q.profile=null;
    q.projected=null;
    if (!route) {map(false);return;}
    const i=byId(q,route.target), [token,range]=String(route.position).split(':'), pos=Number(token);
    q.rank=i>=0?i:0;
    q.pin=Number.isInteger(pos) && pos>0 && pos<=q.p.L ? pos-1 : null;
    const [a,b]=/^\d+-\d+$/.test(range) ? range.split('-').map(Number) : [];
    q.interval=q.pin!=null && a>=1 && a<=pos && pos<=b && b<=q.p.L && b-a>=2 ? [a-1,b-1] : null;
    q.mode=route.method==='graph' && q.p.graph_paths?'graph':'full';
    q.domain=/^(domains|multiple|dom_[1-9]\d*)$/.test(route.method) ? route.method : '';
    const mapped=route.method==='msa' || !!q.domain;
    const saved=q.profiles?.get(history.state?.atlasFits);
    if (saved && saved.scope===q.domain && (route.panel==='family' || mapped)) q.profile=saved;
    q.returnMSA=mapped && route.panel==='family' && route.target!=='-' ? route.target : null;
    if (route.panel==='pair' && mapped) {
      family(false,route.target);
    } else if (route.panel==='family') {
      q.viewed=i>=0;
      family(false);
    } else if (route.target && route.target !== '-' && i < 0) {
      compare(route.target, false);
    } else if (q.hits.length) compare(q.hits[q.rank].uniprot,false);
    else map();
  }

  function hitButton(h) {
    const sk=skMeta(h);
    const el=document.createElement('button');
    el.className='hit-row';
    el.innerHTML='<span class="hit-rank mono"></span><span class="hit-info"><span class="hit-name"></span><span class="hit-sub"><b class="mono"></b><em></em></span></span><small>Compare →</small>';
    el.firstChild.textContent=h.rank;
    const nameEl=el.querySelector('.hit-name');
    nameEl.textContent=h.title || '';
    nameEl.hidden=!h.title;
    el.querySelector('b').textContent=h.uniprot;
    const subMeta=[h.organism || fmt(h.L)+' aa', h.tm_q!=null ? 'TM '+h.tm_q.toFixed(2) : ''].filter(Boolean).join(' · ');
    el.querySelector('em').textContent=subMeta;
    el.querySelector('.hit-sub').prepend(skDot(sk));
    el.title=[h.title,h.organism,sk.name,fmt(h.L)+' aa',h.tm_q!=null?'TM '+h.tm_q.toFixed(2):''].filter(Boolean).join(' · ');
    el.setAttribute('aria-label','Compare '+label(q.p)+' with '+h.uniprot+' · '+el.title);
    const highlight=on=>{ S.previewHit=on?h.uniprot:null; S.ovDirty=true; };
    el.onpointerenter=el.onfocus=()=>highlight(true);
    el.onpointerleave=el.onblur=()=>highlight(false);
    el.onclick=()=>{
      if (q.projected && picker.open) q.projected.filterAt=$('only-partners').checked ? q.pin : null;
      compare(h.uniprot);
    };
    return el;
  }
  function partnerSummary() {
    if (q.pin==null) return null;
    const list=collection(q);
    const maps=list.hits.map(h=>q.maps.get(list.mode+'/'+h.uniprot)).filter(Boolean);
    return { checked:maps.length, paired:maps.filter(m=>m[q.pin]>=0).length,
      total:list.hits.length, complete:maps.length===list.hits.length };
  }
  function displayHits() {
    const term=$('filter-hits').value.trim().toLowerCase(), items=[];
    const list=collection(q);
    for (const h of list.hits) {
      if (![h.uniprot,h.title,h.organism,h.gene,skMeta(h).name].join(' ').toLowerCase().includes(term)) continue;
      const map=q.pin!=null ? q.maps.get(list.mode+'/'+h.uniprot) : null;
      if ($('only-partners').checked && (!map || map[q.pin]<0)) continue;
      const b=hitButton(h);
      if (q.projected) b.firstChild.textContent=items.length+1;
      if (map && !$('partner-filter').hidden) {
        const k=map[q.pin], summary=k<0?'Unpaired':'Residue '+(k+1);
        const action=b.querySelector('small');
        action.textContent=summary+' →';
        if (k<0) action.classList.add('no-partner');
        b.setAttribute('aria-label',b.getAttribute('aria-label')+' · '+summary);
      }
      if (q.projected) {
        const identity=h.identity == null ? '—' : (100*h.identity).toFixed(1)+'%';
        const residue=map ? map[q.pin]<0?'Gap':h.seq[q.pin]+String(map[q.pin]+1) : '';
        const action=b.querySelector('small');
        action.className='hit-identity';
        b.dataset.accession=h.uniprot;
        action.innerHTML='<strong></strong><span class="match-pct">'+identity+'</span><span>'+fmt(h.n)+' pairs</span>';
        action.firstChild.textContent=residue;
        const distance=document.createElement('span');
        distance.className='site-distance';
        distance.hidden=true;
        action.prepend(distance);
        b.setAttribute('aria-label',b.getAttribute('aria-label')+' · '+residue+' · '+identity+' identity over '+h.n+' pairs');
      }
      if (list.viewed && h===list.hits[list.rank]) b.setAttribute('aria-current','true');
      items.push(b);
    }
    $('hit-list').replaceChildren(...items);
    updateDistances();
    if (!items.length) text('hit-list','No matches in this list. Try an accession or a shorter name.');
  }
  // Measure the pinned position with the same fixed correspondences as the 3D
  // viewer. Only fetch on request. Update the labels in place, without re-sorting.
  const checkDistances=$('check-distances');
  let checking=null;
  function updateDistances() {
    const list=q.projected;
    const paired=list && q.pin!=null ? list.hits.filter(h=>h.target_index[q.pin]>=0) : [];
    const measured=paired.map(h=>q.distances.get(list.mode+'/'+h.uniprot)?.[q.pin]).filter(Number.isFinite);
    const ready=measured.length;
    if (document.activeElement===checkDistances && ready===paired.length) $('hit-heading').focus({preventScroll:true});
    checkDistances.hidden=!paired.length || ready===paired.length;
    $('show-profile').hidden=!!checking || ready<2 || ready!==paired.length;
    if (paired.length) {
      const site=aa(q.ca.seq,q.pin);
      $('show-profile').textContent='Show '+paired.length+' fits at '+site+' on alignment →';
      $('show-profile').title='Show distances for every hit paired at '+site+', including filtered rows';
    }
    checkDistances.textContent=checking?'Stop':ready?'Check remaining distances':'Check 3D distances';
    if (!checking && $('filter-hits').value.trim() && paired.length) {
      checkDistances.textContent='Check distances for all '+paired.length+' paired hits';
    }
    text('check-progress',checking ? ready+' of '+paired.length+' fitted' :
      ready===paired.length && ready ? measured.filter(d=>d<5).length+' of '+ready+' site Cα distances under 5 Å' :
      list?.failed ? ready+' of '+paired.length+' fitted. Some fits are unavailable.' : '');
    if (!paired.length) return;
    for (const el of $('hit-list').querySelectorAll('[data-accession]')) {
      const span=el.querySelector('.site-distance');
      const distances=q.distances.get(list.mode+'/'+el.dataset.accession);
      const d=distances?.[q.pin];
      span.hidden=!Number.isFinite(d);
      if (span.hidden) continue;
      const value=d.toFixed(2)+' Å';
      span.textContent=value;
      const context=windowCounts(distances);
      span.title='Site Cα distance in the alignment fit. '+context;
      if (!el.dataset.label) el.dataset.label=el.getAttribute('aria-label');
      el.setAttribute('aria-label',el.dataset.label+' · Cα distance '+value+' · '+context);
    }
  }
  checkDistances.onclick=async()=>{
    if (checking) { checking=null; updateDistances(); return; }
    const ctx=q, list=q.projected, ticket={};
    const todo=list.hits.filter(h=>h.target_index[ctx.pin]>=0 && !ctx.distances.has(list.mode+'/'+h.uniprot));
    checking=ticket; list.failed=false;
    const current=()=>checking===ticket && q===ctx && picker.open && ctx.projected===list;
    async function load() {
      while (current() && todo.length) {
        try { await getFit(ctx,todo.shift(),list.mode); } catch { list.failed=true; }
        if (current()) updateDistances();
      }
    }
    updateDistances();
    await Promise.all([load(),load()]);
    if (current()) { checking=null; updateDistances(); }
  };
  // Keep the set of fitted hits fixed at the original site. Other points on
  // the profile must have the same denominator, even if some rows have gaps.
  $('show-profile').onclick=()=>{
    const list=q.projected, fits=new Map();
    for (const h of list.hits) {
      if (h.target_index[q.pin]<0) continue;
      const d=q.distances.get(list.mode+'/'+h.uniprot);
      if (!Number.isFinite(d?.[q.pin])) return;
      fits.set(h.uniprot,d);
    }
    if (fits.size<2) return;
    const scope=q.domain || '', anchor=aa(q.ca.seq,q.pin);
    const key=[q.p.uniprot,scope,anchor].join('/');
    q.profile={fits,anchor,scope,key};
    q.profiles ||= new Map();
    q.profiles.set(key,q.profile);
    family(false);
  };
  $('clear-profile').onclick=()=>{
    q.profile=null;
    family(false);
  };
  function refreshPartnerFilter(pairedOnly) {
    const counts=partnerSummary(), show=!!(counts?.complete && q.ca);
    $('partner-filter').hidden=!show || (!!q.projected && counts.paired===counts.total);
    if (pairedOnly !== undefined) $('only-partners').checked=show && pairedOnly && counts.paired>0;
    else if (!show) $('only-partners').checked=false;
    if (show) {
      const source=q.projected?(q.domain?'domain hits':'neighbors'):q.mode==='graph'?'stored 0p alignments':'full-chain fits';
      $('partner-filter').querySelector('span').textContent='Hits paired at '+aa(q.ca.seq,q.pin)+' · '+counts.paired+' of '+counts.total+' '+source;
      $('only-partners').disabled=counts.paired===0;
    }
  }
  function choose(pairedOnly=false) {
    const subject = q.pin!=null && q.ca ? aa(q.ca.seq,q.pin) : label(q.p);
    text('hit-heading',q.projected ? 'Compare '+subject+' in 3D' : label(q.p)+' matches');
    $('identity-note').hidden=!q.projected;
    refreshPartnerFilter(pairedOnly);
    $('filter-hits').value=''; renderHitDistribution(); displayHits();
    const touch=matchMedia('(pointer: coarse)').matches;
    $('hit-heading').toggleAttribute('autofocus',touch);
    picker.showModal();
    $(touch?'hit-heading':'filter-hits').focus();
    $('hit-list').scrollTop=0;
  }
  function pairSteps() {
    const list=collection(q), current=list.hits[list.rank];
    const paired=q.projected && q.pin!=null && list.filterAt===q.pin && current.target_index[q.pin]>=0;
    const hits=paired ? list.hits.filter(h=>h.target_index[q.pin]>=0) : list.hits;
    return { hits, index:hits.indexOf(current), paired };
  }
  function updateSteps() {
    const {hits,index,paired}=pairSteps();
    const more = !q.projected && q.totalHits > hits.length;
    const labelTotal = more ? fmt(hits.length) + ' (' + fmt(q.totalHits) + ' total)' : fmt(hits.length);
    text('browse-hits',(paired?'Paired ':q.projected?'Match ':'Hit ')+(index+1)+' of '+labelTotal+'  ▾');
    $('prev-hit').disabled=index<=0;
    $('next-hit').disabled=index>=hits.length-1 && !(!q.projected && q.hasMore);
  }
  async function stepBy(delta) {
    const ctx=q, ver=revision;
    if (!ctx) return;
    const {hits,index}=pairSteps();
    if (hits[index+delta]) {
      compare(hits[index+delta].uniprot);
    } else if (delta > 0 && !ctx.projected && ctx.hasMore) {
      const wasRank = collection(ctx).rank;
      const loaded = await loadMoreHits(ctx);
      if (loaded && q === ctx && revision === ver && S.inspectionPage === 'pair' && !ctx.projected && collection(ctx).rank === wasRank) {
        const next = pairSteps();
        if (next.hits[index + delta]) compare(next.hits[index + delta].uniprot);
      }
    }
  }
  $('filter-hits').oninput=displayHits;
  $('only-partners').onchange=()=>{displayHits(); $('hit-list').scrollTop=0;};
  $('show-partners').onclick=()=>choose(true);
  picker.onkeydown=e=>{
    if (e.key==='Escape') { e.preventDefault(); e.stopPropagation(); picker.close();return; }
    const rows=[...$('hit-list').querySelectorAll('button')];
    if (!rows.length) return;
    const index=rows.indexOf(e.target);
    if (e.key==='ArrowDown' || e.key==='ArrowUp') {
      e.preventDefault();
      const next=index+(e.key==='ArrowDown'?1:-1);
      (next<0?$('filter-hits'):rows[Math.min(next,rows.length-1)]).focus();
    } else if (e.key==='Enter' && e.target===$('filter-hits')) {
      e.preventDefault(); rows[0].click();
    }
  };
  picker.onclick=e=>{
    if (e.target!==picker) return;
    const r=picker.getBoundingClientRect();
    if (e.clientX<r.left || e.clientX>r.right || e.clientY<r.top || e.clientY>r.bottom) picker.close();
  };
  $('close-hits').onclick=()=>picker.close();
  picker.onclose=()=>{
    checking=null;
    if (q && S.inspectionPage==='family') q.projected=null;
    S.previewHit=null; S.ovDirty=true;
  };
  $('all-hits').onclick=()=>choose();
  $('hits-summary').onclick=()=>choose();
  $('load-more-hits').onclick=()=>loadMoreHits();
  $('browse-hits').onclick=()=>choose(pairSteps().paired);
  $('inspect-pairs').onclick=()=>compare(q.hits[q.rank].uniprot);
  $('inspect-family').onclick=()=>family();
  $('pair-back').onclick=()=>q.projected ? family(false) : map();
  $('prev-hit').onclick=()=>stepBy(-1);
  $('next-hit').onclick=()=>stepBy(1);
  $('reset-model').onclick=()=>scene?.reset();
  $('open-match').onclick=()=>selectProtein(collection(q).hits[collection(q).rank].uniprot);
  function failure(id,name,retry) {
    const b=document.createElement('button'); b.className='link'; b.textContent='Try again';
    b.onclick=retry; $(id).replaceChildren(document.createTextNode(name+' '),b); $(id).hidden=false;
  }
  function hitTitle(h) {
    text('match-title',h.title||h.uniprot);
    text('match-meta',[h.organism,fmt(h.L)+' aa'].filter(Boolean).join(' · '));
    text('target-name',h.uniprot); $('chain-b').querySelector('span').textContent=h.uniprot;
    $('open-match').textContent='Open '+h.uniprot+' on map';
  }

  function buildMap(length,pairs,side) {
    const result=new Int32Array(length).fill(-1);
    for (const p of pairs) result[p[side]]=p[1-side];
    return result;
  }
  async function graphPaths(ctx) {
    if (!ctx.paths) {
      ctx.paths=api('/api/graph-paths/'+encodeURIComponent(ctx.p.uniprot),{signal:ctx.request.signal}).then(data=>{
        if (data.query!==ctx.p.uniprot) throw Error('Wrong query');
        const paths=new Map(data.hits.map(h=>[h.uniprot,h.pairs]));
        if (paths.size!==data.hits.length || paths.size>ctx.hits.length) throw Error('Wrong neighbors');
        const maps=new Map();
        for (const h of ctx.hits) {
          const path=paths.get(h.uniprot);
          if (path === undefined) continue;
          if (!Array.isArray(path)) throw Error('Invalid path');
          let x=-1, y=-1;
          for (const pair of path) {
            if (!Array.isArray(pair) || pair.length!==2) throw Error('Invalid path');
            const [i,j]=pair;
            if (!Number.isInteger(i) || !Number.isInteger(j) || i<=x || i>=ctx.p.L || j<=y || j>=h.L) {
              throw Error('Invalid path');
            }
            x=i; y=j;
          }
          maps.set('graph/'+h.uniprot,buildMap(ctx.p.L,path,0));
        }
        if (maps.size!==paths.size) throw Error('Wrong neighbors');
        // Publish only a complete, self-consistent set. A failed load is retryable.
        for (const [key,map] of maps) ctx.maps.set(key,map);
      }).catch(err=>{ctx.paths=null;throw err;});
    }
    return ctx.paths;
  }
  async function getFit(ctx,h,mode) {
    const key=mode+'/'+h.uniprot;
    if (ctx.fits.has(key)) return ctx.fits.get(key);
    const job=(async()=>{
      const options={signal:ctx.request.signal};
      if (mode!=='full') {
        if (mode==='graph') await graphPaths(ctx);
        const mapped = ctx.maps.get(key);
        if (!mapped) throw Error('No stored path for this hit');
        options.method='POST'; options.headers={'Content-Type':'application/json'};
        options.body=JSON.stringify({target_index:Array.from(mapped),target_length:h.L});
      }
      const j=await api(ctx.base+encodeURIComponent(h.uniprot),options);
      if (j.a.uniprot!==ctx.p.uniprot || j.b.uniprot!==h.uniprot || j.a.L!==ctx.p.L || j.b.L!==h.L ||
          j.pairs.length!==j.pair_dist.length || !j.query_frame) throw Error('Inconsistent pair');
      const a=buildMap(j.a.L,j.pairs,0), b=buildMap(j.b.L,j.pairs,1);
      const d=new Float32Array(j.a.L).fill(NaN);
      j.pairs.forEach(([i,k],p)=>{
        if (a[i]!==k || b[k]!==i) throw Error('Inconsistent residue mapping');
        const value=j.pair_dist[p];
        if (!Number.isFinite(value) || value<0) throw Error('Invalid residue distance');
        d[i]=value;
      });
      if (mode!=='full' && a.some((target,i)=>target!==ctx.maps.get(key)[i])) {
        throw Error('The fit changed the supplied residue pairs');
      }
      if ((mode==='msa' || mode==='domains') && !isPlaceholderSeq(j.b.seq) && j.pairs.some(([i,k])=>h.seq[i]!==j.b.seq[k])) {
        throw Error('The aligned sequence differs from the structure');
      }
      if (mode!=='full' && mode!=='graph') ctx.distances.set(key,d);
      ctx.maps.set(key,a);
      return {j,a,b,d};
    })();
    ctx.fits.set(key,job);
    try { return await job; } catch (err) {ctx.fits.delete(key);throw err;}
  }
  async function compare(id,push=true) {
    if (!q) return;
    const ctx=q, list=collection(ctx), rank=byId(list,id), h=list.hits[rank], mode=list.mode;
    if (!h) {openSuperpose(ctx.p.uniprot,id);return;}
    cancelRegion();
    const opening=S.inspectionPage!=='pair';
    if (opening) {
      page('pair'); $('pair-view').scrollTop=0; document.querySelector('.pair-right').scrollTop=0;
    } else {
      if (picker.open) picker.close();
      revision++; ctx.fit=null; ctx.preview=null; ctx.checking=false;
      // Hide the previous hit immediately, without a one-frame jump to a query-only camera.
      scene?.show(ctx.showA,false); scene?.point(-1,-1);
    }
    const version=revision;
    list.rank=rank; ctx.targetOnly=-1; list.viewed=true;
    ctx.returnMSA=ctx.projected ? id : null;
    text('pair-back',ctx.projected?'← Alignment':'← '+label(ctx.p));
    $('pair-back').title=ctx.projected?'Return to the alignment':ctx.p.title || ctx.p.uniprot;
    $('switch-method').hidden=!!ctx.projected || !ctx.p.graph_paths;
    writeRoute(push && opening);
    hitTitle(h); message();
    $('pair-evidence').hidden=true;
    updateSteps();
    $('chain-a').disabled=$('chain-b').disabled=true;
    $('pair-loading').hidden=false;
    text('pair-loading',ctx.projected?'Fitting aligned residues…':mode==='graph'?'Fitting stored 0p pairs…':'Aligning structures…');
    if (opening) $('pair-back').focus({preventScroll:true});
    try {
      const [fit,ca]=await Promise.all([getFit(ctx,h,mode),loadChain(ctx)]);
      if (q!==ctx || version!==revision) return;
      if (!ca || (!isPlaceholderSeq(ca.seq) && !isPlaceholderSeq(fit.j.a.seq) && fit.j.a.seq!==ca.seq)) {
        throw Error('Inconsistent sequence');
      }
      if (isPlaceholderSeq(ca.seq) && !isPlaceholderSeq(fit.j.a.seq)) ca.seq = fit.j.a.seq;
      ctx.fit=fit;
      ctx.windowShown=null;
      scene?.overlay(points(fit.j.b,fit.j.query_frame),fit.a,fit.b);
      $('pair-loading').hidden=true;
      $('pair-evidence').hidden=false;
      renderPair(fit);
      prefetchAdjacent(ctx, version);
    } catch (err) {
      if (q!==ctx || version!==revision) return;
      if (err?.name !== 'AbortError') console.error('Pair compare failed:', err);
      failure('pair-loading',ctx.projected?'These aligned residues could not be fitted.':mode==='graph'?'This stored path could not be fitted.':'The full-chain fit could not be loaded.',()=>compare(id,false));
      if (ctx.p.graph_paths && !ctx.projected) {
        const alt=document.createElement('button'); alt.className='link';
        alt.textContent=mode==='graph'?'Use full-chain fit':'Use stored 0p pairs';
        alt.onclick=changeMethod; $('pair-loading').append(alt);
      }
    }
  }
  function prefetchAdjacent(ctx, version) {
    // Quietly warm the next (and previous) neighbor sequentially so stepping with -> / <- is instant.
    const { hits, index } = pairSteps();
    const mode = collection(ctx).mode;
    const targets = [hits[index + 1], hits[index - 1]].filter(
      h => h && !ctx.fits.has(mode + '/' + h.uniprot)
    );
    if (!targets.length) return;
    (async () => {
      for (const nextHit of targets) {
        if (q !== ctx || revision !== version || S.inspectionPage !== 'pair' || ctx.request.signal.aborted) return;
        try { await getFit(ctx, nextHit, mode); } catch { /* ignore prefetch failure */ }
      }
    })();
  }
  function changeMethod() {
    q.incomplete=false;
    q.mode=q.mode==='graph'?'full':'graph'; compare(q.hits[q.rank].uniprot,false);
  }
  $('switch-method').onclick=changeMethod;
  $('original-fit').onclick=()=>{
    const h=q.hits[q.rank];
    openSuperpose(q.p.uniprot,h.uniprot);
  };
  // Regional views never replace cached hits or the neighborhood's alignment.
  const regionActions=$('region-actions'), refit=$('refit-range'), realign=$('realign-range');
  const restoreFit=$('restore-fit'), status=$('range-status');
  function updateActions() {
    const {fit,interval}=q;
    const changed=!!fit.original;
    const count=interval && fit.j.pairs.filter(([i])=>i>=interval[0] && i<=interval[1]).length;
    refit.hidden=changed || !S.stats?.region_fit || !count || count<8;
    realign.hidden=changed || !interval || interval[1]-interval[0]<7 ||
      !globalThis.Worker || !globalThis.WebAssembly ||
      ![q.ca,fit.j.b].every(c=>c && c.L<=2699 && c.ca.length===3*c.L &&
        c.seq.length===c.L && /^[ARNDCQEGHILKMFPSTWYV]+$/.test(c.seq));
    restoreFit.hidden=!changed;
    regionActions.hidden=!changed && refit.hidden && realign.hidden;
    refit.disabled=realign.disabled=!!q.regionJob;
    status.textContent=fit.description || q.regionMessage || (interval ? 'Query '+(interval[0]+1)+'–'+(interval[1]+1) : '');
  }
  function showRegionalFit(fit) {
    q.fit=fit;
    q.preview=null; q.targetOnly=-1; q.checking=false;
    q.windowShown=null;
    scene?.overlay(points(fit.j.b,fit.j.query_frame),fit.a,fit.b,fit.j.b.breaks);
    renderPair(fit);
    if (fit.original) {
      text('fit-name',fit.fresh?'Regional 0p alignment':'Regional fit');
      text('fit-note',fit.fresh
        ? '0p aligned the selected query residues against the full hit. Restore to see the original pairs.'
        : 'Only selected pairs determine the orientation. Distances and summary statistics cover the full original path.');
    }
  }
  restoreFit.onclick=()=>{if(q?.fit?.original) showRegionalFit(q.fit.original);};
  function newPath(ctx,first,last,signal) {
    const chains=[ctx.ca,ctx.fit.j.b].map(({seq,ca})=>({seq,ca}));
    const worker=new Worker('/static/region-worker.js');
    let timer, cancel;
    return new Promise((resolve,reject)=>{
      cancel=()=>reject(Error('Alignment unavailable'));
      timer=setTimeout(cancel,20000);
      signal.addEventListener('abort',cancel,{once:true});
      worker.onmessage=({data})=>Array.isArray(data?.pairs)?resolve(data.pairs):cancel();
      worker.onerror=worker.onmessageerror=cancel;
      worker.postMessage({chains,first,last,side:0});
    }).finally(()=>{
      clearTimeout(timer);signal.removeEventListener('abort',cancel);worker.terminate();
    });
  }
  function cancelRegion() {
    if (!q) return;
    q.regionJob?.abort();
    q.regionJob=null; q.regionMessage='';
  }
  async function runRegion(fresh) {
    if (!q?.interval || !q.fit || q.fit.original || q.regionJob) return;
    const ctx=q, original=q.fit, {j}=original, [first,last]=q.interval;
    const job=ctx.regionJob=new AbortController();
    const current=()=>q===ctx && ctx.regionJob===job && ctx.fit===original;
    ctx.regionMessage=fresh?'Aligning selection…':'Fitting selection…';
    updateActions();
    let message='Could not fit this range. The original alignment is unchanged.';
    try {
      const pairs=fresh ? await newPath(ctx,first,last,job.signal) : j.pairs;
      if (!current()) return;
      if (pairs.length<8) {
        message='Fewer than eight pairs found. Try a longer range.';
        return;
      }
      const a=buildMap(j.a.L,pairs,0), b=buildMap(j.b.L,pairs,1);
      const body={target_index:Array.from(a),target_length:b.length};
      if (!fresh) body.fit_indices=pairs.flatMap(([i],k)=>i>=first && i<=last?[k]:[]);
      const response=await api(ctx.base+encodeURIComponent(j.b.uniprot),{
        method:'POST',signal:job.signal,headers:{'Content-Type':'application/json'},body:JSON.stringify(body)
      });
      if (!current()) return;
      if (response.a.uniprot!==j.a.uniprot || response.b.uniprot!==j.b.uniprot ||
          response.a.seq!==j.a.seq || response.b.seq!==j.b.seq || !response.query_frame ||
          JSON.stringify(response.pairs)!==JSON.stringify(pairs) ||
          JSON.stringify(response.fit_indices)!==JSON.stringify(body.fit_indices) ||
          response.pair_dist.length!==pairs.length || response.pair_dist.some(v=>!Number.isFinite(v) || v<0))
        throw Error('Inconsistent regional fit');
      const d=new Float32Array(a.length).fill(NaN);
      pairs.forEach(([i],k)=>d[i]=response.pair_dist[k]);
      const description=(fresh?'Realigned':'Fitted')+' query '+(first+1)+'–'+(last+1);
      cancelRegion();
      showRegionalFit({a,b,d,original,fresh,description,j:response});
    } catch {
      // Keep the previous fit when the worker or the server is unavailable.
    } finally {
      if (current()) {ctx.regionJob=null;ctx.regionMessage=message;updateActions();}
    }
  }
  refit.onclick=()=>runRegion(false);
  realign.onclick=()=>runRegion(true);
  const pairTracks=createPairTracks({$,trace,selectRange(side,from,to) {
    if (!q?.fit) return;
    // The existing pin, region search and shared URLs use query coordinates.
    const lo=Math.min(from,to), hi=Math.max(from,to);
    const indices=side ? q.fit.b.slice(lo,hi+1).filter(i=>i>=0) : [lo,hi];
    if (!indices.length) { trace(to,side,true); return; }
    const first=indices[0], last=indices.at(-1);
    q.interval=last>first ? [first,last] : null;
    pairTracks.forgetScroll();
    trace(from<to ? first : last,0,true);
  }});
  function renderPair({j,a,b}) {
    const graph=q.mode==='graph', n=j.pairs.length;
    const pct=L=>(100*n/L).toFixed(1)+'%';
    drawTrack('track-a',a,label(q.p)); drawTrack('track-b',b,j.b.uniprot);
    pairTracks.attach(q.fit);
    text('coverage-text',pct(j.a.L)+' of query · '+pct(j.b.L)+' of hit' +
      (q.projected?' · '+(100*j.seq_identity).toFixed(1)+'% identity':''));
    text('pair-count',fmt(n)+' pairs'); text('fit-name',q.domain?'All aligned pairs':q.projected?'Alignment fit':graph?'Stored 0p alignment':'Full-chain fit');
    text('switch-method',graph?'Realign full chains':'Use stored 0p pairs');
    $('original-fit').hidden=graph || !!q.projected;
    text('fit-note',(q.projected?'This fit keeps the alignment’s residue pairs fixed.':graph?'The fit keeps the stored 0p residue pairs fixed.':'This fit realigns both chains. Its residue pairs can differ from the original search.')+
      ' Bright segments are paired. Dim segments are unpaired. Distances use the fitted Cα positions.');
    const f=(x,k=2)=>x==null?'—':x.toFixed(k);
    const rows=[
      ['RMSD · all '+fmt(n)+' pairs',f(j.rmsd_aligned)+' Å'],
      ['RMSD · '+fmt(j.n_close_5A)+' pairs under 5 Å',j.rmsd_close_5A==null?'—':f(j.rmsd_close_5A)+' Å'],
      ['TM-score · query / hit',f(j.tm_score_norm_a,3)+' / '+f(j.tm_score_norm_b,3)],
      ...(q.projected ? [] : [['Sequence identity · aligned pairs', f(100*j.seq_identity,1)+'%']])
    ];
    $('fit-metrics').innerHTML=rows.map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(v)+'</dd>').join('');
    if (q.domain) $('fit-note').textContent+=' The selected region filters the proteins. Every aligned pair contributes to the fit, including pairs outside the region.';
    if (q.projected || q.interval) $('fit-note').textContent+=' With no selected range, the window includes up to 15 query residues on each side. Counts use the displayed Cα distances in the same fit. Focusing hides residues outside the window.';
    $('chain-a').disabled=$('chain-b').disabled=sceneError;
    focusWindow();
    $('query-site').value=q.pin==null?'':q.pin+1;
    updateChains();
  }
  function updateChains() {
    for (const [id,on] of [['chain-a',q.showA],['chain-b',q.showB]]) {
      press(id,on);
      $(id).title=(on?'Hide ':'Show ')+$(id).textContent.trim();
    }
    scene?.show(q.showA,q.showB); message(); renderSite();
  }
  $('chain-a').onclick=()=>{q.showA=!q.showA;updateChains();};
  $('chain-b').onclick=()=>{q.showB=!q.showB;updateChains();};

  function marker(id,i,n,seq) {
    const t=$(id), bar=t.querySelector('i');
    bar.hidden=i<0;
    if (i>=0) bar.style.left=(100*(i+.5)/n)+'%';
    t.setAttribute('aria-valuenow',Math.max(1,i+1));
    t.setAttribute('aria-valuetext',i<0?'No residue':aa(seq,i));
  }
  function trackShape(map) {
    let path='', i=0;
    while (i<map.length) {
      if (map[i]<0) { i++;continue; }
      const start=i++;
      while (i<map.length && map[i]>=0) i++;
      path+='M'+start+' 0H'+i+'V10H'+start+'Z';
    }
    return '<svg aria-hidden="true" viewBox="0 0 '+map.length+' 10" preserveAspectRatio="none"><path d="'+path+'" fill="currentColor"/></svg>';
  }
  function drawTrack(id,map,name) {
    const t=$(id);
    t.innerHTML=trackShape(map)+'<i hidden></i>';
    t.setAttribute('aria-label',name+' residue'); t.setAttribute('aria-valuemax',map.length);
  }
  function track(id,side) {
    const t=$(id); t.tabIndex=0; t.setAttribute('role','slider'); t.setAttribute('aria-valuemin','1');
    const count=()=>side?q.fit.b.length:q.fit.a.length;
    const pos=e=>{ const r=t.getBoundingClientRect();return bound(Math.floor(count()*(e.clientX-r.left)/r.width),count()); };
    let start=null;
    if (!side) {
      t.onpointerdown=e=>{
        if (e.button!==0 || !q?.fit || q.fit.original) return;
        start={fit:q.fit,x:e.clientX,i:pos(e)};
        t.setPointerCapture(e.pointerId);
      };
      t.onpointercancel=t.onlostpointercapture=()=>{start=null;};
    }
    t.onpointermove=e=>{
      if (!q?.fit) return;
      if (start && start.fit===q.fit && Math.abs(start.x-e.clientX)>3) {
        text('pair-site','Query '+(Math.min(start.i,pos(e))+1)+'–'+(Math.max(start.i,pos(e))+1));
      } else if (e.pointerType!=='touch') trace(pos(e),side,false);
    };
    t.onpointerup=e=>{
      const drag=start;start=null;
      if (!drag || drag.fit!==q?.fit || Math.abs(drag.x-e.clientX)<=3) return;
      const end=pos(e);
      if (end===drag.i) return;
      q.interval=[Math.min(end,drag.i),Math.max(end,drag.i)];
      trace(end,0,true);
    };
    t.onpointerleave=()=>trace(-1,side,false);
    t.onclick=e=>{if (q?.fit) trace(pos(e),side,true);};
    t.onkeydown=e=>{
      if (!q?.fit) return;
      if (e.key==='Escape' && !q.interval) {e.preventDefault();dropPin();return;}
      let p=(side?(q.pin==null?q.targetOnly:q.fit.a[q.pin]):q.pin)??-1;
      if (e.key==='ArrowRight'||e.key==='ArrowUp') p+=e.shiftKey?10:1;
      else if (e.key==='ArrowLeft'||e.key==='ArrowDown') p-=e.shiftKey?10:1;
      else if (e.key==='Home') p=0;
      else if (e.key==='End') p=count()-1;
      else if (e.key==='Enter'||e.key===' ') { if (q.preview?.[side]>=0) p=q.preview[side]; }
      else return;
      e.preventDefault(); trace(bound(p,count()),side,true);
    };
  }
  track('track-a',0); track('track-b',1);
  function exampleSite() {
    if (q.p.uniprot==='Q99ZW2') return q.pin===9?403:9;
    const pairs=q.fit.j.pairs;
    if (!pairs.length) return Math.floor(q.p.L/2);
    const first=pairs[Math.floor(pairs.length/2)][0];
    return first===q.pin?pairs[0][0]:first;
  }
  // The window is in query sequence coordinates. Count only the displayed
  // distances, which the server rounds to hundredths of an ångström.
  function queryWindow() {
    return q.interval || [Math.max(0,q.pin-15), Math.min(q.p.L-1,q.pin+15)];
  }
  function windowCounts(d) {
    const [first,last]=queryWindow();
    let total=0, close=0;
    for (let i=first;i<=last;i++) if (Number.isFinite(d[i])) { total++; if (d[i]<5) close++; }
    return 'Query '+(first+1)+'–'+(last+1)+' · '+(total ? close+' of '+total+' aligned pairs under 5 Å' : 'No aligned pairs');
  }
  function siteWindow() {
    if (!q.interval && (!q.projected || q.pin==null || q.fit.a[q.pin]<0)) return null;
    const [first,last]=queryWindow();
    return {first,last,range:(first+1)+'–'+(last+1)};
  }
  function focusWindow() {
    const span=siteWindow(), {a,b}=q.fit;
    const paired=span && a.subarray(span.first,span.last+1).some(k=>k>=0);
    $('query-region').innerHTML=(span && rangeLink(q.p.uniprot,[span.first,span.last])) ||
      workbenchLink('Search a region',{ q:q.p.uniprot, panel:'regions' });
    if (!paired) q.focusWindow=false;
    // Moving the pin inside an unchanged crop must preserve camera zoom.
    if (q.focusWindow && q.windowShown===span.range) return;
    let masks=null;
    if (q.focusWindow) {
      masks=[a.map((_,i)=>i>=span.first && i<=span.last?i:-1),
        b.map(i=>i>=span.first && i<=span.last?i:-1)];
    }
    if (masks || q.windowShown) scene?.focus(masks);
    q.windowShown=masks ? span.range : null;
    for (const [side,id] of ['track-a','track-b'].entries()) {
      const track=$(id);
      track.querySelector('.trace-window')?.remove();
      if (!masks) continue;
      // Outline the query interval. Fill only the paired runs on both tracks,
      // since a contiguous query selection may skip entire target insertions.
      const band=document.createElement('span');
      band.className='trace-window';
      if (!side) {
        band.style.setProperty('--start',100*span.first/a.length+'%');
        band.style.setProperty('--width',100*(span.last-span.first+1)/a.length+'%');
      }
      band.innerHTML=trackShape(side ? masks[1] : masks[0].map(i=>i<0 ? -1 : a[i]));
      track.querySelector('i').before(band);
    }
    const button=$('focus-site');
    button.hidden=!paired || !scene;
    $('try-site').hidden=!!span;
    press('focus-site',!!masks);
    if (span) {
      button.textContent=masks?'Show full chains':'Focus '+span.range;
      button.title='Show this query sequence window and its paired residues without changing the fit';
    }
  }
  $('focus-site').onclick=()=>{ q.focusWindow=!q.focusWindow; focusWindow(); };
  function updateTip() {
    if (!q?.fit) return;
    const check=$('check-all'); check.hidden=true;
    $('show-partners').hidden=true;
    if (q.fit.original) {
      $('site-tip').querySelector('span').textContent='Temporary view. Stored alignments are unchanged.';
      return;
    }
    let tip='Drag along the query to select a region.';
    if (q.pin==null && q.targetOnly>=0) tip='This hit residue has no query partner. Its pin applies only to this hit.';
    if (q.pin!=null) {
      const {paired:n,checked,total}=partnerSummary();
      $('show-partners').hidden=checked!==total || !n;
      const name=aa(q.ca.seq,q.pin);
      if (checked===total) tip=name+' has a partner in '+n+' of '+total+(q.mode==='graph'?' stored 0p alignments.':' full-chain fits.');
      else if (q.checking) tip='Checking '+name+' · '+checked+' of '+total+' fits ready';
      else tip=q.incomplete?'Some fits were unavailable. '+checked+' of '+total+' checked.':'Change hits to follow '+name+'.';
      if (checked<total) {
        check.hidden=false; check.textContent=q.checking?'Stop':'Check all '+total;
      }
    }
    if (q.projected) {
      check.hidden=true;
      $('show-partners').hidden=true;
      tip='Residue pairs from the alignment';
      if (q.pin!=null) {
        const {paired,total}=partnerSummary();
        const region=siteWindow();
        tip=region ? windowCounts(q.fit.d)
          : paired+' of '+total+' neighbors aligned at '+aa(q.ca.seq,q.pin);
        $('show-partners').hidden=paired===0 || paired===total;
      }
    }
    if (q.interval && !q.projected) tip=windowCounts(q.fit.d)+'. '+tip;
    $('site-tip').querySelector('span').textContent=tip;
  }
  $('check-all').onclick=async()=>{
    if (!q?.fit) return;
    if (q.checking) {q.checking=false;updateTip();return;}
    const ctx=q, ticket={}, mode=ctx.mode;
    ctx.checking=ticket; ctx.incomplete=false;
    const todo=ctx.hits.filter(h=>!ctx.maps.has(mode+'/'+h.uniprot));
    async function load() {
      while (ctx.checking===ticket && todo.length) {
        try {await getFit(ctx,todo.shift(),mode);} catch {ctx.incomplete=true;}
        if (ctx===q && ctx.fit && ctx.mode===mode) updateTip();
      }
    }
    updateTip(); await Promise.all(mode === 'full' ? [load()] : [load(), load()]);
    if (ctx===q && ctx.checking===ticket) {ctx.checking=false;updateTip();}
  };
  function renderSite() {
    if (!q?.fit) return;
    const {j,a,d}=q.fit;
    const [i,k]=q.preview || [q.pin??-1,q.pin==null?q.targetOnly:a[q.pin]];
    const missing=i<0 && k<0, x=aa(j.a.seq,i), y=aa(j.b.seq,k);
    updateActions();
    const range=q.interval;
    pairTracks.select(range && {id:range.join('-'),side:0,first:range[0],last:range[1]});
    pairTracks.mark(i,k,null,!!q.preview);
    marker('track-a',i,a.length,j.a.seq); marker('track-b',k,j.b.L,j.b.seq);
    text('a-val',missing?fmt(j.a.L):x); text('b-val',missing?fmt(j.b.L):y);
    text('pin-state',q.preview?'Preview':missing?'':'Pinned');
    text('pair-site',missing?'Select a residue':i<0?y+' · Unpaired':k<0?x+' · Unpaired':x+' ↔ '+y+' · '+d[i].toFixed(2)+' Å');
    $('clear-pin').hidden=q.pin==null && q.targetOnly<0;
    text('try-site','Try '+aa(j.a.seq,exampleSite()));
    scene?.point(i,k); updateTip();
  }
  function trace(pos,side,commit) {
    if (!q?.ca || S.inspectionPage==='family') return;
    if (!S.inspectionPage) {
      if (side) return;
      $('model-site').hidden=pos<0; text('model-site',aa(q.ca.seq,pos)); scene?.point(pos,-1);
      if (commit && pos>=0 && q.hits.length) { q.pin=pos; compare(q.hits[q.rank].uniprot); }
      return;
    }
    if (!q.fit) return;
    if (pos<0) { q.preview=null; renderSite();return; }
    const i=side?q.fit.b[pos]:pos, j=side?pos:q.fit.a[pos];
    if (commit) {
      cancelRegion();
      if (q.projected && q.pin!==i) q.projected.filterAt=null;
      q.pin=i<0?null:i; q.targetOnly=i<0?j:-1; q.preview=null;
      if (q.interval && (i<q.interval[0] || i>q.interval[1])) q.interval=null;
      updateSteps(); focusWindow();
      pairTracks.reveal(side,pos);
      $('query-site').value=i<0?'':i+1; writeRoute();
    } else q.preview=[i,j];
    renderSite();
  }
  function dropPin() {
    cancelRegion();
    q.interval=null;
    q.pin=q.preview=null; q.targetOnly=-1; q.checking=false; $('query-site').value='';
    if (q.projected) q.projected.filterAt=null;
    updateSteps(); focusWindow(); renderSite();writeRoute();
  }
  $('clear-pin').onclick=dropPin;
  $('jump-site').onsubmit=e=>{e.preventDefault();trace(+$('query-site').value-1,0,true);};
  $('try-site').onclick=()=>trace(exampleSite(),0,true);

  const alignment = createNeighborhoodAlignment({ $, parseNewick, leadWithQuery, label, aa, fmt, rangeLink });
  const tools = $('family-tools'), extra = $('family-extra');
  function closeAnalysis(returnFocus = false) {
    if (extra.hidden) return false;
    const button = tools.querySelector('[aria-expanded=true]');
    button.setAttribute('aria-expanded', 'false');
    extra.hidden = true;
    showFamilyAnalysis(null);
    if (returnFocus) {
      $('family-view').scrollTop = 0;
      button.focus({preventScroll:true});
    }
    return true;
  }
  tools.querySelectorAll('button[data-analysis]').forEach(button => {
    button.onclick = () => {
      const open = button.getAttribute('aria-expanded') === 'true';
      closeAnalysis(open);
      if (open) return;
      $('family-help').open = false;
      button.setAttribute('aria-expanded', 'true');
      extra.hidden = false;
      extra.dataset.kind = button.dataset.analysis;
      showFamilyAnalysis(button.dataset.analysis, q.p, q.neighborhood, q.domains, q.pin, id => {
        const inView = q.visibleRows?.some(row => row.uniprot === id);
        family(false, id, inView ? q.domain : 'domains');
      });
      $('family-view').scrollTo({top: $('family-view').scrollHeight,
        behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth'});
    };
  });
  $('family-help').ontoggle = () => {
    if ($('family-help').open) closeAnalysis(false);
  };
  $('find-feature').addEventListener('click', () => {
    $('family-help').open = false;
    closeAnalysis();
  });

  const scopes = $('region-choices'), changeScope = $('change-scope');
  changeScope.onclick = () => family(true, null, q.domain ? '' : 'domains');
  // Domains share one set of projected residue pairs. Every tree gets its
  // own visible rows and scroll state. Do not recompute site scores on a subset.
  function domainRows(ctx, all) {
    const groups = all.domain_trees || [];
    const selected = groups.find(g => g.id === ctx.domain);
    const repeated = all.aligned_seqs.filter(row =>
      row.is_query || groups.filter(group => group.members.includes(row.uniprot)).length > 1);
    if (!['domains','multiple'].includes(ctx.domain) && !selected) ctx.domain = 'domains';
    scopes.replaceChildren();
    if (groups.length) {
      const title = document.createElement('span');
      title.textContent = 'Shared regions';
      scopes.append(title);
      const choice = (id, name, count, tip) => {
        const button = document.createElement('button');
        button.type = 'button';
        button.dataset.region = id;
        button.setAttribute('aria-pressed', String(ctx.domain === id));
        button.textContent = name;
        const n = document.createElement('small');
        n.textContent = '(' + fmt(count) + ')';
        button.append(n);
        button.title = tip;
        button.setAttribute('aria-label', tip);
        button.onclick = () => family(true, null, id);
        scopes.append(button);
      };
      choice('domains', 'All', all.aligned_seqs.length - 1, 'Show coverage for all domain matches');
      for (const g of [...groups].sort((a,b) => a.q_span[0] - b.q_span[0])) {
        const range = g.q_span.join('–'), count = g.members.length - 1;
        choice(g.id, range, count, 'Structural tree for query residues ' + range + ' · ' + count + ' matches');
      }
      if (repeated.length > 1 && repeated.length < all.aligned_seqs.length) {
        choice('multiple', groups.length === 2 ? 'In both trees' : 'In multiple trees', repeated.length - 1,
          'Show hits in more than one region tree. Ranges can overlap.');
      }
    }
    scopes.hidden = !groups.length;
    const info = all.retrieval || {};
    const notes = ['The domain search tests candidates from available sources. A missing hit can reflect limited retrieval.'];
    if (Number.isInteger(info.n_candidates)) notes.push(fmt(info.n_candidates) + ' candidates.');
    if (info.truncated) notes.push('The search reached its compute limit.');
    if (!info.incoming_available) notes.push('Incoming matches were unavailable.');
    text('retrieval-note', notes.join(' '));
    if (ctx.domain === 'multiple') {
      if (repeated.length < 2) throw Error('No common tree members');
      return {...all, aligned_seqs:repeated, msa_tracks:{}};
    }
    if (!selected) return all;
    const members = new Set(selected.members);
    const aligned_seqs = all.aligned_seqs.filter(row => members.has(row.uniprot));
    if (!selected.newick || aligned_seqs.length !== members.size) throw Error('Invalid region tree');
    return {...all, aligned_seqs, span:selected.q_span, trees:{struct_dist:selected.newick}, msa_tracks:{}};
  }

  async function family(push = true, fixedTarget = null, scope = q?.domain || '') {
    if (!q || (S.inspectionPage === 'family' && push && scope === q.domain)) return;
    const ctx = q, deep = !!scope, switching = scope !== (ctx.domain || '');
    if (switching) {
      ctx.profile = null;
      if (!ctx.domain) ctx.previousMSA = ctx.returnMSA;
      ctx.returnMSA = deep ? null : ctx.previousMSA;
    }
    ctx.domain = scope;
    ctx.projected = null;
    page('family');
    const version = revision, query = ctx.p;
    const hit = ctx.returnMSA || (!deep && ctx.viewed ? ctx.hits[ctx.rank]?.uniprot : null);
    $('family-view').classList.toggle('is-domain', deep);
    scopes.hidden = true;
    for (const key of ['region-help','domain-scores','retrieval-note']) $(key).hidden = !deep;
    $('neighbor-scores').hidden = deep;
    changeScope.textContent = deep ? '← Neighbors' : 'Shared domains';
    for (const control of tools.querySelectorAll('[data-analysis]')) {
      control.hidden = deep || control.dataset.analysis === 'deep';
    }
    text('family-title', query.uniprot === 'Q99ZW2' ? 'SpCas9' : query.title || query.uniprot);
    const caption = [query.uniprot, query.organism, fmt(query.L) + ' aa'].filter(Boolean);
    text('family-caption', caption.join(' · '));
    text('back-match', hit ? 'Back to comparison' : 'Compare structures');
    $('back-match').title = hit || 'Compare with the first structural neighbor';
    tools.querySelector('[data-analysis=profile]').textContent =
      query.phylo?.family_id != null ? 'Family details' : 'Profile & members';
    $('back-match').hidden = deep || !ctx.hits.length || !!ctx.returnMSA;
    $('back-match').onclick = () => compare(ctx.hits[ctx.rank].uniprot);
    $('family-view').scrollTop = 0;
    $('family-content').hidden = true;
    $('family-loading').hidden = false;
    text('family-loading', deep ? 'Finding shared regions…' : 'Loading tree and alignment…');
    $('family-title').focus({preventScroll:true});
    if (!fixedTarget) writeRoute(push);
    try {
      const source = deep ? 'domains' : 'neighborhood';
      const id = encodeURIComponent(query.uniprot);
      const path = deep ? 'deep/' + id : 'neighborhood/' + id;
      const [response, chain] = await Promise.all([
        ctx[source] || api('/api/phylo/' + path, {signal:ctx.request.signal}), loadChain(ctx)
      ]);
      if (q !== ctx || revision !== version) return;
      if (response.query_uniprot !== query.uniprot ||
          response.source !== (deep ? 'deep_3d' : 'neighborhood_3d')) throw Error('Inconsistent alignment');
      if (deep && response.aligned_seqs.length < 2) {
        text('family-loading', response.discovery_notes?.[0]?.detail || 'No shared regions were returned for these candidates.');
        return;
      }
      const data = deep ? domainRows(ctx, response) : response;
      ctx.viewports ||= {};
      const state = ctx.viewports[scope] ||= {};
      const list = chain && alignmentHits(data, query);
      if (deep && chain && !list) throw Error('Missing mappings');
      $('family-loading').hidden = true;
      $('family-content').hidden = false;
      if (ctx.returnMSA && list && byId(list, ctx.returnMSA) >= 0) {
        $('back-match').hidden = false;
        $('back-match').onclick = () => {
          ctx.projected = list;
          list.filterAt = ctx.pin;
          compare(ctx.returnMSA);
        };
      } else if (ctx.returnMSA) {
        ctx.returnMSA = null;
        $('back-match').hidden = deep || !ctx.hits.length;
        text('back-match', 'Compare structures');
        $('back-match').title = 'Compare with the first structural neighbor';
        writeRoute();
      }
      // A fresh full-chain fit would not represent the highlighted alignment.
      if (ctx.profile && !ctx.returnMSA) $('back-match').hidden = true;
      if (list) {
        for (const h of list.hits) ctx.maps.set(list.mode + '/' + h.uniprot, h.target_index);
      }
      const n = alignment.open({
        data, query, chain, hit, state, pin:ctx.pin, interval:ctx.interval, profile:ctx.profile,
        pinSite(pos, interval) {
          if (deep && pos !== ctx.pin) closeAnalysis();
          ctx.interval = interval;
          ctx.pin = pos; ctx.targetOnly = -1; writeRoute();
        },
        inspect: list ? () => { ctx.projected = list; choose(true); } : null,
        compare(row) {
          if (deep && !list) {
            text('find-note', 'The structure is unavailable. The alignment can still be explored.');
            $('find-note').hidden = false;
            return;
          }
          ctx.projected = list;
          if (list) list.filterAt = null;
          compare(row.uniprot);
        },
      });
      ctx[source] = response;
      ctx.visibleRows = data.aligned_seqs;
      tools.querySelector('[data-analysis=deep]').hidden = !deep;
      caption.push(fmt(n - 1) + (deep ? ' domain matches' : ' neighbors'));
      if (deep && response.retrieval?.truncated) caption.push('Limited search');
      if (hit && !data.aligned_seqs.some(row => row.uniprot === hit)) caption.push(hit + ' is outside this tree');
      text('family-caption', caption.join(' · '));
      if (fixedTarget) {
        if (list && byId(list, fixedTarget) >= 0) {
          list.filterAt = ctx.pin;
          ctx.projected = list;
          compare(fixedTarget, false);
        } else {
          writeRoute();
          text('find-note','The shared residue mapping is unavailable. Showing the alignment.');
          $('find-note').hidden=false;
        }
      }
    } catch (err) {
      if (q !== ctx || revision !== version) return;
      if (err?.name !== 'AbortError') console.error('Family view failed:', err);
      $('family-content').hidden = true;
      scopes.hidden = true;
      if (deep) ctx.domains = null;
      else ctx.neighborhood = null;
      failure('family-loading', deep ? 'This domain alignment is unavailable.' :
        'A neighborhood alignment is unavailable for this protein.', () => family(false, fixedTarget));
    }
  }

  function escape() {
    if ($('family-help').open) {
      $('family-help').open=false;
      $('family-help').querySelector('summary').focus();
      return true;
    }
    if (closeAnalysis(true)) return true;
    if (S.inspectionPage==='family' && alignment.clearInterval()) return true;
    if (S.inspectionPage==='family' && q?.profile) { $('clear-profile').click();return true; }
    if (S.inspectionPage==='pair' && q?.interval && q.fit) {
      cancelRegion();
      q.interval=null; q.focusWindow=false; focusWindow(); renderSite(); writeRoute();
      return true;
    }
    if (S.inspectionPage==='pair' && q?.projected) { family(false);return true; }
    if (S.inspectionPage==='family' && q?.domain) { family(false,null,'');return true; }
    if (S.inspectionPage) { map();return true; }
    if ($('detail').classList.contains('record-open')) { $('record-back').click();return true; }
    return false;
  }
  return {select,clear,metadata,escape,restore,map,compare,family};
}
