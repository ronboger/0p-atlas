/* Selected protein and structural neighbors. Coordinates are zero-based internally.
 * Convert to one-based positions only for display and shareable URLs. */
'use strict';
function createAtlasInspector({ $, S, api, fmt, openProteinPhylo, openSuperpose,
  esc, workbenchLink, selectProtein, syncButtons, syncPlotLayout, clearHover }) {
  const text = (id, s) => { $(id).textContent = s; };
  const press = (id, on) => $(id).setAttribute('aria-pressed', String(on));
  const bound = (x, n) => Math.max(0,Math.min(n-1,x));
  const aa = (s,i) => i == null || i < 0 ? '—' : s[i]+String(i+1);
  const label = p => p.uniprot === 'Q99ZW2' ? 'SpCas9' : p.uniprot;
  const byId = (q,id) => q.hits.findIndex(h => h.uniprot === id);
  const stage = $('model-stage'), picker = $('hit-picker');
  let q=null, scene=null, sceneError=false, revision=0;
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
    text('all-hits','All '+fmt(q.hits.length));
    $('all-hits').hidden=!q.hits.length;
    $('inspect-pairs').disabled=!q.hits.length;
    $('inspect-family').disabled=S.stats?.phylo_available===false;
    if (picker.open && !$('hit-list').contains(document.activeElement)) displayHits();
    if (S.inspectionPage==='pair') hitTitle(q.hits[q.rank]);
  }
  function writeRoute(push=false) {
    if (!q) return;
    const parts=[q.p.uniprot];
    if (S.inspectionPage) {
      parts.push(S.inspectionPage,q.viewed && q.hits[q.rank] ? q.hits[q.rank].uniprot : '-',q.pin==null?'-':q.pin+1);
    }
    const hash='#'+parts.join('/');
    if (hash!==location.hash) history[push?'pushState':'replaceState'](null,'',location.pathname+location.search+hash);
  }
  function page(name) {
    revision++;
    if (picker.open) picker.close();
    clearHover(); S.previewHit=null; S.inspectionPage=name;
    S.ovDirty=S.dirty=true;
    if (q) { q.preview=null; q.fit=null; }
    document.body.classList.toggle('in-inspector',!!name);
    document.body.classList.add('drawer-closed');
    $('pair-view').hidden=name!=='pair';
    $('detail').inert=!!name;
    syncButtons('#views','view',0);
    record(false);
    stage.hidden=!q;
    $('model-site').hidden=true;
    if (q) {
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
    page('');
    if (save) writeRoute();
    if (q && was) $(was==='pair'?'inspect-pairs':'inspect-family').focus({preventScroll:true});
  }
  function clear() {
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
  function select(p,route) {
    q?.request.abort(); scene?.query(null);
    const ctx=q={p, hits:p.neighbors||[], rank:0, pin:null, targetOnly:-1,
      showA:true, showB:true, request:new AbortController(), fits:new Map(),
      base:'/api/superpose/'+encodeURIComponent(p.uniprot)+'/', viewed:false};
    $('detail').setAttribute('aria-labelledby','protein-name');
    $('fit-details').open=false; $('query-site').value=''; $('query-site').max=p.L;
    text('query-name',label(p)); text('pair-back','← '+label(p));
    text('query-meta',(p.uniprot==='Q99ZW2'?p.uniprot+' · ':'')+fmt(p.L)+' aa');
    $('pair-back').title=p.title || p.uniprot;
    $('chain-a').querySelector('span').textContent=label(p);
    $('jump-site').querySelector('label').textContent=label(p)+' residue';
    $('query-region').innerHTML=workbenchLink('Search a region',{ q:p.uniprot, panel:'regions' });
    ctx.chain=api('/api/ca/'+encodeURIComponent(p.uniprot),{signal:ctx.request.signal}).then(ca=>{
      if (ca.uniprot!==p.uniprot || ca.L!==p.L) throw Error('Query mismatch');
      ctx.ca=ca; configureScene(ctx); return ca;
    }).catch(()=>{ if (q===ctx) {ctx.chainError=true;message();} return null; });
    restore(route);
    metadata(p);
  }

  function restore(route) {
    if (!q) return;
    if (!route) {map(false);return;}
    const i=byId(q,route.target), pos=Number(route.position);
    q.rank=i>=0?i:0;
    q.pin=Number.isInteger(pos) && pos>0 && pos<=q.p.L ? pos-1 : null;
    if (q.hits.length) compare(q.hits[q.rank].uniprot,false);
    else map();
  }

  function hitButton(h) {
    const el=document.createElement('button');
    el.className='hit-row';
    el.innerHTML='<span class="hit-rank mono"></span><span><b class="mono"></b><em></em></span><small>Compare →</small>';
    el.firstChild.textContent=h.rank;
    el.querySelector('b').textContent=h.uniprot;
    el.querySelector('em').textContent=h.organism || h.title || fmt(h.L)+' aa';
    el.title=[h.title,h.organism,fmt(h.L)+' aa'].filter(Boolean).join(' · ');
    el.setAttribute('aria-label','Compare '+label(q.p)+' with '+h.uniprot+' · '+el.title);
    const highlight=on=>{ S.previewHit=on?h.uniprot:null; S.ovDirty=true; };
    el.onpointerenter=el.onfocus=()=>highlight(true);
    el.onpointerleave=el.onblur=()=>highlight(false);
    el.onclick=()=>compare(h.uniprot);
    return el;
  }
  function displayHits() {
    const term=$('filter-hits').value.trim().toLowerCase(), items=[];
    for (const h of q.hits) {
      if (![h.uniprot,h.title,h.organism,h.gene].join(' ').toLowerCase().includes(term)) continue;
      const b=hitButton(h);
      if (q.viewed && h===q.hits[q.rank]) b.setAttribute('aria-current','true');
      items.push(b);
    }
    $('hit-list').replaceChildren(...items);
    if (!items.length) text('hit-list','No matches in this list. Try an accession or a shorter name.');
  }
  function choose() {
    text('hit-heading',label(q.p)+' matches');
    $('filter-hits').value=''; displayHits();
    picker.showModal(); $('filter-hits').focus(); $('hit-list').scrollTop=0;
  }
  $('filter-hits').oninput=displayHits;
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
  picker.onclose=()=>{ S.previewHit=null; S.ovDirty=true; };
  $('all-hits').onclick=$('browse-hits').onclick=()=>choose();
  $('inspect-pairs').onclick=()=>compare(q.hits[q.rank].uniprot);
  $('inspect-family').onclick=()=>openProteinPhylo(q.p.uniprot,q.p);
  $('pair-back').onclick=()=>map();
  $('prev-hit').onclick=()=>compare(q.hits[q.rank-1].uniprot);
  $('next-hit').onclick=()=>compare(q.hits[q.rank+1].uniprot);
  $('reset-model').onclick=()=>scene?.reset();
  $('open-match').onclick=()=>selectProtein(q.hits[q.rank].uniprot);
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
  async function getFit(ctx,h) {
    const key=h.uniprot;
    if (ctx.fits.has(key)) return ctx.fits.get(key);
    const job=(async()=>{
      const options={signal:ctx.request.signal};
      const j=await api(ctx.base+encodeURIComponent(h.uniprot),options);
      if (j.a.uniprot!==ctx.p.uniprot || j.b.uniprot!==h.uniprot || j.a.L!==ctx.p.L || j.b.L!==h.L ||
          j.pairs.length!==j.pair_dist.length || !j.query_frame) throw Error('Inconsistent pair');
      const a=buildMap(j.a.L,j.pairs,0), b=buildMap(j.b.L,j.pairs,1);
      const d=new Float32Array(j.a.L).fill(NaN);
      j.pairs.forEach(([i,k],p)=>{if (a[i]!==k || b[k]!==i) throw Error('Inconsistent residue mapping'); d[i]=j.pair_dist[p];});
      return {j,a,b,d};
    })();
    ctx.fits.set(key,job);
    try { return await job; } catch (err) {ctx.fits.delete(key);throw err;}
  }
  async function compare(id,push=true) {
    if (!q) return;
    const ctx=q, rank=byId(ctx,id), h=ctx.hits[rank];
    if (!h) {openSuperpose(ctx.p.uniprot,id);return;}
    const opening=S.inspectionPage!=='pair';
    if (opening) {
      page('pair'); $('pair-view').scrollTop=0; document.querySelector('.pair-right').scrollTop=0;
    } else {
      if (picker.open) picker.close();
      revision++; ctx.fit=null; ctx.preview=null;
      // Hide the previous hit immediately, without a one-frame jump to a query-only camera.
      scene?.show(ctx.showA,false); scene?.point(-1,-1);
    }
    const version=revision;
    ctx.rank=rank; ctx.targetOnly=-1; ctx.viewed=true;
    writeRoute(push && opening);
    hitTitle(h); message();
    $('pair-evidence').hidden=true;
    text('browse-hits','Hit '+(rank+1)+' of '+ctx.hits.length+'  ▾');
    $('prev-hit').disabled=rank===0; $('next-hit').disabled=rank===ctx.hits.length-1;
    $('chain-a').disabled=$('chain-b').disabled=true;
    $('pair-loading').hidden=false;
    text('pair-loading','Aligning structures…');
    if (opening) $('pair-back').focus({preventScroll:true});
    try {
      const [fit,ca]=await Promise.all([getFit(ctx,h),ctx.chain]);
      if (q!==ctx || version!==revision) return;
      if (!ca || fit.j.a.seq!==ca.seq) throw Error('Inconsistent sequence');
      ctx.fit=fit;
      scene?.overlay(points(fit.j.b,fit.j.query_frame),fit.a,fit.b);
      $('pair-loading').hidden=true;
      $('pair-evidence').hidden=false;
      renderPair(fit);
    } catch (err) {
      if (q!==ctx || version!==revision) return;
      failure('pair-loading','The full-chain fit could not be loaded.',()=>compare(id,false));
    }
  }
  $('original-fit').onclick=()=>{
    const h=q.hits[q.rank];
    openSuperpose(q.p.uniprot,h.uniprot);
  };
  function renderPair({j,a,b}) {
    const n=j.pairs.length;
    const pct=L=>(100*n/L).toFixed(1)+'%';
    drawTrack('track-a',a,label(q.p)); drawTrack('track-b',b,j.b.uniprot);
    text('coverage-text',pct(j.a.L)+' of query · '+pct(j.b.L)+' of hit');
    text('pair-count',fmt(n)+' pairs'); text('fit-name','Full-chain fit');
    text('fit-note','This fit realigns both chains. Its residue pairs can differ from the original search.'+
      ' Bright segments are paired. Dim segments are unpaired. Distances use the fitted Cα positions.');
    const f=(x,k=2)=>x==null?'—':x.toFixed(k);
    const rows=[
      ['RMSD · all '+fmt(n)+' pairs',f(j.rmsd_aligned)+' Å'],
      ['RMSD · '+fmt(j.n_close_5A)+' pairs under 5 Å',j.rmsd_close_5A==null?'—':f(j.rmsd_close_5A)+' Å'],
      ['TM-score · query / hit',f(j.tm_score_norm_a,3)+' / '+f(j.tm_score_norm_b,3)],
      ['Sequence identity · aligned pairs',f(100*j.seq_identity,1)+'%']
    ];
    $('fit-metrics').innerHTML=rows.map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(v)+'</dd>').join('');
    $('chain-a').disabled=$('chain-b').disabled=sceneError;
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
  function drawTrack(id,map,name) {
    let path='', i=0;
    while (i<map.length) {
      if (map[i]<0) { i++;continue; }
      const start=i++;
      while (i<map.length && map[i]>=0) i++;
      path+='M'+start+' 0H'+i+'V10H'+start+'Z';
    }
    const t=$(id);
    t.innerHTML='<svg aria-hidden="true" viewBox="0 0 '+map.length+' 10" preserveAspectRatio="none"><path d="'+path+'" fill="currentColor"/></svg><i hidden></i>';
    t.setAttribute('aria-label',name+' residue'); t.setAttribute('aria-valuemax',map.length);
  }
  function track(id,side) {
    const t=$(id); t.tabIndex=0; t.setAttribute('role','slider'); t.setAttribute('aria-valuemin','1');
    const count=()=>side?q.fit.b.length:q.fit.a.length;
    const pos=e=>{ const r=t.getBoundingClientRect();return bound(Math.floor(count()*(e.clientX-r.left)/r.width),count()); };
    t.onpointermove=e=>{ if (q?.fit && e.pointerType!=='touch') trace(pos(e),side,false); };
    t.onpointerleave=()=>trace(-1,side,false);
    t.onclick=e=>{if (q?.fit) trace(pos(e),side,true);};
    t.onkeydown=e=>{
      if (!q?.fit) return;
      if (e.key==='Escape') {e.preventDefault();dropPin();return;}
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
  function updateTip() {
    if (!q?.fit) return;
    let tip='Hover to trace a pair. Click to pin it across hits.';
    if (q.pin==null && q.targetOnly>=0) tip='This hit residue has no query partner. Its pin applies only to this hit.';
    if (q.pin!=null) tip='Change hits to follow '+aa(q.ca.seq,q.pin)+'.';
    $('site-tip').querySelector('span').textContent=tip;
  }
  function renderSite() {
    if (!q?.fit) return;
    const {j,a,d}=q.fit;
    const [i,k]=q.preview || [q.pin??-1,q.pin==null?q.targetOnly:a[q.pin]];
    const missing=i<0 && k<0, x=aa(j.a.seq,i), y=aa(j.b.seq,k);
    marker('track-a',i,a.length,j.a.seq); marker('track-b',k,j.b.L,j.b.seq);
    text('a-val',missing?fmt(j.a.L):x); text('b-val',missing?fmt(j.b.L):y);
    text('pin-state',q.preview?'Preview':missing?'':'Pinned');
    text('pair-site',missing?'Select a residue':i<0?y+' · Unpaired':k<0?x+' · Unpaired':x+' ↔ '+y+' · '+d[i].toFixed(2)+' Å');
    $('clear-pin').hidden=q.pin==null && q.targetOnly<0;
    text('try-site','Try '+aa(j.a.seq,exampleSite()));
    scene?.point(i,k); updateTip();
  }
  function trace(pos,side,commit) {
    if (!q?.ca) return;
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
      q.pin=i<0?null:i; q.targetOnly=i<0?j:-1; q.preview=null;
      $('query-site').value=i<0?'':i+1; writeRoute();
    } else q.preview=[i,j];
    renderSite();
  }
  function dropPin() {
    q.pin=q.preview=null; q.targetOnly=-1; $('query-site').value='';
    renderSite();writeRoute();
  }
  $('clear-pin').onclick=dropPin;
  $('jump-site').onsubmit=e=>{e.preventDefault();trace(+$('query-site').value-1,0,true);};
  $('try-site').onclick=()=>trace(exampleSite(),0,true);
  function escape() {
    if (S.inspectionPage) { map();return true; }
    if ($('detail').classList.contains('record-open')) { $('record-back').click();return true; }
    return false;
  }
  return {select,clear,metadata,escape,restore,map,compare};
}
