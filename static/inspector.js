/* Selected protein and structural neighbors. Coordinates are zero-based internally.
 * Convert to one-based positions only for display and shareable URLs. */
'use strict';
function createAtlasInspector({ $, S, api, fmt, openProteinPhylo, openSuperpose }) {
  const text = (id, s) => { $(id).textContent = s; };
  const aa = (s,i) => i == null || i < 0 ? '—' : s[i]+String(i+1);
  const label = p => p.uniprot === 'Q99ZW2' ? 'SpCas9' : p.uniprot;
  const stage = $('model-stage'), picker = $('hit-picker');
  let q=null, scene=null, sceneError=false;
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
  }
  function clear() {
    q?.request.abort();
    q=null; scene?.query(null);
    if (picker.open) picker.close();
    stage.hidden=true; record(false);
    $('detail').setAttribute('aria-labelledby','detail-title');
  }
  function message() {
    text('model-message',sceneError?'3D unavailable':q?.chainError?'Structure unavailable':!q?.ca?'Loading structure…':'');
  }
  function configureScene(ctx) {
    if (q!==ctx || ctx.rendered || !ctx.ca || sceneError) return;
    try {
      scene ||= createAtlasRibbon(stage,trace);
      scene.query(points(ctx.ca)); ctx.rendered=true;
    } catch (err) { console.error(err); sceneError=true; }
    message();
  }
  function points(chain) {
    if (chain.ca.length!==chain.L*3 || chain.L<2 || chain.seq.length!==chain.L) throw Error('Invalid trace');
    return Array.from({length:chain.L},(_,i)=>chain.ca.slice(i*3,i*3+3));
  }
  function select(p) {
    clear();
    const ctx=q={p, hits:p.neighbors||[], request:new AbortController()};
    record(false);
    $('small-model').append(stage);
    stage.hidden=false;
    $('model-site').hidden=true; message();
    ctx.chain=api('/api/ca/'+encodeURIComponent(p.uniprot),{signal:ctx.request.signal}).then(ca=>{
      if (ca.uniprot!==p.uniprot || ca.L!==p.L) throw Error('Query mismatch');
      ctx.ca=ca; configureScene(ctx); return ca;
    }).catch(()=>{ if (q===ctx) {ctx.chainError=true;message();} return null; });
    metadata(p);
  }

  function compare(id) {
    if (picker.open) picker.close();
    openSuperpose(q.p.uniprot,id);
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
  $('all-hits').onclick=choose;
  $('inspect-pairs').onclick=()=>compare(q.hits[0].uniprot);
  $('inspect-family').onclick=()=>openProteinPhylo(q.p.uniprot,q.p);
  $('reset-model').onclick=()=>scene?.reset();
  function trace(pos) {
    if (!q?.ca) return;
    $('model-site').hidden=pos<0;
    text('model-site',aa(q.ca.seq,pos));
    scene?.point(pos,-1);
  }
  function escape() {
    if ($('detail').classList.contains('record-open')) { $('record-back').click();return true; }
    return false;
  }
  return {select,clear,metadata,escape};
}
