/* One alignment, two levels of detail. All indices here are zero-based.
 * Full sequence positions keep the gaps in an experimental coordinate model.
 * A column has two residues if and only if the supplied alignment paired them. */
'use strict';
function pairColumns(fit) {
  const {a,b,observed,j}=fit, columns=[], runs=[];
  const lengths=[a.length,observed?.length || b.length];
  const lookup=lengths.map(n=>new Int32Array(n).fill(-1));
  const pos=k=>j.b.author_numbers?j.b.author_numbers[k]-1:k;
  let i=0,k=0,run;
  function add(q,t) {
    if (q>=0) lookup[0][q]=columns.length;
    if (t>=0) lookup[1][t]=columns.length;
    columns.push([q,t]);
  }
  for (const [x,y] of j.pairs) {
    const z=pos(y);
    if (!Number.isInteger(x) || !Number.isInteger(y) || !Number.isInteger(z) ||
        x<i || z<k || x>=lengths[0] || z>=lengths[1] || a[x]!==y || b[y]!==x)
      throw Error('Unordered alignment');
    if (!run || x!==i || z!==k) {run={q:x,t:z,n:0};runs.push(run);}
    // Insertions on both sides have no implied pairing or alignment register.
    while (i<x) add(i++,-1);
    while (k<z) add(-1,k++);
    add(i++,k++);run.n++;
  }
  while (i<lengths[0]) add(i++,-1);
  while (k<lengths[1]) add(-1,k++);
  return {lengths,columns,lookup,runs};
}

function createPairTracks({$,trace,selectRange}) {
  const plot=$('pair-bands'), toggle=$('sequence-toggle'), region=$('sequences');
  const pane=$('sequence-scroll'), strip=$('sequence-strip');
  const width=15, cells=new Map();
  let fit=null, model=null, range=null, mark=-1;
  let cursor=null, drag=null, busy=0, hovered=-1, oldKey='';
  let fresh=true, savedScroll=null, runAt=null, scrollDrag=0;
  const shown=()=>fit && !region.hidden && pane.clientWidth;
  const dense=t=>t<0?-1:fit.observed?fit.observed[t]:t;
  const target=k=>k<0?-1:fit.j.b.author_numbers?fit.j.b.author_numbers[k]-1:k;
  const close=i=>fit.d[i]<5;
  const within=(q,t)=>range ? (range.side?t:q)>=range.first && (range.side?t:q)<=range.last :
    true;
  function bandPath(q,t,n) {
    const [x,y]=model.lengths, a=q*10000/x, b=t*10000/y, c=(q+n)*10000/x,d=(t+n)*10000/y;
    return 'M'+a+' 0C'+a+' 480 '+b+' 520 '+b+' 1000H'+d+'C'+d+' 520 '+c+' 480 '+c+' 0Z';
  }
  function bands() {
    if(!fit) return;
    cells.get(mark)?.classList.remove('marked');
    const [a,b]=model.lengths;
    let svg='<defs><linearGradient id="pair-gradient" x1="0%" y1="0%" x2="0%" y2="100%"><stop class="q-stop"/><stop class="t-stop" offset="1"/></linearGradient></defs>';
    for (const [index,r] of model.runs.entries()) {
      svg+='<g data-run="'+index+'">';
      let start=0;
      while (start<r.n) {
        const near=close(r.q+start),on=within(r.q+start,r.t+start);
        let end=start+1;
        while (end<r.n && near===close(r.q+end) && on===within(r.q+end,r.t+end)) end++;
        const style=on?(near?'near':'far'):'outside';
        svg+='<path class="'+style+'" d="'+bandPath(r.q+start,r.t+start,end-start)+'"/>';
        start=end;
      }
      svg+='</g>';
    }
    plot.innerHTML=svg+'<path id="pair-hairline" fill="none" vector-effect="non-scaling-stroke"/>';
    cursor=$('pair-hairline'); hovered=-1;mark=-1;
    plot.setAttribute('aria-label',fit.j.pairs.length+' aligned pairs in '+model.runs.length+' consecutive runs. Brighter bands join Cα positions under 5 angstroms apart.');
    plot.dataset.pairs=String(fit.j.pairs.length);
    plot.dataset.close=String(fit.j.pair_dist.filter(x=>x<5).length);
  }
  function showRun(index) {
    if(index===hovered)return;
    plot.querySelector('.pointed')?.classList.remove('pointed');
    hovered=index;
    if(index<0)return;
    plot.querySelector('[data-run="'+index+'"]').classList.add('pointed');
  }
  function leaveBand(){if(hovered>=0)trace(-1,0,false);}
  plot.onpointerleave=plot.onpointercancel=leaveBand;
  plot.onpointermove=e=>{
    if (!fit || e.pointerType==='touch') return;
    const el=e.target.closest('[data-run]');
    if (!el) {leaveBand();return;}
    const u=Number(el.dataset.run), r=model.runs[u];
    // Invert the same monotone cubic used for the ribbon boundary.
    const rect=plot.getBoundingClientRect(), y=(e.clientY-rect.top)/rect.height;
    let l=0,h=1;
    for(let step=0;step<14;step++){
      const t=(l+h)/2,s=1-t;
      if(1.44*s*s*t+1.56*s*t*t+t*t*t<y) l=t; else h=t;
    }
    const w=l*l*(3-2*l);
    const x=(e.clientX-rect.left)/rect.width;
    const begin=(1-w)*r.q/model.lengths[0]+w*r.t/model.lengths[1];
    const unit=(1-w)/model.lengths[0]+w/model.lengths[1];
    trace(r.q+Math.min(r.n-1,Math.max(0,Math.floor((x-begin)/unit))),0,false);
  };
  plot.onclick=e=>{
    const el=e.target.closest('[data-run]');
    if (!el || !fit) return;
    const r=model.runs[+el.dataset.run];leaveBand();
    if(r.n===1) trace(r.q,0,true);
    else selectRange(0,r.q,r.q+r.n-1);
  };
  function createCell(col) {
    const cell=document.createElement('div'), [i,t]=model.columns[col], k=dense(t);
    const a=i<0?'–':fit.j.a.seq[i], b=t<0?'–':k<0?'?':fit.j.b.seq[k];
    const pair=i>=0 && k>=0, match=pair && a===b && a!=='X';
    cell.className='pair-col'+(pair?' paired':'')+(pair&&close(i)?' near':'')+(match?' identical':'');
    cell.style.left=(col*width)+'px';
    cell.dataset.col=col;
    cell.dataset.query=i<0?'':i+1;cell.dataset.target=t<0?'':t+1;
    const digit=p=>p>=0 && (p+1)%10===0?String(p+1):'';
    cell.innerHTML='<small></small><b></b><i></i><b></b><small></small>';
    [digit(i),a,'',b,digit(t)].forEach((v,n)=>{cell.children[n].textContent=v;});
    cell.classList.toggle('selected',!!range && within(i,t));
    cell.classList.toggle('marked',col===mark);
    if(i<0) cell.children[1].className='gap';
    if(t<0||k<0) cell.children[3].className='gap';
    return cell;
  }
  function paint(){
    busy=0;
    if(!shown()) return;
    const first=Math.max(0,Math.floor(pane.scrollLeft/width)-12);
    const last=Math.min(model.columns.length,Math.ceil((pane.scrollLeft+pane.clientWidth)/width)+12);
    for(const [n,cell] of cells) if(n<first || n>=last){cell.remove();cells.delete(n);}
    const batch=document.createDocumentFragment();
    for(let c=first;c<last;c++) if(!cells.has(c)) {
      const cell=createCell(c);cells.set(c,cell);batch.append(cell);
    }
    strip.append(batch);
    const left=Math.max(0,Math.floor(pane.scrollLeft/width));
    const right=Math.min(model.columns.length-1,Math.ceil((pane.scrollLeft+pane.clientWidth)/width)-1);
    for(const [s,id] of ['track-a','track-b'].entries()) {
      let start=-1,end=-1;
      for(let c=left;c<=right;c++){
        const p=model.columns[c][s];if(p<0)continue;
        if(start<0)start=p;end=p;
      }
      const parent=$(id);
      let line=parent.querySelector('.sequence-extent');
      if(!line){line=document.createElement('span');line.className='sequence-extent';parent.append(line);}
      line.hidden=start<0;
      line.style.left=(100*start/model.lengths[s])+'%';
      line.style.width=(100*(end-start+1)/model.lengths[s])+'%';
    }
    pane.dataset.first=String(left);pane.dataset.last=String(right);
  }
  function schedule(){if(!busy)busy=requestAnimationFrame(paint);}
  pane.onscroll=schedule;
  new ResizeObserver(schedule).observe(pane);
  function reveal(side,p,force=false){
    if(!shown()) return;
    const col=model.lookup[side][p];if(!(col>=0))return;
    const x=(col+.5)*width;
    if(force || x<pane.scrollLeft+width || x>pane.scrollLeft+pane.clientWidth-width) pane.scrollLeft=Math.round((x-pane.clientWidth/2)/width)*width;
    paint();
  }
  function startSequence(){
    if(!shown()) return;
    if(savedScroll!=null) {pane.scrollLeft=savedScroll;savedScroll=null;paint();}
    else if(mark>=0) {pane.scrollLeft=(mark+.5)*width-pane.clientWidth/2;paint();}
    else if(range) {
      // Center the selected block on a true pair, even across a long insertion.
      const mid=(range.first+range.last)/2;
      let best=-1;
      for(const [i,k] of fit.j.pairs) {
        const pos=range.side?target(k):i;
        if(pos>=range.first && pos<=range.last && (best<0 || Math.abs(mid-pos)<Math.abs(mid-best)))best=pos;
      }
      reveal(range.side,best>=0?best:Math.floor(mid),true);
    }
    else if(model.runs.length) {pane.scrollLeft=Math.max(0,model.lookup[0][model.runs[0].q]-3)*width;paint();}
    else paint();
  }
  toggle.onclick=()=>{
    if(shown()) savedScroll=pane.scrollLeft;
    region.hidden=!region.hidden;
    toggle.setAttribute('aria-expanded',String(!region.hidden));
    toggle.textContent=region.hidden?'Show sequences':'Hide sequences';
    if(region.hidden){
      for(const name of ['track-a','track-b']) $(name).querySelector('.sequence-extent')?.remove();
    } else startSequence();
  };
  function column(e){
    return Math.min(model.columns.length-1,Math.max(0,Math.floor((e.clientX-strip.getBoundingClientRect().left)/width)));
  }
  function point(col,side,commit) {
    const [i,t]=model.columns[col],k=dense(t);
    if(t>=0 && k<0){trace(-1,0,false);return;}
    if(i<0) side=1;
    if(k<0) side=0;
    trace(side?k:i,side,commit);
  }
  function sideAt(e){const r=strip.getBoundingClientRect();return Number(e.clientY>=r.top+r.height/2);}
  function clearDraft(){
    if(scrollDrag) cancelAnimationFrame(scrollDrag);
    scrollDrag=0;drag=null;strip.querySelector('.sequence-draft')?.remove();
  }
  function draftColumn(e) {
    const rect=pane.getBoundingClientRect();
    return column({clientX:Math.max(rect.left,Math.min(rect.right-1,e.clientX))});
  }
  function previewDrag() {
    scrollDrag=0;
    if(!drag || drag.fit!==fit)return;
    const rect=pane.getBoundingClientRect();
    const edge=drag.x<rect.left ? drag.x-rect.left : drag.x>rect.right ? drag.x-rect.right : 0;
    if(edge){
      const before=pane.scrollLeft;
      pane.scrollLeft+=Math.sign(edge)*Math.min(18,Math.ceil(Math.abs(edge)/3));
      if(before!==pane.scrollLeft)scrollDrag=requestAnimationFrame(previewDrag);
    }
    const col=draftColumn({clientX:drag.x});
    let band=strip.querySelector('.sequence-draft');
    if(!band){band=document.createElement('span');band.className='sequence-draft';strip.append(band);}
    band.style.left=width*Math.min(col,drag.col)+'px';
    band.style.width=width*(Math.abs(col-drag.col)+1)+'px';
    point(col,drag.side,false);
  }
  strip.onpointerdown=e=>{
    if(!fit || !e.isPrimary || e.button!==0 || e.pointerType==='touch')return;
    const col=column(e), side=sideAt(e);
    drag={col,side,fit,x:e.clientX};strip.setPointerCapture(e.pointerId);
  };
  strip.onpointermove=e=>{
    if(!fit || e.pointerType==='touch')return;
    const col=column(e);
    if(drag && drag.fit===fit){
      drag.x=e.clientX;
      if(!scrollDrag)previewDrag();
      return;
    }
    point(col,sideAt(e),false);
  };
  strip.onlostpointercapture=strip.onpointercancel=clearDraft;
  strip.onpointerup=e=>{
    if(!drag || drag.fit!==fit) return;
    const {col,side}=drag, end=draftColumn(e);
    clearDraft();
    if(end===col){point(col,side,true);return;}
    const pts=[];
    for(let x=Math.min(col,end);x<=Math.max(col,end);x++) if(model.columns[x][side]>=0)pts.push(model.columns[x][side]);
    if(pts.length===1)point(model.lookup[side][pts[0]],side,true);
    if(pts.length>1) {
      const bounds=col<end?[pts[0],pts.at(-1)]:[pts.at(-1),pts[0]];
      selectRange(side,...bounds);
    }
  };
  strip.onclick=e=>{if(e.pointerType==='touch' && fit) point(column(e),sideAt(e),true);};
  strip.onpointerleave=()=>{if(fit&&!drag)trace(-1,0,false);};
  pane.onwheel=e=>{
    if(Math.abs(e.deltaX)>Math.abs(e.deltaY) || e.ctrlKey || e.shiftKey)return;
    const next=pane.scrollLeft+e.deltaY*(e.deltaMode===1?width:e.deltaMode===2?pane.clientWidth:1);
    const max=pane.scrollWidth-pane.clientWidth;
    if(next<0&&pane.scrollLeft===0 || next>max&&pane.scrollLeft>=max-1)return;
    e.preventDefault();pane.scrollLeft=next;
  };
  pane.onkeydown=e=>{
    if(!fit)return;
    if(e.key==='Escape' && drag) {
      e.preventDefault();e.stopPropagation();clearDraft();trace(-1,0,false);return;
    }
    let pos=mark<0?Math.floor((pane.scrollLeft+pane.clientWidth/2)/width):mark;
    if(e.key==='ArrowRight'||e.key==='ArrowLeft')pos+=(e.key==='ArrowRight'?1:-1)*(e.shiftKey?10:1);
    else if(e.key==='Home')pos=0;
    else if(e.key==='End')pos=model.columns.length-1;
    else if(e.key!=='Enter'&&e.key!==' ')return;
    e.preventDefault();
    pos=Math.max(0,Math.min(pos,model.columns.length-1));
    point(pos,0,true);
    const [i,t]=model.columns[pos]; reveal(i<0?1:0,i<0?t:i);
  };
  return {
    attach(data) {
      const previous=fit;
      const same=previous && previous.a===data.a && previous.b===data.b;
      if(!same) {fresh=true;savedScroll=null;range=null;pane.scrollLeft=0;}
      fit=data;model=pairColumns(data);
      runAt=new Int32Array(model.lengths[0]).fill(-1);
      model.runs.forEach((r,n)=>runAt.fill(n,r.q,r.q+r.n));
      clearDraft();cursor=null;mark=-1;oldKey='';
      strip.replaceChildren();cells.clear();
      strip.style.width=(width*model.columns.length)+'px';
      strip.dataset.columns=model.columns.length;
      $('seq-name-a').textContent=$('query-name').textContent;
      $('seq-name-b').textContent=$('target-name').textContent;
      $('seq-gap-key').hidden=!fit.observed;
    },
    select(next) {
      if (!fit) return;
      const changed=range?.id!==next?.id;
      range=next;
      const key=range?.id || 'all';
      if(oldKey!==key){
        oldKey=key;bands();
        for(const [col,cell] of cells)cell.classList.toggle('selected',!!range && within(...model.columns[col]));
      }
      if(changed || fresh) {savedScroll=null;fresh=false;startSequence();}
      else paint();
    },
    reveal,
    forgetScroll(){savedScroll=null;},
    mark(i,k,gap,preview) {
      if(!fit || !cursor)return;
      showRun(preview && i>=0 && k>=0 ? runAt[i] : -1);
      const t=gap?gap-1:target(k);
      const next=i>=0?model.lookup[0][i]:t>=0?model.lookup[1][t]:-1;
      if(next!==mark){cells.get(mark)?.classList.remove('marked');cells.get(next)?.classList.add('marked');}
      mark=next;
      if(i>=0 && t>=0){
        const x=(i+.5)*10000/model.lengths[0],y=(t+.5)*10000/model.lengths[1];
        cursor.setAttribute('d','M'+x+' 0C'+x+' 480 '+y+' 520 '+y+' 1000');
      }else cursor.removeAttribute('d');
    }
  };
}
