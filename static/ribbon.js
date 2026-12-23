/* Backbone cartoons. Preserve the input Cα coordinates and residue numbers for
 * distance, fitting and picking. Smoothing affects the drawn surface only. */
'use strict';

function atlasCartoon(pts, breaks, assigned) {
  const n=pts.length, cuts=new Set(breaks);
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const unit=a=>{const r=Math.sqrt(dot(a,a))||1; return [a[0]/r,a[1]/r,a[2]/r];};
  const mix=(a,b,t)=>a.map((x,k)=>x+(b[k]-x)*t);
  const same=(a,b)=>dot(a,b)<0?a.map(x=>-x):a;
  const d2=(i,j)=>{
    const a=pts[i],b=pts[j];
    return (a[0]-b[0])**2+(a[1]-b[1])**2+(a[2]-b[2])**2;
  };
  const inside=(d,a,b)=>d>=a*a && d<=b*b;
  const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
  for (let i=1;i<n;i++) if (!inside(d2(i,i-1),2.5,4.5)) cuts.add(i);
  const starts=[0], runs=[];
  for (let i=1;i<n;i++) if (cuts.has(i)) starts.push(i);
  starts.push(n);
  for (let k=1;k<starts.length;k++) runs.push([starts[k-1],starts[k]-1]);

  // Same distance windows as tools/annotate_atlas_continents.py:ss_from_ca.
  // Cα-only records cannot provide a hydrogen-bond assignment.
  function estimate() {
    const ss=Array(n).fill('C');
    for (const [lo,hi] of runs) {
      if (hi-lo<4) continue;
      for (let i=lo;i+3<=hi;i++)
        if (inside(d2(i,i+2),6,7.2) && inside(d2(i,i+3),9,10.8)) ss.fill('E',i,i+4);
      for (let i=lo;i+4<=hi;i++)
        if (inside(d2(i,i+3),4.5,5.8) && inside(d2(i,i+4),5.5,6.8)) ss.fill('H',i,i+5);
    }
    for (let i=0;i<n;i++) if (ss[i]==='E') {
      let paired=false;
      for (let j=0;j<n;j++) if (Math.abs(i-j)>=4 && d2(i,j)<=5.5*5.5) {paired=true; break;}
      if (!paired) ss[i]='C';
    }
    for (const [lo,hi] of runs) for (let i=lo,j;i<=hi;i=j) {
      for (j=i+1;j<=hi && ss[i]===ss[j];j++) {}
      if (j-i<(ss[i]==='H'?5:3)) ss.fill('C',i,j);
      // A five-Cα window includes both flanking residues. Move each end in
      // one step except at a chain break or terminus, where evidence ends.
      if (ss[i]==='H') {
        if (i>lo) ss[i]='C';
        if (j<=hi) ss[j-1]='C';
      }
    }
    return ss.join('');
  }
  const known=typeof assigned==='string' && assigned.length===n && /^[HEC]+$/.test(assigned);
  const ss=known?assigned:estimate();
  const steps=n>1600?4:6, sides=12, rings=(n-1)*steps+1;
  const vertices=new Float32Array(rings*sides*7);
  const indices=new Uint32Array((n-runs.length)*steps*sides*6);
  let count=0;
  // Rounded rectangle profiles give sheets and helices a broad face and a
  // softly bevelled edge. The turns have a circular section.
  const profiles=[1,.56].map(power=>Array.from({length:sides},(_,j)=>{
    const a=2*Math.PI*j/sides, c=Math.cos(a), s=Math.sin(a);
    const raise=(v,e)=>Math.sign(v)*Math.abs(v)**e;
    return [raise(c,power),raise(s,power),raise(c,2-power),raise(s,2-power)];
  }));
  const centers=pts.slice(), axes=[], slopes=[], arrows=new Map();
  for (const [lo,hi] of runs) {
    // No spline, derivative, normal or triangle may cross missing residues.
    const at=(i)=>pts[clamp(i,lo,hi)];
    for (let i=lo;i<=hi;i++) {
      const a=at(i-1), b=pts[i], c=at(i+1);
      const bend=sub(mix(a,c,.5),b);
      // The binormal points along the helix or across a pleated strand.
      axes[i]=unit(cross(sub(c,a),bend));
      if (ss[i]==='E' && i>lo && i<hi) centers[i]=mix(b,mix(a,c,.5),.48);
    }
    for (let i=lo,j;i<=hi;i=j) {
      for (j=i+1;j<=hi && ss[i]===ss[j];j++) {}
      if (ss[i]==='C') continue;
      if (ss[i]==='E' && j-i>=2)
        for (let k=Math.max(i,j-3);k<j;k++) arrows.set(k,j-1);
      // Align alternating pleats and smooth the helix axis within each element.
      const raw=axes.slice(i,j);
      for (let k=0;k<raw.length;k++) {
        const sum=[0,0,0];
        for (let r=Math.max(0,k-2);r<=Math.min(raw.length-1,k+2);r++) {
          const p=same(raw[r],sum);
          for (let a=0;a<3;a++) sum[a]+=p[a]*(3-Math.abs(k-r));
        }
        axes[i+k]=unit(sum);
      }
    }
    for (let i=lo;i<=hi;i++) {
      const left=centers[Math.max(lo,i-1)], right=centers[Math.min(hi,i+1)];
      let slope=sub(right,left);
      if (i!==lo && i!==hi) slope=slope.map(x=>x*.5);
      if (ss[i]==='H' && i>lo && i<hi && ss[i-1]==='H' && ss[i+1]==='H') {
        const axial=dot(slope,axes[i]);
        slope=slope.map((x,l)=>x+.48*(x-axial*axes[i][l]));
      }
      slopes[i]=slope;
      if (i!==lo) axes[i]=same(axes[i],axes[i-1]);
    }
    let last=null;
    for (let k=lo*steps;k<=hi*steps;k++) {
      const x=k/steps, i=Math.floor(x), j=Math.min(hi,i+1), t=x-i;
      const a=centers[i], b=centers[j], center=[], tangent=[];
      for (let l=0;l<3;l++) {
        const p=slopes[i][l], q=3*(b[l]-a[l])-2*p-slopes[j][l], r=2*(a[l]-b[l])+p+slopes[j][l];
        center.push(a[l]+t*(p+t*(q+t*r)));
        tangent.push(p+t*(2*q+3*t*r));
      }
      const dir=dot(tangent,tangent)>1e-8 ? unit(tangent) : [0,0,1];
      let axis=mix(axes[i],axes[j],t);
      if (ss[i]==='C' && ss[j]==='C' && last) axis=last;
      let v=cross(dir,axis);
      if (dot(v,v)<.001) v=cross(dir,Math.abs(dir[0])<.8?[1,0,0]:[0,1,0]);
      v=unit(v);
      let u=unit(cross(v,dir));
      if (last && dot(u,last)<0) {u=u.map(x=>-x); v=v.map(x=>-x);}
      last=u;
      const blend=t*t*(3-2*t);
      const size=s=>s==='H'?1.85:s==='E'?1.54:.35;
      let w=size(ss[i])*(1-blend)+size(ss[j])*blend;
      let h=.35;
      const end=arrows.get(i);
      if (end!==undefined) {
        const remaining=end-x;
        // A directional arrow points toward the C terminus of each strand.
        if (remaining>=1 && remaining<1.2) w=1.54+(1.2-remaining)*5.4;
        if (remaining<1) {
          w=.10+2.52*Math.max(0,remaining)+.25*Math.min(1,Math.max(0,-remaining)*2);
          h=Math.min(.35,w);
          if (remaining<-.5 && ss[j]!=='C') w+=2*(-remaining-.5)*(size(ss[j])-.35);
        }
      }
      const profile=profiles[Number(w>.5)];
      let ptr=k*sides*7;
      for (let z=0;z<sides;z++) {
        const [c,s,nc,ns]=profile[z];
        for (let l=0;l<3;l++) vertices[ptr++]=center[l]+w*c*u[l]+h*s*v[l];
        const nx=nc/w, ny=ns/h, inv=1/Math.sqrt(nx*nx+ny*ny);
        for (let l=0;l<3;l++) vertices[ptr++]=(nx*u[l]+ny*v[l])*inv;
        vertices[ptr++]=x;
        if (k>lo*steps) {
          const m=k*sides+z, l=k*sides+(z+1)%sides;
          indices[count++]=m-sides; indices[count++]=l-sides; indices[count++]=m;
          indices[count++]=l-sides; indices[count++]=l; indices[count++]=m;
        }
      }
    }
  }
  return {vertices,indices,count,steps,sides,rings,ss,known};
}

function createAtlasRibbon(stage, trace) {
  const canvas = stage.querySelector('canvas');
  const gl = canvas.getContext('webgl2', { alpha: true, antialias: true, powerPreference: 'low-power' });
  if (!gl) throw new Error('WebGL2 unavailable');
  const [line, markA, markB] = stage.querySelector('svg').children;
  let program, uniform, buffer;
  function initGL() {
    program = gl.createProgram();
    function attach(type, source) {
      const s = gl.createShader(type);
      gl.shaderSource(s, source); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
      gl.attachShader(program, s); gl.deleteShader(s);
    }
    attach(gl.VERTEX_SHADER, `#version 300 es
    layout(location=0) in vec3 position;
    layout(location=1) in vec3 normal;
    layout(location=2) in float seq;
    layout(location=3) in float paired;
    uniform mat3 view;
    uniform vec3 center;
    uniform vec2 scale;
    out vec3 n;
    out float site;
    out float strength;
    void main() {
      vec3 p = view * (position - center);
      gl_Position = vec4(p.xy * scale, -p.z / 4096., 1.);
      n = view * normal; site = seq; strength = paired;
    }`);
    attach(gl.FRAGMENT_SHADER, `#version 300 es
    precision highp float;
    in vec3 n;
    in float site;
    in float strength;
    uniform int chain;
    uniform bool picking;
    uniform bool light;
    uniform bool isolate;
    out vec4 color;
    void main() {
      if (isolate && strength < .5) discard;
      if (picking) {
        int i = int(round(site)) + 1;
        color = vec4(float(i & 255), float((i >> 8) & 255), float(chain), 255.) / 255.;
        return;
      }
      vec3 m = normalize(n);
      if (m.z < 0.) m = -m;
      vec3 key = normalize(vec3(-1., 2., 2.));
      float diffuse = .28 + .11*m.y + .73*max(dot(key, m), 0.)
                       + .25*max(dot(normalize(vec3(1., -1., .7)), m), 0.);
      float specular = pow(max(dot(m, normalize(key + vec3(0.,0.,1.))), 0.), 24.);
      vec3 ink = chain == 0 ? vec3(.52,.75,1.) : vec3(1.,.92,.77);
      vec3 dim = chain == 0 ? vec3(.255,.32,.414) : vec3(.415,.404,.36);
      if (light) {
        ink = chain == 0 ? vec3(.21,.49,.81) : vec3(.82,.52,.19);
        dim = vec3(.66,.68,.71);
      }
      vec3 base = mix(dim, ink, isolate ? max(0., 2.*strength - 1.) : strength);
      color = vec4(base * sqrt(max(.09, diffuse)) + .14 * specular, 1.);
    }`);
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    gl.useProgram(program); gl.enable(gl.DEPTH_TEST); gl.disable(gl.DITHER);
    uniform = Object.fromEntries(['view','center','scale','chain','picking','light','isolate'].map(k => [k, gl.getUniformLocation(program, k)]));
    // Pick the front surface of either visible ribbon with a one-pixel ID/depth buffer.
    buffer = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, buffer);
    for (const [slot, type] of [[gl.COLOR_ATTACHMENT0, gl.RGBA8], [gl.DEPTH_ATTACHMENT, gl.DEPTH_COMPONENT16]]) {
      const b = gl.createRenderbuffer();
      gl.bindRenderbuffer(gl.RENDERBUFFER, b); gl.renderbufferStorage(gl.RENDERBUFFER, type, 1, 1);
      gl.framebufferRenderbuffer(gl.FRAMEBUFFER, slot, gl.RENDERBUFFER, b);
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  }
  initGL();
  const dot = (a,b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
  const unit = a => { const l = Math.sqrt(dot(a,a)) || 1; return a.map(v => v/l); };
  const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const minus = (a,b) => a.map((v,i) => v-b[i]);
  const eye = () => [[1,0,0], [0,1,0], [0,0,1]];
  function describe() {
    const names=chains.map((m,i)=>m && visible[i] ? m.source : '').filter(Boolean);
    const detail=names.length===2 && names[0]!==names[1] ? 'Query · '+names[0]+' / Match · '+names[1] : names[0];
    canvas.dataset.secondary=names.join('|');
    if (detail) canvas.setAttribute('aria-description','Secondary structure · '+detail);
    else canvas.removeAttribute('aria-description');
  }
  function mesh(pts, breaks, assignment) {
    const {rings,sides,steps,vertices,indices,count,known}=atlasCartoon(pts,breaks,assignment?.states);
    const source=known ? assignment.source || 'Supplied' : 'Estimated from Cα coordinates';
    const vao=gl.createVertexArray(), pos=gl.createBuffer(), id=gl.createBuffer(), tint=gl.createBuffer();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER,pos); gl.bufferData(gl.ARRAY_BUFFER,vertices,gl.STATIC_DRAW);
    for (const [slot,size,offset] of [[0,3,0],[1,3,12],[2,1,24]]) {
      gl.enableVertexAttribArray(slot); gl.vertexAttribPointer(slot,size,gl.FLOAT,false,28,offset);
    }
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,id); gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,indices,gl.STATIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER,tint);
    gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3,1,gl.UNSIGNED_BYTE,true,0,0);
    gl.bindVertexArray(null);
    return {pts, breaks, assignment, vao, count, source, tint(mates, mask) {
      const a=new Uint8Array(rings*sides);
      if (!mates && !mask) a.fill(255);
      else for (let k=0;k<rings;k++) {
        const i=Math.round(k/steps);
        if (mask && mask[i]<0) continue;
        // In a crop, keep unpaired query residues visible but dim.
        const tint=mates?.[i]>=0 ? 255 : mask ? 128 : 0;
        if (tint) a.fill(tint,k*sides,(k+1)*sides);
      }
      gl.bindBuffer(gl.ARRAY_BUFFER,tint); gl.bufferData(gl.ARRAY_BUFFER,a,gl.DYNAMIC_DRAW);
    }, dispose() {
      gl.deleteVertexArray(vao); for (const b of [pos,id,tint]) gl.deleteBuffer(b);
    }};
  }
  let chains=[null,null], visible=[true,true], sites=[-1,-1], center=[0,0,0], view=eye();
  let w=0,h=0,unitPx=1,zoom=1,dirty=0;
  let pairing=null, masks=null, fullPose=null;
  // Crop the displayed traces only. The fit, residue mapping and distances
  // stay fixed. The same mask controls rendering, picking and the camera.
  function focus(maps) {
    if (maps && !masks) fullPose={center,zoom};
    masks=maps;
    chains.forEach((m,k)=>m?.tint(pairing?.[k],maps?.[k]));
    if (maps) {
      const pts=chains[0].pts.filter((_,i)=>maps[0][i]>=0);
      center=[0,1,2].map(j=>pts.reduce((sum,p)=>sum+p[j],0)/pts.length);
      zoom=1;
    } else if (fullPose) {
      ({center,zoom}=fullPose);
      fullPose=null;
    }
    pose(); requestDraw();
  }
  function pose() {
    if (!chains[0] || !w || !h) return;
    // Fit both chains around the same pivot. No camera changes on hide/show.
    // Preserve explicit user zoom, even when a long terminal segment would clip.
    let spanX=0, spanY=0;
    for (const [k,m] of chains.entries()) if (m) for (const [i,p] of m.pts.entries()) {
      if (masks && masks[k][i]<0) continue;
      const v=minus(p,center);
      spanX=Math.max(spanX,Math.abs(dot(v,view[0])));
      spanY=Math.max(spanY,Math.abs(dot(v,view[1])));
    }
    unitPx=.91*Math.min(w/(2*spanX+3),h/(2*spanY+3));
  }
  function reset(all=true) {
    const lo=[Infinity,Infinity,Infinity], hi=[-Infinity,-Infinity,-Infinity];
    for (const [k,chain] of chains.entries()) {
      if (!chain || (!all && k)) continue;
      for (const [i,p] of chain.pts.entries()) {
        if (masks && masks[k][i]<0) continue;
        for (let j=0;j<3;j++) {
          lo[j]=Math.min(lo[j],p[j]); hi[j]=Math.max(hi[j],p[j]);
        }
      }
    }
    if (!Number.isFinite(lo[0])) return;
    view=eye(); zoom=1;
    center=lo.map((v,i) => (v+hi[i])/2); pose(); requestDraw();
  }
  function marks() {
    const points = sites.map((i,k) => {
      const mark=k ? markB : markA, point=masks && !(masks[k][i]>=0) ? null : chains[k]?.pts[i];
      mark.style.display=point && visible[k] ? '' : 'none';
      if (!point || !visible[k]) return null;
      const v=minus(point,center);
      const x=w/2+dot(view[0],v)*zoom*unitPx, y=h/2-dot(view[1],v)*zoom*unitPx;
      mark.setAttribute('cx',x); mark.setAttribute('cy',y);
      return [x,y];
    });
    line.style.display=points.every(Boolean) ? '' : 'none';
    if (points.every(Boolean)) points.forEach(([x,y],k) => {
      line.setAttribute('x'+(k+1),x); line.setAttribute('y'+(k+1),y);
    });
  }
  function draw(x=null,y=null) {
    if (!w || !h || gl.isContextLost()) return;
    const pick=x!==null;
    gl.bindFramebuffer(gl.FRAMEBUFFER, pick ? buffer : null);
    gl.viewport(pick?-x:0,pick?-y:0,canvas.width,canvas.height);
    gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
    gl.uniform1i(uniform.picking, +pick);
    gl.uniform1i(uniform.isolate, +!!masks);
    gl.uniform1i(uniform.light, +(document.documentElement.dataset.theme==='light'));
    gl.uniform2f(uniform.scale,2*zoom*unitPx/w,2*zoom*unitPx/h);
    gl.uniform3fv(uniform.center,center);
    gl.uniformMatrix3fv(uniform.view,false,[0,1,2].flatMap(i => view.map(row => row[i])));
    chains.forEach((m,k) => {
      if (!m || !visible[k]) return;
      gl.uniform1i(uniform.chain,k); gl.bindVertexArray(m.vao);
      gl.drawElements(gl.TRIANGLES,m.count,gl.UNSIGNED_INT,0);
    });
    gl.bindVertexArray(null);
    if (!pick) marks();
  }
  function requestDraw() {
    if (!dirty) dirty=requestAnimationFrame(() => { dirty=0; draw(); });
  }
  function resize() {
    const d=Math.min(2,devicePixelRatio||1);
    w=canvas.clientWidth; h=canvas.clientHeight;
    if (!w || !h) return;
    canvas.width=Math.round(w*d); canvas.height=Math.round(h*d);
    pose(); requestDraw();
  }
  new ResizeObserver(resize).observe(stage);
  new MutationObserver(requestDraw).observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
  canvas.addEventListener('webglcontextlost', e => { e.preventDefault(); stopPick(); });
  canvas.addEventListener('webglcontextrestored', () => {
    try {
      initGL();
      chains = chains.map(m => m ? mesh(m.pts, m.breaks, m.assignment) : null);
      chains.forEach((m, k) => m?.tint(pairing?.[k], masks?.[k]));
      resize(); requestDraw();
    } catch (err) { console.error('Ribbon WebGL restore failed:', err); }
  });
  function rotate(dx,dy) {
    for (const [i,j,t] of [[0,2,dx],[1,2,-dy]]) {
      const a=view[i], b=view[j];
      view[i]=a.map((v,k) => v*Math.cos(t)+b[k]*Math.sin(t));
      view[j]=b.map((v,k) => v*Math.cos(t)-a[k]*Math.sin(t));
    }
    const r0 = unit(view[0]);
    const r1 = unit(minus(view[1], r0.map(v => v * dot(view[1], r0))));
    view = [r0, r1, cross(r0, r1)];
    requestDraw();
  }
  function scale(factor) { zoom=Math.max(.15,Math.min(15,zoom*factor)); requestDraw(); }
  function pick(e,commit=false) {
    const b=canvas.getBoundingClientRect();
    const x=Math.floor((e.clientX-b.left)*canvas.width/b.width), y=canvas.height-1-Math.floor((e.clientY-b.top)*canvas.height/b.height);
    if (x<0 || x>=canvas.width || y<0 || y>=canvas.height) return;
    draw(x,y);
    const p=new Uint8Array(4);
    gl.readPixels(0,0,1,1,gl.RGBA,gl.UNSIGNED_BYTE,p);
    gl.bindFramebuffer(gl.FRAMEBUFFER,null);
    trace(p[0]+256*p[1]-1,p[2],commit);
  }
  let drag=null, pending=0;
  function stopPick() { cancelAnimationFrame(pending); pending=0; }
  canvas.onpointerdown=e => {
    if (e.button!==0 || (drag && !e.isPrimary)) return;
    stopPick(); drag={id:e.pointerId,x:e.clientX,y:e.clientY,moved:false}; canvas.setPointerCapture(e.pointerId);
  };
  canvas.onpointermove=e => {
    if (drag) {
      if (e.pointerId!==drag.id) return;
      const dx=e.clientX-drag.x, dy=e.clientY-drag.y;
      if (!drag.moved && Math.hypot(dx,dy)<4) return;
      if (!drag.moved) trace(-1,0,false);
      rotate(dx*.012,dy*.012);
      drag={id:drag.id,x:e.clientX,y:e.clientY,moved:true};
    } else if (e.pointerType!=='touch') {
      stopPick(); pending=requestAnimationFrame(() => { pending=0; pick(e); });
    }
  };
  canvas.onpointerup=e => { if (drag && e.pointerId===drag.id) { if (!drag.moved) pick(e,true); drag=null; } };
  canvas.onpointercancel=canvas.onlostpointercapture=e=>{ if (drag && e.pointerId===drag.id) drag=null; };
  canvas.onpointerleave=()=>{stopPick(); trace(-1,0,false);};
  canvas.ondblclick=()=>reset();
  canvas.onwheel=e=>{e.preventDefault(); scale(Math.exp(-e.deltaY*.002));};
  canvas.onkeydown=e=>{
    if (e.key==='Home') reset();
    else if (e.key==='+' || e.key==='=') scale(1.2);
    else if (e.key==='-') scale(1/1.2);
    else if (e.key.startsWith('Arrow')) rotate(.2*((e.key==='ArrowRight')-(e.key==='ArrowLeft')),.2*((e.key==='ArrowDown')-(e.key==='ArrowUp')));
    else return;
    e.preventDefault();
  };
  return {
    focus,
    query(pts, breaks, assignment) {
      fullPose=masks=pairing=null;
      stopPick(); for (const m of chains) m?.dispose();
      chains=[pts ? mesh(pts,breaks,assignment) : null,null]; visible=[true,true]; sites=[-1,-1];
      describe(); chains[0]?.tint(null); resize(); if (pts) reset(false); else requestDraw();
    },
    overlay(pts, a, b, breaks, assignment) {
      if (masks) focus(null);
      pairing=pts ? [a,b] : null;
      stopPick(); chains[1]?.dispose(); chains[1]=pts ? mesh(pts,breaks,assignment) : null;
      describe(); chains[0]?.tint(a); chains[1]?.tint(b); sites=[-1,-1]; if (zoom===1) pose(); requestDraw();
    },
    point(i,j) { sites=[i,j]; marks(); },
    show(a,b) { visible=[a,b]; describe(); requestDraw(); },
    reset, resize,
  };
}
