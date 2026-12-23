/* Small Cα ribbon renderer. Width follows local curvature, not assigned secondary structure.
 * A single WebGL context follows the selected protein between map and comparison. */
'use strict';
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
  const at = (v,i) => v[Math.max(0, Math.min(v.length-1, i))];
  function mesh(pts, target) {
    const n = pts.length, sides = 10, steps = n > 1400 ? 3 : 5;
    const rings = (n-1)*steps + 1;
    const vertices = new Float32Array(rings*sides*7);
    const indices = new Uint32Array((rings-1)*sides*6);
    const axes = [], widths = [], gaps = new Set();
    const angles = Array.from({length:sides}, (_,i) => [Math.cos(2*Math.PI*i/sides),Math.sin(2*Math.PI*i/sides)]);
    let prev = [1,0,0], ptr = 0, count = 0;
    for (let i=0; i<n; i++) {
      const d = minus(at(pts,i+2),at(pts,i-2)), span = Math.sqrt(dot(d,d));
      let axis = unit(pts[i].map((x,j) => at(pts,i-1)[j] + at(pts,i+1)[j] - 2*x));
      if (!i || i===n-1 || dot(axis,axis)<.01) axis=prev;
      if (dot(prev,axis)<0) axis=axis.map(v => -v);
      axes.push(axis); prev=axis;
      widths.push(target ? .78 : span>4.6 && span<7.2 ? 1.48 : span>11.5 ? 1.09 : .60);
      if (i && Math.hypot(...minus(pts[i],pts[i-1])) > 5.1) gaps.add(i);
    }
    for (let k=0; k<rings; k++) {
      const i=Math.min(n-2,Math.floor(k/steps)), t=k/steps-i;
      const a=at(pts,i-1), b=pts[i], c=pts[i+1], d=at(pts,i+2);
      const center=[], tangent=[];
      for (let j=0;j<3;j++) {
        const p=c[j]-a[j], q=2*a[j]-5*b[j]+4*c[j]-d[j], r=3*(b[j]-c[j])+d[j]-a[j];
        center.push(b[j]+.5*t*(p+t*(q+t*r)));
        tangent.push(p+2*t*q+3*t*t*r);
      }
      const axis=axes[i].map((v,j) => v*(1-t)+axes[i+1][j]*t);
      let v=unit(cross(tangent,axis));
      if (dot(v,v)<.01) v=unit(cross(tangent,[0,1,1]));
      const u=unit(cross(v,tangent));
      const w=widths[i]*(1-t)+widths[i+1]*t, h=target ? .39 : .32;
      for (let j=0;j<sides;j++) {
        const [co,si] = angles[j];
        for (let l=0;l<3;l++) vertices[ptr++]=center[l]+w*co*u[l]+h*si*v[l];
        const normal = unit(u.map((x,l) => h*co*x+w*si*v[l]));
        for (const x of normal) vertices[ptr++]=x;
        vertices[ptr++]=k/steps;
        if (k && !gaps.has(Math.ceil(k/steps))) {
          const m=k*sides+j, l=k*sides+(j+1)%sides;
          indices.set([m-sides,l-sides,m,l-sides,l,m],count); count+=6;
        }
      }
    }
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
    return {pts, vao, count, tint(mates, mask) {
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
      chains = chains.map((m, k) => m ? mesh(m.pts, k > 0) : null);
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
    query(pts) {
      fullPose=masks=pairing=null;
      stopPick(); for (const m of chains) m?.dispose();
      chains=[pts ? mesh(pts,false) : null,null]; visible=[true,true]; sites=[-1,-1];
      chains[0]?.tint(null); resize(); if (pts) reset(false); else requestDraw();
    },
    overlay(pts, a, b) {
      if (masks) focus(null);
      pairing=pts ? [a,b] : null;
      stopPick(); chains[1]?.dispose(); chains[1]=pts ? mesh(pts,true) : null;
      chains[0]?.tint(a); chains[1]?.tint(b); sites=[-1,-1]; if (zoom===1) pose(); requestDraw();
    },
    point(i,j) { sites=[i,j]; marks(); },
    show(a,b) { visible=[a,b]; requestDraw(); },
    reset, resize,
  };
}
