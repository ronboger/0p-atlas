/* AFDB-2M Protein Universe Atlas — WebGL2 renderer + overlay + structure viewer.
 * Zero dependencies. Section marks (§n) refer to DESIGN_ADVICE.md.
 */
'use strict';
(() => {
  const $ = (id) => document.getElementById(id);
  const DPR = Math.min(window.devicePixelRatio || 1, 2);
  const REDUCED = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const fmt = (n) => (n == null ? '—' : Number(n).toLocaleString('en-US'));
  const kfmt = (n) => (n >= 1e6 ? (n / 1e6).toFixed(2) + 'M' : n >= 1e3 ? Math.round(n / 1e3) + 'k' : String(n));
  const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
  const smoother = (l) => l * l * l * (l * (l * 6 - 15) + 10);
  const api = async (u, options) => { const r = await fetch(u, options); if (!r.ok) throw new Error(`${u} → ${r.status}`); return r.json(); };
  const STATS_URL = '/api/stats?compact=1';   // must equal the preload in index.html
  const workbench = document.querySelector('meta[name="atlas-workbench"]')?.content;
  function workbenchLink(label, params) {
    if (!workbench) return '';
    const url = workbench + '?' + new URLSearchParams(params);
    return `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(label)} ↗</a>`;
  }
  if (workbench) {
    $('add-protein').innerHTML = workbenchLink('+ Add protein', { add: 1 });
    $('map-guide').insertAdjacentHTML('afterend', `<div class="links">
      <span class="mobile-add">${workbenchLink('+ Add protein', { add: 1 })}</span>
      ${workbenchLink('Distinct regions', { view: 'roles', list: 1, basis: 'supported', screen: 'distinct' })}
    </div>`);
  }
  const METRIC = {
    tm: 'TM-score: overall 3D fold similarity, 0–1. Above 0.5 usually means the same fold.',
    lr: 'Long-range local 3D accuracy, 0–1',
    plddt: 'AlphaFold confidence, 0–100. A score of 70 or higher is confident.',
    neighbors: 'Number of closely related structures across the 2M universe',
    members: 'Number of AlphaFold DB proteins represented by this structure',
    mutual: 'Mutual top-32 match',
    bridge: 'Measures how evenly a protein’s close matches are spread across galaxies. Zero means all its matches are in one galaxy or it has no matches.',
  };
  const DOMAINS = [
    ['Unknown', '#64748b'], ['Bacteria', '#4db6ac'], ['Archaea', '#f6ad55'],
    ['Eukaryota', '#9b8afb'], ['Viruses', '#e889b5'],
  ];
  const roleX = (degree) => Math.log1p(Math.min(degree, 500)) / Math.log1p(500);

  // ---------------------------------------------------------------- state
  const S = {
    W: 0, H: 0, cx: 0, cy: 0, zoom: 1,
    fromView: 0, toView: 0, morphT: 1, morphStart: 0, MORPH_MS: REDUCED ? 0 : 850,
    plot: null, colorMode: 0, kingdom: -1, lmin: 0, lmax: 65535, degMin: 0, plddtMin: 0,
    exposure: 1, size: 1.8, glow: 0.35, spot: -1, light: false,
    n: 0, nTotal: 0, coordLim: 1.25, plddtAvail: false, version: 0, stage: 'init',
    stats: null, continents: new Map(), sel: null, selT0: 0, hover: null, hubLabels: [], dirty: true, hdr: true,
    phyloOpen: false, showLabels: true, showLinks: true, inspectionPage: '', previewHit: null,
    fps: 0, lenMax: 2700, sig: '', isFull: false,
    ovDirty: true,      // 2-D overlay only (hover, labels, tooltip): never forces the 2M-point WebGL pass
    glFrames: 0, ovFrames: 0,
  };

  // ---------------------------------------------------------------- colour (§2) — OKLCH → linear sRGB
  function oklabToLinear(L, a, b) {
    const l_ = L + 0.3963377774 * a + 0.2158037573 * b;
    const m_ = L - 0.1055613458 * a - 0.0638541728 * b;
    const s_ = L - 0.0894841775 * a - 1.2914855480 * b;
    const l = l_ ** 3, m = m_ ** 3, s = s_ ** 3;
    return [4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s,
      -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s,
      -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s].map((v) => clamp(v, 0, 1));
  }
  const oklch = (L, C, hDeg) => { const h = hDeg * Math.PI / 180; return [L, C * Math.cos(h), C * Math.sin(h)]; };
  const lin2srgb = (v) => (v <= 0.0031308 ? 12.92 * v : 1.055 * Math.pow(v, 1 / 2.4) - 0.055);
  const srgb2lin = (v) => (v <= 0.04045 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4));
  const hex2lin = (h) => [1, 3, 5].map((i) => srgb2lin(parseInt(h.slice(i, i + 2), 16) / 255));
  const lin2css = (c, a = 1) => `rgba(${c.map((v) => Math.round(255 * lin2srgb(v))).join(',')},${a})`;
  const CONT = Array.from({ length: 16 }, (_, i) => oklabToLinear(...oklch(0.74, 0.115, (28 + i * 137.508) % 360)));
  function rampFrom(stops) {          // stops in OKLCH, interpolated in OKLab → 256 linear-RGB entries
    const lab = stops.map((s) => oklch(...s));
    return Array.from({ length: 256 }, (_, i) => {
      const t = i / 255 * (lab.length - 1), k = Math.min(Math.floor(t), lab.length - 2), f = t - k;
      return oklabToLinear(...[0, 1, 2].map((j) => lab[k][j] * (1 - f) + lab[k + 1][j] * f));
    });
  }
  const RAMP_LEN = rampFrom([[0.30, 0.11, 295], [0.52, 0.12, 245], [0.70, 0.12, 185], [0.84, 0.13, 130], [0.95, 0.11, 100]]);
  const RAMP_DEG = rampFrom([[0.30, 0.10, 15], [0.52, 0.17, 30], [0.72, 0.16, 55], [0.88, 0.12, 85], [0.98, 0.03, 95]]);
  const AF = { vh: '#0053D6', h: '#65CBF3', l: '#FFDB13', vl: '#FF7D45' };
  const AF_LIN = Object.fromEntries(Object.entries(AF).map(([k, v]) => [k, hex2lin(v)]));
  const plddtLin = (p) => (p > 254 ? [0.25, 0.25, 0.27] : p >= 90 ? AF_LIN.vh : p >= 70 ? AF_LIN.h : p >= 50 ? AF_LIN.l : AF_LIN.vl);

  // ---------------------------------------------------------------- WebGL2 setup (§1)
  const glc = $('gl');
  const gl = glc.getContext('webgl2', { antialias: false, alpha: false, premultipliedAlpha: false, preserveDrawingBuffer: false, powerPreference: 'high-performance' });
  if (!gl) { document.body.innerHTML = '<p style="padding:40px;font:16px sans-serif">This browser cannot draw the protein map. Try a browser with WebGL2 support.</p>'; return; }
  S.hdr = !!gl.getExtension('EXT_color_buffer_float');
  gl.getExtension('EXT_float_blend');

  const VS_POINTS = `#version 300 es
precision highp float; precision highp int;
layout(location=0) in vec2 a_v0;
layout(location=3) in float a_len; layout(location=4) in float a_deg; layout(location=5) in vec2 a_cat;
layout(location=6) in float a_kingdom; layout(location=7) in float a_human;
layout(location=8) in float a_bridge;
uniform int u_from, u_to, u_mode, u_spot, u_kingdom;
uniform float u_t, u_lim, u_size, u_energy, u_lmin, u_lmax, u_degmin, u_plddtmin, u_lenmax;
uniform vec2 u_center, u_scale, u_fold_offset, u_plot_center, u_plot_scale;
uniform sampler2D u_ramp;
out vec3 v_col; out float v_e;
uint mixh(uint x) { x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16; return x; }
uint positionKey() {
  ivec2 q = ivec2(round(a_v0 * 32767.0)) + ivec2(32768);
  return uint(q.x) * 65536u + uint(q.y);
}
vec2 project(int v) {
  if (v == 0) return (a_v0 * u_lim - u_center) * u_scale + u_fold_offset;
  uint h1 = mixh(positionKey() ^ uint(a_len)), h2 = mixh(h1 ^ 0x9e3779b9u);
  float rx = float(h1 & 0xffffu) / 65535.0, ry = float(h2 & 0xffffu) / 65535.0;
  float jx = (rx - 0.5) * 0.85, jy = (ry - 0.5) * 0.012;
  float degJ = a_deg == 0.0 ? rx * 0.45 : max(0.0, a_deg + jx);
  float brJ = a_bridge == 0.0 ? ry * 0.014 : clamp(a_bridge + jy, 0.0, 1.0);
  vec2 p = vec2(clamp(log(1.0 + degJ) / log(501.0), 0.0, 1.0), brJ);
  return (2.0 * p - 1.0) * u_plot_scale + u_plot_center;
}
void main() {
  int kingdom = int(a_kingdom);
  bool taxonomyMatch = u_kingdom < 0 || (u_kingdom == 9 ? a_human > 0.5 : kingdom == u_kingdom);
  bool keep = taxonomyMatch && a_len >= u_lmin &&
              a_len <= u_lmax && a_deg >= u_degmin && (a_cat.y > 254.5 || a_cat.y >= u_plddtmin);
  if (!keep) { gl_Position = vec4(2.0, 2.0, 2.0, 1.0); gl_PointSize = 0.0; v_col = vec3(0.0); v_e = 0.0; return; }
  float t = 1.0;
  if (u_from != u_to) {                          // §4 staggered morph, hash of the quantised sphere position
    uint h = mixh(positionKey());
    float d = float(h & 0xffffffu) / 16777215.0 * 0.3;
    float l = clamp((u_t - d) / 0.7, 0.0, 1.0);
    t = l * l * l * (l * (l * 6.0 - 15.0) + 10.0);
  }
  vec2 p = project(u_to);
  if (u_from != u_to) p = mix(project(u_from), p, t);
  gl_Position = vec4(p, 0.0, 1.0);
  float dn = log(1.0 + a_deg) / log(501.0);
  int cl = int(a_cat.x + 0.5);
  vec3 c;
  if (u_mode == 0) c = texelFetch(u_ramp, ivec2(cl, 0), 0).rgb;
  else if (u_mode == 1) c = texelFetch(u_ramp, ivec2(int(clamp((log(max(a_len, 1.0)) - log(30.0)) / (log(u_lenmax) - log(30.0)), 0.0, 1.0) * 255.0), 1), 0).rgb;
  else if (u_mode == 2) c = texelFetch(u_ramp, ivec2(int(clamp(dn, 0.0, 1.0) * 255.0), 2), 0).rgb;
  else if (u_mode == 4) c = texelFetch(u_ramp, ivec2(kingdom, 4), 0).rgb;
  else if (u_mode == 5) c = texelFetch(u_ramp, ivec2(cl, 5), 0).rgb;
  else c = texelFetch(u_ramp, ivec2(int(min(a_cat.y, 255.0)), 3), 0).rgb;
  float e = u_energy * (0.7 + 0.6 * dn);
  if (u_to == 0 && max(abs(a_v0.x), abs(a_v0.y)) > 0.9995) e *= 0.1;
  if (u_spot >= 0 && cl != u_spot) {             // §2.5 dim, don't hide
    float y = dot(c, vec3(0.2126, 0.7152, 0.0722));
    c = mix(c, vec3(y), 0.75); e *= 0.06;
  }
  v_col = c; v_e = e;
  gl_PointSize = max(1.5, u_size * (0.85 + 0.5 * dn));
}`;
  const FS_POINTS = `#version 300 es
precision highp float;
in vec3 v_col; in float v_e; out vec4 o;
void main() {
  vec2 c = gl_PointCoord * 2.0 - 1.0; float r2 = dot(c, c);
  if (r2 > 1.0) discard;
  float w = exp(-4.0 * r2) * v_e;                 // Gaussian splat; rgb = colour·w, a = density
  o = vec4(v_col * w, w);
}`;
  const VS_QUAD = `#version 300 es
void main() { vec2 p = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2); gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0); }`;
  // pass 2: density-compensated tone map into a linear [0,1] texture (no glow yet)
  const FS_TONE = `#version 300 es
precision highp float;
uniform sampler2D u_acc; uniform vec2 u_res; uniform float u_exposure, u_light; uniform vec3 u_paper;
out vec4 o;
float aces(float x) { return clamp((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14), 0.0, 1.0); }
void main() {
  vec4 s = texelFetch(u_acc, ivec2(gl_FragCoord.xy), 0);
  float lum = aces(0.38 * log(1.0 + u_exposure * s.a));
  vec3 hue = s.a > 1e-7 ? s.rgb / s.a : vec3(0.0);   // §1.2 mean hue, tone-mapped luminance
  vec3 col;
  if (u_light < 0.5) {
    float y = dot(hue, vec3(0.2126, 0.7152, 0.0722));
    hue = max(mix(vec3(y), hue, 1.45), 0.0);       // overlapping galaxies average to grey: restore chroma
    col = hue * lum * 1.5;
    col = mix(col, vec3(lum), smoothstep(0.86, 1.0, lum) * 0.14);   // §1.3 white-hot cores only at the very top
  } else {                                         // §3 subtractive ink on paper
    col = mix(u_paper, hue * 0.26, min(1.0, lum * 1.08));
  }
  o = vec4(col, 1.0);
}`;
  // pass 3: bloom from the mip chain of the *tone-mapped* image (blurring linear density before the log
  // curve turns every coarse texel edge into a hard step), vignette, sRGB encode, dither
  const FS_COMP = `#version 300 es
precision highp float;
uniform sampler2D u_tone; uniform vec2 u_res; uniform float u_glow, u_light;
out vec4 o;
vec4 bil(vec2 uv, int lod) {
  ivec2 sz = textureSize(u_tone, lod), hi = sz - 1;
  vec2 c = uv * vec2(sz) - 0.5; ivec2 i = ivec2(floor(c)); vec2 f = fract(c);
  vec4 a = texelFetch(u_tone, clamp(i, ivec2(0), hi), lod), b = texelFetch(u_tone, clamp(i + ivec2(1, 0), ivec2(0), hi), lod);
  vec4 d = texelFetch(u_tone, clamp(i + ivec2(0, 1), ivec2(0), hi), lod), e = texelFetch(u_tone, clamp(i + ivec2(1, 1), ivec2(0), hi), lod);
  return mix(mix(a, b, f.x), mix(d, e, f.x), f.y);
}
vec3 glowAt(vec2 uv, int lod) {
  vec2 px = exp2(float(lod)) / u_res;
  return (0.4 * bil(uv, lod) + 0.15 * (bil(uv + px, lod) + bil(uv - px, lod) + bil(uv + vec2(px.x, -px.y), lod) + bil(uv + vec2(-px.x, px.y), lod))).rgb;
}
vec3 toSRGB(vec3 c) { c = clamp(c, 0.0, 1.0); return mix(12.92 * c, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(0.0031308, c)); }
float h12(vec2 p) { vec3 p3 = fract(vec3(p.xyx) * 0.1031); p3 += dot(p3, p3.yzx + 33.33); return fract((p3.x + p3.y) * p3.z); }
void main() {
  vec2 uv = gl_FragCoord.xy / u_res;
  vec3 col = texelFetch(u_tone, ivec2(gl_FragCoord.xy), 0).rgb;
  if (u_light < 0.5) {
    if (u_glow > 0.0) col += u_glow * (0.55 * glowAt(uv, 2) + 0.45 * glowAt(uv, 4) + 0.25 * glowAt(uv, 6));   // §1.4
    col += vec3(0.0030, 0.0042, 0.0080) * (1.0 - 0.9 * length(uv - 0.5));
  }
  o = vec4(toSRGB(col) + (h12(gl_FragCoord.xy) - 0.5) / 255.0, 1.0);       // §1.6 dither
}`;

  function compile(vs, fs) {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const sh = gl.createShader(type); gl.shaderSource(sh, src); gl.compileShader(sh);
      if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh));
      gl.attachShader(p, sh);
    }
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    const u = {}; const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
    for (let i = 0; i < n; i++) { const name = gl.getActiveUniform(p, i).name; u[name] = gl.getUniformLocation(p, name); }
    return { p, u };
  }
  const progPts = compile(VS_POINTS, FS_POINTS);
  const progTone = compile(VS_QUAD, FS_TONE);
  const progComp = compile(VS_QUAD, FS_COMP);
  const vaoPts = gl.createVertexArray();
  const vaoQuad = gl.createVertexArray();
  const bufs = {};

  // Ramp texture rows: galaxy, length, neighbors, confidence, domain of life, macro fold type.
  const FOLD_TYPES = [
    ['All-α globular (repeats & HTH)', '#e07a9a'],
    ['Transmembrane α-helical', '#f0a854'],
    ['α/β enzymes & regulators', '#5ea8dc'],
    ['Disordered / low-confidence', '#94a3b8'],
  ];
  const CONT_FOLD_TYPE = [0, 2, 0, 1, 3, 2, 1, 1, 2, 2, 1, 2, 2, 0, 3, 2];
  const rampTex = gl.createTexture();
  (function uploadRamp() {
    const d = new Float32Array(256 * 6 * 4);
    const put = (row, i, c) => { const o = (row * 256 + i) * 4; d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 1; };
    for (let i = 0; i < 256; i++) {
      put(0, i, CONT[i % 16]); put(1, i, RAMP_LEN[i]); put(2, i, RAMP_DEG[i]); put(3, i, plddtLin(i));
      put(5, i, hex2lin(FOLD_TYPES[CONT_FOLD_TYPE[i % 16]][1]));
    }
    DOMAINS.forEach(([, color], i) => put(4, i, hex2lin(color)));
    gl.bindTexture(gl.TEXTURE_2D, rampTex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, 256, 6, 0, gl.RGBA, gl.FLOAT, d);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
  })();

  // HDR accumulation target (+ a mipmapped tone-mapped target for bloom)
  let accTex = null, fbo = null, toneTex = null, fbo2 = null, fbW = 0, fbH = 0;
  function makeTarget(w, h, fmt, mips) {
    const tex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texStorage2D(gl.TEXTURE_2D, mips ? 1 + Math.floor(Math.log2(Math.max(w, h))) : 1, fmt, w, h);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, mips ? gl.LINEAR_MIPMAP_LINEAR : gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    const fb = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, fb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    const ok = gl.checkFramebufferStatus(gl.FRAMEBUFFER) === gl.FRAMEBUFFER_COMPLETE;
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    return { tex, fb, ok };
  }
  function ensureFBO() {
    const w = glc.width, h = glc.height;
    if (fbo && w === fbW && h === fbH) return;
    for (const x of [accTex, toneTex]) if (x) gl.deleteTexture(x);
    for (const x of [fbo, fbo2]) if (x) gl.deleteFramebuffer(x);
    let a = makeTarget(w, h, S.hdr ? gl.RGBA16F : gl.RGBA8, false);
    if (!a.ok && S.hdr) { S.hdr = false; a = makeTarget(w, h, gl.RGBA8, false); }       // §1.7 LDR fallback
    const b = makeTarget(w, h, S.hdr ? gl.RGBA16F : gl.RGBA8, true);
    accTex = a.tex; fbo = a.fb; toneTex = b.tex; fbo2 = b.fb; fbW = w; fbH = h;
  }

  // ---------------------------------------------------------------- binary point buffers (AFDBPTS2, §9)
  // Wire format (server.py `_pack_v2_points` / `_pack_v2_view`): every vertex array is in View-0 Morton order.
  //   pos0  sorted 32-bit Morton keys as uint32 deltas, 4 byte planes  -> int16 [n,2] (exact)
  //   len, deg  uint16 as lo/hi byte planes;  cat  [cluster, pLDDT_u8] as 2 byte planes
  //   view_v2/{1,2}  pos int16 [N,2] as x-lo, x-hi, y-lo, y-hi planes (same vertex order as full_v2)
  const SIG0 = (document.querySelector('meta[name="atlas-sig"]') || {}).content || '';
  const withSig = (u, sig) => (sig ? `${u}?v=${sig}` : u);
  // Self-contained (no closure refs): runs in a Web Worker (source = wireCodec.toString()) and on the main
  // thread as a fallback; test_atlas.py executes this exact function in node against the Python reference.
  function wireCodec() {
    const c8 = (x) => { x &= 0x5555; x = (x | (x >>> 1)) & 0x3333; x = (x | (x >>> 2)) & 0x0f0f; return (x | (x >>> 4)) & 0x00ff; };
    const LUT = new Uint16Array(65536);           // 16 Morton bits -> (8 x bits) | (8 y bits) << 8
    for (let k = 0; k < 65536; k++) LUT[k] = c8(k) | (c8(k >>> 1) << 8);
    function readContainer(buf) {
      const u8 = new Uint8Array(buf);
      const magic = String.fromCharCode(...u8.subarray(0, 8));
      if (magic !== 'AFDBPTS2') throw new Error('bad point buffer magic ' + magic);
      const hlen = new DataView(buf).getUint32(8, true);
      const hdr = JSON.parse(new TextDecoder().decode(u8.subarray(12, 12 + hlen)));
      const sec = (name) => { const s = hdr.sections[name]; return u8.subarray(s.offset, s.offset + s.bytes); };
      return { hdr, sec };
    }
    // two byte planes -> Uint16Array (little-endian GPU upload; SHORT attributes reinterpret the same bits)
    function planes16(src, n) {
      const lo = src.subarray(0, n), hi = src.subarray(n, 2 * n), out = new Uint16Array(n);
      for (let i = 0; i < n; i++) out[i] = lo[i] | (hi[i] << 8);
      return out;
    }
    function decodePoints(buf) {
      const t0 = performance.now();
      const { hdr, sec } = readContainer(buf);
      const n = hdr.n, p = sec('pos0');
      const b0 = p.subarray(0, n), b1 = p.subarray(n, 2 * n), b2 = p.subarray(2 * n, 3 * n), b3 = p.subarray(3 * n, 4 * n);
      const sh = hdr.sections.pos0.pos_shift || 0, half = sh ? 1 << (sh - 1) : 0;   // preview: cell centres
      const xy = new Uint32Array(n);                // little-endian int16 pairs; v ^ 0x8000 == v - 32768
      let key = 0;
      for (let i = 0; i < n; i++) {
        key = (key + (b0[i] | (b1[i] << 8) | (b2[i] << 16) | (b3[i] << 24))) | 0;
        const lo = LUT[key & 0xffff], hi = LUT[key >>> 16];
        const x = (lo & 255) | ((hi & 255) << 8), y = (lo >>> 8) | (hi & 0xff00);
        xy[i] = ((((x << sh) + half) ^ 0x8000) & 0xffff) | ((((y << sh) + half) ^ 0x8000) << 16);
      }
      return { hdr, n, pos0: new Int16Array(xy.buffer), len: planes16(sec('len'), n), deg: planes16(sec('deg'), n),
        cat: planes16(sec('cat'), n),             // u16 = cluster | pLDDT << 8 == interleaved [cluster, pLDDT] bytes
        decodeMs: performance.now() - t0 };
    }
    function decodeView(buf) {
      const t0 = performance.now();
      const { hdr, sec } = readContainer(buf);
      const n = hdr.n, s = sec('pos');
      const a = s.subarray(0, n), b = s.subarray(n, 2 * n), c = s.subarray(2 * n, 3 * n), d = s.subarray(3 * n, 4 * n);
      const xy = new Uint32Array(n);
      for (let i = 0; i < n; i++) xy[i] = a[i] | (b[i] << 8) | (c[i] << 16) | (d[i] << 24);
      return { hdr, n, pos: new Int16Array(xy.buffer), decodeMs: performance.now() - t0 };
    }
    async function fetchBuf(url, onProg, priority) {
      let r;
      try {
        r = priority ? await fetch(url, { priority }) : await fetch(url);
      } catch (err) {
        if (!priority || !(err instanceof TypeError)) throw err;
        r = await fetch(url);
      }
      if (!r.ok) throw new Error(url + ' → ' + r.status);
      const sig = r.headers.get('x-content-sig');
      const total = +r.headers.get('x-raw-bytes') || 0;    // decoded size (Content-Length is the gzip size)
      if (!r.body || !total || !onProg) return { buf: await r.arrayBuffer(), sig };
      let out = new Uint8Array(total), got = 0;
      const rd = r.body.getReader();
      for (;;) {
        const { done, value } = await rd.read();
        if (done) break;
        if (got + value.length > out.length) { const o2 = new Uint8Array(Math.max(out.length * 2, got + value.length)); o2.set(out); out = o2; }
        out.set(value, got); got += value.length; onProg(Math.min(1, got / total));
      }
      return { buf: got === out.length ? out.buffer : out.slice(0, got).buffer, sig };
    }
    return { readContainer, decodePoints, decodeView, fetchBuf };
  }
  // end wireCodec
  const codec = wireCodec();
  const { fetchBuf } = codec;
  // fetch + gunzip + decode off the main thread; the main thread only uploads the typed arrays to the GPU
  const loader = (() => {
    let w = null, seq = 0;
    const jobs = new Map();
    try {
      const src = `const C = (${wireCodec.toString()})();
self.onmessage = async (e) => {
  const { id, url } = e.data;
  try {
    let last = 0;
    const { buf } = await C.fetchBuf(url, (f) => { if (f - last > 0.02 || f === 1) { last = f; self.postMessage({ id, prog: f }); } }, 'low');
    const out = C.decodePoints(buf);
    const rt = performance.getEntriesByName(url).pop();          // transferSize 0 == HTTP cache hit
    out.transfer = rt ? { transferSize: rt.transferSize, encodedBodySize: rt.encodedBodySize, decodedBodySize: rt.decodedBodySize } : null;
    const tr = [out.pos0, out.len, out.deg, out.cat].map((a) => a.buffer);
    self.postMessage({ id, out }, tr);
  } catch (err) { self.postMessage({ id, err: String(err && err.message || err) }); }
};`;
      w = new Worker(URL.createObjectURL(new Blob([src], { type: 'text/javascript' })));
      w.onmessage = (e) => {
        const j = jobs.get(e.data.id); if (!j) return;
        if (e.data.prog != null) { if (j.onProg) j.onProg(e.data.prog); return; }
        jobs.delete(e.data.id);
        if (e.data.err) j.reject(new Error(e.data.err)); else j.resolve(e.data.out);
      };
      w.onerror = () => { for (const j of jobs.values()) j.fallback(); jobs.clear(); w = null; };
    } catch (e) { w = null; }
    async function mainThread(url, onProg) {
      const { buf } = await fetchBuf(url, onProg, 'low');
      return codec.decodePoints(buf);
    }
    return (url, onProg) => {
      if (!w) return mainThread(url, onProg);
      return new Promise((resolve, reject) => {
        const id = ++seq;
        jobs.set(id, { resolve, reject, onProg, fallback: () => mainThread(url, onProg).then(resolve, reject) });
        w.postMessage({ id, url: new URL(url, location.href).href });
      });
    };
  })();
  S.worker = true;

  // Big arrays go to fresh GL buffers in <= 4 MB slices, one slice per animation frame (a single 20 MB
  // bufferData costs ~40 ms of main thread in Chromium); the old buffers keep rendering until the atomic swap.
  const UPLOAD_SLICE = 4 << 20;
  function uploadBuffers(arrs) {
    const out = {}, jobs = [];
    for (const [k, a] of Object.entries(arrs)) {
      const u8 = new Uint8Array(a.buffer, a.byteOffset, a.byteLength), b = gl.createBuffer();
      out[k] = b; gl.bindBuffer(gl.ARRAY_BUFFER, b);
      if (u8.length <= UPLOAD_SLICE) gl.bufferData(gl.ARRAY_BUFFER, u8, gl.STATIC_DRAW);
      else {
        gl.bufferData(gl.ARRAY_BUFFER, u8.length, gl.STATIC_DRAW);
        for (let o = 0; o < u8.length; o += UPLOAD_SLICE) jobs.push([b, u8, o]);
      }
    }
    if (!jobs.length) return Promise.resolve(out);
    return new Promise((resolve) => {
      const pump = () => {
        const [b, u8, o] = jobs.shift();
        gl.bindBuffer(gl.ARRAY_BUFFER, b);
        gl.bufferSubData(gl.ARRAY_BUFFER, o, u8, o, Math.min(UPLOAD_SLICE, u8.length - o));
        if (jobs.length) requestAnimationFrame(pump); else resolve(out);
      };
      requestAnimationFrame(pump);
    });
  }
  function setBuf(name, b) { if (bufs[name] && bufs[name] !== b) gl.deleteBuffer(bufs[name]); bufs[name] = b; }
  function bindAttribs() {
    gl.bindVertexArray(vaoPts);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufs.v0); gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.SHORT, true, 4, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufs.len); gl.enableVertexAttribArray(3); gl.vertexAttribPointer(3, 1, gl.UNSIGNED_SHORT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufs.deg); gl.enableVertexAttribArray(4); gl.vertexAttribPointer(4, 1, gl.UNSIGNED_SHORT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufs.cat); gl.enableVertexAttribArray(5); gl.vertexAttribPointer(5, 2, gl.UNSIGNED_BYTE, false, 0, 0);
    for (const [name, loc] of [['kingdom', 6], ['human', 7], ['bridge', 8]]) {
      if (bufs[name]) {
        gl.bindBuffer(gl.ARRAY_BUFFER, bufs[name]);
        gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, 1, gl.UNSIGNED_BYTE, name === 'bridge', 0, 0);
      } else gl.disableVertexAttribArray(loc);
    }
    gl.bindVertexArray(null);
  }
  const taxonomyJobs = new Map();
  let rolesJob = null;
  function resetRolesBuffer() {
    rolesJob = null;
    setBuf('bridge', null);
  }
  function resetTaxonomyBuffers() {
    taxonomyJobs.clear();
    setBuf('kingdom', null); setBuf('human', null);
  }
  async function uploadPoints(d) {
    const nb = await uploadBuffers({ v0: d.pos0, len: d.len, deg: d.deg, cat: d.cat });
    for (const [name, buf] of Object.entries(nb)) setBuf(name, buf);
    resetTaxonomyBuffers();
    resetRolesBuffer();
    bindAttribs();
    const h = d.hdr;
    S.n = h.n; S.nTotal = h.n_total; S.coordLim = h.coord_lim; S.version = h.version; S.sig = h.content_sig;
    S.isFull = h.kind === 'full_v2';
    S.plddtAvail = !!h.plddt_available;
    S.dirty = true; S.ovDirty = true;
  }
  let fullJob = null;
  async function ensureRoles() {
    await fullJob;
    if (bufs.bridge) return;
    if (rolesJob) return rolesJob;
    const sig = S.stats?.roles_sig;
    if (!sig || !S.isFull || S.stats.content_sig !== S.sig) throw new Error('network roles unavailable');
    const job = (async () => {
      const data = await fetchBuf(withSig('/api/points/roles_v2', sig));
      if (rolesJob !== job || data.sig !== sig || data.buf.byteLength !== S.n) throw new Error('roles data changed');
      const { bridge } = await uploadBuffers({ bridge: new Uint8Array(data.buf) });
      if (rolesJob !== job) {
        gl.deleteBuffer(bridge);
        throw new Error('roles data changed');
      }
      setBuf('bridge', bridge);
      bindAttribs(); S.dirty = true; S.ovDirty = true;
    })();
    rolesJob = job;
    try { await job; } finally { if (rolesJob === job) rolesJob = null; }
  }
  async function ensureTaxonomy(name) {
    await fullJob;
    if (bufs[name]) return;
    if (taxonomyJobs.has(name)) return taxonomyJobs.get(name);
    const sig = S.stats?.kingdom_sig;
    if (!S.isFull || !S.stats?.kingdom_available || S.stats.content_sig !== S.sig) throw new Error('taxonomy unavailable');
    const url = withSig('/api/points/kingdom_v2', sig) + (name === 'human' ? '&human=true' : '');
    const job = (async () => {
      const data = await fetchBuf(url);
      if (data.sig !== sig || data.buf.byteLength !== S.n || taxonomyJobs.get(name) !== job) throw new Error('data changed');
      const loaded = await uploadBuffers({ [name]: new Uint8Array(data.buf) });
      if (taxonomyJobs.get(name) !== job) {
        gl.deleteBuffer(loaded[name]);
        throw new Error('data changed');
      }
      setBuf(name, loaded[name]); bindAttribs(); S.dirty = true;
    })();
    taxonomyJobs.set(name, job);
    try { await job; } finally { if (taxonomyJobs.get(name) === job) taxonomyJobs.delete(name); }
  }

  // ---------------------------------------------------------------- camera
  let leftInset = 0, rightInset = 0, compactTop = 0;
  const compactMap = () => S.W < 760 && S.sel && !S.inspectionPage;
  const compactHeight = () => Math.max(100, (compactTop || S.H * 0.45) - 56);
  function visibleCenter() {
    if (compactMap()) return [S.W / 2, 54 + compactHeight() / 2];
    return [S.W < 760 ? S.W / 2 : leftInset + (S.W - leftInset - rightInset) / 2, S.H / 2];
  }
  const ppu = () => compactMap() ? S.zoom * Math.min(S.W, compactHeight() * 1.15) / 2.6
    : S.zoom * Math.min(S.W < 760 ? S.W : Math.max(1, S.W - leftInset - rightInset), S.H) / 2.6;
  function toScreen(x, y) {
    const [vcx, vcy] = visibleCenter(), k = ppu();
    return [vcx + (x - S.cx) * k, vcy - (y - S.cy) * k];
  }
  function toWorld(sx, sy) {
    const [vcx, vcy] = visibleCenter(), k = ppu();
    return [S.cx + (sx - vcx) / k, S.cy - (sy - vcy) / k];
  }
  function quantizedFoldPoint(coords) {
    return coords.map((v) => {
      const q = Math.fround(Math.fround(v / S.coordLim) * 32767);
      const floor = Math.floor(q);
      return clamp(q - floor === 0.5 ? floor + (floor & 1) : Math.round(q), -32767, 32767);
    });
  }
  const foldPointToScreen = (protein) => toScreen(...quantizedFoldPoint(protein.coords[0]).map((q) => q * S.coordLim / 32767));
  let camTween = null;
  function flyTo(x, y, zoom, ms = 900) {
    if (REDUCED) ms = 0;
    camTween = { x0: S.cx, y0: S.cy, z0: S.zoom, x1: x, y1: y, z1: zoom, t0: performance.now(), ms };
  }

  function syncPlotLayout() {
    const closed = document.body.classList.contains('drawer-closed');
    $('drawer').inert = closed;
    $('drawer-toggle').setAttribute('aria-expanded', String(!closed));
    const drawerWidth = closed ? 0 : ($('drawer')?.offsetWidth || 276) + 14;
    const detailEl = $('detail');
    const detailWidth = detailEl?.classList.contains('hidden') ? 0 : (detailEl?.offsetWidth || 380) + 14;
    const nextCompactTop = S.W < 760 && detailEl && !detailEl.classList.contains('hidden') ? detailEl.offsetTop : 0;
    if (drawerWidth !== leftInset || detailWidth !== rightInset || nextCompactTop !== compactTop) {
      leftInset = drawerWidth; rightInset = detailWidth; compactTop = nextCompactTop;
      S.dirty = true;
      clearHover();
    }
    S.ovDirty = true;
    if (S.toView >= 2) return;
    if (S.toView === 0 && S.fromView === 0) return;
    const room = S.W - drawerWidth - detailWidth;
    const left = 66 + (room >= 300 ? drawerWidth : 0);
    const right = S.W - 25 - (room >= 300 ? detailWidth : 0);
    const top = 84;
    const bottom = Math.max(top + 50, S.H - Math.max(110, $('legend').offsetHeight + 52));
    S.plot = { left, right, top, bottom };
    S.dirty = true;
  }

  // ---------------------------------------------------------------- resize
  const ov = $('overlay'); const ctx = ov.getContext('2d');
  function resize() {
    S.W = window.innerWidth; S.H = window.innerHeight;
    const dpr = window.devicePixelRatio || 1;
    const glDpr = Math.min(dpr, 1.5), overlayDpr = Math.min(dpr, 2);
    // Both canvases cover the same CSS viewport. Scale only the backing buffers.
    glc.width = Math.round(S.W * glDpr); glc.height = Math.round(S.H * glDpr);
    ov.width = Math.round(S.W * overlayDpr); ov.height = Math.round(S.H * overlayDpr);
    ctx.setTransform(ov.width / S.W, 0, 0, ov.height / S.H, 0, 0);
    tipSize = null;
    S.dirty = true; syncPlotLayout(); sizeMol(); sizeEgo();
  }
  window.addEventListener('resize', resize);

  // ---------------------------------------------------------------- GL frame
  function drawGL() {
    ensureFBO();
    const k = ppu();
    const plotShare = S.fromView + (S.toView - S.fromView) * smoother(S.morphT);
    const drawZoom = Math.pow(S.zoom, 1 - plotShare);
    const sizePx = Math.max(1.5, S.size * (glc.width / S.W) * Math.pow(drawZoom, 0.35));
    const nRatio = S.n ? S.nTotal / S.n : 1;
    let energy = nRatio * Math.pow(drawZoom, 1.15) * Math.pow(2.6 / sizePx, 2);         // §1.5
    energy *= 1 - 0.45 * plotShare;
    let exposure = 0.35 * S.exposure;
    if (!S.hdr) { energy /= 48; exposure *= 48; }
    gl.bindFramebuffer(gl.FRAMEBUFFER, fbo);
    gl.viewport(0, 0, glc.width, glc.height);
    gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT);
    if (S.n) {
      gl.useProgram(progPts.p);
      const u = progPts.u;
      gl.uniform1i(u.u_from, bufs.bridge ? S.fromView : 0);
      gl.uniform1i(u.u_to, bufs.bridge ? S.toView : 0); gl.uniform1f(u.u_t, S.morphT);
      gl.uniform1f(u.u_lim, S.coordLim);
      const [vcx, vcy] = visibleCenter();
      gl.uniform2f(u.u_center, S.cx, S.cy); gl.uniform2f(u.u_scale, 2 * k / S.W, 2 * k / S.H);
      gl.uniform2f(u.u_fold_offset, 2 * vcx / S.W - 1, 1 - 2 * vcy / S.H);
      if (S.plot) {
        const { left, right, top, bottom } = S.plot;
        gl.uniform2f(u.u_plot_center, (left + right) / S.W - 1, 1 - (top + bottom) / S.H);
        gl.uniform2f(u.u_plot_scale, (right - left) / S.W, (bottom - top) / S.H);
      }
      gl.uniform1f(u.u_size, sizePx); gl.uniform1f(u.u_energy, energy);
      gl.uniform1f(u.u_lmin, S.lmin); gl.uniform1f(u.u_lmax, S.lmax); gl.uniform1f(u.u_degmin, S.degMin);
      gl.uniform1f(u.u_plddtmin, S.plddtAvail ? S.plddtMin : 0); gl.uniform1f(u.u_lenmax, S.lenMax);
      gl.uniform1i(u.u_mode, S.colorMode); gl.uniform1i(u.u_spot, S.spot); gl.uniform1i(u.u_kingdom, S.kingdom);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, rampTex); gl.uniform1i(u.u_ramp, 0);
      gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE); gl.blendEquation(gl.FUNC_ADD);
      gl.bindVertexArray(vaoPts);
      gl.drawArrays(gl.POINTS, 0, S.n);                 // 2,026,453 points, one draw call
      gl.bindVertexArray(null);
      gl.disable(gl.BLEND);
    }
    // pass 2: tone map → toneTex
    gl.bindFramebuffer(gl.FRAMEBUFFER, fbo2);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, accTex);
    gl.useProgram(progTone.p);
    const t = progTone.u;
    gl.uniform1i(t.u_acc, 0); gl.uniform2f(t.u_res, glc.width, glc.height);
    gl.uniform1f(t.u_exposure, exposure); gl.uniform1f(t.u_light, S.light ? 1 : 0);
    gl.uniform3fv(t.u_paper, hex2lin('#f3f0e8'));
    gl.bindVertexArray(vaoQuad); gl.drawArrays(gl.TRIANGLES, 0, 3);
    // pass 3: bloom + encode → screen
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.bindTexture(gl.TEXTURE_2D, toneTex);
    const glow = S.light ? 0 : S.glow;
    if (glow > 0) gl.generateMipmap(gl.TEXTURE_2D);
    gl.useProgram(progComp.p);
    const c = progComp.u;
    gl.uniform1i(c.u_tone, 0); gl.uniform2f(c.u_res, glc.width, glc.height);
    gl.uniform1f(c.u_glow, glow * 0.9); gl.uniform1f(c.u_light, S.light ? 1 : 0);
    gl.drawArrays(gl.TRIANGLES, 0, 3); gl.bindVertexArray(null);
  }

  // ---------------------------------------------------------------- overlay (§5 §6)
  const FONT_SANS = getComputedStyle(document.documentElement).getPropertyValue('--sans').trim();
  const FONT_MONO = getComputedStyle(document.documentElement).getPropertyValue('--mono').trim();
  const contName = (c) => S.continents.get(c)?.short_name || `Galaxy ${String(c + 1).padStart(2, '0')}`;
  const contSummary = (c) => (S.continents.get(c)?.summary || '')
    .replace(/\bno (?:structural )?neighbou?r at S_norm\s*>=\s*8\b/g, 'no closely related structures')
    .replace(/\bmedian degree (\d+)\b/g, 'a median of $1 structural neighbors')
    .replace(/\bcentroid\b/g, 'center')
    .replace(/\bcontinents\b/g, 'galaxies').replace(/\bcontinent\b/g, 'galaxy');
  const contCss = (c, a = 1) => lin2css(CONT[c], a);
  const contDot = (c) => `<span class="cont-dot" style="background:${contCss(c)}" aria-hidden="true"></span>`;
  function textHalo(t, x, y, fill, halo, lw = 3) {
    ctx.lineWidth = lw; ctx.strokeStyle = halo; ctx.strokeText(t, x, y); ctx.fillStyle = fill; ctx.fillText(t, x, y);
  }
  function roundedRectPath(x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    if (ctx.roundRect) {
      ctx.roundRect(x, y, w, h, rr);
      return;
    }
    ctx.moveTo(x + rr, y);
    ctx.lineTo(x + w - rr, y);
    ctx.arc(x + w - rr, y + rr, rr, -Math.PI / 2, 0);
    ctx.lineTo(x + w, y + h - rr);
    ctx.arc(x + w - rr, y + h - rr, rr, 0, Math.PI / 2);
    ctx.lineTo(x + rr, y + h);
    ctx.arc(x + rr, y + h - rr, rr, Math.PI / 2, Math.PI);
    ctx.lineTo(x, y + rr);
    ctx.arc(x + rr, y + rr, rr, Math.PI, Math.PI * 1.5);
    ctx.closePath();
  }
  let galaxyAnchors = [];
  function layoutGalaxyAnchors(clusters) {
    ctx.save();
    ctx.font = `550 11.5px ${FONT_SANS}`;
    const anchors = clusters.filter((c) => c.n > 0).map(({ id, centroid: [[wx, wy]] }) => {
      const name = contName(id), halfW = (ctx.measureText(name).width + 26) / 2;
      return { id, name, wx, wy, x: wx, y: wy, halfW };
    });
    ctx.restore();

    const ry = 0.175, spring = 0.065;
    for (let step = 0; step < 45; step++) {
      for (const a of anchors) {
        a.x += (a.wx - a.x) * spring;
        a.y += (a.wy - a.y) * spring;
      }
      for (let i = 0; i < anchors.length; i++) {
        const a = anchors[i];
        for (let j = i + 1; j < anchors.length; j++) {
          const b = anchors[j];
          // Allow more room for long names. Convert the label width at the reference viewport into world units.
          const rx = Math.max(0.28, (a.halfW + b.halfW + 10) * 2.6 / 720 * Math.SQRT2);
          const dx = (b.x - a.x) / rx, dy = (b.y - a.y) / ry;
          const distance = Math.hypot(dx, dy);
          if (distance >= 1) continue;
          const push = (1 - distance) / 2;
          const px = distance ? dx / distance * push * rx : 0;
          const py = distance ? dy / distance * push * ry : push * ry;
          a.x -= px;
          a.y -= py;
          b.x += px;
          b.y += py;
        }
      }
    }
    return anchors;
  }
  function drawContinentLabels() {
    const zoomFade = clamp((2.9 - S.zoom) / 1.3, 0, 1);
    if (!S.showLabels || (!zoomFade && S.spot < 0)) return;
    const scale = Math.min(1, Math.min(S.W, S.H) / 720);
    ctx.save();
    ctx.font = `550 ${11.5 * scale}px ${FONT_SANS}`;
    ctx.textAlign = 'left'; ctx.textBaseline = 'middle'; ctx.lineJoin = 'round';
    const padX = 8 * scale, pillH = 21 * scale, radius = 10.5 * scale, dotR = 3 * scale, dotGap = 6 * scale;
    for (const { id, name, x, y } of galaxyAnchors) {
      const [sx, sy] = toScreen(x, y);
      const spotted = S.spot === id;
      const alpha = spotted ? 1 : (S.spot >= 0 ? 0.26 : 1) * zoomFade;
      if (alpha <= 0) continue;
      const textW = ctx.measureText(name).width;
      const pillW = textW + 2 * padX + 2 * dotR + dotGap;
      const pillX = sx - pillW / 2, pillY = sy - pillH / 2;
      if (pillX > S.W || pillX + pillW < 0 || pillY > S.H || pillY + pillH < 0) continue;
      ctx.globalAlpha = alpha;
      roundedRectPath(pillX, pillY, pillW, pillH, radius);
      ctx.fillStyle = S.light ? 'rgba(248, 245, 238, 0.86)' : (spotted ? 'rgba(8, 12, 20, 0.90)' : 'rgba(8, 12, 20, 0.76)');
      ctx.fill();
      ctx.lineWidth = 1;
      ctx.strokeStyle = contCss(id, spotted ? (S.light ? 0.75 : 0.72) : (S.light ? 0.42 : 0.32));
      ctx.stroke();
      const dotX = pillX + padX + dotR;
      ctx.fillStyle = contCss(id); ctx.beginPath(); ctx.arc(dotX, sy, dotR, 0, 2 * Math.PI); ctx.fill();
      ctx.fillStyle = S.light ? 'rgba(22, 27, 36, 0.95)' : 'rgba(244, 248, 255, 0.96)';
      ctx.fillText(name, dotX + dotR + dotGap, sy);
    }
    ctx.restore();
  }
  function drawHubLabels() {
    if (S.zoom < 2 || !S.hubLabels.length) return;
    const a = clamp((S.zoom - 2) / 0.8, 0, 1);
    ctx.font = `500 10.5px ${FONT_MONO}`;
    ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    const placed = [];
    for (const h of S.hubLabels) {
      const [sx, sy] = foldPointToScreen(h);
      if (sx < 0 || sy < 0 || sx > S.W || sy > S.H) continue;
      const box = [sx - 4, sy - 7, sx + 80, sy + 7];
      if (placed.some((b) => !(box[2] < b[0] || box[0] > b[2] || box[3] < b[1] || box[1] > b[3]))) continue;
      placed.push(box);
      ctx.beginPath(); ctx.arc(sx, sy, 4, 0, Math.PI * 2);
      ctx.strokeStyle = S.light ? `rgba(40,40,40,${0.6 * a})` : `rgba(255,255,255,${0.55 * a})`; ctx.lineWidth = 1; ctx.stroke();
      textHalo(h.uniprot, sx + 7, sy, S.light ? `rgba(30,30,30,${0.9 * a})` : `rgba(235,238,245,${0.9 * a})`,
        S.light ? `rgba(243,240,232,${0.8 * a})` : `rgba(0,0,0,${0.7 * a})`, 3);
    }
  }
  function bez(p0, c, p1, t) {
    const u = 1 - t; return [u * u * p0[0] + 2 * u * t * c[0] + t * t * p1[0], u * u * p0[1] + 2 * u * t * c[1] + t * t * p1[1]];
  }
  let arcHits = [];
  function drawArcs(now) {
    arcHits = [];
    const sel = S.sel; if (!sel) return;
    const p0 = foldPointToScreen(sel);
    const nbs = sel.neighbors || [];
    const highlight = S.previewHit;
    const show = S.showLinks || highlight;
    const sMax = Math.max(1e-6, ...nbs.map((n) => n.s_norm ?? n.spectral_cos ?? 0));
    ctx.save();
    ctx.globalCompositeOperation = S.light ? 'source-over' : 'lighter';
    ctx.lineCap = 'round';
    nbs.forEach((nb, k) => {
      if (!show || (highlight && nb.uniprot !== highlight)) return;
      const g = REDUCED || highlight ? 1 : smoother(clamp((now - S.selT0 - k * 18) / 520, 0, 1));          // §6.4 grow by rank
      if (g <= 0) return;
      const p1 = foldPointToScreen(nb);
      const dx = p1[0] - p0[0], dy = p1[1] - p0[1], L = Math.hypot(dx, dy);
      if (L < 1) return;
      const c = [(p0[0] + p1[0]) / 2 + dy * 0.22, (p0[1] + p1[1]) / 2 - dx * 0.22];          // §6.1 consistent bend
      const rel = clamp((nb.s_norm ?? nb.spectral_cos ?? 0) / sMax, 0, 1);
      const col = CONT[nb.cluster];
      const steps = Math.max(8, Math.min(48, Math.round(L / 10)));
      const path = new Path2D();
      path.moveTo(p0[0], p0[1]);
      for (let i = 1; i <= steps; i++) { const q = bez(p0, c, p1, (i / steps) * g); path.lineTo(q[0], q[1]); }
      ctx.setLineDash(nb.reciprocal === false ? [5, 5] : []);
      const passes = S.light ? [[3.2, 0.10], [1.2 + 1.4 * rel, 0.55 + 0.4 * rel]] :
        [[7 + 4 * rel, 0.05 + 0.05 * rel], [3 + 2 * rel, 0.12 + 0.12 * rel], [0.8 + 1.0 * rel, 0.45 + 0.5 * rel]];   // §6.3
      for (const [w, a] of passes) {
        ctx.lineWidth = w;
        ctx.strokeStyle = S.light ? `rgba(${col.map((v) => Math.round(150 * lin2srgb(v))).join(',')},${a})` : lin2css(col, a);
        ctx.stroke(path);
      }
      ctx.setLineDash([]);
      if (g >= 1) {
        const ph = REDUCED ? .5 : ((now / 1700) + k * 0.137) % 1;                                              // direction pulse
        const q = bez(p0, c, p1, ph);
        ctx.fillStyle = S.light ? `rgba(60,60,60,0.5)` : `rgba(255,250,235,${0.35 + 0.4 * rel})`;
        ctx.beginPath(); ctx.arc(q[0], q[1], 1.2 + rel, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = S.light ? lin2css(col.map((v) => v * 0.5), 0.95) : lin2css(col, 0.95);
        ctx.beginPath(); ctx.arc(p1[0], p1[1], 2.4 + 1.4 * rel, 0, Math.PI * 2); ctx.fill();
        arcHits.push({ x: p1[0], y: p1[1], nb });
      }
    });
    ctx.restore();
    // selection reticle
    const pulse = REDUCED ? .5 : 0.5 + 0.5 * Math.sin(now / 380);
    ctx.fillStyle = 'rgba(10,15,24,.92)';
    ctx.beginPath(); ctx.arc(p0[0], p0[1], 10 + 2*pulse, 0, Math.PI*2); ctx.fill();
    ctx.strokeStyle = '#ffe5a5';
    ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.arc(p0[0], p0[1], 7 + 2 * pulse, 0, Math.PI * 2); ctx.stroke();
    ctx.beginPath(); ctx.arc(p0[0], p0[1], 4.8, 0, Math.PI * 2); ctx.fillStyle = ctx.strokeStyle; ctx.fill();
    // Keep the label on the free side of the marker, inside the visible plot.
    ctx.font = '600 12px ' + FONT_SANS;
    ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    const name = sel.uniprot === 'Q99ZW2' ? 'SpCas9' : sel.uniprot;
    const width = ctx.measureText(name).width + 18;
    const right = S.W - (S.W < 760 ? 0 : rightInset);
    const x = p0[0] + 16 + width > right ? p0[0] - width - 14 : p0[0] + 14;
    const y = p0[1] < 90 ? p0[1] + 8 : p0[1] - 12;
    ctx.fillStyle = 'rgba(10,15,24,.91)';
    roundedRectPath(x, y - 13, width, 26, 13); ctx.fill();
    ctx.fillStyle = '#fbf1d6'; ctx.fillText(name, x + 9, y);
    if (highlight && arcHits.length) {
      const a = arcHits[0];
      ctx.strokeStyle = '#fff4be'; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.arc(a.x, a.y, 6, 0, Math.PI * 2); ctx.stroke();
    }
  }
  function rolesToScreen(degree, bridge) {
    const { left, right, top, bottom } = S.plot;
    return [left + roleX(degree) * (right - left), bottom - bridge * (bottom - top)];
  }
  function mixRoleHash(x) {
    x = Math.imul(x ^ (x >>> 16), 0x7feb352d);
    x = Math.imul(x ^ (x >>> 15), 0x846ca68b);
    return x ^ (x >>> 16);
  }
  function rolePointToScreen(protein) {
    // Mirror project(1) in VS_POINTS, including undoing the API's rounding of the bridge byte.
    const [qx, qy] = quantizedFoldPoint(protein.coords[0]);
    const key = ((qx + 32768) << 16) | (qy + 32768);
    const h = mixRoleHash(key ^ Math.min(protein.L, 65535));
    const rx = (h & 0xffff) / 65535, ry = (mixRoleHash(h ^ 0x9e3779b9) & 0xffff) / 65535;
    const degree = protein.deg_snorm8, bridge = Math.round(protein.bridge_p * 255) / 255;
    return rolesToScreen(degree === 0 ? rx * 0.45 : degree + (rx - 0.5) * 0.85,
      bridge === 0 ? ry * 0.014 : clamp(bridge + (ry - 0.5) * 0.012, 0, 1));
  }
  function drawHover() {
    const h = S.hover;
    if (!h || S.morphT < 1) return;
    const [sx, sy] = S.toView === 1 ? rolePointToScreen(h) : foldPointToScreen(h);
    const { left, right, top, bottom } = S.toView === 1 ? S.plot : { left: 0, right: S.W, top: 0, bottom: S.H };
    const c = S.light ? 'rgba(30,34,40,' : 'rgba(230,236,245,';
    ctx.strokeStyle = c + '0.12)'; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(left, sy + 0.5); ctx.lineTo(right, sy + 0.5);
    ctx.moveTo(sx + 0.5, top); ctx.lineTo(sx + 0.5, bottom); ctx.stroke();
    ctx.strokeStyle = c + '0.85)';
    ctx.beginPath();
    for (const [a, b] of [[[-11, 0], [-5, 0]], [[5, 0], [11, 0]], [[0, -11], [0, -5]], [[0, 5], [0, 11]]]) {
      ctx.moveTo(sx + a[0], sy + a[1]); ctx.lineTo(sx + b[0], sy + b[1]);
    }
    ctx.stroke();
  }
  function drawPlotAxes() {
    const { left, right, top, bottom } = S.plot;
    const ink = S.light ? 'rgba(30,34,40,' : 'rgba(230,236,245,';
    const line = (x0, y0, x1, y1, opacity) => {
      ctx.strokeStyle = `${ink}${opacity})`;
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
    };
    ctx.save();
    ctx.lineWidth = 1;
    ctx.fillStyle = `${ink}0.84)`;
    ctx.font = `11px ${FONT_MONO}`;
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    for (const degree of [0, 5, 25, 100, 500]) {
      const [x] = rolesToScreen(degree, 0);
      line(x, top, x, bottom + 4, 0.15);
      ctx.fillText(degree === 500 ? '500+' : degree, x, bottom + 15);
    }
    ctx.textAlign = 'right';
    for (const [bridge, label] of [[0, '0.0'], [0.25, '0.25'], [0.50, '0.50'], [0.75, '0.75'], [1, '1.0']]) {
      const [, y] = rolesToScreen(0, bridge);
      line(left - 4, y, right, y, 0.15);
      ctx.fillText(label, left - 8, y);
    }
    const [midX, midY] = rolesToScreen(10, 0.45);
    ctx.setLineDash([5, 4]);
    line(midX, top, midX, bottom, 0.55);
    line(left, midY, right, midY, 0.55);
    ctx.setLineDash([]);
    line(left, top, left, bottom, 0.5);
    line(left, bottom, right, bottom, 0.5);
    ctx.textAlign = 'center';
    for (const [x0, x1, y0, y1, label, description] of [
      [left, midX, top, midY, 'Rare Cross-Fold Bridges', 'few neighbors, spanning distinct folds'],
      [midX, right, top, midY, 'Multi-Domain Super-Bridges', 'hubs linking multiple galaxies'],
      [left, midX, midY, bottom, 'Structural Orphans', 'few neighbors, isolated'],
      [midX, right, midY, bottom, 'Core Fold Hubs', 'large families, single galaxy'],
    ]) {
      const x = (x0 + x1) / 2, y = y0 + (y1 - y0) * 0.37, w = x1 - x0 - 12;
      const halo = S.light ? 'rgba(243,240,232,.9)' : 'rgba(4,6,10,.85)';
      ctx.font = `600 12px ${FONT_SANS}`;
      ctx.strokeStyle = halo; ctx.lineWidth = 3; ctx.lineJoin = 'round';
      ctx.strokeText(label, x, y, w);
      ctx.fillStyle = `${ink}0.91)`; ctx.fillText(label, x, y, w);
      ctx.font = `11px ${FONT_SANS}`;
      ctx.strokeText(description, x, y + 16, w);
      ctx.fillStyle = `${ink}0.75)`; ctx.fillText(description, x, y + 16, w);
    }
    ctx.font = `600 12px ${FONT_SANS}`;
    ctx.fillStyle = `${ink}0.90)`;
    ctx.fillText('Structural Degree (neighbors)', (left + right) / 2, bottom + 36);
    ctx.translate(left - 44, (top + bottom) / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText('Inter-Galaxy Bridge Score', 0, 0);
    ctx.restore();
  }
  const network = { data: null, job: null, layout: null, hover: null, selected: null };
  const networkName = (id) => S.continents.get(id)?.short_name || network.data?.nodes.find((n) => n.id === id)?.short_name || contName(id);
  function loadContinentNetwork() {
    if (network.data || network.job) return;
    network.job = api('/api/continent_network').then((data) => {
      const byStrength = data.edges.filter((e) => e.n_tm05 > 0).sort((a, b) => b.n_tm05 - a.n_tm05);
      const selected = new Set(byStrength.slice(0, 32));
      for (const { id } of data.nodes) {
        for (const edge of byStrength.filter((e) => e.source === id || e.target === id).slice(0, 2)) selected.add(edge);
      }
      network.data = { ...data, edges: byStrength.filter((e) => selected.has(e)) };
      S.ovDirty = true;
    }).catch(() => {
      if (S.toView === 2) setStatusMsg('Galaxy Network unavailable');
    }).finally(() => { network.job = null; S.ovDirty = true; });
  }
  function layoutNetwork() {
    const left = leftInset, right = Math.max(left, S.W - rightInset);
    const top = 74, bottom = Math.max(top, S.H - 80);
    const key = [left, right, top, bottom].join('/');
    if (network.layout?.key === key) return network.layout;
    const { nodes, edges } = network.data;
    const sorted = [...nodes].sort((a, b) => Math.atan2(b.y, b.x) - Math.atan2(a.y, a.x) || a.id - b.id);
    const cx = (left + right) / 2, cy = (top + bottom) / 2;
    const radius = Math.min(0.30 * (right - left), 0.38 * (bottom - top));
    const countMax = Math.max(1, ...nodes.map((n) => n.count));
    const maxR = Math.min(15, radius * 0.14);
    const size = clamp(radius * 0.085, 9, 12);
    const font = `500 ${size}px ${FONT_SANS}`;
    ctx.save();
    ctx.font = font;
    const plotted = sorted.map((node, i) => {
      const angle = 2 * Math.PI * (i + 0.5) / sorted.length;
      const cos = Math.cos(angle), sin = Math.sin(angle), side = cos >= 0 ? 1 : -1;
      const x = cx + radius * cos, y = cy + radius * sin;
      const r = Math.min(maxR, Math.max(2.5, maxR * Math.sqrt(node.count / countMax)));
      const tx = x + side * Math.max(5, (r + 8) * Math.abs(cos));
      const ty = clamp(y + (r + 8) * sin, top + size / 2, bottom - size / 2);
      const available = side > 0 ? right - tx - 8 : tx - left - 8;
      const name = networkName(node.id);
      let label = name;
      if (ctx.measureText(label).width > available) {
        let end = name.length;
        while (end > 0 && ctx.measureText(name.slice(0, end).trimEnd() + '…').width > available) end--;
        label = end > 0 ? name.slice(0, end).trimEnd() + '…' : '';
      }
      return { node, x, y, r, side, tx, ty, label, labelWidth: ctx.measureText(label).width };
    });
    ctx.restore();
    for (const side of [-1, 1]) {
      const labels = plotted.filter((n) => n.side === side && n.label).sort((a, b) => a.ty - b.ty);
      const gap = Math.min(size + 3, (bottom - top - size) / Math.max(1, labels.length - 1));
      let y = top + size / 2;
      for (const n of labels) {
        n.ty = Math.max(y, n.ty);
        y = n.ty + gap;
      }
      y = bottom - size / 2;
      for (const n of labels.reverse()) {
        n.ty = Math.min(y, n.ty);
        y = n.ty - gap;
      }
    }
    const byId = new Map(plotted.map((n) => [n.node.id, n]));
    const arcs = edges.map((edge) => {
      const a = byId.get(edge.source), b = byId.get(edge.target);
      const path = new Path2D();
      path.moveTo(a.x, a.y);
      path.quadraticCurveTo(0.45 * (a.x + b.x) / 2 + 0.55 * cx, 0.45 * (a.y + b.y) / 2 + 0.55 * cy, b.x, b.y);
      return { edge, path, a, b, strength: Math.log1p(edge.n_tm05) / Math.log1p(edges[0].n_tm05) };
    });
    network.layout = { key, plotted, arcs, font, size };
    return network.layout;
  }
  function drawContinentNetwork() {
    const ink = S.light ? '#1e2228' : '#e9edf5';
    const muted = S.light ? '#555e69' : '#a2acbc';
    ctx.save();
    if (!network.data) {
      ctx.fillStyle = muted;
      ctx.textAlign = 'center'; ctx.font = `13px ${FONT_SANS}`;
      ctx.fillText(network.job ? 'Loading Galaxy Network…' : 'Galaxy Network unavailable', ...visibleCenter());
      ctx.restore();
      return;
    }
    const { plotted, arcs, font } = layoutNetwork();
    const focus = network.hover?.edge || (!network.hover?.node && network.selected);
    const active = network.hover?.node?.id ?? S.spot;
    ctx.lineCap = 'round';
    const ordered = [...arcs].reverse().sort((a, b) => Number(a.edge === focus) - Number(b.edge === focus));
    for (const { edge, path, strength, a, b } of ordered) {
      const hot = edge === focus;
      const incident = active >= 0 && (edge.source === active || edge.target === active);
      const opacity = (focus || active >= 0) && !hot && !incident ? 0.06 : 0.15 + 0.46 * strength;
      const blend = ctx.createLinearGradient(a.x, a.y, b.x, b.y);
      blend.addColorStop(0, contCss(edge.source, opacity));
      blend.addColorStop(1, contCss(edge.target, opacity));
      ctx.strokeStyle = hot ? (S.light ? '#8a5a00' : '#e9d8a6') : blend;
      ctx.lineWidth = hot ? 3.2 : 0.65 + strength * (incident ? 2.6 : 1.65);
      ctx.stroke(path);
    }
    ctx.font = font;
    for (const { node, x, y, r, side, tx, ty, label } of plotted) {
      const hot = node.id === active || (focus && (focus.source === node.id || focus.target === node.id));
      ctx.beginPath(); ctx.arc(x, y, r, 0, 2 * Math.PI);
      ctx.fillStyle = contCss(node.id);
      ctx.shadowColor = contCss(node.id, S.light ? 0.45 : 0.65); ctx.shadowBlur = hot ? 12 : 5;
      ctx.fill(); ctx.shadowBlur = 0;
      ctx.strokeStyle = hot ? ink : (S.light ? 'rgba(30,34,40,.42)' : 'rgba(243,245,252,.48)');
      ctx.lineWidth = hot ? 2 : 1; ctx.stroke();
      ctx.textAlign = side < 0 ? 'right' : 'left'; ctx.textBaseline = 'middle';
      ctx.fillStyle = hot ? ink : muted;
      ctx.fillText(label, tx, ty);
    }
    ctx.restore();
  }
  function networkHit(x, y) {
    if (!network.data) return null;
    const { plotted, arcs, size } = layoutNetwork();
    const node = plotted.find((n) => Math.hypot(n.x - x, n.y - y) <= Math.max(8, n.r + 3)) ||
      plotted.find((n) => n.label && Math.abs(n.ty - y) <= size / 2 + 1 &&
        (x - n.tx) * n.side >= -2 && (x - n.tx) * n.side <= n.labelWidth + 2);
    if (node) return node;
    ctx.save();
    ctx.lineWidth = 8;
    const hit = arcs.find(({ path }) => ctx.isPointInStroke(path, x * ov.width / S.W, y * ov.height / S.H));
    ctx.restore();
    return hit || null;
  }
  function hoverNetwork(x, y) {
    const hit = networkHit(x, y);
    if (hit !== network.hover) { network.hover = hit; S.ovDirty = true; }
    glc.style.cursor = hit ? 'pointer' : '';
    if (!hit) { hideTip(); return; }
    const { node, edge } = hit;
    setTipContent(node
      ? `<b>${esc(networkName(node.id))}</b><br>${fixed(node.pct, 1, '%')} of proteins · TM ≥ 0.5 · ${fmt(node.within_tm05)} within · ${fmt(node.cross_tm05)} across galaxies`
      : `<b>${esc(networkName(edge.source))} ↔ ${esc(networkName(edge.target))}</b><br>` +
        `${fmt(edge.n_tm05)} same-fold bridges (TM ≥ 0.5) · mean TM ${fixed(edge.mean_tm, 2)}`);
    positionTip(x, y);
  }
  function clickNetwork(x, y) {
    const hit = networkHit(x, y);
    if (!hit) return;
    clearHover();
    if (hit.node) spotlightContinent(hit.node.id);
    else renderBridgeCard(hit.edge);
  }
  function selectOnFoldMap(uniprot) {
    setView(0);
    selectProtein(uniprot, true);
  }
  function renderBridgeCard(edge) {
    spotlightContinent(-1);
    network.selected = edge;
    const name = (id) => `${contDot(id)} ${esc(networkName(id))}`;
    const proteinLine = (b, side) => {
      const acc = b[side + '_uniprot'], query = acc || b[side + '_dom_id'];
      return `<button class="bridge-protein" data-protein="${esc(query)}">` +
        `${contDot(b[side + '_cluster'])} <b class="mono">${esc(acc || query)}</b> ` +
        `${esc(b[side + '_title'] || 'Uncharacterized protein')}` +
        `<em>${esc(b[side + '_organism'] || '')}</em></button>`;
    };
    const examples = edge.top_bridges.slice(0, 8);
    $('detail-body').innerHTML = `<div class="galaxy-guide">
      <div class="muted tiny">Galaxy Bridge</div>
      <h2 id="detail-title">${name(edge.source)} ↔ ${name(edge.target)}</h2>
      <dl class="kv">
        <dt>Same-fold bridges (TM ≥ 0.5)</dt><dd>${fmt(edge.n_tm05)}</dd>
        <dt>Total top-32 links</dt><dd>${fmt(edge.n_all32)}</dd>
        <dt title="${METRIC.tm}">Mean TM-score</dt><dd>${fixed(edge.mean_tm, 2)}</dd>
      </dl>
      ${examples.length ? `<h3>Example bridge proteins</h3>
        <ul class="bridge-examples">${examples.map((b, i) => `<li>
          ${proteinLine(b, 'src')}${proteinLine(b, 'dst')}
          <div class="bridge-metrics mono"><span title="${METRIC.tm}">TM ${fixed(b.tm_q, 2)}</span>
            <span title="${METRIC.lr}">lDDT ${fixed(b.lrlddt_q, 2)}</span>
            <button class="superpose" data-pair="${i}" title="Superpose 3D structures" aria-label="Superpose bridge proteins in 3D">⊕</button>
          </div></li>`).join('')}</ul>` : ''}
    </div>`;
    $('detail').classList.add('galaxy-detail');
    $('detail').classList.remove('hidden');
    $('detail').scrollTop = 0;
    $('detail-close').title = 'Close galaxy bridge';
    $('detail-close').setAttribute('aria-label', 'Close galaxy bridge');
    $('detail-body').querySelectorAll('[data-protein]').forEach((button) => {
      button.onclick = () => selectOnFoldMap(button.dataset.protein);
    });
    $('detail-body').querySelectorAll('[data-pair]').forEach((button) => {
      const b = examples[button.dataset.pair];
      button.onclick = async () => {
        button.disabled = true;
        try {
          const [src, dst] = await Promise.all(['src', 'dst'].map(async (side) => b[side + '_uniprot'] ||
            (await api(`/api/protein/${b[side + '_dom_id']}`)).uniprot));
          if (button.isConnected) openSuperpose(src, dst);
        } catch { setStatusMsg('Could not load bridge proteins'); }
        finally { button.disabled = false; }
      };
    });
    syncPlotLayout();
  }

  function drawOverlay(now) {
    ctx.clearRect(0, 0, S.W, S.H);
    arcHits = [];
    if (S.toView === 2) { drawContinentNetwork(); return; }
    if (S.morphT < 1) return;
    if (S.toView === 1) {
      if (!bufs.bridge) return;
      drawPlotAxes();
      if (S.sel?.bridge_p != null) {
        const [x, y] = rolePointToScreen(S.sel);
        ctx.strokeStyle = S.light ? '#8a5a00' : '#e9d8a6';
        ctx.lineWidth = 1.5; ctx.beginPath(); ctx.arc(x, y, 8, 0, 2 * Math.PI); ctx.stroke();
      }
    } else {
      drawContinentLabels();
      drawHubLabels();
      drawArcs(now);
    }
    drawHover();
  }

  // ---------------------------------------------------------------- main loop
  let lastT = performance.now(), fpsAcc = 0, fpsN = 0;
  function frame(now) {
    requestAnimationFrame(frame);
    const dt = now - lastT; lastT = now; fpsAcc += dt; fpsN++;
    if (fpsAcc > 500) { S.fps = 1000 * fpsN / fpsAcc; fpsAcc = 0; fpsN = 0; updateStatus(); }
    if (camTween) {
      const tt = camTween.ms ? clamp((now - camTween.t0) / camTween.ms, 0, 1) : 1, e = smoother(tt);
      // zoom interpolates geometrically so the fly feels uniform
      S.zoom = camTween.z0 * Math.pow(camTween.z1 / camTween.z0, e);
      S.cx = camTween.x0 + (camTween.x1 - camTween.x0) * e; S.cy = camTween.y0 + (camTween.y1 - camTween.y0) * e;
      S.dirty = true; if (tt >= 1) { camTween = null; scheduleHubLabels(); }
    }
    if (S.morphT < 1) {
      S.morphT = S.MORPH_MS ? clamp((now - S.morphStart) / S.MORPH_MS, 0, 1) : 1;
      S.dirty = true;
      if (S.morphT >= 1) { S.fromView = S.toView; setView(wantView); scheduleHubLabels(); }
    }
    if (S.phyloOpen || S.inspectionPage) return;
    if (S.dirty) $('map-reset').hidden = Math.abs(S.zoom - 1) < .01 && Math.abs(S.cx) + Math.abs(S.cy) < .01;
    // WebGL splat pass only when camera / morph / filters / sliders / theme / spotlight / data changed;
    // the overlay redraws when it changed or animates (selection arcs + reticle pulse).
    let drew = false;
    if (S.dirty && S.toView !== 2) { drawGL(); S.dirty = false; drew = true; S.glFrames++; }
    if (drew || S.ovDirty || (!REDUCED && S.sel && S.toView === 0)) { drawOverlay(now); S.ovDirty = false; S.ovFrames++; }
  }

  // ---------------------------------------------------------------- interaction: pan/zoom/hover/click
  const pointers = new Map();
  let drag = null, pinch = null, moved = false, pointPress = null;
  glc.addEventListener('pointerdown', (e) => {
    if (e.button !== 0 || S.morphT < 1) return;
    if (S.toView !== 0) {
      pointPress = { view: S.toView, pointer: e.pointerId, x: e.clientX, y: e.clientY };
      return;
    }
    glc.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, [e.clientX, e.clientY]);
    moved = false; camTween = null;
    if (pointers.size === 1) drag = { x: e.clientX, y: e.clientY, cx: S.cx, cy: S.cy };
    if (pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      pinch = { d: Math.hypot(a[0] - b[0], a[1] - b[1]), z: S.zoom }; drag = null;
    }
  });
  glc.addEventListener('pointermove', (e) => {
    if (pointers.has(e.pointerId)) pointers.set(e.pointerId, [e.clientX, e.clientY]);
    if (pinch && pointers.size === 2) {
      const [a, b] = [...pointers.values()];
      setZoom(pinch.z * Math.hypot(a[0] - b[0], a[1] - b[1]) / pinch.d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2);
      moved = true; return;
    }
    if (drag) {
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      if (Math.abs(dx) + Math.abs(dy) > 3) moved = true;
      if (moved) { const k = ppu(); S.cx = drag.cx - dx / k; S.cy = drag.cy + dy / k; S.dirty = true; hideTip(); }
      return;
    }
    hoverAt(e.clientX, e.clientY);
  });
  const endPointer = (e) => {
    pointers.delete(e.pointerId);
    if (pointers.size < 2) pinch = null;
    const tap = pointPress?.view === S.toView && pointPress.pointer === e.pointerId &&
      Math.hypot(e.clientX - pointPress.x, e.clientY - pointPress.y) < 6;
    if (pointPress?.pointer === e.pointerId) pointPress = null;
    if ((drag && !moved || tap) && e.type === 'pointerup') clickAt(e.clientX, e.clientY);
    if (moved) scheduleHubLabels();
    if (pointers.size === 0) drag = null;
  };
  glc.addEventListener('pointerup', endPointer);
  glc.addEventListener('pointercancel', endPointer);
  glc.addEventListener('pointerleave', () => { pointPress = null; clearHover(); });
  function setZoom(z, sx, sy) {
    const [wx, wy] = toWorld(sx, sy);
    S.zoom = clamp(z, 0.5, 400);
    const [vcx, vcy] = visibleCenter(), k = ppu();
    S.cx = wx - (sx - vcx) / k; S.cy = wy + (sy - vcy) / k;
    S.dirty = true;
  }
  glc.addEventListener('wheel', (e) => {
    if (S.toView !== 0 || S.morphT < 1) return;
    e.preventDefault(); camTween = null;
    setZoom(S.zoom * Math.exp(-e.deltaY * (e.deltaMode === 1 ? 0.05 : 0.0016)), e.clientX, e.clientY);
    scheduleHubLabels();
  }, { passive: false });
  glc.addEventListener('dblclick', (e) => {
    if (S.toView !== 0 || S.morphT < 1) return;
    const [x, y] = toWorld(e.clientX, e.clientY);
    flyTo(x, y, S.zoom * 2.5, 600);
  });

  const filterQS = () => `min_len=${S.lmin}&max_len=${Math.min(S.lmax, 65535)}&min_deg=${S.degMin}` +
    (S.plddtAvail && S.plddtMin > 0 ? `&min_plddt=${S.plddtMin}` : '') +
    (S.kingdom >= 0 ? `&kingdom=${S.kingdom}` : '');
  let hoverBusy = false, hoverNext = null, hoverEpoch = 0, roleDescriptionTimer = 0;
  function clearHover() {
    hoverEpoch++; hoverNext = null; S.hover = null; S.ovDirty = true; hideTip();
    network.hover = null; glc.style.cursor = '';
  }
  function pointPickURL(sx, sy, pixels) {
    if (S.toView === 1) {
      if (!bufs.bridge) return null;
      const { left, right, top, bottom } = S.plot;
      if (sx < left - pixels || sx > right + pixels || sy < top - pixels || sy > bottom + pixels) return null;
      let x = clamp((sx - left) / (right - left), 0, 1);
      const y = clamp((bottom - sy) / (bottom - top), 0, 1);
      // The API indexes the original degree and bridge bins.
      const bin = Math.round(Math.expm1(x * Math.log(501)));
      if (x >= roleX(Math.max(0, bin - 0.425)) && x <= roleX(bin + (bin === 0 ? 0.45 : 0.425))) x = roleX(bin);
      const r = pixels / Math.min(right - left, bottom - top) + (y <= 0.014 ? 0.014 : 0.006);
      return `/api/pick_roles?x=${x}&y=${y}&r=${r}&${filterQS()}`;
    }
    const [x, y] = toWorld(sx, sy);
    const r = Math.max(pixels / ppu(), Math.SQRT2 * S.coordLim / (2 * 32767));
    return `/api/pick?view=0&x=${x}&y=${y}&r=${r}&${filterQS()}`;
  }
  function hoverAt(sx, sy) {
    if (S.toView === 2) { hoverNetwork(sx, sy); return; }
    if (S.morphT < 1 || !S.n) return;
    hoverNext = [sx, sy];
    if (hoverBusy) return;
    hoverBusy = true;
    requestAnimationFrame(async () => {
      if (!hoverNext) { hoverBusy = false; return; }
      const [hx, hy] = hoverNext; hoverNext = null;
      const epoch = hoverEpoch;
      try {
        const url = pointPickURL(hx, hy, 9);
        const j = url ? await api(url) : { hit: null };
        if (epoch === hoverEpoch) {
          if (S.hover?.dom_id !== j.hit?.dom_id) S.ovDirty = true;
          S.hover = j.hit;
          if (j.hit) showTip(j.hit, hx, hy); else hideTip();
        }
      } catch (err) { /* transient */ }
      hoverBusy = false;
      if (hoverNext) hoverAt(...hoverNext);
    });
  }
  const tip = $('tooltip');
  tip.style.left = tip.style.top = '0';
  let lastTipKey = null, lastTipTitle = '', tipSize = null, tipX = 0, tipY = 0;
  function setTipContent(html) {
    lastTipKey = null;
    tipSize = null;
    tip.innerHTML = html;
  }
  function showTip(h, sx, sy) {
    const roles = S.toView === 1;
    const key = `${S.toView}:${h.dom_id}`;
    const title = roles ? h.title || (key === lastTipKey ? lastTipTitle : '') : '';
    if (key !== lastTipKey || title !== lastTipTitle) {
      clearTimeout(roleDescriptionTimer);
      setTipContent(roles
        ? `<b>${esc(h.uniprot)}</b><br>${esc(title || 'Description unavailable')}<br>` +
          `${fmt(h.deg_snorm8)} structural neighbors · Bridge score ${fixed(h.bridge_p, 2)}`
        : `<b>${esc(h.title || h.uniprot)}</b><br>${h.organism ? esc(h.organism) + '<br>' : ''}${h.title ? esc(h.uniprot) + ' · ' : ''}${fmt(h.L)} aa · ${contDot(h.cluster)} ${esc(contName(h.cluster))}` +
          (h.plddt != null ? ` · pLDDT ${h.plddt.toFixed(1)}` : ''));
      lastTipKey = key;
      lastTipTitle = title;
      if (roles && !title) {
        const epoch = hoverEpoch;
        roleDescriptionTimer = setTimeout(async () => {
          try {
            const { items } = await api(`/api/descriptions?ids=${encodeURIComponent(h.uniprot)}`);
            const description = items[h.uniprot]?.title;
            if (description && epoch === hoverEpoch && lastTipKey === key && S.hover?.dom_id === h.dom_id) {
              S.hover.title = description;
              showTip(S.hover, tipX, tipY);
            }
          } catch { /* cached metadata may be unavailable */ }
        }, 140);
      }
    }
    positionTip(sx, sy);
  }
  function positionTip(sx, sy) {
    tipX = sx; tipY = sy;
    if (!tipSize) {
      tip.classList.remove('hidden');
      tipSize = tip.getBoundingClientRect();
    }
    const { width, height } = tipSize;
    const x = Math.min(S.W - width - 8, sx + 16), y = Math.min(S.H - height - 8, sy + 16);
    tip.style.transform = `translate(${x}px, ${y}px)`;
  }
  function hideTip() {
    clearTimeout(roleDescriptionTimer);
    lastTipKey = null;
    tipSize = null;
    tip.classList.add('hidden');
  }
  async function clickAt(sx, sy) {
    if (S.toView === 2) { clickNetwork(sx, sy); return; }
    if (S.morphT < 1) return;
    const hit = arcHits.find((h) => Math.hypot(h.x - sx, h.y - sy) < 9);
    if (hit && S.sel) { inspection.compare(hit.nb.uniprot); return; }
    const view = S.toView, seq = selectionSeq;
    const url = pointPickURL(sx, sy, 10);
    if (!url) return;
    try {
      const j = await api(url);
      if (S.toView !== view || seq !== selectionSeq) return;
      if (j.hit) selectProtein(j.hit.uniprot, false); else clearSelection();
    } catch { setStatusMsg('Could not select a protein'); }
  }

  // ---------------------------------------------------------------- semantic zoom hub labels (§5)
  let hubTimer = 0, hubSeq = 0;
  function scheduleHubLabels() {
    clearTimeout(hubTimer);
    const my = ++hubSeq;
    hubTimer = setTimeout(async () => {
      if (!S.showLabels || S.toView !== 0 || S.zoom < 2 || S.morphT < 1) { if (S.hubLabels.length) { S.hubLabels = []; S.ovDirty = true; } return; }
      const [x0, y1] = toWorld(0, 0), [x1, y0] = toWorld(S.W, S.H);
      const snap = (v) => Math.round(v * 100) / 100;
      try {
        const j = await api(`/api/labels?view=0&x0=${snap(x0)}&y0=${snap(y0)}&x1=${snap(x1)}&y1=${snap(y0 === y1 ? y1 + 0.01 : y1)}&limit=${S.zoom > 6 ? 40 : 18}&${filterQS()}`);
        if (my === hubSeq) { S.hubLabels = j.labels || []; S.ovDirty = true; }
      } catch (e) { /* ignore */ }
    }, 220);
  }

  // ---------------------------------------------------------------- selection + detail panel
  let selectionSeq = 0;
  function setProteinHash(uniprot, replace = false) {
    const hash = uniprot ? '#' + encodeURIComponent(uniprot) : '';
    if (hash === location.hash) return;
    const url = location.pathname + location.search + hash;
    if (replace) history.replaceState(history.state, '', url);
    else history.pushState(history.state, '', url);
  }
  async function selectProtein(q, fly = true, fromHash = false, route = null) {
    if (S.phyloOpen) return;
    const seq = ++selectionSeq;
    let p;
    try { p = await api(`/api/protein/${encodeURIComponent(q)}`); } catch (e) {
      if (seq === selectionSeq) setStatusMsg(`Protein not found · ${q}`);
      return;
    }
    if (seq !== selectionSeq) return;
    S.sel = p; S.selT0 = performance.now(); network.selected = null;
    if (!route || !fromHash) setProteinHash(p.uniprot, fromHash);
    if (S.W < 760) document.body.classList.add('drawer-closed');
    clearHover();
    updateMapControls();
    renderDetail(p);
    inspection.select(p, route);
    if (fly && S.toView === 0) {
      flyTo(...p.coords[0], Math.max(S.zoom, 3.5), route ? 0 : 650);
    }
  }
  function clearSelection(fromHash = false) {
    selectionSeq++;
    S.sel = null; S.ovDirty = true; network.selected = null;
    updateMapControls();
    inspection.clear();
    renderContinentGuide();
    if (!fromHash) setProteinHash('');
  }
  function selectFromHash() {
    const hash = location.hash.slice(1);
    if (!hash) { setView(0, true); clearSelection(true); return; }
    const [id, panel, target, position, method] = hash.split('/');
    let protein = id;
    try { protein = decodeURIComponent(id); } catch { /* Use the literal hash. */ }
    const route = panel === 'pair' || panel === 'family' ? { panel, target, position, method } : null;
    // Keep the current panel mounted between inspection links. Redrawing the
    // two-million-point map for a single intermediate frame stalls navigation.
    if (!route || !S.inspectionPage) setView(0, true);
    if (S.sel?.uniprot === protein) { selectionSeq++; inspection.restore(route); return; }
    selectProtein(protein, true, true, route);
  }
  window.addEventListener('hashchange', selectFromHash);
  const descLine = ({ title, organism }) => {
    const text = [title, organism].filter(Boolean).join(' · ');
    return { text, html: [title && `<strong>${esc(title)}</strong>`,
      organism && `<em class="muted">${esc(organism)}</em>`].filter(Boolean).join(' · ') };
  };
  function renderDescription(el, entry) {
    const { text, html } = descLine(entry);
    el.title = text;
    el.innerHTML = html;
  }
  function updateProteinHeader(p) {
    const title = $('detail-title');
    title.textContent = p.title || 'Uncharacterized protein';
    title.classList.toggle('untitled', !p.title || /^uncharacterized protein$/i.test(p.title));
    const domain = DOMAINS[p.superkingdom];
    const organism = p.organism ? `<em>${esc(p.organism)}</em>` : '';
    const badge = p.superkingdom > 0 && domain
      ? `<span class="domain-badge"><i style="background:${domain[1]}"></i>${esc(p.superkingdom_name || domain[0])}</span>` : '';
    $('protein-subtitle').innerHTML = [
      `<span class="mono" title="UniProt ID">${esc(p.uniprot)}</span>`, organism, badge,
    ].filter(Boolean).join('<span class="muted" aria-hidden="true">·</span>');
    $('protein-gene').textContent = p.gene ? `Gene · ${p.gene}` : '';
    $('protein-gene').classList.toggle('hidden', !p.gene);
    const isUnchar = !p.title || /^uncharacterized protein$/i.test(p.title);
    const famName = p.phylo?.family_name;
    const inferred = isUnchar && famName && !/^uncharacterized structural family/i.test(famName)
      ? `Inferred from structural family: ${famName}` : '';
    const fnText = [inferred, p.function_note || ''].filter(Boolean).join(' · ');
    $('protein-function').textContent = fnText;
    $('protein-function').classList.toggle('hidden', !fnText);
  }
  function hydrateDescriptions(p, rows) {
    const updateHeader = (entry, prefer) => {
      for (const key of ['title', 'gene', 'organism', 'function_note', 'superkingdom_name']) {
        if (entry[key] && (prefer || !p[key])) p[key] = entry[key];
      }
      updateProteinHeader(p);
      inspection.metadata(p);
    };
    const loadBatch = (proteins, retry) => {
      if (S.sel !== p || !proteins.length) return;
      const ids = proteins.map((n) => n.dom_id).join(',');
      api(`/api/descriptions?ids=${ids}`).then(({ items }) => {
        if (S.sel !== p) return;
        for (const n of proteins) {
          const entry = items[n.uniprot];
          if (!entry) continue;
          if (n === p) updateHeader(entry, false);
          else {
            n.title = n.title || entry.title;
            n.organism = n.organism || entry.organism;
            renderDescription(rows.get(n.uniprot), n);
          }
        }
        inspection.metadata(p);
        // The index can finish slower PDB reads after the first response.
        if (retry) setTimeout(() => loadBatch(proteins.filter((n) => !n.title), false), 900);
      }).catch(() => {});
    };
    loadBatch([p, ...(p.neighbors || [])].filter((n) => !n.title || !n.organism), true);
    if (!p.function_note || !p.gene) {
      api(`/api/uniprot/${encodeURIComponent(p.uniprot)}`).then((entry) => {
        if (S.sel === p && entry) updateHeader(entry, true);
      }).catch(() => {});
    }
  }
  function renderNeighborItem(p, n) {
    return `<li class="neighbor-card" data-u="${esc(n.uniprot)}">
          <div class="neighbor-top">
            <span class="neighbor-rank">#${n.rank}</span>
            <button class="neighbor-id mono" title="Open ${esc(n.uniprot)}">${contDot(n.cluster)} <b>${esc(n.uniprot)}</b></button>
            ${n.reciprocal ? `<span class="mutual" title="${METRIC.mutual}" aria-label="${METRIC.mutual}">↔</span>` : ''}
            <span class="neighbor-metrics">
              <span class="metric-chip">${fmt(n.L)} aa</span>
              ${n.tm_q == null ? '' : `<span class="metric-chip" title="${METRIC.tm}">TM ${n.tm_q.toFixed(2)}</span>`}
              ${n.lrlddt_q == null ? '' : `<span class="metric-chip" title="${METRIC.lr}">lDDT ${n.lrlddt_q.toFixed(2)}</span>`}
            </span>
            <button class="superpose" title="Superpose 3D structures" aria-label="Superpose ${esc(n.uniprot)} with ${esc(p.uniprot)}">⊕</button>
          </div>
          <div class="description neighbor-description"></div>
        </li>`;
  }
  function tmSparkline(profile) {
    if (!profile || profile.length < 4) return '';
    const w = 332, h = 28, pad = 2;
    const pts = profile.map((v, i) => {
      const x = (i / (profile.length - 1)) * w;
      const y = h - pad - clamp(v, 0, 1) * (h - 2 * pad);
      return `${x.toFixed(1)},${y.toFixed(1)}`;
    }).join(' ');
    const y05 = (h - pad - 0.5 * (h - 2 * pad)).toFixed(1);
    return `<div class="tm-spark" title="How 3D similarity changes down the ranked list. The dashed line marks the same-fold threshold.">
      <div class="spark-caption">3D similarity profile</div>
      <svg viewBox="0 0 ${w} ${h}" preserveAspectRatio="none" aria-hidden="true">
        <line x1="0" y1="${y05}" x2="${w}" y2="${y05}" class="spark-ref"/>
        <polygon points="0,${h} ${pts} ${w},${h}" class="spark-fill"/>
        <polyline points="${pts}" class="spark-line"/>
      </svg>
      <div class="spark-labels mono"><span>#1 · TM ${profile[0].toFixed(2)}</span><span>TM 0.5</span><span>tail · TM ${profile[profile.length - 1].toFixed(2)}</span></div>
    </div>`;
  }
  function hydrateRows(p, items, rows) {
    const missing = items.filter((n) => !n.title || !n.organism);
    for (let i = 0; i < missing.length; i += 36) {
      const chunk = missing.slice(i, i + 36);
      api(`/api/descriptions?ids=${encodeURIComponent(chunk.map((n) => n.uniprot).join(','))}`).then((res) => {
        if (S.sel !== p) return;
        const map = res.items || {};
        for (const n of chunk) {
          const entry = map[n.uniprot];
          if (!entry) continue;
          n.title = n.title || entry.title;
          n.organism = n.organism || entry.organism;
          renderDescription(rows.get(n.uniprot), n);
        }
      }).catch(() => {});
    }
  }
  function renderDetail(p) {
    const nb = p.neighbors || [];
    const moreLabel = (shown, total, cap) => `Show ${fmt(Math.min(total, cap) - shown)} more (top ${fmt(cap)})`;
    const universe = (S.stats?.n_proteins / 1e6 || 2.026453).toFixed(2) + 'M';
    const bridgeRole = p.bridge_p === 0 ? 'Fold specialist' : 'Inter-galaxy';
    const nTm05 = p.n_tm_ge_05 ?? (nb.length && nb.every(n => n.tm_q != null)
      ? nb.filter(n => n.tm_q >= 0.5).length : null);
    const limitedBrowse = p.deep_browse_available === false;
    const sameFoldText = nTm05 == null ? '' : limitedBrowse
      ? `${fmt(nTm05)} same-fold in top ${fmt(nb.length)} (TM ≥ 0.5)`
      : `${fmt(nTm05)} same-fold matches (TM ≥ 0.5)`;
    const quality = p.plddt >= 90 ? 'Very high' : p.plddt >= 70 ? 'Confident' : p.plddt >= 50 ? 'Low' : 'Very low';
    const confidence = p.plddt == null ? '—'
      : `${p.plddt.toFixed(1)} <span class="quality">${quality}</span>`;
    $('detail-body').innerHTML = `
      <h2 id="detail-title"></h2>
      <div class="protein-subtitle" id="protein-subtitle"></div>
      <div class="muted tiny hidden" id="protein-gene"></div>
      <p class="protein-function hidden" id="protein-function"></p>
      <dl class="kv">
        <dt>Length</dt><dd>${fmt(p.L)} aa</dd>
        <dt>Galaxy</dt><dd><button class="galaxy-pill" title="${esc(contSummary(p.cluster))}">${contDot(p.cluster)} ${esc(contName(p.cluster))}</button></dd>
        <dt title="${METRIC.plddt}">Confidence (pLDDT)</dt><dd>${confidence}</dd>
        <dt title="${METRIC.neighbors}">Structural neighbors</dt><dd>${fmt(p.deg_snorm8)}</dd>
        <dt title="${METRIC.bridge}">Bridge score</dt><dd title="${METRIC.bridge}">${p.bridge_p == null ? '—' : `${fixed(p.bridge_p, 2)} · ${bridgeRole}`}</dd>
        ${p.cluster_size > 0 ? `<dt title="${METRIC.members}">Cluster members</dt><dd>${fmt(p.cluster_size)}</dd>` : ''}
      </dl>
      ${renderPhyloBridge(p)}
      <div class="links">
        <button id="btn-struct">View 3D structure</button>
        <button id="btn-ego">Neighborhood graph</button>
        ${workbenchLink('Search a region', { q: p.uniprot, panel: 'regions' })}
        <a href="${esc(p.afdb_url)}" target="_blank" rel="noopener">AlphaFold DB ↗</a>
        <a href="${esc(p.uniprot_url)}" target="_blank" rel="noopener">UniProt ↗</a>
        ${p.has_pdb ? `<a href="/api/pdb/${esc(p.uniprot)}" download>PDB ↓</a>` : ''}
      </div>
      <div class="neighbor-header">
        <h3 class="neighbor-heading" id="nb-heading">Top ${fmt(nb.length)} closest structures</h3>
        <div class="neighbor-sub">
          <span ${nTm05 == null ? 'hidden' : ''} class="tm-badge${nTm05 > 0 ? ' hi' : ''}" title="Matches whose 3D shapes meet the same-fold threshold">${sameFoldText}</span>
          <span class="muted">Ranked across all ${universe} proteins</span>
          ${limitedBrowse ? `<span class="muted">· top ${fmt(nb.length)} only on this server</span>` : ''}
          <span class="muted">· dashed arc = one-way</span>
        </div>
      </div>
      ${tmSparkline(p.tm_profile)}
      <ol class="neighbor-list" id="nb-list">${nb.map((n) => renderNeighborItem(p, n)).join('')}</ol>
      ${p.has_more ? `<button class="load-more-btn" id="nb-more">${moreLabel(nb.length, p.total_3d_alignments, p.browse_cap)}</button>` : ''}`;
    updateProteinHeader(p);
    $('detail').classList.remove('hidden', 'galaxy-detail');
    $('detail').scrollTop = 0;
    $('detail-close').title = 'Close protein inspector';
    $('detail-close').setAttribute('aria-label', 'Close protein inspector');
    $('detail-body').querySelector('.galaxy-pill').onclick = () => spotlightContinent(p.cluster);
    $('btn-struct').onclick = () => openStructure(p.uniprot);
    $('btn-ego').onclick = () => openEgo(p);
    if ($('btn-phylo')) $('btn-phylo').onclick = () => inspection.family();
    const rows = new Map();
    const bindRow = (row, n) => {
      const description = row.querySelector('.neighbor-description');
      rows.set(n.uniprot, description);
      renderDescription(description, n);
      row.onclick = (e) => {
        if (e.target.closest('.superpose')) openSuperpose(p.uniprot, n.uniprot);
        else selectProtein(n.uniprot, true);
      };
    };
    $('detail-body').querySelectorAll('.neighbor-card').forEach((row, i) => bindRow(row, nb[i]));
    let shown = nb.length;
    const moreBtn = $('nb-more');
    if (moreBtn) {
      moreBtn.onclick = async () => {
        moreBtn.disabled = true;
        moreBtn.textContent = 'Loading more structures…';
        try {
          const j = await api(`/api/protein/${encodeURIComponent(p.uniprot)}/neighbors?offset=${shown}&limit=100`);
          if (S.sel !== p) return;
          const list = $('nb-list');
          const added = j.neighbors || [];
          const frag = document.createElement('template');
          frag.innerHTML = added.map((n) => renderNeighborItem(p, n)).join('');
          const newCards = [...frag.content.querySelectorAll('.neighbor-card')];
          list.appendChild(frag.content);
          newCards.forEach((row, idx) => bindRow(row, added[idx]));
          shown += added.length;
          $('nb-heading').textContent = `Showing ${fmt(shown)} closest structures`;
          hydrateRows(p, added, rows);
          if (j.has_more) {
            moreBtn.disabled = false;
            moreBtn.textContent = moreLabel(shown, j.total, j.browse_cap);
          } else {
            moreBtn.remove();
          }
        } catch {
          if (S.sel === p) {
            moreBtn.disabled = false;
            moreBtn.textContent = 'Retry loading more structures';
          }
        }
      };
    }
    syncPlotLayout();
    hydrateDescriptions(p, rows);
  }
  $('detail-close').onclick = () => S.sel ? clearSelection() : spotlightContinent(-1);

  function updateMapControls() {
    document.body.classList.toggle('has-protein', !!S.sel);
    $('toggle-arcs').hidden = !S.sel;
    $('map-examples').hidden = !!S.sel;
  }
  $('map-info').onclick = () => {
    $('map-guide').open = true;
    toggleDrawer();
    $('drawer').scrollTop = 0;
    $('map-guide').querySelector('summary').focus({preventScroll:true});
  };
  $('map-reset').onclick = () => flyTo(0, 0, 1, 550);
  $('toggle-arcs').onclick = () => {
    S.showLinks = !S.showLinks;
    S.ovDirty = true;
    S.selT0 = performance.now();
    $('toggle-arcs').setAttribute('aria-pressed', String(S.showLinks));
    $('toggle-arcs').textContent = S.showLinks ? 'Hide connections' : 'Show connections';
  };
  for (const el of document.querySelectorAll('[data-example]')) el.onclick = () => pickSearch(el.dataset.example);

  // ---------------------------------------------------------------- search
  const suggestions=[['Q99ZW2','SpCas9'],['A0A420E610','DUF2057 domain-containing protein'],['K1MKE3','Hydroxymethylglutaryl-CoA synthase']];
  function searchExamples() {
    const box=$('search-results');
    box.innerHTML='<div class="suggest-label">Examples</div>';
    function example(id,name,route) {
      const b=document.createElement('button');
      b.className='item ex-item'; b.type='button';
      b.innerHTML='<b class="mono">'+id+'</b> '+name;
      b.onmousedown=e=>e.preventDefault(); b.onclick=()=>pickSearch(id,route); box.append(b);
    }
    for (const [id,name] of suggestions) example(id,name);
    if (S.stats?.phylo_available && !S.phyloOpen) {
      box.insertAdjacentHTML('beforeend','<div class="suggest-label">Explore an alignment</div>');
      example('A0A2U1S336','Compare W39 across structures',{panel:'family',position:'39:24-54'});
      example('A0A1Z5T3N8','Which regions are shared?',{panel:'family',position:'234',method:'domains'});
    } else {
      example('A0A1Z5T3N8','Compare structural neighbors');
    }
    box.classList.remove('hidden');
  }
  const sIn = $('search'), sRes = $('search-results');
  const mapSearchPlaceholder = sIn.placeholder;
  function updateSearchPlaceholder() {
    sIn.placeholder = innerWidth < 760 ? 'Search proteins' : innerWidth < 1040 ? 'Protein, gene or UniProt ID'
      : S.phyloOpen ? 'Open a protein in Phylogeny & MSAs' : mapSearchPlaceholder;
  }
  updateSearchPlaceholder();
  window.addEventListener('resize', updateSearchPlaceholder);
  let sTimer = 0, sItems = [], sIdx = -1, searchAbort = null;
  function hideSearch() {
    clearTimeout(sTimer); searchAbort?.abort(); searchAbort = null; openFirstResult = false;
    sItems = []; sIdx = -1;
    sRes.classList.add('hidden');
  }
  let openFirstResult = false;
  const looksLikeAcc = (q) => /^([A-Za-z][0-9][A-Za-z0-9]{3}[0-9]([A-Za-z0-9]{4})?|AF-[A-Za-z0-9]+-F\d+)$/i.test(q);
  async function runSearch() {
    const q = sIn.value.trim();
    if (!q) return;
    const request = new AbortController();
    searchAbort = request;
    try {
      const r = await fetch(`/api/search?q=${encodeURIComponent(q)}&limit=12`, { signal: request.signal });
      if (!r.ok) throw new Error('search unavailable');
      const j = await r.json();
      if (request.signal.aborted) return;
      sItems = j.results;
      sIdx = sItems.length ? 0 : -1;
      if (openFirstResult) {
        if (sItems.length) pickSearch(sItems[0].uniprot);
        else if (looksLikeAcc(q)) pickSearch(q.toUpperCase());
        else renderSearch();
      } else renderSearch();
    } catch {
      if (!request.signal.aborted) {
        if (openFirstResult && looksLikeAcc(q)) pickSearch(q.toUpperCase());
        else {
          sRes.innerHTML = '<div class="item muted">Search is temporarily unavailable</div>';
          sRes.classList.remove('hidden');
        }
      }
    } finally {
      if (searchAbort === request) { searchAbort = null; openFirstResult = false; }
    }
  }
  sIn.addEventListener('input', () => {
    hideSearch();
    if (!sIn.value.trim()) { searchExamples(); return; }
    sTimer = setTimeout(runSearch, 170);
  });
  function renderSearch() {
    sRes.innerHTML = sItems.length ? sItems.map((r, i) => {
      const d = descLine(r);
      return `<button type="button" class="item${i === sIdx ? ' sel' : ''}" data-u="${esc(r.uniprot)}">
        <span class="search-top"><b class="mono">${esc(r.uniprot)}</b>
          <span class="search-galaxy" title="${esc(contName(r.cluster))}">${contDot(r.cluster)} <span>${esc(contName(r.cluster))}</span></span>
          <span class="muted">${fmt(r.L)} aa</span></span>
        <span class="description" title="${esc(d.text)}">${d.html || '<span class="muted">Description unavailable</span>'}</span>
      </button>`;
    }).join('') : '<div class="item muted">No matching proteins</div>';
    sRes.classList.remove('hidden');
    sRes.querySelectorAll('.item[data-u]').forEach((el) => {
      el.onmousedown = (e) => e.preventDefault();
      el.onclick = () => pickSearch(el.dataset.u);
    });
  }
  function pickSearch(u,exampleRoute) {
    hideSearch(); sIn.blur();
    if (u) {
      sIn.value = '';
      if (S.toView === 3) openProteinPhylo(u);
      else {
        const route = exampleRoute || (S.inspectionPage === 'family' ? { panel: 'family' } : null);
        selectProtein(u, true, false, route);
      }
    }
  }
  sIn.addEventListener('keydown', (e) => {
    if (e.isComposing) return;
    const rows = sRes.classList.contains('hidden') ? [] : sRes.querySelectorAll('button.item');
    if ((e.key === 'ArrowDown' || e.key === 'ArrowUp') && rows.length) {
      e.preventDefault();
      sIdx = clamp(sIdx + (e.key === 'ArrowDown' ? 1 : -1), 0, rows.length - 1);
      rows.forEach((row,i) => row.classList.toggle('sel', i === sIdx));
      rows[sIdx].scrollIntoView({ block: 'nearest' });
    } else if (e.key === 'Enter') {
      e.preventDefault();
      if (rows[sIdx] && !sRes.classList.contains('hidden')) rows[sIdx].click();
      else if (sIn.value.trim()) {
        // A fast Enter should resolve a name through the same ranked search as typing.
        clearTimeout(sTimer);
        openFirstResult = true;
        if (!searchAbort) runSearch();
      }
    } else if (e.key === 'Escape') { e.preventDefault(); hideSearch(); sIn.blur(); }
  });
  sIn.addEventListener('focus', () => {
    if (!sIn.value) searchExamples();
    else { hideSearch(); sIn.select(); runSearch(); }
  });
  sIn.addEventListener('blur', hideSearch);

  // ---------------------------------------------------------------- drawer controls
  let wantView = 0, mapView = 0;
  async function setView(v, native = false) {
    if (v === 3 && S.sel && !native && !S.phyloOpen) { inspection.family(); return; }
    if (S.inspectionPage) inspection.map(!native);
    if (v === 0 && S.phyloOpen && S.sel) inspection.map(!native);
    if (v !== 0 && v !== 3) v = 0;
    wantView = v;
    if (v === 3) {
      if (!S.phyloOpen) {
        mapView = S.toView;
        S.toView = 3;
        S.morphT = 1;
        S.phyloOpen = true;
        selectionSeq++;
        clearHover();
        hideSearch();
        updateSearchPlaceholder();
        document.body.classList.add('phylo-view');
        $('phylo-workspace').classList.remove('hidden');
        syncButtons('#views', 'view', v);
        initPhyloWorkspace();
      }
      return;
    }
    if (S.phyloOpen) {
      S.phyloOpen = false;
      S.fromView = S.toView = mapView;
      S.morphT = 1;
      S.dirty = true;
      document.body.classList.remove('phylo-view');
      $('phylo-workspace').classList.add('hidden');
      hideSearch();
      updateSearchPlaceholder();
      hideTip();
      syncPlotLayout();
    }
    if (v === S.toView) { syncButtons('#views', 'view', v); return; }
    if (v !== 2 && S.morphT < 1) return;
    if (v === 1 && !bufs.bridge) {
      syncButtons('#views', 'view', S.toView, v);
      setStatusMsg('Loading network roles…');
      try { await ensureRoles(); } catch {
        if (wantView === v) {
          wantView = S.toView;
          syncButtons('#views', 'view', S.toView);
          setStatusMsg('Network roles unavailable');
        }
        return;
      }
      if (wantView !== v || S.toView === v) return;
      setStatusMsg('');
    }
    const prev = S.toView;
    const morph = v !== 2 && prev !== 2 && S.MORPH_MS > 0;
    S.fromView = morph ? prev : v;
    S.toView = v; S.morphT = morph ? 0 : 1; S.morphStart = performance.now();
    S.dirty = true; clearHover(); S.hubLabels = []; scheduleHubLabels();
    document.body.classList.toggle('network-view', v === 2);
    syncButtons('#views', 'view', v);
    if (v !== 0 && S.W < 760) document.body.classList.add('drawer-closed');
    if (v === 2) loadContinentNetwork();
    if (v === 0) {
      const target = S.sel?.coords[0] ?? S.stats?.clusters.find((c) => c.id === S.spot)?.centroid?.[0];
      if (target) flyTo(...target, S.zoom, S.MORPH_MS);
    }
    syncPlotLayout();
  }
  document.querySelectorAll('#views button').forEach((b) => { b.onclick = () => setView(+b.dataset.view); });

  function syncButtons(selector, key, active, pending) {
    document.querySelectorAll(`${selector} button`).forEach((b) => {
      const selected = +b.dataset[key] === active;
      b.classList.toggle('active', selected);
      b.classList.toggle('pending', +b.dataset[key] === pending);
      b.setAttribute('aria-pressed', selected);
    });
  }
  let colorSeq = 0, kingdomSeq = 0;
  async function setColorMode(m) {
    const seq = ++colorSeq;
    if (m === 3 && !S.plddtAvail) return;
    if (m === 4 && !bufs.kingdom) {
      syncButtons('#color-modes', 'mode', S.colorMode, m);
      setStatusMsg('Loading domain of life…');
      try { await ensureTaxonomy('kingdom'); } catch {
        if (seq === colorSeq) { syncButtons('#color-modes', 'mode', S.colorMode); setStatusMsg('Domain of life data unavailable'); }
        return;
      }
      if (seq !== colorSeq) return;
      setStatusMsg('');
    }
    S.colorMode = m; S.dirty = true;
    syncButtons('#color-modes', 'mode', m);
    renderLegend();
  }
  document.querySelectorAll('#color-modes button').forEach((b) => { b.onclick = () => setColorMode(+b.dataset.mode); });
  async function setKingdom(k) {
    const seq = ++kingdomSeq, name = k === 9 ? 'human' : 'kingdom';
    if (k >= 0 && !bufs[name]) {
      syncButtons('#kingdom-filters', 'kingdom', S.kingdom, k);
      setStatusMsg('Loading domain of life…');
      try { await ensureTaxonomy(name); } catch {
        if (seq === kingdomSeq) { syncButtons('#kingdom-filters', 'kingdom', S.kingdom); setStatusMsg('Domain of life data unavailable'); }
        return;
      }
      if (seq !== kingdomSeq) return;
      setStatusMsg('');
    }
    S.kingdom = k; S.dirty = true; clearHover(); scheduleHubLabels();
    syncButtons('#kingdom-filters', 'kingdom', k);
  }
  document.querySelectorAll('#kingdom-filters button').forEach((b) => { b.onclick = () => setKingdom(+b.dataset.kingdom); });

  function restoreTaxonomy() {
    if (S.colorMode === 4) setColorMode(S.stats.kingdom_available ? 4 : 0);
    if (S.kingdom >= 0) setKingdom(S.stats.kingdom_available ? S.kingdom : -1);
  }

  // length sliders are log-scaled over [1, max L]
  const lenFromSlider = (v) => (v <= 0 ? 0 : Math.round(Math.exp(Math.log(S.lenMax) * v / 100)));
  function bindSliders() {
    $('row-plddt').title = METRIC.plddt;
    $('row-deg').title = METRIC.neighbors;
    $('viewer-color').querySelector('[data-c="plddt"]').title = METRIC.plddt;
    const on = (id, fn) => { const el = $(id); el.addEventListener('input', () => { fn(+el.value); S.dirty = true; clearHover(); scheduleHubLabels(); }); fn(+el.value); };
    on('f-lmin', (v) => { S.lmin = lenFromSlider(v); $('v-lmin').textContent = fmt(S.lmin); });
    on('f-lmax', (v) => { S.lmax = v >= 100 ? 65535 : lenFromSlider(v); $('v-lmax').textContent = v >= 100 ? 'max' : fmt(S.lmax); });
    on('f-deg', (v) => { S.degMin = v; $('v-deg').textContent = fmt(v); });
    on('f-plddt', (v) => { S.plddtMin = v; $('v-plddt').textContent = S.plddtAvail ? String(v) : 'Unavailable'; });
    on('f-exp', (v) => { S.exposure = Math.pow(2, v / 10); $('v-exp').textContent = S.exposure.toFixed(1) + '×'; });
    on('f-size', (v) => { S.size = v / 10; $('v-size').textContent = (v / 10).toFixed(1); });
    on('f-glow', (v) => { S.glow = v / 100; $('v-glow').textContent = v + '%'; });
  }
  function syncPlddtControls() {
    $('mode-plddt').disabled = !S.plddtAvail;
    $('mode-plddt').title = S.plddtAvail ? METRIC.plddt : 'Confidence data is unavailable';
    $('row-plddt').classList.toggle('disabled', !S.plddtAvail);
    $('f-plddt').disabled = !S.plddtAvail;
    $('v-plddt').textContent = S.plddtAvail ? String(S.plddtMin) : 'Unavailable';
  }
  const ARCH_TAG = { 'all-alpha': 'α', 'alpha/beta': 'α/β', 'alpha+beta': 'α+β', 'all-beta': 'β', 'disordered/coil': 'coil' };
  const fixed = (n, digits, unit = '') => n == null ? '—' : `${n.toFixed(digits)}${unit}`;
  function spotlightContinent(id) {
    const c = S.stats?.clusters.find((c) => c.id === id && c.n > 0);
    S.spot = c?.id ?? -1;
    S.dirty = true;
    for (const button of $('clusters').querySelectorAll('.cl')) {
      const selected = +button.dataset.c === S.spot;
      button.classList.toggle('on', selected);
      button.setAttribute('aria-pressed', selected);
    }
    clearSelection();
    if (S.toView === 0) {
      if (c) flyTo(...c.centroid[0], clamp(S.zoom, 1.6, 2.2));
      else flyTo(0, 0, 1);
    }
  }
  function renderClusters() {
    $('clusters').innerHTML = S.stats.clusters.map((c) => {
      const a = S.continents.get(c.id), selected = S.spot === c.id;
      const name = contName(c.id), summary = contSummary(c.id);
      const fullTitle = summary ? `${name} — ${summary}` : name;
      return `<button class="cl${selected ? ' on' : ''}" data-c="${c.id}" aria-pressed="${selected}" ${c.n ? '' : 'disabled'}
        title="${esc(fullTitle)}">
        ${contDot(c.id)}<span class="cl-name">${esc(name)}</span>
        ${a?.arch_class ? `<span class="arch" aria-label="${esc(a.arch_class)}">${esc(ARCH_TAG[a.arch_class] || a.arch_class)}</span>` : ''}
        <span class="n">${a?.stats.pct != null ? fixed(a.stats.pct, 1, '%') : kfmt(c.n)}</span></button>`;
    }).join('');
    $('clusters').querySelectorAll('.cl').forEach((button) => {
      button.onclick = () => {
        const id = +button.dataset.c;
        spotlightContinent(id === S.spot && !S.sel ? -1 : id);
      };
    });
  }
  function renderContinentGuide() {
    const cluster = S.stats?.clusters.find((c) => c.id === S.spot);
    if (!cluster) { $('detail').classList.add('hidden'); syncPlotLayout(); return; }
    const c = S.continents.get(cluster.id);
    const s = c?.stats || { count: cluster.n, pct: 100 * cluster.n / S.stats.n_proteins };
    const ss = [['helix', 'Helix', s.pct_helix], ['strand', 'Strand', s.pct_strand], ['coil', 'Coil', s.pct_coil]];
    const metrics = [
      ['Median length', fmt(s.median_L) + ' aa', 'Median sequence length in amino acids'],
      ['Mean confidence', fixed(s.mean_plddt, 1), METRIC.plddt],
      ['≥2 membrane-spanning regions', fixed(s.pct_tm_ge2, 1, '%'), 'Share of sampled proteins with at least two predicted membrane-spanning regions'],
      ['Median best-match TM-score', fixed(s.median_top1_tm, 3), METRIC.tm],
      ['Uncharacterized', fixed(s.pct_uncharacterized, 1, '%'), 'Share of sampled proteins named uncharacterized'],
    ];
    $('detail-body').innerHTML = `
      <div class="galaxy-guide">
        <h2 id="detail-title">${contDot(cluster.id)} ${esc(contName(cluster.id))}</h2>
        <div class="guide-meta">${c ? `<span class="arch-badge">${esc(c.arch_class)}</span>` : ''}
          <span>${fmt(s.count)} proteins · ${fixed(s.pct, 1, '%')} of universe</span></div>
        ${c ? `<p class="guide-summary">${esc(contSummary(cluster.id))}</p>
          <h3>Secondary structure</h3>
          <div class="ss-bar" aria-hidden="true">${ss.map(([key, , pct]) => `<span class="ss-${key}" style="flex-grow:${pct}"></span>`).join('')}</div>
          <div class="ss-legend">${ss.map(([key, label, pct]) => `<span><i class="ss-${key}" aria-hidden="true"></i>${label} ${fixed(pct, 1, '%')}</span>`).join('')}</div>
          ${domainGuide(s)}
          <dl class="kv">${metrics.map(([label, value, title]) => `<dt title="${title}">${label}</dt><dd>${value}</dd>`).join('')}</dl>
          <h3>Enriched families</h3>
          <ul class="family-pills">${c.top_families.map((f) => `<li>${esc(f)}</li>`).join('')}</ul>
          ${c.top_pfam?.length ? `<h3>Enriched Pfam domains ${s.pct_with_pfam != null ? `<span class="muted">(${fixed(s.pct_with_pfam, 0, '%')} annotated)</span>` : ''}</h3>
          <ul class="family-pills">${c.top_pfam.map((p) => `<li title="${esc(p.id)} · ${p.enrichment}× enriched vs. universe">${esc(p.name)} <span class="muted">${esc(p.id)} · ${p.enrichment}×</span></li>`).join('')}</ul>` : ''}
          ${c.top_ec?.length ? `<h3>Enzyme classes (EC)</h3>
          <ul class="family-pills">${c.top_ec.map((e) => `<li>${esc(e.class)} <span class="muted">${fixed(e.pct, 1, '%')}</span></li>`).join('')}</ul>` : ''}
          <h3>Landmark proteins</h3>
          <div class="guide-landmarks">${c.landmarks.map((l) => `<button class="guide-landmark" data-u="${esc(l.uniprot)}">
            <span class="landmark-title">${esc(l.title)}</span>
            <span class="landmark-meta mono"><b>${esc(l.uniprot)}</b> · ${fmt(l.L)} aa · <span title="${METRIC.plddt}">pLDDT ${fixed(l.plddt, 1)}</span></span>
          </button>`).join('')}</div>` : ''}
      </div>`;
    $('detail').classList.add('galaxy-detail');
    $('detail').classList.remove('hidden');
    $('detail').scrollTop = 0;
    $('detail-close').title = 'Show all galaxies';
    $('detail-close').setAttribute('aria-label', 'Show all galaxies');
    $('detail-body').querySelectorAll('.guide-landmark').forEach((button) => {
      button.onclick = () => selectProtein(button.dataset.u, true);
    });
    syncPlotLayout();
  }
  function domainGuide(stats) {
    if (stats.pct_bacteria == null) return '';
    const parts = [stats.pct_bacteria, stats.pct_archaea, stats.pct_eukaryota].map((pct, i) => [DOMAINS[i + 1], pct]);
    const organisms = (Array.isArray(stats.top_organisms) ? stats.top_organisms : Object.entries(stats.top_organisms || {}))
      .map((item) => Array.isArray(item) ? item[0] : typeof item === 'string' ? item : item?.organism || item?.name)
      .filter(Boolean).slice(0, 4);
    return `<h3>Domain of Life</h3>
      <div class="domain-bar" aria-hidden="true">${parts.map(([[, color], pct]) =>
        `<span style="background:${color};width:${clamp(Number(pct) || 0, 0, 100)}%"></span>`).join('')}</div>
      <div class="ss-legend">${parts.map(([[label, color], pct]) => pct == null ? '' :
        `<span><i style="background:${color}"></i>${label} ${fixed(pct, 1, '%')}</span>`).join('')}</div>
      ${stats.n_human == null ? '' : `<div class="domain-caption">${fmt(stats.n_human)} human proteins</div>`}
      ${organisms.length ? `<div class="domain-caption">Common organisms · ${organisms.map((name) => `<em>${esc(name)}</em>`).join(' · ')}</div>` : ''}`;
  }
  function renderLegend() {
    const el = $('legend');
    el.classList.toggle('hidden', S.colorMode === 0);
    const grad = (ramp) => `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map((t) => lin2css(ramp[Math.round(t * 255)])).join(',')})`;
    $('map-color-note').hidden = S.colorMode !== 0;
    if (S.colorMode === 0) {
      el.replaceChildren();
    } else if (S.colorMode === 1) {
      el.innerHTML = `<div><b>Length (aa)</b></div><div class="bar" style="background:${grad(RAMP_LEN)}"></div>
        <div class="ticks mono"><span>30</span><span>${Math.round(Math.sqrt(30 * S.lenMax))}</span><span>${fmt(S.lenMax)}</span></div>`;
    } else if (S.colorMode === 2) {
      el.innerHTML = `<div><b title="${METRIC.neighbors}">Structural neighbors</b></div><div class="bar" style="background:${grad(RAMP_DEG)}"></div>
        <div class="ticks mono"><span>0</span><span>22</span><span>500</span></div>`;
    } else if (S.colorMode === 4) {
      el.innerHTML = '<b>Domain of Life</b>' + [1, 2, 3, 4, 0].map((i) => {
        const [label, color] = DOMAINS[i];
        return `<div><span class="sw" style="background:${color}"></span>${label}</div>`;
      }).join('');
    } else if (S.colorMode === 5) {
      el.innerHTML = '<b>Macro fold architecture</b>' + FOLD_TYPES.map(([label, color]) =>
        `<div><span class="sw" style="background:${color}"></span>${label}</div>`).join('');
    } else {
      el.innerHTML = `<div><b title="${METRIC.plddt}">AlphaFold pLDDT</b></div>` + [['vh', '≥ 90'], ['h', '70–90'], ['l', '50–70'], ['vl', '< 50']]
        .map(([k, t]) => `<div><span class="sw" style="background:${AF[k]}"></span>${t}</div>`).join('');
    }
    syncPlotLayout();
  }
  function renderBookmarks(j) {
    const groups = {};
    for (const b of j.bookmarks) {
      const group = b.group === 'Continent representatives' ? 'Galaxy landmarks' : b.group;
      const label = group === 'Galaxy landmarks' && /^Continent \d+$/.test(b.label) ? contName(b.cluster) : b.label;
      (groups[group] ||= []).push({ ...b, label });
    }
    $('bookmarks').innerHTML = Object.entries(groups).map(([g, items]) => `<div class="grp">${esc(g)}</div>` +
      items.map((b) => `<button class="bm" data-u="${esc(b.uniprot)}" title="${esc(b.label)} · ${esc(b.note)}"><span>${esc(b.label)}</span><span class="note">${esc(b.note)}</span></button>`).join('')).join('');
    $('bookmarks').querySelectorAll('.bm').forEach((el) => { el.onclick = () => selectProtein(el.dataset.u, true); });
  }
  function renderSources() {
    const src = S.stats.sources || {};
    const label = { coords: 'Map positions', cluster16: 'Galaxies', deg_snorm8: 'Structural neighbors',
      top32: 'Closest structures', plddt: 'AlphaFold confidence' };
    $('sources').innerHTML = Object.entries(src).map(([k, v]) => `<div><span>${esc(label[k] || k)}</span><span class="${String(v).startsWith('exact') ? 'exact' : ''}" title="${esc(String(v).replace('TM_ms Horn0', 'TM-score').replace('lrLDDT', 'lDDT'))}">${esc(String(v).split(':')[0])}</span></div>`).join('') +
      `<div><span>Graphics</span><span>${S.hdr ? 'High dynamic range' : 'Standard range'}</span></div>` +
      (S.stats.plddt_progress ? `<div class="muted" style="display:block;margin-top:4px">${esc(S.stats.plddt_progress.slice(0, 60))}</div>` : '');
  }
  let statusMsg = '', statusMsgT = 0;
  function setStatusMsg(m) { statusMsg = m; statusMsgT = performance.now(); updateStatus(); }
  function updateStatus() {
    const text = statusMsg && performance.now() - statusMsgT < 4000 ? statusMsg : '';
    if ($('status').textContent !== text) $('status').textContent = text;
  }
  function toggleTheme() {
    S.light = !S.light;
    document.documentElement.dataset.theme = S.light ? 'light' : 'dark';
    $('theme-toggle').textContent = S.light ? 'Dark observatory' : 'Light atlas';
    $('phylo-theme').textContent = S.light ? '☾' : '☼';
    $('phylo-theme').setAttribute('aria-label', S.light ? 'Switch to dark theme' : 'Switch to light theme');
    S.dirty = true; S.ovDirty = true; molDirty = true;
    drawEgo();
    if (S.phyloOpen || !$('family-extra').hidden) phylo.resizeCharts?.();
    if (molOpen && mol.chains.length) recolor();
    try { localStorage.setItem('atlas-theme', S.light ? 'light' : 'dark'); } catch (e) { /* ignore */ }
  }
  $('theme-toggle').onclick = toggleTheme;
  $('reset-view').onclick = () => { setView(0); flyTo(0, 0, 1); };
  const toggleDrawer = () => {
    if (S.phyloOpen || S.inspectionPage) return;
    document.body.classList.toggle('drawer-closed');
    syncPlotLayout();
  };
  $('drawer-toggle').onclick = toggleDrawer;
  $('toggle-labels')?.addEventListener('click', (e) => {
    S.showLabels = !S.showLabels;
    e.currentTarget.classList.toggle('active', S.showLabels);
    e.currentTarget.setAttribute('aria-pressed', S.showLabels);
    S.ovDirty = true;
    scheduleHubLabels();
  });

  function openAbout() {
    $('about-backdrop')?.classList.remove('hidden');
    $('about-modal')?.classList.remove('hidden');
    $('about-close')?.focus({ preventScroll: true });
  }
  function closeAbout() {
    $('about-backdrop')?.classList.add('hidden');
    $('about-modal')?.classList.add('hidden');
    $('about-btn')?.focus({ preventScroll: true });
  }
  if ($('about-btn')) $('about-btn').onclick = openAbout;
  if ($('about-close')) $('about-close').onclick = closeAbout;
  if ($('about-backdrop')) $('about-backdrop').onclick = closeAbout;
  if ($('about-copy-bib')) {
    $('about-copy-bib').onclick = async () => {
      const btn = $('about-copy-bib');
      const text = $('about-bibtex')?.textContent || '';
      try {
        await navigator.clipboard.writeText(text);
        btn.textContent = 'Copied';
        setTimeout(() => { btn.textContent = 'Copy BibTeX'; }, 1600);
      } catch {
        btn.textContent = 'Select & copy';
        setTimeout(() => { btn.textContent = 'Copy BibTeX'; }, 1600);
      }
    };
  }

  window.addEventListener('keydown', (e) => {
    if (e.defaultPrevented || $('hit-picker').open) return;
    if (e.key === 'Escape' && $('about-modal') && !$('about-modal').classList.contains('hidden')) { closeAbout(); return; }
    if (e.key === 'Escape' && !$('viewer').classList.contains('hidden')) { closeViewer(); return; }
    if (e.key === 'Escape' && ego.open) { closeEgo(); return; }
    if (e.key === 'Escape' && e.target !== sIn && !S.phyloOpen && !document.body.classList.contains('drawer-closed')) { toggleDrawer(); return; }
    if (e.key === 'Escape' && e.target !== sIn && inspection.escape()) return;
    if (e.target.tagName === 'INPUT' && e.target.type !== 'range') return;
    if (e.key === '1') setView(0);
    else if (e.key === '2') setView(3);
    else if (e.key === 'f' || e.key === 'F') toggleDrawer();
    else if (e.key === 't' || e.key === 'T') toggleTheme();
    else if (e.key === 's' || e.key === 'S') { mol.spin = !mol.spin; }
    else if (e.key === '/') {
      e.preventDefault();
      const input = S.phyloOpen ? $('phylo-search') : sIn;
      input.focus(); input.select();
    }
    else if (e.key === 'Escape') {
      if (S.phyloOpen) setView(0);
      else if (!S.sel && S.spot >= 0) spotlightContinent(-1);
      else clearSelection();
    }
  });

  // ---------------------------------------------------------------- phylogeny workspace
  const PHYLO_FEEDS = [
    ['largest', 'All Families', 'Full-length structural families (≥2 well-folded proteins, TM ≥ 0.55) covering 549k proteins. Search any of all 2.03M proteins above for a live MSA & tree.'],
    ['dark', 'Dark / Unannotated', 'Structural families with no Pfam, PGAP, or UniProt domain annotation — uncharacterized folds across the tree of life.'],
    ['fusions', 'Fusion Hubs', 'Multi-domain proteins whose separate domains match two or more distinct structural families (domain fusions & architecture bridges).'],
  ];
  const PHYLO_FEED_API_KIND = { dark: 'novel' };
  const phyloFeedApiKind = (kind) => PHYLO_FEED_API_KIND[kind] || kind;
  const PHYLO_EXAMPLES = [
    ['U2UMQ6', 'AsCas12a', 'AsCas12a (U2UMQ6) — domain-level tree & MSA linking Cas12a, Cas12f, TnpB (IS605 OrfB / IS891), and RuvC resolvases', 'deep'],
    ['D3BGR4', 'Class II Fusogens (HAP2)', 'Class II fusogens (D3BGR4) — pan-kingdom tree uniting eukaryotic HAP2 gamete fusogens, Phlebovirus G2 / EFF-1 fusogens, and archaeal Bathyarchaeota Fusexin', 'auto'],
    ['A0A1F7XB69', 'Ribosomal uS13', 'Small ribosomal subunit protein uS13 (A0A1F7XB69) — universal Bacteria + Archaea + Eukaryota LUCA family #464', 'auto'],
    ['A0A3D4F8Q1', 'Protein kinase', 'Protein kinase (A0A3D4F8Q1) — 545-member family with Structure + Seq ML tree & conservation logo', 'auto'],
  ];
  const TREE_METHOD_DESCRIPTIONS = {
    joint_ml: 'Maximum-likelihood tree using both 3D structure and amino-acid sequence — best balance of deep fold and fine divergence.',
    struct_ml: 'Maximum-likelihood tree from 3D structural states alone (ignores sequence; ideal below 15% sequence identity).',
  };
  const DISTANCE_TREE_BUILDERS = new Map([
    ['bionj', 'BioNJ'],
    ['bme', 'Balanced Minimum Evolution (BME)'],
    ['nj', 'Neighbor-Joining (NJ)'],
  ]);
  const TREE_SOURCES = [['joint_ml', 'Structure + Seq ML'], ['struct_ml', 'Structure ML'], ['struct_dist', '3D Distance']];
  const phylo = {
    kind: 'largest', items: [], query: '', total: 0, next: 0, listRequest: null, familyRequest: null,
    family: null, context: null, started: false, treeMode: 'phylogram', resizeCharts: null, feedActive: true,
  };
  const phyloNumber = (v, digits = 2) => Number.isFinite(v) ? v.toFixed(digits) : '—';
  const phyloBadges = (values) => [...new Set(values.filter(Boolean))].map((v) =>
    `<span class="phylo-badge">${esc(v)}</span>`).join('');
  function renderPhyloBridge(p) {
    const info = p.phylo;
    if (!info) return '';
    const placed = info.family_id != null || info.architecture?.length;
    const nearest = info.nearest_family;
    const domain = info.architecture?.find((d) => String(d.family_id) === String(info.family_id)) ?? info.architecture?.[0];
    const familyName = info.family_name || domain?.family_name;
    let description = placed
      ? `<strong>${esc(familyName || 'Placed structural domains')}</strong>${info.n_members != null ? ` · ${fmt(info.n_members)} members` : ''}`
      : nearest ? `Structural singleton · closest family: <strong>${esc(nearest.family_name)}</strong> (TM ${phyloNumber(nearest.tm_q)})`
        : esc(info.status_label || 'Structural singleton');
    if (Number.isInteger(info.n_homologs) && (info.family_id == null || info.n_members < 8)) {
      description = `${fmt(info.n_homologs)} 3D structural homolog${info.n_homologs === 1 ? '' : 's'}`;
      if (info.family_id != null && info.n_members != null) {
        const label = familyName ? familyName.replace(/ (?:core )?family$/i, '') + ' core family' : 'Core family';
        const attached = info.n_attached != null ? ` + ${fmt(info.n_attached)} attached` : '';
        description += ` · <strong>${esc(label)}</strong> (${fmt(info.n_members)} core${attached})`;
      }
    }
    return `<section class="phylo-bridge">
      <h3>Phylogeny &amp; Family</h3>
      <div>${description}</div>
      <div class="phylo-badges">${phyloBadges([
        domain?.p_start != null ? `aa ${fmt(domain.p_start)}–${fmt(domain.p_end)} · TM ${phyloNumber(domain.tm_core)}` : null,
        ...(info.badges || []),
      ])}</div>
      <button id="btn-phylo" class="btn phylo-primary">View Phylogeny &amp; MSA →</button>
    </section>`;
  }
  function phyloMessage(message) {
    phylo.resizeCharts = null;
    hideTip();
    $('phylo-main').innerHTML = `<div class="phylo-empty" role="status">${esc(message)}</div>`;
  }
  async function phyloFetch(path, signal) {
    const r = await fetch('/api/phylo/' + path, { signal });
    if (!r.ok) throw new Error(r.status);
    return r.json();
  }
  function renderPhyloExamples() {
    const box = $('phylo-examples');
    if (!box || box.childElementCount) return;
    box.innerHTML = `<span class="tiny muted">Try:</span>` + PHYLO_EXAMPLES.map(([acc, label, tip, mode]) =>
      `<button type="button" class="phylo-example-pill" data-example-acc="${acc}" data-example-mode="${mode || 'auto'}" title="${esc(tip)}">${esc(label)}</button>`
    ).join('');
    box.onclick = (e) => {
      const btn = e.target.closest('[data-example-acc]');
      if (btn) openProteinPhylo(btn.dataset.exampleAcc, null, btn.dataset.exampleMode === 'deep' ? 'deep' : null);
    };
  }
  function initPhyloWorkspace() {
    if (!S.stats) { if (!phylo.familyRequest) phyloMessage('Loading phylogeny data…'); return; }
    const stats = S.stats.phylo_stats;
    $('phylo-stats').textContent = stats
      ? 'Live MSAs & trees for all 2.03M proteins'
      : 'Phylogeny data unavailable';
    $('phylo-stats').title = stats
      ? `${fmt(stats.n_placed_total)} proteins in ${fmt(stats.n_families)} strict full-length families; live 3D MSAs, structural distance trees, and Shared Domains on demand for all ${fmt(S.stats.n_proteins)} proteins.`
      : '';
    renderPhyloExamples();
    renderPhyloFeeds();
    $('phylo-search').disabled = !S.stats.phylo_available;
    if (!S.stats.phylo_available) {
      phyloMessage('Phylogeny and alignment data are currently unavailable.');
      return;
    }
    if (!phylo.started) {
      phylo.started = true;
      if (!phylo.familyRequest) phyloMessage('Loading discovery families…');
      loadPhyloList();
    }
  }
  function renderPhyloFeeds() {
    const counts = S.stats?.phylo_stats?.discovery_counts || {};
    $('phylo-feeds').innerHTML = PHYLO_FEEDS.map(([kind, label, title]) => {
      const apiKind = phyloFeedApiKind(kind);
      const count = counts[kind] ?? counts[apiKind] ?? (kind === 'largest' ? S.stats?.phylo_stats?.n_families : null);
      return `<button class="phylo-chip" data-kind="${kind}" title="${esc(title)}"
        aria-pressed="${phylo.feedActive && !phylo.query && kind === phylo.kind}" ${S.stats?.phylo_available ? '' : 'disabled'}>
        <span class="phylo-chip-label">${esc(label)}</span><span class="mono">${fmt(count)}</span>
      </button>`;
    }).join('');
    const desc = $('phylo-feed-desc');
    if (desc) {
      const cur = PHYLO_FEEDS.find(([kind]) => kind === phylo.kind);
      desc.textContent = (!phylo.query && cur) ? cur[2] : '';
    }
  }
  function phyloComposition(counts = {}, detailed = false, human = 0) {
    const entries = DOMAINS.map(([name, color], key) => [name, color, Number(counts?.[name] ?? counts?.[key] ?? 0)]);
    const present = entries.filter(([, , n]) => n > 0);
    const legend = entries.filter(([, , n], i) => (i >= 1 && i <= 3) || n > 0);
    const labels = present.map(([name, , n]) => `${name} ${fmt(n)}`).join(' · ');
    return `<div class="phylo-composition" title="${esc(labels)}">
      ${present.length ? `<div class="domain-bar" role="img" aria-label="${esc(labels)}">${present.map(([, color, n]) =>
        `<span style="flex:${n};background:${color}"></span>`).join('')}</div>` : ''}
      ${detailed ? `<div class="phylo-domain-key">${legend.map(([name, color, n]) =>
        `<span><i class="cont-dot" style="background:${color}"></i>${name} <b>${fmt(n)}</b></span>`).join('')}
        <span><i class="cont-dot phylo-human"></i>Human <b>${fmt(human)}</b></span></div>` : ''}
    </div>`;
  }
  function syncPhyloCards() {
    const cards = [...$('phylo-families').querySelectorAll('.phylo-family-card')];
    const current = cards.find((card) => card.dataset.family === String(phylo.family?.family_id));
    const liveId = 'nb:' + phylo.context?.protein?.uniprot;
    const active = current ?? (['neighborhood_3d', 'deep_3d'].includes(phylo.family?.source)
      ? cards.find((card) => card.dataset.family === liveId)
        ?? cards.find((card) => card.dataset.family === String(phylo.context?.summary?.family_id))
      : null);
    for (const card of cards) card.setAttribute('aria-pressed', card === active);
  }
  let phyloSearchTimer = null;
  let phyloSelectFirst = false;
  function selectFirstPhyloResult(query) {
    if (phylo.items.length) selectPhyloCard(phylo.items[0].family_id);
    else if (/^[A-Z0-9]{6,10}$/i.test(query) && /\d/.test(query)) openProteinPhylo(query);
  }
  async function loadPhyloList(append = false) {
    clearTimeout(phyloSearchTimer);
    phyloSearchTimer = null;
    phylo.listRequest?.abort();
    const request = new AbortController();
    phylo.listRequest = request;
    const status = $('phylo-results-meta'), more = $('phylo-more');
    const query = phylo.query, offset = append ? phylo.next : 0;
    more.classList.add('hidden');
    if (!append) $('phylo-families').replaceChildren();
    status.textContent = query ? 'Searching trees…' : 'Loading families…';
    try {
      const path = query ? `search?q=${encodeURIComponent(query)}` : `discoveries?kind=${phyloFeedApiKind(phylo.kind)}&offset=${offset}`;
      const result = await phyloFetch(path, request.signal);
      if (request.signal.aborted) return;
      const items = query ? result : result.items;
      phylo.items = append ? [...phylo.items, ...items] : items;
      phylo.total = query ? items.length : result.total;
      phylo.next = offset + items.length;
      const resultType = query && items.some((item) => String(item.family_id).startsWith('nb:')) ? 'trees' : 'families';
      status.textContent = phylo.total ? `${fmt(phylo.total)}${query ? ' matching' : ''} ${resultType}`
        : `No matching ${query ? 'trees' : 'families'}`;
      more.classList.toggle('hidden', Boolean(query) || !items.length || phylo.next >= phylo.total);
      const cards = items.map((item) => `<button class="phylo-family-card" data-family="${esc(item.family_id)}" aria-pressed="false">
        <strong>${esc(item.display_name)}</strong><span class="phylo-card-count mono">${fmt(item.n_members)} ${String(item.family_id).startsWith('nb:') ? 'homologs' : 'members'}</span>
        ${phyloComposition(item.superkingdom_counts)}
        <span class="phylo-card-note" title="${esc(item.note || item.rep_title || '')}">${esc(item.note || item.badges?.[0] || item.rep_title || '')}</span>
      </button>`).join('');
      if (append) $('phylo-families').insertAdjacentHTML('beforeend', cards);
      else $('phylo-families').innerHTML = cards;
      syncPhyloCards();
      if (items.length && !query && (S.phyloOpen || (!$('family-extra').hidden && $('family-extra').dataset.kind === 'browse')) && !phylo.family && !phylo.familyRequest && !phylo.context) loadPhyloFamily(items[0].family_id);
      if (!items.length && !phylo.family && !phylo.familyRequest && !phylo.context) phyloMessage('Choose a discovery feed or search for a family.');
      if (phyloSelectFirst) selectFirstPhyloResult(query);
    } catch {
      if (request.signal.aborted) return;
      status.textContent = 'Families could not be loaded.';
      more.classList.remove('hidden');
      if (!phylo.family && !phylo.familyRequest && !phylo.context) phyloMessage('Families could not be loaded. Try a discovery feed or search again.');
    } finally {
      if (phylo.listRequest === request) {
        phylo.listRequest = null;
        phyloSelectFirst = false;
        more.textContent = (phylo.next > offset && phylo.next < phylo.total) ? 'Load more families' : 'Retry';
      }
    }
  }
  $('phylo-search').oninput = (e) => {
    clearTimeout(phyloSearchTimer);
    phylo.listRequest?.abort();
    phyloSelectFirst = false;
    phylo.query = e.target.value.trim();
    phylo.next = 0;
    phylo.items = [];
    $('phylo-families').replaceChildren();
    $('phylo-more').classList.add('hidden');
    $('phylo-results-meta').textContent = phylo.query ? 'Searching trees…' : 'Loading families…';
    renderPhyloFeeds();
    phyloSearchTimer = setTimeout(loadPhyloList, 190);
  };
  $('phylo-search').onkeydown = (e) => {
    if (e.key === 'Escape') { e.target.blur(); return; }
    if (e.key !== 'Enter') return;
    e.preventDefault();
    const q = e.target.value.trim();
    if (phyloSearchTimer !== null || phylo.listRequest) {
      phyloSelectFirst = Boolean(q);
      if (phyloSearchTimer !== null) loadPhyloList();
    } else {
      selectFirstPhyloResult(q);
    }
  };
  $('phylo-feeds').onclick = (e) => {
    const chip = e.target.closest('[data-kind]');
    if (!chip) return;
    phyloSelectFirst = false;
    phylo.kind = chip.dataset.kind;
    phylo.feedActive = true;
    phylo.query = $('phylo-search').value = '';
    phylo.next = 0;
    renderPhyloFeeds();
    loadPhyloList();
  };
  $('phylo-families').onclick = (e) => {
    const card = e.target.closest('[data-family]');
    if (card) selectPhyloCard(card.dataset.family);
  };
  $('phylo-more').onclick = () => loadPhyloList(phylo.next > 0 && !phylo.query);
  $('phylo-theme').onclick = toggleTheme;

  function setPhyloMapChip(protein) {
    const head = $('phylo-sidebar')?.querySelector('.phylo-sidebar-head');
    if (!head) return;
    head.querySelector('.phylo-active-chip')?.remove();
    if (!protein) return;
    const chip = document.createElement('div');
    chip.className = 'phylo-active-chip';
    const name = protein.title?.match(/\bCas\d+[a-z0-9]*\b/i)?.[0] || protein.gene || protein.title;
    chip.textContent = `Opened from Fold Map: ${protein.uniprot}${name ? ' · ' + name : ''}`;
    head.insertBefore(chip, $('phylo-search'));
  }

  // Reuse the existing domain, family and discovery panels in place. Keep the
  // current neighborhood and scroll position mounted above them throughout.
  function showFamilyAnalysis(kind, protein, neighborhood, domains, querySite, compareDomain) {
    const panel = $('phylo-workspace');
    phylo.familyRequest?.abort();
    phylo.familyRequest = null;
    hideTip();
    if (!kind) {
      panel.classList.add('hidden');
      $('viewer').before(panel);
      // An interrupted load or another protein's analysis must not be shown
      // in place of the discovery list when it is opened again.
      phylo.family = phylo.context = null;
      setPhyloMapChip(null);
      syncPhyloCards();
      phyloMessage('Choose a family to explore its tree and alignment.');
      return;
    }
    $('family-extra').append(panel);
    panel.classList.remove('hidden');
    if (kind === 'browse') {
      initPhyloWorkspace();
      return;
    }
    const context = { protein, summary: protein.phylo || {}, neighborhood };
    const id = encodeURIComponent(protein.uniprot);
    if (kind === 'deep' && domains?.query_uniprot === protein.uniprot) {
      phylo.family = domains;
      phylo.context = {...context, querySite, compareDomain};
      renderPhyloFamily();
    } else if (kind === 'deep') {
      loadPhyloSelection('deep/' + id, false, context);
    } else if (context.summary.family_id != null) {
      loadPhyloFamily(context.summary.family_id, context, protein.dom_id);
    } else if (neighborhood) {
      phylo.family = neighborhood;
      phylo.context = context;
      renderPhyloFamily();
    } else {
      loadPhyloSelection('protein/' + id, true);
    }
  }

  function openProteinPhylo(query, fromMap = null, preferMode = null) {
    if (S.inspectionPage !== 'family') setView(3, true);
    phylo.feedActive = false;
    renderPhyloFeeds();
    setPhyloMapChip(fromMap);
    loadPhyloSelection(`protein/${encodeURIComponent(query)}`, true, null, preferMode);
  }
  function selectPhyloCard(fid) {
    phylo.feedActive = true;
    renderPhyloFeeds();
    setPhyloMapChip(null);
    const key = String(fid);
    if (key.startsWith('nb:') || key.startsWith('deep:')) {
      const acc = key.slice(key.indexOf(':') + 1);
      loadPhyloSelection(`protein/${encodeURIComponent(acc)}`, true);
      return;
    }
    loadPhyloFamily(fid);
  }
  function loadPhyloFamily(fid, context = null, highlight = null) {
    const params = highlight == null ? '' : `?highlight=${encodeURIComponent(highlight)}`;
    loadPhyloSelection(`family/${encodeURIComponent(fid)}${params}`, false, context);
  }
  async function loadPhyloSelection(path, protein, context = null, preferMode = null) {
    phylo.familyRequest?.abort();
    const request = new AbortController();
    phylo.familyRequest = request;
    phyloMessage(path.startsWith('deep/') ? 'Looking for shared domains…' : protein ? (preferMode === 'deep' ? 'Computing deep Shared Domains MSA & trees…' : 'Finding structural families for this protein…') : 'Loading tree and alignment…');
    try {
      const deepPromise = (protein && preferMode === 'deep' && path.startsWith('protein/'))
        ? phyloFetch(`deep/${path.slice('protein/'.length)}`, request.signal).catch(() => null)
        : null;
      const response = await phyloFetch(path, request.signal);
      if (request.signal.aborted) return;
      if (protein) {
        const deepResp = deepPromise ? await deepPromise : null;
        if (request.signal.aborted) return;
        phylo.context = { protein: response.protein, summary: response.phylo,
          family: response.family, neighborhood: response.neighborhood, deep: deepResp };
        const bestHomolog = (response.family && (response.family.n_members >= 5 || !response.neighborhood))
          ? response.family : (response.neighborhood || response.family);
        phylo.family = (preferMode === 'deep' && deepResp) ? deepResp : bestHomolog;
      } else {
        phylo.context = context;
        phylo.family = response;
        if (context) context[response.source === 'deep_3d' ? 'deep' : 'family'] = response;
      }
      syncPhyloCards();
      renderPhyloFamily();
    } catch (e) {
      if (request.signal.aborted) return;
      phylo.family = phylo.context = null;
      syncPhyloCards();
      phyloMessage(path.startsWith('deep/') ? 'Shared domains are unavailable for this protein.' : e.message === '404' ? (protein ? 'Protein not found in the Atlas.' : 'Family not found.')
        : 'Phylogeny data could not be loaded. Try selecting a family again.');
    } finally {
      if (phylo.familyRequest === request) phylo.familyRequest = null;
    }
  }

  function phyloModeControls(context, active) {
    if (!context) return '';
    const { neighborhood, deep, family } = context;
    const homologMode = (family && (family.n_members >= 5 || !neighborhood)) ? 'family' : 'neighborhood';
    const homologData = context[homologMode];
    const homologActive = active !== 'deep';
    const button = (mode, label, f, isActive, tip) =>
      `<button type="button" data-phylo-mode="${mode}" aria-pressed="${isActive}" title="${esc(tip)}"
        class="${isActive ? 'active' : ''}">${label}${f ? ` (${fmt(f.n_members)})` : ''}</button>`;
    return `<div class="phylo-mode-bar">
      <div class="seg small phylo-seg" role="group" aria-label="Protein alignment mode">
        ${button(homologMode, 'Full-length', homologData, homologActive, 'Full-length structural homologs and ortholog family')}
        ${button('deep', 'Domain-level', deep, active === 'deep', 'Shared structural domains across different protein architectures')}
      </div><span class="phylo-mode-status" role="status"></span>
    </div>`;
  }
  async function selectPhyloMode(button, context) {
    phylo.familyRequest?.abort();
    const mode = button.dataset.phyloMode;
    const focusMode = () => $('phylo-main').querySelector(`[data-phylo-mode="${mode}"]`)?.focus({ preventScroll: true });
    if (context[mode]) {
      phylo.familyRequest = null;
      phylo.family = context[mode];
      syncPhyloCards();
      if (button.getAttribute('aria-pressed') !== 'true') {
        renderPhyloFamily();
        focusMode();
      } else $('phylo-main').querySelector('.phylo-mode-status').textContent = '';
      return;
    }
    const request = new AbortController();
    phylo.familyRequest = request;
    const deep = mode === 'deep';
    const status = $('phylo-main').querySelector('.phylo-mode-status');
    status.textContent = deep ? 'Finding shared 3D domains…' : 'Aligning 3D homologs…';
    try {
      const family = await phyloFetch(`${mode}/${encodeURIComponent(context.protein.uniprot)}`, request.signal);
      if (request.signal.aborted) return;
      if (!family) throw new Error('404');
      context[mode] = phylo.family = family;
      syncPhyloCards();
      renderPhyloFamily();
      focusMode();
    } catch (e) {
      if (request.signal.aborted) return;
      if (deep) status.textContent = 'Shared domains could not be loaded. Select Shared Domains to retry.';
      else status.textContent = e.message === '503'
        ? '3D neighborhood alignments are unavailable.' : 'Could not load the 3D alignment. Select 3D Homolog MSA to retry.';
    } finally {
      if (phylo.familyRequest === request) phylo.familyRequest = null;
    }
  }

  function renderPhyloArchitecture({ protein, summary }, active) {
    const domains = (summary.architecture || []).filter((d) => Number.isFinite(d.p_start) && d.p_end >= d.p_start)
      .sort((a, b) => a.p_start - b.p_start);
    if (!domains.length) return '';
    const length = Math.max(protein.L || 1, ...domains.map((d) => d.p_end));
    const lanes = [];
    const shapes = domains.map((d, i) => {
      let lane = lanes.findIndex((end) => end < d.p_start);
      if (lane < 0) lane = lanes.length;
      lanes[lane] = d.p_end;
      const x = ((d.p_start - 1) / length) * 100, width = ((d.p_end - d.p_start + 1) / length) * 100;
      const label = `${d.family_name} · aa ${fmt(d.p_start)}–${fmt(d.p_end)} · TM ${phyloNumber(d.tm_core)}`;
      return `<rect class="phylo-domain-block${String(active) === String(d.family_id) ? ' active' : ''}"
        x="${x}%" y="${lane * 23 + 3}" width="${width}%" height="18" rx="4"
        role="button" tabindex="0" aria-label="${esc(label)}" data-domain="${i}"><title>${esc(label)}</title></rect>`;
    });
    return { domains, html: `<section class="phylo-architecture">
      <h3>Domain architecture <span class="mono">${esc(protein.uniprot)}</span></h3>
      <svg width="100%" height="${lanes.length * 23}" role="group" aria-label="Placed structural domains">
        <line x1="0" x2="100%" y1="12" y2="12" class="phylo-axis"/>${shapes.join('')}
      </svg>
      <div class="phylo-architecture-scale mono"><span>1</span><span>${fmt(length)} aa</span></div>
      <div class="phylo-badges">${domains.map((d, i) =>
        `<button class="phylo-badge" data-domain="${i}" aria-pressed="${String(active) === String(d.family_id)}">
          <b>${esc(d.family_name)}</b> · ${fmt(d.p_start)}–${fmt(d.p_end)} aa · TM ${phyloNumber(d.tm_core)}</button>`).join('')}</div>
    </section>` };
  }
  // Draw runs in residue coordinates. A single bounding box would fill internal gaps.
  function residueBars(indices) {
    let path = '';
    for (let i = 0; i < indices.length; i++) {
      if (indices[i] < 0) continue;
      const start = i;
      while (indices[i + 1] >= 0) i++;
      path += `M${start} 0h${i + 1 - start}v1H${start}Z`;
    }
    return `<svg viewBox="0 0 ${indices.length} 1" preserveAspectRatio="none" aria-hidden="true"><path fill="currentColor" d="${path}"/></svg>`;
  }
  function renderDeepDomainMap(f) {
    const rows = (f.aligned_seqs || []).filter((r) => !r.is_query && r.blocks?.length);
    const qRow = (f.aligned_seqs || []).find((r) => r.is_query);
    const Lq = Math.max(1, qRow?.L || f.msa_tracks?.msa_width || 1);
    if (!rows.length) return '';
    const sorted = [...rows].sort((a, b) => (a.blocks[0].q_start - b.blocks[0].q_start) || (b.blocks.reduce((s, x) => s + x.n_aligned, 0) - a.blocks.reduce((s, x) => s + x.n_aligned, 0)));
    const roleLabel = { compact_domain: 'Shorter', larger_host: 'Larger', distant_homolog: 'Similar length' };
    const htmlRows = sorted.map((r) => {
      const blocks = r.blocks;
      const spanLo = blocks[0].q_start, spanHi = blocks[blocks.length - 1].q_end;
      const conn = blocks.length > 1
        ? `<span class="deep-map-conn" style="left:${((spanLo - 1) / Lq * 100).toFixed(2)}%;width:${((spanHi - spanLo + 1) / Lq * 100).toFixed(2)}%"></span>` : '';
      const segs = blocks.map((b) => {
        const left = ((b.q_start - 1) / Lq * 100).toFixed(2);
        const width = Math.max(1.2, ((b.q_end - b.q_start + 1) / Lq * 100)).toFixed(2);
        return `<span class="deep-map-seg role-${esc(r.role || 'compact_domain')}" style="left:${left}%;width:${width}%"></span>`;
      }).join('');
      const tmBest = r.role === 'compact_domain' ? r.tm_t : r.role === 'larger_host' ? r.tm_q : Math.max(r.tm_q ?? -Infinity, r.tm_t ?? -Infinity);
      const tmText = Number.isFinite(tmBest) ? `TM ${tmBest.toFixed(2)}` : 'Placement';
      const lenText = Number.isFinite(r.L) ? `${fmt(r.L)} aa` : '';
      const spans = blocks.map((b) => `${b.q_start}–${b.q_end}`).join(', ');
      const tip = `${r.uniprot} (${r.L} aa) · ${r.title || 'Uncharacterized'} · aligned on query aa ${spans} · TM q/t ${phyloNumber(r.tm_q)}/${phyloNumber(r.tm_t)} · click to superpose in 3D`;
      return `<button type="button" class="deep-map-row" data-deep-superpose="${esc(r.uniprot)}" title="${esc(tip)}">
        <span class="deep-map-id"><b class="mono">${esc(r.uniprot)}</b> <span class="muted">${esc((r.title || 'Uncharacterized').slice(0, 34))}</span></span>
        <span class="deep-map-track">${conn}${segs}</span>
        <span class="deep-map-meta mono"><span class="deep-role-tag role-${esc(r.role || 'compact_domain')}">${roleLabel[r.role] || 'Match'}</span> ${lenText ? `${lenText} · ` : ''}${tmText}</span>
      </button>`;
    }).join('');
    return `<section id="phylo-domains-sec" class="phylo-panel deep-map-card" aria-label="Shared domain coverage map">
      <div class="phylo-arch-head">
        <strong>Where ${fmt(rows.length)} structural relatives align on ${esc(f.query_uniprot || 'query')}</strong>
        <span class="deep-map-key">
          <span><i class="deep-map-dot role-compact_domain"></i>Shorter (&lt;75% length)</span>
          <span><i class="deep-map-dot role-larger_host"></i>Larger (&gt;135% length)</span>
          <span><i class="deep-map-dot role-distant_homolog"></i>Similar length</span>
        </span>
      </div>
      <div class="tiny muted deep-map-explainer">
        ${rows.length > 1 && rows.every(r => r.target_index?.length === Lq) ? '<button type="button" class="btn" id="deep-compare" aria-pressed="false">Compare regions</button>' : ''}
        <span id="deep-hint" role="status">Select a row to see its alignment in 3D. Thin lines join split blocks.</span>
      </div>
      <div class="deep-map-axis mono"><span>1 aa</span><span>${fmt(Math.round(Lq / 2))} aa</span><span>${fmt(Lq)} aa</span></div>
      <div class="deep-map-list">${htmlRows}</div>
    </section>`;
  }
  function compareRegions(f, button) {
    const toggle = $('deep-compare'), hint = $('deep-hint');
    const rows = [...$('phylo-domains-sec').querySelectorAll('[data-deep-superpose]')];
    const active = toggle.getAttribute('aria-pressed') === 'true';
    if (button === toggle) {
      toggle.setAttribute('aria-pressed', String(!active));
      toggle.textContent = active ? 'Compare regions' : 'Done';
      for (const row of rows) {
        if (active) { row.removeAttribute('aria-pressed'); row.title = row.dataset.tip; }
        else { row.setAttribute('aria-pressed', 'false'); row.dataset.tip = row.title; row.title = 'Select to compare regions'; }
      }
    } else {
      const selected = rows.filter(row => row.getAttribute('aria-pressed') === 'true');
      if (selected.length === 2 && !selected.includes(button)) selected.forEach(row => row.setAttribute('aria-pressed', 'false'));
      button.setAttribute('aria-pressed', String(!selected.includes(button)));
    }
    for (const row of rows) row.querySelector('.deep-map-track svg:not(.exact-coverage)')?.remove();
    if (toggle.getAttribute('aria-pressed') === 'false') {
      hint.textContent = hint.dataset.original || 'Select a row to see its alignment in 3D. Thin lines join split blocks.';
      return;
    }
    const chosen = rows.filter(row => row.getAttribute('aria-pressed') === 'true');
    if (chosen.length < 2) {
      hint.textContent = chosen.length ? 'Select a second match.' : 'Select two matches to compare on the query.';
      return;
    }
    const [a, b] = chosen.map(row => f.aligned_seqs.find(r => r.uniprot === row.dataset.deepSuperpose).target_index);
    const shared = a.map((j, i) => b[i] >= 0 ? j : -1);
    const count = map => map.filter(j => j >= 0).length;
    const n = count(shared), shorter = Math.min(count(a), count(b));
    hint.textContent = `${n} of ${shorter} query residues shared (${(100 * n / shorter).toFixed(1)}% of the smaller match).`;
    for (const row of chosen) row.querySelector('.deep-map-track').insertAdjacentHTML('beforeend', residueBars(shared));
  }
  function renderDeepProvenance({ caveat, retrieval }) {
    const badges = [];
    if (retrieval?.incoming_available === false || retrieval?.outgoing_available === false) {
      const available = [
        retrieval.outgoing_available && 'Outgoing',
        retrieval.incoming_available && 'Incoming',
        retrieval.placements_available && 'placements',
      ].filter(Boolean).join(' + ');
      const missing = retrieval.incoming_available === false && retrieval.outgoing_available === false
        ? 'edge indexes' : retrieval.incoming_available === false ? 'reverse index' : 'outgoing index';
      badges.push(available ? `${available} only (${missing} unavailable)` : `${missing} unavailable`);
    }
    if (retrieval?.truncated) badges.push('Compute-budgeted preview');
    return `<div class="phylo-deep-provenance">
      ${caveat ? `<p class="phylo-caveat">${esc(caveat)}</p>` : ''}
      ${phyloBadges(badges)}
    </div>`;
  }
  function renderPhyloFamily() {
    const f = phylo.family, ctx = phylo.context, main = $('phylo-main');
    const neighborhood = f?.source === 'neighborhood_3d';
    const deep = f?.source === 'deep_3d';
    const deepEmpty = deep && (f.aligned_seqs?.length ?? 0) <= 1;
    const modes = phyloModeControls(ctx, f && (deep ? 'deep' : neighborhood ? 'neighborhood' : 'family'));
    main.onclick = (e) => {
      const button = e.target.closest('[data-phylo-mode]');
      if (button && ctx) selectPhyloMode(button, ctx);
      const row = e.target.closest('[data-deep-superpose]');
      if (e.target.id === 'deep-compare' || (row && $('deep-compare')?.getAttribute('aria-pressed') === 'true')) {
        compareRegions(f, row || e.target);
        return;
      }
      if (row && f?.query_uniprot) {
        const acc = row.dataset.deepSuperpose;
        if (ctx?.compareDomain) ctx.compareDomain(acc);
        else openSuperpose(f.query_uniprot, acc, f.aligned_seqs.find(r => r.uniprot === acc));
        return;
      }
      const jump = e.target.closest('[data-phylo-jump]');
      if (jump) {
        const section = $(jump.dataset.phyloJump);
        if (section.tagName === 'DETAILS') {
          section.open = true;
          const members = $('phylo-members');
          if (!members.childElementCount) renderPhyloMembers(f, members, f.members);
        }
        main.scrollTo({
          top: main.scrollTop + section.getBoundingClientRect().top - main.getBoundingClientRect().top,
          behavior: REDUCED ? 'auto' : 'smooth',
        });
      }
    };
    if (!f) {
      if (!ctx) {
        phyloMessage('Choose a family to explore its tree and alignment.');
        return;
      }
      phylo.resizeCharts = null;
      main.innerHTML = `<header class="phylo-hero">${modes}<h1>${esc(ctx.protein.uniprot)}</h1>
        <p class="phylo-mode-status">${esc(ctx.summary.status_label || 'No structural family match is available.')}</p></header>`;
      return;
    }
    const nearest = !neighborhood && !deep && ctx?.summary.family_id == null ? ctx?.summary.nearest_family : null;
    const attached = f.attached_members || [];
    const architecture = ctx && renderPhyloArchitecture(ctx, f.family_id);
    const annotation = (db, hit) => hit ? [db, hit.acc || hit, hit.name].filter(Boolean).join(' · ') : null;
    const annotations = [annotation('Pfam', f.pfam39), annotation('PGAP', f.pgap13)].filter(Boolean);
    if (/novel|dark/i.test(`${f.novelty_tier} ${f.display_name}`)) annotations.push('Novel dark-proteome family');
    const heroTitle = deep && ctx?.protein?.title
      ? `${ctx.protein.title} (${ctx.protein.uniprot})`
      : f.display_name;
    const deepSubtitle = deep
      ? '<p class="phylo-source-note">Cross-architecture shared domains &amp; remote structural relatives across AFDB-2M (evolutionary direction unresolved).</p>'
      : '';
    const exportUrl = `/api/phylo/family/${encodeURIComponent(String(f.family_id))}/export`;
    const exportScope = deep || neighborhood ? (f.query_uniprot || String(f.family_id)) : `Family #${f.family_id}`;
    let exportTitle = deep
      ? 'Download ZIP: region Newick tree(s), FASTA alignment, column conservation & pLDDT, and member scores'
      : neighborhood
        ? `Download ZIP: ${DISTANCE_TREE_BUILDERS.get(f.builder) || 'distance'} Newick tree, FASTA alignment, column conservation & pLDDT, and member scores`
        : f.has_alignment_export
          ? 'Download ZIP: Newick trees, Stockholm & FASTA alignment, full-resolution column conservation & pLDDT, and member scores'
          : 'Download ZIP: Newick trees, consensus profile, full-resolution column conservation & pLDDT, and member scores';
    const supports = deep ? (f.domain_trees || []).map((region) => region.branch_supports)
      : Object.values(f.branch_supports || {});
    const supportMethods = [...new Set(supports.map((support) => support?.method).filter(Boolean))];
    if (supportMethods.length) exportTitle += ` · ${supportMethods.join(', ')} branch supports`;
    main.innerHTML = `<header class="phylo-hero">
      <div class="phylo-hero-meta">
        <span class="phylo-badge mono">${deep ? 'Domain-level' : neighborhood ? 'Full-length homologs' : `Family #${esc(f.family_id)}`}</span>
        <span>${f.n_attached > 0 ? `${fmt(f.n_members)} core · ${fmt(f.n_attached)} attached` : `${fmt(f.n_members)} members`}</span>
      </div>
      <h1>${esc(heroTitle)}</h1>
      <div class="phylo-hero-toolbar">
        ${modes}
        ${deepEmpty ? '' : `<div class="phylo-toolbar-right">
          <nav class="phylo-jump" aria-label="Jump to section">
            <button type="button" data-phylo-jump="phylo-tree-sec">Tree</button>
            ${deep ? '<button type="button" data-phylo-jump="phylo-domains-sec">Domains</button>' : ''}
            <button type="button" data-phylo-jump="phylo-msa-sec">MSA &amp; Logo</button>
            <button type="button" data-phylo-jump="phylo-members-sec">Members</button>
          </nav>
          <a class="phylo-export-btn" href="${exportUrl}" download aria-label="${esc(`Export bundle (ZIP) for ${exportScope}`)}" title="${esc(exportTitle)}">Export bundle <span aria-hidden="true">↓</span></a>
        </div>`}
      </div>
      ${deepSubtitle}
      ${deepEmpty ? '<p class="phylo-empty deep-empty">' + esc(f.discovery_notes?.[0]?.detail || (f.retrieval?.truncated ? 'The search reached its compute limit.' : 'No shared domains met the alignment criteria.')) + '</p>' : ''}
      ${annotations.length || (f.badges || []).length ? `<div class="phylo-badges">${phyloBadges([...annotations, ...(f.badges || [])])}</div>` : ''}
      ${phyloComposition(f.superkingdom_counts, true, f.n_human)}
      ${nearest ? `<div class="phylo-context"><strong>${esc(ctx.protein.uniprot)} · ${esc(ctx.summary.status_label || 'Structural singleton')}.</strong>
        Showing its closest structural family match via <span class="mono">${esc(nearest.via_uniprot)}</span> · TM ${phyloNumber(nearest.tm_q)}.</div>` : ''}
      ${!deep ? (architecture?.html || '') : ''}
      ${f.discovery_notes?.length ? `<section class="phylo-notes">
        <h3>Evolutionary discoveries</h3><div>${f.discovery_notes.map((note) =>
          `<article><h4>${esc(note.title)}</h4><p>${esc(note.detail)}</p></article>`).join('')}</div></section>` : ''}
    </header>
    ${deepEmpty ? '' : `<section id="phylo-tree-sec" class="phylo-panel" aria-labelledby="phylo-tree-title">
      <div class="phylo-panel-head"><h2 id="phylo-tree-title">Phylogenetic tree</h2></div>
      <div id="phylo-tree-panel"></div>
    </section>
    ${deep ? renderDeepDomainMap(f) : ''}
    <section id="phylo-msa-sec" class="phylo-panel" aria-labelledby="phylo-msa-title">
      <div class="phylo-panel-head"><h2 id="phylo-msa-title">Structural MSA &amp; sequence logo</h2></div>
      <div id="phylo-msa-panel"></div>
    </section>
    <details id="phylo-members-sec" class="phylo-panel phylo-members"><summary>${deep ? 'Domain relatives and query' : neighborhood ? '3D homologs' : 'Core members'}
      <span class="mono">(${fmt(f.members.length)})</span></summary><div id="phylo-members"></div></details>`}
    ${attached.length ? `<details class="phylo-panel phylo-members"><summary>Attached &amp; multi-domain
      <span class="mono">(${fmt(f.n_attached ?? attached.length)})</span></summary><div id="phylo-attached"></div></details>` : ''}`;
    if (deep && ctx?.compareDomain && $('phylo-domains-sec')) {
      // The embedded entry point is Region overlap. Keep this task first.
      const section = $('phylo-domains-sec');
      main.prepend(section);
      const hint = $('deep-hint');
      hint.dataset.original = 'Select a hit for 3D. Bright segments mark aligned residues.';
      hint.textContent = hint.dataset.original;
      const query = f.aligned_seqs.find(row => row.is_query);
      const pos = ctx.querySite;
      for (const button of section.querySelectorAll('[data-deep-superpose]')) {
        const hit = f.aligned_seqs.find(row => row.uniprot === button.dataset.deepSuperpose);
        const track = button.querySelector('.deep-map-track');
        track.innerHTML = residueBars(hit.target_index);
        track.firstElementChild.classList.add('exact-coverage');
        if (pos == null) continue;
        const marker = document.createElement('i');
        marker.className = 'deep-pin';
        marker.style.left = (100 * (pos + .5) / query.seq.length) + '%';
        const target = hit.target_index[pos];
        marker.title = query.seq[pos] + (pos + 1) + ' · ' + (target < 0 ? 'gap' : hit.seq[pos] + (target + 1));
        button.title = marker.title + ' · ' + button.title;
        track.append(marker);
      }
    }
    main.scrollTop = 0;
    if (architecture) {
      const chooseDomain = (el) => {
        const d = architecture.domains[+el.dataset.domain];
        loadPhyloFamily(d.family_id, ctx, d.core_uniprot ?? ctx.protein.dom_id);
      };
      main.querySelectorAll('[data-domain]').forEach((el) => {
        el.onclick = () => chooseDomain(el);
        if (el.tagName.toLowerCase() === 'rect') el.onkeydown = (e) => {
          if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); chooseDomain(el); }
        };
      });
    }
    const tree = deepEmpty ? null : setupPhyloTree(f, ctx);
    const resizeMsa = deepEmpty ? null : setupPhyloMsa(f, deep ? [] : tree?.leafOrder);
    phylo.resizeCharts = () => { tree?.resize(); resizeMsa?.(); };
    for (const [id, rows] of [['phylo-members', f.members], ['phylo-attached', attached]]) {
      const container = $(id);
      if (!container) continue;
      container.parentElement.ontoggle = (e) => {
        if (e.currentTarget.open && !container.childElementCount) renderPhyloMembers(f, container, rows);
      };
    }
  }

  function leadWithQuery(tree, query, members) {
    // Rotate sibling clades without changing topology or branch lengths.
    let node = tree.nodes.find(n => !n.children.length && (members?.get(n.label)?.uniprot || n.label) === query);
    for (; node?.parent; node = node.parent) {
      const siblings = node.parent.children;
      siblings.splice(siblings.indexOf(node), 1);
      siblings.unshift(node);
    }
  }

  function parseNewick(source, sortChildren = true) {
    let i = 0, root = null, parent = null, expectNode = true;
    const nodes = [], endOfToken = /[(),:;\[\]\s]/;
    function skip() {
      while (i < source.length) {
        if (/\s/.test(source[i])) { i++; continue; }
        if (source[i] !== '[') break;
        let depth = 1;
        while (depth && ++i < source.length) {
          if (source[i] === '[') depth++;
          if (source[i] === ']') depth--;
        }
        if (depth) throw new Error('Unclosed Newick comment');
        i++;
      }
    }
    function label() {
      skip();
      let value = '';
      const quote = source[i];
      if (quote === "'" || quote === '"') {
        i++;
        while (i < source.length) {
          const ch = source[i++];
          if (ch !== quote) { value += ch; continue; }
          if (source[i] === quote) { value += quote; i++; continue; }
          return value;
        }
        throw new Error('Unclosed Newick label');
      }
      const start = i;
      while (i < source.length && !endOfToken.test(source[i])) i++;
      return source.slice(start, i);
    }
    function suffix(node) {
      node.label = label();
      skip();
      if (source[i] === ':') {
        i++;
        const value = label();
        node.length = Number(value);
        if (!value || !Number.isFinite(node.length)) throw new Error('Invalid Newick branch length');
      }
    }
    skip();
    while (i < source.length) {
      const ch = source[i];
      if (expectNode) {
        if (ch === ')' || ch === ',' || ch === ';') throw new Error('Missing Newick node');
        const node = { parent, children: [], label: '', length: null };
        nodes.push(node);
        if (parent) parent.children.push(node);
        else if (root) throw new Error('Multiple Newick roots');
        else root = node;
        if (ch === '(') { parent = node; i++; }
        else { suffix(node); expectNode = false; }
      } else if (ch === ',' && parent) {
        expectNode = true;
        i++;
      } else if (ch === ')' && parent) {
        i++;
        suffix(parent);
        parent = parent.parent;
      } else if (ch === ';' && !parent) {
        i++;
        break;
      } else throw new Error('Invalid Newick tree');
      skip();
    }
    skip();
    if (!root || parent || expectNode || i !== source.length) throw new Error('Incomplete Newick tree');
    for (let j = nodes.length - 1; j >= 0; j--) {
      const node = nodes[j];
      node.size = node.children.length ? node.children.reduce((sum, child) => sum + child.size, 0) : 1;
      node.height = node.children.reduce((max, child) => Math.max(max, child.height + 1), 0);
      if (sortChildren) node.children.sort((a, b) => b.size - a.size);
    }
    return { root, nodes };
  }

  function phyloMemberActions(member, representative, compact = false) {
    return `<button class="btn" data-action="structure" title="View 3D structure of ${esc(member.uniprot)}">${compact ? 'View 3D' : 'View 3D structure'}</button>
      ${representative && representative.uniprot !== member.uniprot
        ? `<button class="btn" data-action="superpose" title="Superpose vs. representative ${esc(representative.uniprot)}">${compact ? 'Superpose' : 'Superpose vs. representative'}</button>` : ''}
      <button class="btn" data-action="map" title="Locate ${esc(member.uniprot)} on Fold Map">${compact ? 'Map' : 'Locate on Fold Map'}</button>
      ${compact ? '' : '<button class="btn" data-action="protein">Open protein</button>'}`;
  }
  function runPhyloMemberAction(action, member, representative) {
    const { uniprot, dom_id } = member;
    hideTip();
    if (action === 'structure') openStructure(uniprot);
    else if (action === 'superpose') openSuperpose(uniprot, representative.uniprot);
    else if (action === 'map') selectOnFoldMap(dom_id ?? uniprot);
    else if (action === 'protein') { setView(0); selectProtein(dom_id ?? uniprot, false); }
  }
  function phyloRepresentative(f) {
    const rep = phylo.items.find((item) => String(item.family_id) === String(f.family_id))?.rep_uniprot;
    return (rep && f.members.find((m) => m.uniprot === rep)) || f.members[0];
  }
  function setupPhyloTree(f, context) {
    const panel = $('phylo-tree-panel');
    const neighborhood = f.source === 'neighborhood_3d', deep = f.source === 'deep_3d';
    const preferred = f.trees?.default_tree;
    const regions = new Map((f.domain_trees || []).map((region) => [region.id, region]));
    const sources = (deep
      ? (f.domain_trees || []).map((tree) => [tree.id, `Region ${tree.label} (${fmt(tree.n_members)})`, tree.newick])
      : TREE_SOURCES.map(([key, label]) => [key, label, f.trees?.[key]]))
      .filter(([, , newick]) => newick?.trim());
    if (!sources.length) {
      panel.innerHTML = deep
        ? '<p class="phylo-empty">The relatives cover separate query regions with too little shared overlap for a single tree. See the domain coverage map and MSA below.</p>'
        : '<p class="phylo-empty">No tree is available for this family.</p>';
      return;
    }
    const newickBySource = new Map(sources.map(([key, , newick]) => [key, newick]));
    let source = newickBySource.has(preferred) ? preferred : sources[0][0];
    const methodDescription = (key) => {
      if (deep) {
        const builder = DISTANCE_TREE_BUILDERS.get(regions.get(key)?.builder) || 'Distance';
        return `${builder} tree computed over the shared aligned structural core for this region.`;
      }
      if (key === 'struct_dist') {
        const builder = DISTANCE_TREE_BUILDERS.get(neighborhood ? f.builder : f.tree_builders?.[key]) || 'Distance';
        const scope = neighborhood ? ' across the closest homologs' : '';
        return `${builder} tree built from pairwise 3D structural distances${scope}.`;
      }
      return TREE_METHOD_DESCRIPTIONS[key] || '';
    };
    panel.innerHTML = `<div class="phylo-tree-controls">
      ${deep ? `<div class="deep-domain-trees" role="group" aria-label="Domain structural similarity trees">${sources.map(([key, name]) =>
        `<button type="button" class="phylo-badge" data-source="${esc(key)}" title="${esc(methodDescription(key))}">${esc(name)}</button>`).join('')}</div>`
        : sources.length > 1 ? `<div class="seg small phylo-seg" role="group" aria-label="Tree source">${sources.map(([key, name]) =>
          `<button data-source="${key}" title="${esc(methodDescription(key))}">${esc(name)}</button>`).join('')}</div>` : ''}
      <div class="seg small phylo-seg" role="group" aria-label="Branch layout">
        <button data-layout="phylogram" title="Phylogram: branch lengths reflect evolutionary / structural distance">Branch lengths</button><button data-layout="cladogram" title="Cladogram: equal-length tips showing branching order only">Topology only</button>
      </div>
      <input class="phylo-input" id="phylo-leaf-search" type="search" placeholder="Filter tree members…" aria-label="Highlight tree members">
      <span id="phylo-leaf-count" class="mono phylo-mode-status" role="status"></span>
    </div>
    <div id="phylo-tree-method-desc" class="phylo-tree-method-desc tiny muted" role="note"></div>
    <div id="phylo-tree-actions" class="hidden"></div>
    <div id="phylo-tree-scroll" tabindex="0" role="region" aria-label="${deep ? 'Scrollable domain similarity tree' : 'Scrollable phylogenetic tree'}"></div>
    <div id="phylo-tree-scale" class="phylo-tree-scale mono"></div>`;
    const scroll = $('phylo-tree-scroll'), actions = $('phylo-tree-actions'), search = $('phylo-leaf-search'), leafCount = $('phylo-leaf-count'), scale = $('phylo-tree-scale');
    const methodDesc = $('phylo-tree-method-desc');
    const representative = phyloRepresentative(f), memberByLabel = new Map(), cache = new Map();
    for (const m of f.members) {
      if (m.tree_label) memberByLabel.set(m.tree_label, m);
      if (!memberByLabel.has(m.uniprot)) memberByLabel.set(m.uniprot, m);
    }
    const highlighted = f.members.find((m) => f.highlight_dom_id != null && String(m.dom_id) === String(f.highlight_dom_id));
    const core = context?.summary.architecture?.find((d) => String(d.family_id) === String(f.family_id))?.core_uniprot;
    const highlight = neighborhood || deep ? f.query_uniprot || f.aligned_seqs?.find((row) => row.is_query)?.uniprot || highlighted?.uniprot
      : highlighted?.uniprot || core || context?.summary.nearest_family?.via_uniprot;
    const isHighlighted = (member) => Boolean(highlight && member.uniprot === highlight);
    let leaves = [], selected = null, lastWidth = 0, phylogram = true, treeHasLengths = true;
    function syncControls() {
      panel.querySelectorAll('button[data-source], button[data-layout]').forEach((b) => {
        const active = b.dataset.source === source || b.dataset.layout === (phylogram ? 'phylogram' : 'cladogram');
        b.classList.toggle('active', active);
        b.setAttribute('aria-pressed', active);
        b.disabled = !treeHasLengths && b.dataset.layout === 'phylogram';
      });
      if (methodDesc) methodDesc.textContent = methodDescription(source);
    }
    function showActions(member, focus = false) {
      selected = member;
      actions.classList.toggle('hidden', !member);
      actions.innerHTML = !member ? '' : `<div><b class="mono">${esc(member.uniprot)}</b> ${esc(member.title || '')}
        <em>${esc(member.organism || '')}</em></div><div class="phylo-actions">${phyloMemberActions(member, representative)}
        <button class="btn" data-action="close" aria-label="Close leaf actions">×</button></div>`;
      scroll.querySelectorAll('.phylo-leaf').forEach((b, i) =>
        b.setAttribute('aria-pressed', Boolean(member && leaves[i]?.member.uniprot === member.uniprot)));
      if (focus) actions.querySelector('button')?.focus({ preventScroll: true });
    }
    actions.onclick = (e) => {
      const action = e.target.closest('[data-action]')?.dataset.action;
      if (action === 'close') {
        const leaf = scroll.querySelector('.phylo-leaf[aria-pressed="true"]');
        showActions(null);
        leaf?.focus({ preventScroll: true });
      } else if (action && selected) runPhyloMemberAction(action, selected, representative);
    };
    function matchLeaves() {
      const term = search.value.trim().toLowerCase();
      let first = null, hits = 0;
      scroll.querySelectorAll('.phylo-leaf').forEach((b, i) => {
        const member = leaves[i].member;
        const match = Boolean(term && [member.uniprot, member.title, member.organism, member.superkingdom_name]
          .some((v) => v?.toLowerCase().includes(term)));
        b.classList.toggle('phylo-leaf-match', match);
        b.classList.toggle('phylo-leaf-highlight', Boolean(isHighlighted(member) && (!term || match)));
        b.classList.toggle('phylo-leaf-faint', Boolean(term && !match));
        if (match) {
          hits += 1;
          if (!first) first = b;
        }
      });
      if (leafCount) leafCount.textContent = term
        ? `${hits} / ${leaves.length} match${hits === 1 ? '' : 'es'}${hits ? '' : ' — no matching tips'}`
        : '';
      return first;
    }
    search.oninput = matchLeaves;
    search.onkeydown = (e) => {
      if (e.key === 'Enter') {
        const first = matchLeaves();
        first?.scrollIntoView({ block: 'nearest', inline: 'nearest' });
        first?.focus({ preventScroll: true });
      }
    };
    function drawTree(center = false) {
      const supportMeta = deep ? regions.get(source)?.branch_supports
        : f.branch_supports?.[source];
      let tree;
      try {
        if (!cache.has(source)) {
          const parsed = parseNewick(newickBySource.get(source), !neighborhood && !deep);
          if (neighborhood && highlight) leadWithQuery(parsed, highlight, memberByLabel);
          cache.set(source, parsed);
        }
        tree = cache.get(source);
      } catch {
        scroll.classList.remove('phylo-tree-fit');
        scroll.innerHTML = '<p class="phylo-empty">This tree could not be read. Try another tree source.</p>';
        scale.textContent = '';
        syncControls();
        return;
      }
      const width = lastWidth = Math.max(660, scroll.clientWidth);
      const branchWidth = Math.round(clamp(width * 0.36, 215, 490));
      const left = 16, labelX = left + branchWidth + 11, rowHeight = 22, top = 14;
      const { root, nodes } = tree;
      // A midpoint split has one marker. A midpoint on a terminal edge has none.
      const midpointChildren = deep && root.children.length === 2 ? root.children : [];
      const midpointSupport = midpointChildren.every((child) => child.children.length)
        ? midpointChildren.find((child) => child.label.trim()) : null;
      treeHasLengths = nodes.some((n) => n !== root && n.length);
      phylogram = phylo.treeMode === 'phylogram' && treeHasLengths;
      syncControls();
      let min = 0, max = 0;
      for (const node of nodes) {
        node.distance = node.parent ? node.parent.distance + (node.length ?? 0) : 0;
        min = Math.min(min, node.distance);
        max = Math.max(max, node.distance);
      }
      leaves = [];
      const stack = [root], ordered = [];
      while (stack.length) {
        const node = stack.pop();
        ordered.push(node);
        if (!node.children.length) {
          node.member = memberByLabel.get(node.label) || { uniprot: node.label };
          node.y = top + leaves.length * rowHeight;
          leaves.push(node);
        }
        for (let i = node.children.length - 1; i >= 0; i--) stack.push(node.children[i]);
      }
      scroll.classList.toggle('phylo-tree-fit', leaves.length <= 28);
      const span = phylogram ? max - min || 1 : root.height || 1;
      const coord = (n) => phylogram ? n.distance - min : root.height - n.height;
      const branches = [], guides = [], supports = [];
      for (let i = ordered.length - 1; i >= 0; i--) {
        const n = ordered[i];
        n.x = left + branchWidth * coord(n) / span;
        if (n.children.length) {
          const y0 = n.children[0].y, y1 = n.children.at(-1).y;
          n.y = (y0 + y1) / 2;
          branches.push(`M${n.x},${y0}V${y1}`, ...n.children.map((c) => `M${n.x},${c.y}H${c.x}`));
          if (n === root || (midpointChildren.includes(n) && n !== midpointSupport)) continue;
          if (supportMeta && n.label.trim()) {
            const raw = Number(n.label);
            const pct = supportMeta.newick_scale === 'fraction' ? raw * 100 : raw;
            if (Number.isFinite(raw) && pct >= 0 && pct <= 100) {
              const pctText = `${Number(pct.toFixed(2))}%`;
              const tier = pct >= 80 ? 'hi' : pct >= 50 ? 'mid' : 'lo';
              const tip = `${supportMeta.method}: ${pctText}` + (supportMeta.reps && supportMeta.block
                ? ` · ${fmt(supportMeta.reps)} ${supportMeta.circular ? 'circular ' : ''}block replicates · block length ${supportMeta.block}` : '');
              supports.push(`<circle cx="${n.x}" cy="${n.y}" r="2.8" class="phylo-support phylo-support-${tier}" role="img" aria-label="${esc(tip)}"><title>${esc(tip)}</title></circle>`);
            }
          } else if (!supportMeta && n.label) {
            supports.push(`<circle cx="${n.x}" cy="${n.y}" r="2.3" class="phylo-support"><title>Internal node ${esc(n.label)}</title></circle>`);
          }
        } else guides.push(`M${n.x},${n.y}H${labelX}`);
      }
      const rows = leaves.map(({ member: m, y }, i) => {
        const [, color] = DOMAINS[m.superkingdom] || DOMAINS.find(([name]) => name === m.superkingdom_name) || DOMAINS[0];
        const label = [m.uniprot, m.title, m.organism, m.is_outlier ? 'Outlier' : null].filter(Boolean).join(' · ');
        return `<foreignObject x="${labelX}" y="${y - rowHeight / 2}" width="${width - labelX - 4}" height="${rowHeight}">
          <button type="button" class="phylo-leaf${isHighlighted(m) ? ' phylo-leaf-highlight' : ''}" data-leaf="${i}"
            aria-label="${esc(label)}" aria-pressed="false">
            <i class="cont-dot${m.is_human ? ' phylo-human' : ''}" style="background:${color}"></i>
            <b class="mono">${esc(m.uniprot || 'Unnamed leaf')}</b>
            <span>${esc(m.title || '')}</span><em>${esc(m.organism || '')}</em>
            ${m.is_outlier ? '<small class="phylo-outlier">outlier</small>' : ''}
          </button></foreignObject>`;
      }).join('');
      const height = top * 2 + (leaves.length - 1) * rowHeight;
      scroll.innerHTML = `<svg width="${width}" height="${height}" aria-label="Rectangular tree of ${leaves.length} proteins">
        <path class="phylo-tree-guides" d="${guides.join('')}"/><path class="phylo-branches" d="${branches.join('')}"/>
        <path id="phylo-lineage" class="phylo-lineage"/>${supports.join('')}${rows}</svg>`;
      const lineage = $('phylo-lineage');
      function trace(node) {
        let d = node ? `M${labelX},${node.y}H${node.x}` : '';
        for (let n = node; n?.parent; n = n.parent) d += `H${n.parent.x}V${n.parent.y}`;
        lineage.setAttribute('d', d);
      }
      scroll.querySelectorAll('.phylo-leaf').forEach((b, i) => {
        const node = leaves[i], m = node.member;
        b.onpointerenter = (e) => {
          trace(node);
          setTipContent(`<b>${esc(m.uniprot)}${m.title ? ` · ${esc(m.title)}` : ''}</b>
            <br>${esc(m.organism || 'Organism unavailable')} · ${esc(m.superkingdom_name || 'Unknown domain')}
            ${m.L != null ? `<br>${fmt(m.L)} aa · pLDDT ${phyloNumber(m.plddt, 1)}` : ''}
            ${m.loo_anomaly != null ? ` · Leave-one-out score ${phyloNumber(m.loo_anomaly)}` : ''}`);
          positionTip(e.clientX, e.clientY);
        };
        b.onpointerleave = () => { trace(null); hideTip(); };
        b.onfocus = () => trace(node);
        b.onblur = () => trace(null);
        b.onclick = (e) => {
          hideTip();
          if (m.dom_id != null || memberByLabel.has(node.label)) showActions(m, e.detail === 0);
        };
      });
      if (phylogram) {
        const target = span / 4, order = 10 ** Math.floor(Math.log10(target));
        const unit = (target >= 5 * order ? 5 : target >= 2 * order ? 2 : 1) * order;
        scale.innerHTML = `<svg width="${branchWidth * unit / span + 2}" height="9" aria-hidden="true">
          <path class="phylo-axis" d="M1,1V7H${branchWidth * unit / span + 1}V1" fill="none"/></svg>
          ${Number(unit.toPrecision(2))} ${neighborhood || deep || source === 'struct_dist' ? 'structural distance' :
            source === 'joint_ml' ? 'substitutions per site (joint model)' : 'structural substitutions per site'} · ${fmt(leaves.length)} tips`;
      } else scale.textContent = `${fmt(leaves.length)} tips · Branching order`;
      if (highlight && !leaves.some((n) => isHighlighted(n.member))) scale.append(' · Selected protein is outside this tree.');
      if (supportMeta) {
        const detail = supportMeta.method + (supportMeta.reps && supportMeta.block
          ? ` · ${fmt(supportMeta.reps)} ${supportMeta.circular ? 'circular ' : ''}block replicates · block length ${supportMeta.block}` : '');
        scale.insertAdjacentHTML('beforeend', `<span class="phylo-support-legend" title="${esc(detail)}">
          <span>${esc(supportMeta.method)}:</span><span><i class="phylo-support-hi" aria-hidden="true"></i>≥80%</span><span><i class="phylo-support-mid" aria-hidden="true"></i>50–&lt;80%</span><span><i class="phylo-support-lo" aria-hidden="true"></i>&lt;50%</span></span>`);
      }
      if (selected) showActions(selected);
      matchLeaves();
      if (center) {
        const index = leaves.findIndex((n) => isHighlighted(n.member));
        scroll.scrollTop = index < 0 ? 0 : Math.max(0, leaves[index].y - scroll.clientHeight / 2);
      }
    }
    panel.querySelectorAll('button[data-source], button[data-layout]').forEach((b) => {
      b.onclick = () => {
        if (b.dataset.source) {
          source = b.dataset.source;
          showActions(null);
          drawTree(true);
        } else {
          phylo.treeMode = b.dataset.layout;
          drawTree();
        }
      };
    });
    drawTree(true);
    return {
      leafOrder: leaves.map(({ member }) => member.uniprot),
      resize: () => { if (Math.max(660, scroll.clientWidth) !== lastWidth) drawTree(); },
    };
  }

  function renderPhyloMembers(f, container, members) {
    const attached = container.id === 'phylo-attached';
    const representative = attached ? null : phyloRepresentative(f);
    const columns = [['title', 'Protein'], ['organism', 'Organism'], ...(attached
      ? [['p_start', 'Matched domain span'], ['tm_core', 'TM_core']]
      : [['L', 'Length'], ['plddt', 'pLDDT'], ['loo_anomaly', 'Outlier']])];
    let sort = 'title', direction = 1, ordered = [];
    const collate = new Intl.Collator('en', { numeric: true });
    container.innerHTML = `<div class="phylo-table-scroll"><table><thead><tr>${columns.map(([key, label]) =>
      `<th scope="col"><button data-sort="${key}">${label}<span aria-hidden="true"></span></button></th>`).join('')}
      <th scope="col">Actions</th></tr></thead><tbody></tbody></table></div>`;
    function drawRows() {
      const value = (m) => sort === 'title' ? m.title || m.uniprot : m[sort];
      ordered = [...members].sort((a, b) => {
        const x = value(a), y = value(b);
        if (x == null || y == null) return Number(x == null) - Number(y == null);
        return direction * (typeof x === 'number' && typeof y === 'number' ? x - y : collate.compare(x, y));
      });
      container.querySelectorAll('[data-sort]').forEach((btn) => {
        const active = btn.dataset.sort === sort;
        btn.parentElement.setAttribute('aria-sort', active ? (direction === 1 ? 'ascending' : 'descending') : 'none');
        btn.firstElementChild.textContent = active ? (direction === 1 ? ' ↑' : ' ↓') : '';
      });
      container.querySelector('tbody').innerHTML = ordered.map((m, i) =>
        `<tr data-row="${i}"${f.highlight_dom_id != null && String(m.dom_id) === String(f.highlight_dom_id) ? ' class="phylo-member-highlight"' : ''}>
          <td><b class="mono">${esc(m.uniprot)}</b> ${esc(m.title || '')}</td><td><em>${esc(m.organism || '—')}</em></td>
          ${attached ? `<td class="mono">${m.p_start != null && m.p_end != null ? `aa ${fmt(m.p_start)}–${fmt(m.p_end)}` : '—'}</td>
            <td class="mono">${phyloNumber(m.tm_core)}</td>` :
            `<td class="mono">${fmt(m.L)}</td><td class="mono">${phyloNumber(m.plddt, 1)}</td>
            <td class="mono">${phyloNumber(m.loo_anomaly)} ${m.is_outlier ? '<span class="phylo-outlier">outlier</span>' : ''}</td>`}
          <td><div class="phylo-actions">${phyloMemberActions(m, representative, true)}</div></td>
        </tr>`).join('');
    }
    container.onclick = (e) => {
      const key = e.target.closest('[data-sort]')?.dataset.sort;
      if (key) {
        direction = sort === key ? -direction : ['title', 'organism'].includes(key) ? 1 : -1;
        sort = key;
        drawRows();
      }
      const action = e.target.closest('[data-action]')?.dataset.action;
      if (action) runPhyloMemberAction(action, ordered[+e.target.closest('tr').dataset.row], representative);
    };
    drawRows();
  }

  const MAX_AA_BITS = Math.log2(20);
  const AA_CHEMISTRY = [
    ['AILMFWV', 'Hydrophobic'], ['STNQ', 'Polar'], ['KRH', 'Positive'],
    ['DE', 'Negative'], ['CY', 'Aromatic / special'], ['PG', 'Proline / glycine'],
  ];
  const AA_GROUP = new Map(AA_CHEMISTRY.flatMap(([letters], i) => [...letters].map((aa) => [aa, i])));
  const LOGO_COL_WIDTH = 16;
  function nearestColumn(items, pos, position) {
    if (!items.length) return -1;
    let a = 0, b = items.length - 1;
    while (a < b) {
      const mid = (a + b) >> 1;
      if (position(items[mid]) < pos) a = mid + 1;
      else b = mid;
    }
    return a > 0 && pos - position(items[a - 1]) < position(items[a]) - pos ? a - 1 : a;
  }
  function renderDeepMsaLabel(row, queryLength) {
    const roles = {
      query: 'Query',
      compact_domain: 'Shorter',
      larger_host: 'Larger',
      distant_homolog: 'Similar length',
    };
    const role = Object.hasOwn(roles, row.role) ? row.role : row.is_query ? 'query' : 'distant_homolog';
    const direction = { outgoing: 'out', incoming: 'in' }[row.direction] ?? row.direction ?? '—';
    const metrics = [
      `Role: ${row.role || role} · Retrieval: ${direction}`,
      `TM_q / TM_t: ${row.tm_q ?? '—'} / ${row.tm_t ?? '—'}`,
      `lrLDDT_q / lrLDDT_t: ${row.lrlddt_q ?? '—'} / ${row.lrlddt_t ?? '—'}`,
      `k / kh: ${row.k ?? '—'} / ${row.kh ?? '—'}`,
    ];
    const title = [row.uniprot, row.title, row.organism, ...metrics].filter(Boolean).join('\n');
    const tm = (value) => phyloNumber(value).replace(/^0\./, '.');
    const segments = (row.blocks || []).map((block) => {
      const { q_start, q_end, t_start, t_end } = block;
      if (![q_start, q_end, t_start, t_end].every(Number.isInteger) ||
          q_start < 1 || q_end < q_start || q_end > queryLength ||
          t_start < 1 || t_end < t_start || (Number.isFinite(row.L) && t_end > row.L)) return '';
      const left = 100 * (q_start - 1) / queryLength;
      const width = 100 * (q_end - q_start + 1) / queryLength;
      const coordinates = `Query aa ${q_start}–${q_end} · Target aa ${t_start}–${t_end}`;
      return `<button type="button" class="deep-cov-seg" data-query-start="${q_start}"
        style="left:${left}%;width:${width}%" title="${esc([coordinates, ...metrics].join('\n'))}"
        aria-label="${esc(`${row.uniprot}: ${coordinates}. Go to query residue ${q_start}.`)}"></button>`;
    }).join('');
    return `<div class="phylo-seq-label deep-seq-label" data-role="${role}" title="${esc(title)}">
      <div class="deep-seq-meta"><b class="mono">${esc(row.uniprot)}</b>
        ${row.title ? `<span class="deep-seq-title">${esc(row.title)}</span>` : ''}
        <span class="deep-seq-length mono">${fmt(row.L)} aa</span></div>
      <div class="deep-cov-bar">${segments}</div>
      <div class="deep-seq-meta"><span class="deep-role">${roles[role]}</span>
        <span class="phylo-tm mono">TM q/t ${tm(row.tm_q)}/${tm(row.tm_t)}</span></div>
    </div>`;
  }
  function setupPhyloMsa(f, leafOrder = []) {
    const panel = $('phylo-msa-panel'), tracks = f.msa_tracks || {}, logo = f.logo;
    const deep = f.source === 'deep_3d', neighborhood = f.source === 'neighborhood_3d';
    // Older core exports use nats; live neighborhood entropy already uses bits.
    const entropyIsBits = (f.track_units?.aa_entropy ?? (neighborhood || deep ? 'bits' : 'nats')) === 'bits';
    const confidenceIsClippedPlddt = (f.track_units?.mean_conf ?? (neighborhood || deep ? 'clipped_plddt' : null)) === 'clipped_plddt';
    const positions = tracks.positions || [];
    const columns = (logo?.columns || []).filter((c) => Number.isFinite(c.pos)).sort((a, b) => a.pos - b.pos);
    const width = tracks.msa_width || positions.at(-1) || 1;
    const first = positions[0] === 0 ? 0 : 1;
    const last = Math.max(first + 1, first + width - 1, positions.at(-1) ?? 0);
    const profileLen = logo?.profile_len || columns.at(-1)?.pos || width;
    // Core profile positions can omit full-alignment columns. Prefer an exact
    // mapping when present and otherwise navigate to the same relative region.
    const approximate = positions.length && columns.length && profileLen !== width && columns.some((c) => c.msa_pos == null);
    const msaPos = (c) => c.msa_pos ?? (approximate ? first + (c.pos - 1) * (last - first) / Math.max(1, profileLen - 1) : c.pos);
    const order = new Map(leafOrder.map((acc, index) => [acc, index]));
    const sequences = [...(f.aligned_seqs || [])].sort((a, b) =>
      Number(Boolean(b.is_query)) - Number(Boolean(a.is_query)) ||
      (order.get(a.uniprot) ?? leafOrder.length) - (order.get(b.uniprot) ?? leafOrder.length));
    const query = sequences.find((row) => row.is_query);
    const querySeq = query?.seq, queryLength = query?.L || width;
    const consensus = sequences.length ? columns.map((c) => {
      const aas = c.aas || c.top_aas || [];
      return aas.reduce((best, aa) => aa[1] > (best?.[1] ?? 0) ? aa : best, null)?.[0];
    }) : [];
    const sequencePos = sequences.length ? columns.map((c) => Math.round(msaPos(c)) - first) : [];
    const logoWidth = columns.length * LOGO_COL_WIDTH;
    const markers = (tracks.invisible_sites || []).map((site) => typeof site === 'number'
      ? { pos: site } : { ...site, pos: site.pos ?? site.col, cc: site.cc ?? site.Cc }).filter((site) => Number.isFinite(site.pos));
    const losses = (tracks.core_loss_cols || []).map((site) => typeof site === 'number' ? site : site.pos ?? site.col)
      .filter(Number.isFinite);
    const ccMin = (tracks.cc || []).some((cc) => cc < 0) ? -1 : 0;
    panel.innerHTML = `<section class="phylo-profile">
      <div class="phylo-subhead"><h3>Alignment overview</h3><span class="mono">${fmt(width)} columns
        ${tracks.step > 1 ? `· sampled every ${fmt(tracks.step)} columns` : ''}</span></div>
      <div class="phylo-track-key">
        <span class="phylo-key-cc">3D conservation (C<sub>c</sub>)</span><span class="phylo-key-entropy">Sequence entropy</span>
        <span class="phylo-key-occ">Occupancy</span>
        ${markers.length ? '<span class="phylo-key-site">Sequence-invisible sites</span>' : ''}
        ${losses.length ? '<span class="phylo-key-loss">Core loss</span>' : ''}
      </div>
      ${positions.length ? `<svg id="phylo-profile-svg" width="100%" height="115" tabindex="0" role="group"
        aria-label="Alignment profile. Use arrow keys to inspect columns and Enter to show a column in the sequence logo."></svg>
      <div id="phylo-profile-readout" class="phylo-readout mono" aria-live="off"></div>` : '<p class="phylo-empty">No alignment tracks are available.</p>'}
      </section>
      <section class="phylo-logo-section">
        <div class="phylo-subhead"><h3>${neighborhood || deep ? 'Sequence logo' : 'Core sequence logo'}</h3>
          <span class="mono">${columns.length ? `${fmt(logo.profile_len || columns.length)} positions · 0–4.32 bits` : ''}</span></div>
        ${columns.length ? `<div class="phylo-logo-legend">
          <span class="phylo-heat-key"><i></i>3D conservation</span>
          ${AA_CHEMISTRY.map(([letters, name], i) => `<span class="phylo-aa-${i}" title="${letters}"><i></i>${name}</span>`).join('')}
        </div>
        <div id="phylo-logo-scroll" class="${sequences.length ? 'phylo-has-sequences' : ''}${deep ? ' deep-msa' : ''}" tabindex="0" role="region"
          aria-label="Sequence logo${sequences.length ? ' and aligned sequences' : ''}. Scroll horizontally or use arrow keys to inspect residues.">
          <div class="phylo-logo-content" style="--phylo-logo-width:${logoWidth}px">
            ${sequences.length ? '<div class="phylo-logo-gutter" aria-hidden="true"></div>' : ''}
            <div id="phylo-logo-track"><svg id="phylo-logo-svg" height="128" aria-hidden="true"></svg></div>
            ${sequences.length ? `<h4 class="phylo-aligned-heading">${deep ? `Query coverage <span class="mono">1–${fmt(queryLength)} aa</span>` : 'Aligned Sequences'}</h4>
              <div class="phylo-aligned-rows">
                <canvas id="phylo-aligned-canvas" aria-hidden="true"></canvas>
                ${sequences.map((row) => `<div class="phylo-seq-row${row.is_query ? ' phylo-seq-query' : ''}">
                  ${deep ? renderDeepMsaLabel(row, queryLength) : `<div class="phylo-seq-label mono" title="${esc([row.uniprot, row.title, row.organism, row.is_query ? 'Query' : null].filter(Boolean).join(' · '))}">
                    <b>${esc(row.uniprot)}</b><span class="phylo-tm">TM ${phyloNumber(row.tm_q)}</span>
                  </div>`}</div>`).join('')}
              </div>` : ''}
          </div>
        </div>
        <div id="phylo-logo-readout" class="phylo-readout mono" aria-live="off"></div>` : '<p class="phylo-empty">No sequence logo is available for this family.</p>'}
      </section>`;
    const profile = $('phylo-profile-svg'), logoScroll = $('phylo-logo-scroll'), logoSvg = $('phylo-logo-svg');
    const sequenceCanvas = $('phylo-aligned-canvas'), sequenceCtx = sequenceCanvas?.getContext('2d');
    const gutter = panel.querySelector('.phylo-logo-gutter');
    const profileReadout = $('phylo-profile-readout'), logoReadout = $('phylo-logo-readout');
    const overviewPrompt = columns.length
      ? `Select an alignment column to move the logo${approximate ? ' to the corresponding approximate region' : ''}.`
      : 'Hover or use arrow keys to inspect alignment columns.';
    const misalignedAxes = columns.some((c) => c.msa_pos != null && c.msa_pos !== c.pos);
    const logoPrompt = 'Hover or use arrow keys to inspect amino-acid frequencies.';
    const profileMove = (pos) => nearestColumn(positions, pos, (p) => p);
    let activeProfile = -1, logoIndex = -1, markedLogo = -1, chartWidth = 0, logoStart = -1, logoEnd = -1;
    let logoFrame = 0, logoTheme = S.light;
    let shownSite = null, crosshair = null, crossDot = null;
    const plot = { left: 32, right: 24, top: 10, bottom: 88 };
    const cx = (pos) => plot.left + (pos - first) / (last - first) * (chartWidth - plot.left - plot.right);
    const cy = (v, max = 1, min = 0) => plot.bottom - clamp((v - min) / (max - min), 0, 1) * (plot.bottom - plot.top);
    const percent = (v) => Number.isFinite(v) ? `${Math.round(100 * v)}%` : '—';
    function updateProfileReadout(idx, site = null) {
      if (!profile) return '';
      activeProfile = idx;
      shownSite = site;
      if (idx < 0) {
        crosshair?.setAttribute('visibility', 'hidden');
        crossDot?.setAttribute('visibility', 'hidden');
        profileReadout.textContent = overviewPrompt;
        return '';
      }
      const pos = site?.pos ?? positions[idx], conservation = site?.cc ?? tracks.cc?.[idx];
      const x = cx(pos);
      crosshair.setAttribute('d', `M${x},${plot.top}V${plot.bottom}`);
      crosshair.removeAttribute('visibility');
      crossDot.setAttribute('cx', x);
      const hasConservation = Number.isFinite(conservation);
      if (hasConservation) crossDot.setAttribute('cy', cy(conservation, 1, ccMin));
      crossDot.setAttribute('visibility', hasConservation ? 'visible' : 'hidden');
      const occupancy = site?.occ ?? tracks.occ?.[idx];
      const entropy = site?.aa_entropy ?? tracks.aa_entropy?.[idx];
      const entropyBits = Number.isFinite(entropy) ? entropy / (entropyIsBits ? 1 : Math.LN2) : null;
      const confidence = tracks.mean_conf?.[idx];
      // Legacy tracks average clamp((pLDDT - 50) / 30, 0, 1).
      const clippedMean = confidenceIsClippedPlddt ? confidence
        : Number.isFinite(confidence) && occupancy > 0 ? 50 + 30 * confidence : null;
      const label = `Col ${fmt(pos)} · 3D conservation ${phyloNumber(conservation)} · Sequence entropy ${phyloNumber(entropyBits)} bits · Occupancy ${percent(occupancy)} · Mean clipped pLDDT ${phyloNumber(clippedMean, 1)}`;
      profileReadout.textContent = (site ? 'Sequence-invisible site · ' : '') + label;
      return label;
    }
    function drawProfile() {
      if (!profile) return;
      const w = Math.max(200, profile.clientWidth);
      if (w === chartWidth) return;
      chartWidth = w;
      const tickCount = w > 500 ? 6 : 3;
      const axisCols = [...new Set(Array.from({ length: tickCount }, (_, i) =>
        Math.round(first + (last - first) * i / (tickCount - 1))))];
      const makePath = (arr, max, area, min = 0) => {
        let d = '', open = false;
        const baseline = cy(0, max, min);
        const close = () => { if (area && open) d += `V${baseline}Z`; open = false; };
        positions.forEach((pos, i) => {
          const v = arr?.[i], x = cx(pos);
          if (!Number.isFinite(v)) { close(); return; }
          const y = cy(v, max, min);
          d += open ? `L${x},${y}` : area ? `M${x},${baseline}V${y}` : `M${x},${y}`;
          open = true;
        });
        close();
        return d;
      };
      const grid = [ccMin, (1 + ccMin) / 2, 1].map((n) => {
        const y = cy(n, 1, ccMin);
        return `<line x1="${plot.left}" x2="${w - plot.right}" y1="${y}" y2="${y}" class="phylo-grid"/>
          <text x="${plot.left - 6}" y="${y + 3}" text-anchor="end">${n.toFixed(1)}</text>`;
      }).join('');
      profile.setAttribute('viewBox', `0 0 ${w} 115`);
      profile.innerHTML = `${grid}<text x="${w - 2}" y="13" text-anchor="end" class="phylo-profile-entropy-axis">4.32</text>
        <path d="${makePath(tracks.occ, 1, true)}" class="phylo-occ-area"/>
        <path d="${makePath(tracks.cc, 1, true, ccMin)}" class="phylo-cc-area"/>
        <path d="${makePath(tracks.cc, 1, false, ccMin)}" class="phylo-cc-line"/>
        <path d="${makePath(tracks.aa_entropy, entropyIsBits ? MAX_AA_BITS : Math.log(20), false)}" class="phylo-entropy-line"/>
        ${losses.map((pos) => `<path d="M${cx(pos)},${plot.bottom}v5" class="phylo-core-loss"/>`).join('')}
        ${markers.map((site, i) => {
          const y = cy(site.cc ?? tracks.cc?.[profileMove(site.pos)] ?? 1, 1, ccMin), x = cx(site.pos);
          return `<path data-site="${i}" class="phylo-site" d="M${x},${y - 3.5}l3.5,3.5 -3.5,3.5 -3.5,-3.5z"><title>Sequence-invisible site · column ${fmt(site.pos)}</title></path>`;
        }).join('')}
        <path class="phylo-crosshair" visibility="hidden"/><circle class="phylo-crossdot" r="3" visibility="hidden"/>
        ${axisCols.map((pos) => `<text x="${cx(pos)}" y="109" text-anchor="middle">${fmt(pos)}</text>`).join('')}`;
      crosshair = profile.querySelector('.phylo-crosshair');
      crossDot = profile.querySelector('.phylo-crossdot');
      updateProfileReadout(activeProfile, shownSite);
    }
    function showLogoColumn(idx, scroll = false) {
      if (!logoScroll || idx < 0) return;
      markedLogo = idx;
      updateLogoReadout(idx);
      if (scroll) logoScroll.scrollTo({ left: (idx + 0.5) * LOGO_COL_WIDTH - (logoScroll.clientWidth - (gutter?.offsetWidth || 0)) / 2,
        behavior: REDUCED ? 'auto' : 'smooth' });
      drawLogo(true);
    }
    function selectProfileColumn(idx, site) {
      if (idx >= 0) showLogoColumn(nearestColumn(columns, site?.pos ?? positions[idx], msaPos), true);
    }
    if (profile) {
      function hitProfile(e) {
        const { left, width: displayed } = profile.getBoundingClientRect();
        const fraction = clamp(((e.clientX - left) * chartWidth / displayed - plot.left) /
          (chartWidth - plot.left - plot.right), 0, 1);
        const marker = e.target.closest('[data-site]')?.dataset.site;
        const site = marker == null ? null : markers[+marker];
        return [profileMove(site?.pos ?? (first + fraction * (last - first))), site];
      }
      profile.onpointermove = (e) => {
        const hit = hitProfile(e);
        if (hit[0] !== activeProfile || hit[1] !== shownSite) updateProfileReadout(...hit);
      };
      profile.onpointerleave = () => { if (document.activeElement !== profile) updateProfileReadout(-1); };
      profile.onclick = (e) => selectProfileColumn(...hitProfile(e));
      profile.onfocus = () => { if (activeProfile < 0) updateProfileReadout(0); };
      profile.onkeydown = (e) => {
        if (e.key === 'Enter') { selectProfileColumn(activeProfile, shownSite); return; }
        if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(e.key)) return;
        e.preventDefault();
        const idx = e.key === 'Home' ? 0 : e.key === 'End' ? positions.length - 1
          : clamp(activeProfile + (e.key === 'ArrowRight' ? 1 : -1), 0, positions.length - 1);
        updateProfileReadout(idx);
      };
    }
    function updateLogoReadout(idx) {
      logoIndex = idx;
      if (idx < 0) { logoReadout.textContent = logoPrompt; return ''; }
      const c = columns[idx], aas = [...(c.aas || c.top_aas || [])].filter(([, freq]) => freq > 0).sort((a, b) => b[1] - a[1]);
      const consensus = aas[0]?.[0] ?? '—';
      const pos = misalignedAxes && c.msa_pos != null ? `Core ${fmt(c.pos)} · Col ${fmt(c.msa_pos)}`
        : `${approximate ? 'Core col' : 'Col'} ${fmt(c.pos)}`;
      const label = `${pos} · Consensus: ${consensus} · Info ${phyloNumber(c.bits, 1)} bits · 3D conservation ${phyloNumber(c.cc)}`;
      const residues = aas.slice(0, 5).map(([aa, freq]) => `${aa} ${percent(freq)}`).join(' · ');
      logoReadout.textContent = [label, residues].filter(Boolean).join(' · ');
      return `<b>${esc(label)}</b>${residues ? `<br>${esc(residues)}` : ''}`;
    }
    function drawSequences(start, end) {
      if (!sequenceCtx) return;
      const rows = sequenceCanvas.parentElement;
      const rowHeight = rows.clientHeight / sequences.length;
      const css = getComputedStyle(rows);
      const muted = css.getPropertyValue('--phylo-ink').trim();
      const colors = AA_CHEMISTRY.map((_, i) => css.getPropertyValue(`--phylo-aa-${i}`).trim());
      const dpr = window.devicePixelRatio || 1;
      const w = (end - start) * LOGO_COL_WIDTH, h = rows.clientHeight;
      sequenceCanvas.width = Math.ceil(w * dpr);
      sequenceCanvas.height = Math.ceil(h * dpr);
      Object.assign(sequenceCanvas.style, { left: `${start * LOGO_COL_WIDTH}px`, width: `${w}px`, height: `${h}px` });
      sequenceCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
      sequenceCtx.font = `600 11px ${FONT_MONO}`;
      sequenceCtx.textAlign = 'center';
      sequenceCtx.textBaseline = 'middle';
      if (markedLogo >= start && markedLogo < end) {
        sequenceCtx.globalAlpha = 0.17;
        sequenceCtx.fillStyle = css.getPropertyValue('--accent').trim();
        sequenceCtx.fillRect((markedLogo - start) * LOGO_COL_WIDTH, 0, LOGO_COL_WIDTH, h);
      }
      sequences.forEach((row, i) => {
        for (let j = start; j < end; j++) {
          const pos = sequencePos[j], aa = row.seq[pos];
          const gap = !aa || aa === '-' || aa === '.' || aa === '·';
          const match = row.is_query || aa === querySeq?.[pos] || aa === consensus[j];
          sequenceCtx.fillStyle = (match && colors[AA_GROUP.get(aa)]) || muted;
          sequenceCtx.globalAlpha = gap ? 0.45 : 1;
          sequenceCtx.fillText(gap ? '·' : aa, (j - start + 0.5) * LOGO_COL_WIDTH, (i + 0.5) * rowHeight);
        }
      });
    }
    function drawLogo(force = false) {
      if (!logoScroll) return;
      // Keep a small buffer around the visible columns so smooth scrolling reuses the rendered rows.
      const chunk = sequenceCtx ? 12 : 1;
      const chunkWidth = chunk * LOGO_COL_WIDTH;
      const viewportWidth = logoScroll.clientWidth - (gutter?.offsetWidth || 0);
      if (viewportWidth <= 0) return;
      const start = Math.max(0, Math.floor(logoScroll.scrollLeft / chunkWidth) * chunk - chunk);
      const end = Math.min(columns.length, Math.ceil((logoScroll.scrollLeft + viewportWidth) / chunkWidth) * chunk + chunk);
      if (!force && start === logoStart && end === logoEnd && logoTheme === S.light) return;
      logoStart = start; logoEnd = end;
      logoTheme = S.light;
      logoSvg.style.left = `${start * LOGO_COL_WIDTH}px`;
      logoSvg.setAttribute('width', (end - start) * LOGO_COL_WIDTH);
      logoSvg.innerHTML = columns.slice(start, end).map((c, i) => {
        const x = i * LOGO_COL_WIDTH, selected = start + i === markedLogo;
        const color = Number.isFinite(c.cc)
          ? `color-mix(in srgb, var(--phylo-heat-hi) ${clamp(c.cc, 0, 1) * 100}%, var(--phylo-heat-lo))` : 'var(--line)';
        const stack = clamp((c.bits || 0) / MAX_AA_BITS, 0, 1) * 86;
        let bottom = 108;
        const letters = [...(c.aas || c.top_aas || [])].sort((a, b) => b[1] - a[1]).map(([aa, freq]) => {
          const h = clamp(freq, 0, 1) * stack;
          const y = bottom;
          bottom -= h;
          if (h < 0.6 || !AA_GROUP.has(aa)) return '';
          return `<text class="phylo-logo-aa phylo-aa-${AA_GROUP.get(aa)}" x="0" y="0"
            transform="translate(${x + 8},${y}) scale(1,${h / 14})">${esc(aa)}</text>`;
        }).join('');
        return `${selected ? `<rect class="phylo-logo-selected" x="${x}" y="0" width="16" height="127"/>` : ''}
          <rect x="${x + 1}" y="3" width="14" height="12" rx="2" fill="${color}"/>
          ${letters}
          <path d="M${x + 8},109v${c.pos % 10 === 0 ? 6 : 3}" class="phylo-axis"/>
          ${c.pos % 10 === 0 || start + i === 0 ? `<text class="phylo-logo-tick" x="${x + 8}" y="126">${c.pos}</text>` : ''}`;
      }).join('');
      drawSequences(start, end);
    }
    if (logoScroll) {
      logoReadout.textContent = logoPrompt;
      logoScroll.onscroll = () => {
        if (logoFrame) return;
        logoFrame = requestAnimationFrame(() => {
          logoFrame = 0;
          if (logoScroll.isConnected) { drawLogo(); hideTip(); }
        });
      };
      logoScroll.onpointermove = (e) => {
        const { left } = logoScroll.getBoundingClientRect();
        const x = e.clientX - left - logoScroll.clientLeft - (gutter?.offsetWidth || 0);
        const index = Math.floor((x + logoScroll.scrollLeft) / LOGO_COL_WIDTH);
        if (x < 0 || index < 0 || index >= columns.length) { hideTip(); return; }
        if (index !== logoIndex || tip.classList.contains('hidden')) setTipContent(updateLogoReadout(index));
        positionTip(e.clientX, e.clientY);
      };
      logoScroll.onpointerleave = hideTip;
      if (deep) logoScroll.onclick = (e) => {
        const start = e.target.closest('[data-query-start]')?.dataset.queryStart;
        if (start != null) showLogoColumn(nearestColumn(columns, Number(start), msaPos), true);
      };
      logoScroll.onkeydown = (e) => {
        if (e.target !== logoScroll || !['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(e.key)) return;
        e.preventDefault();
        const current = logoIndex < 0 ? Math.floor(logoScroll.scrollLeft / LOGO_COL_WIDTH) : logoIndex;
        const idx = e.key === 'Home' ? 0 : e.key === 'End' ? columns.length - 1
          : clamp(current + (e.key === 'ArrowRight' ? 1 : -1), 0, columns.length - 1);
        showLogoColumn(idx, true);
        const trackIdx = profileMove(msaPos(columns[idx]));
        if (trackIdx >= 0) updateProfileReadout(trackIdx);
      };
    }
    drawProfile();
    drawLogo();
    return () => { drawProfile(); drawLogo(); };
  }
  new ResizeObserver(() => { if (S.phyloOpen || !$('family-extra').hidden) phylo.resizeCharts?.(); }).observe($('phylo-main'));

  // ---------------------------------------------------------------- neighborhood graph
  const egoCanvas = $('ego-canvas'), egoCtx = egoCanvas.getContext('2d');
  const ego = { open: false, seq: 0, graph: null, nodes: [], color: 0, focus: -1, hover: -1, drag: null, W: 0, H: 0 };
  function layoutEgo(graph) {
    const { max, min, sqrt } = Math;
    const n = graph.nodes.length, m = graph.edges.length;
    const x = new Float64Array(n), y = new Float64Array(n);
    const fx = new Float64Array(n), fy = new Float64Array(n);
    for (let i = 1; i < n; i++) {
      const angle = (i - 1) / (n - 1) * 2 * Math.PI - Math.PI / 2;
      x[i] = 0.68 * Math.cos(angle);
      y[i] = 0.68 * Math.sin(angle);
    }
    const source = Uint8Array.from(graph.edges, (e) => e.source);
    const target = Uint8Array.from(graph.edges, (e) => e.target);
    const rest = Float64Array.from(graph.edges, (e) => e.is_center ? 0.65 : 0.25);
    const strength = Float64Array.from(graph.edges, (e) => (e.is_center ? 0.42 : 0.60) * (0.7 + (e.tm_q ?? 0.5)));
    const repulsion = 1.45 ** 2 / n;
    function repel() {
      for (let i = 0; i < n; i++) { fx[i] = -x[i] * 0.06; fy[i] = -y[i] * 0.06; }
      for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
          const dx = x[j] - x[i], dy = y[j] - y[i];
          const f = repulsion / max(dx * dx + dy * dy, 0.0001);
          fx[i] -= dx * f; fy[i] -= dy * f; fx[j] += dx * f; fy[j] += dy * f;
        }
      }
    }
    function pullSprings() {
      for (let e = 0; e < m; e++) {
        const a = source[e], b = target[e];
        const dx = x[b] - x[a], dy = y[b] - y[a];
        const dist = sqrt(dx * dx + dy * dy);
        const f = strength[e] * (dist - rest[e]) / max(dist, 0.01);
        fx[a] += dx * f; fy[a] += dy * f; fx[b] -= dx * f; fy[b] -= dy * f;
      }
    }
    function moveNeighbors(step) {
      for (let i = 1; i < n; i++) {
        const f = step / max(0.5, sqrt(fx[i] * fx[i] + fy[i] * fy[i]));
        x[i] = max(-1.1, min(1.1, x[i] + fx[i] * f));
        y[i] = max(-1.1, min(1.1, y[i] + fy[i] * f));
      }
    }
    for (let tick = 0; tick < 120; tick++) {
      repel();
      pullSprings();
      moveNeighbors(0.08 * (1 - tick / 120) + 0.002);
    }
    return graph.nodes.map((node, i) => ({ ...node, x: x[i], y: y[i] }));
  }
  function sizeEgo() {
    if (!ego.open) return;
    const { width, height } = egoCanvas.getBoundingClientRect();
    ego.W = width; ego.H = height;
    egoCanvas.width = Math.round(width * DPR); egoCanvas.height = Math.round(height * DPR);
    egoCtx.setTransform(DPR, 0, 0, DPR, 0, 0);
    drawEgo();
  }
  function egoScale() {
    return [Math.max(1, Math.min(ego.W * 0.42, ego.H * 0.55)), Math.max(1, ego.H * 0.39)];
  }
  function egoPoint(n) {
    const [sx, sy] = egoScale();
    return [ego.W / 2 + sx * n.x, ego.H / 2 + sy * n.y];
  }
  function drawEgo() {
    if (!ego.open) return;
    egoCtx.clearRect(0, 0, ego.W, ego.H);
    if (!ego.graph) return;
    const ink = S.light ? '#1e2228' : '#e9edf5', accent = S.light ? '#8a5a00' : '#e9d8a6';
    const active = ego.hover;
    const positions = ego.nodes.map(egoPoint);
    const adjacent = new Set([active]);
    egoCtx.lineCap = 'round';
    for (const { source, target, tm_q: tm, is_center: center } of ego.graph.edges) {
      const hot = source === active || target === active;
      if (hot) { adjacent.add(source); adjacent.add(target); }
      const alpha = active >= 0 ? (hot ? 0.88 : 0.075) : (center ? 0.37 : 0.20);
      egoCtx.strokeStyle = S.light ? `rgba(59,78,92,${alpha})` : `rgba(157,187,210,${alpha})`;
      egoCtx.lineWidth = (hot ? 1.7 : 0.7) + (tm ?? 0.5) * 0.9;
      egoCtx.beginPath(); egoCtx.moveTo(...positions[source]); egoCtx.lineTo(...positions[target]); egoCtx.stroke();
    }
    for (let i = 0; i < ego.nodes.length; i++) {
      const n = ego.nodes[i], [x, y] = positions[i], center = i === 0;
      const r = center ? 11 : 5.5 + 2 * (n.tm_q ?? 0);
      const color = ego.color ? (center ? accent : contCss((n.community - 1) % CONT.length)) : contCss(n.cluster);
      egoCtx.globalAlpha = active < 0 || center || adjacent.has(i) ? 1 : 0.35;
      egoCtx.beginPath(); egoCtx.arc(x, y, r, 0, 2 * Math.PI);
      egoCtx.fillStyle = color; egoCtx.fill();
      egoCtx.strokeStyle = i === active || center ? accent : (S.light ? '#58606c' : '#d6dce6');
      egoCtx.lineWidth = i === active || center ? 2 : 0.75; egoCtx.stroke();
    }
    egoCtx.globalAlpha = 1;
    egoCtx.font = `600 11px ${FONT_MONO}`;
    egoCtx.textAlign = 'center'; egoCtx.textBaseline = 'middle'; egoCtx.lineJoin = 'round';
    for (const i of new Set([0, active])) {
      if (i < 0) continue;
      const [x, y] = positions[i], tx = clamp(x, 38, ego.W - 38);
      const ty = clamp(y + (i === 0 ? 22 : -16), 10, ego.H - 10);
      egoCtx.strokeStyle = S.light ? '#f3f0e8' : '#0e121a';
      egoCtx.lineWidth = 4; egoCtx.strokeText(ego.nodes[i].uniprot, tx, ty);
      egoCtx.fillStyle = ink; egoCtx.fillText(ego.nodes[i].uniprot, tx, ty);
    }
  }
  function egoStats(stats) {
    $('ego-stats').innerHTML = `
      <span title="Number of closest structures included in this graph">${fmt(stats.n_neighbors)} neighbors</span>
      <span title="Matches between two neighbors of the selected protein">${fmt(stats.n_neighbor_edges)} cross-links</span>
      <span title="Share of possible links between neighbors that appear in the graph">Local clustering C = ${fixed(stats.local_clustering, 2)}</span>
      <span title="Groups of neighbors linked to one another, including single neighbors with no link">${fmt(stats.n_communities)} sub-clusters</span>`;
  }
  function inspectEgo(i) {
    const n = ego.nodes[i];
    ego.focus = i;
    $('ego-node').classList.toggle('hidden', !n);
    if (!n) return;
    const { text, html } = descLine(n);
    $('ego-description').innerHTML = `<b class="mono">${esc(n.uniprot)}</b> · ${html || 'Description unavailable'}` +
      (n.tm_q == null ? '' : ` · <span title="${METRIC.tm}">TM ${fixed(n.tm_q, 2)}</span>`);
    $('ego-description').title = [n.uniprot, text, n.tm_q == null ? '' : `TM ${fixed(n.tm_q, 2)}`].filter(Boolean).join(' · ');
    $('ego-jump').disabled = i === 0;
    $('ego-superpose').disabled = i === 0;
  }
  async function openEgo(p) {
    hideTip();
    ego.returnFocus = document.activeElement;
    const seq = ++ego.seq;
    Object.assign(ego, { open: true, graph: null, nodes: [], focus: -1, hover: -1, drag: null });
    $('ego-modal').classList.remove('hidden');
    $('ego-title').textContent = `Neighborhood graph · ${p.uniprot}`;
    $('ego-stats').textContent = 'Loading neighborhood…';
    $('ego-close').focus();
    inspectEgo(-1); sizeEgo();
    try {
      const graph = await api(`/api/protein/${encodeURIComponent(p.uniprot)}/ego_graph`);
      if (seq !== ego.seq) return;
      ego.graph = graph; ego.nodes = layoutEgo(graph);
      egoStats(graph.stats);
      sizeEgo();
      const missing = ego.nodes.filter((n) => !n.title || !n.organism);
      if (missing.length) {
        const ids = encodeURIComponent(missing.map((n) => n.uniprot).join(','));
        api(`/api/descriptions?ids=${ids}`).then(({ items }) => {
          if (seq !== ego.seq) return;
          for (const n of missing) {
            n.title ||= items[n.uniprot]?.title;
            n.organism ||= items[n.uniprot]?.organism;
          }
          inspectEgo(ego.focus);
        }).catch(() => {});
      }
    } catch {
      if (seq === ego.seq) $('ego-stats').textContent = 'Neighborhood graph unavailable';
    }
  }
  function closeEgo() {
    ego.seq++; ego.open = false; ego.drag = null;
    $('ego-modal').classList.add('hidden'); hideTip();
    ego.returnFocus?.focus();
  }
  function jumpEgo(i) {
    if (i <= 0) return;
    const { uniprot } = ego.nodes[i];
    closeEgo();
    selectOnFoldMap(uniprot);
  }
  function egoCursor(e) {
    const { left, top } = egoCanvas.getBoundingClientRect();
    return [e.clientX - left, e.clientY - top];
  }
  function egoHit(x, y) {
    let hit = -1, nearest = Infinity;
    ego.nodes.forEach((n, i) => {
      const [px, py] = egoPoint(n), d = Math.hypot(px - x, py - y);
      if (d < nearest && d <= (i === 0 ? 13 : 10)) { hit = i; nearest = d; }
    });
    return hit;
  }
  egoCanvas.addEventListener('pointerdown', (e) => {
    const [x, y] = egoCursor(e), i = egoHit(x, y);
    if (i < 0 || ego.drag) return;
    egoCanvas.setPointerCapture(e.pointerId);
    ego.drag = { i, x, y, pointer: e.pointerId, moved: false };
    ego.hover = i; inspectEgo(i); drawEgo();
  });
  egoCanvas.addEventListener('pointermove', (e) => {
    const [x, y] = egoCursor(e);
    const drag = ego.drag;
    if (drag) {
      if (!drag.i || drag.pointer !== e.pointerId) return;
      if (Math.hypot(x - drag.x, y - drag.y) <= 3 && !drag.moved) return;
      drag.moved = true;
      const [sx, sy] = egoScale(), node = ego.nodes[drag.i];
      node.x = clamp(x - ego.W / 2, -ego.W / 2 + 12, ego.W / 2 - 12) / sx;
      node.y = clamp(y - ego.H / 2, -ego.H / 2 + 12, ego.H / 2 - 12) / sy;
      egoCanvas.style.cursor = 'grabbing';
      drawEgo();
      return;
    }
    const i = egoHit(x, y);
    if (i === ego.hover) return;
    ego.hover = i;
    egoCanvas.style.cursor = i > 0 ? 'grab' : i === 0 ? 'pointer' : '';
    if (i >= 0) inspectEgo(i);
    drawEgo();
  });
  function endEgoDrag(e) {
    const drag = ego.drag;
    if (!drag || drag.pointer !== e.pointerId) return;
    ego.drag = null; egoCanvas.style.cursor = '';
    if (e.type === 'pointerup' && !drag.moved) jumpEgo(drag.i);
  }
  egoCanvas.addEventListener('pointerup', endEgoDrag);
  egoCanvas.addEventListener('pointercancel', endEgoDrag);
  egoCanvas.addEventListener('lostpointercapture', endEgoDrag);
  egoCanvas.addEventListener('pointerleave', () => { if (!ego.drag) { ego.hover = -1; drawEgo(); } });
  egoCanvas.addEventListener('keydown', (e) => {
    if (!ego.nodes.length || !['ArrowLeft', 'ArrowRight', 'Enter'].includes(e.key)) return;
    e.preventDefault();
    if (e.key === 'Enter') { jumpEgo(ego.focus); return; }
    const n = ego.nodes.length;
    const i = (Math.max(0, ego.focus) + (e.key === 'ArrowRight' ? 1 : n - 1)) % n;
    ego.hover = i; inspectEgo(i); drawEgo();
  });
  $('ego-close').onclick = closeEgo;
  $('ego-jump').onclick = () => jumpEgo(ego.focus);
  $('ego-superpose').onclick = () => {
    const center = ego.nodes[0], target = ego.nodes[ego.focus];
    if (center && target && center !== target) openSuperpose(center.uniprot, target.uniprot);
  };
  document.querySelectorAll('#ego-color button').forEach((button) => {
    button.onclick = () => {
      ego.color = +button.dataset.mode;
      syncButtons('#ego-color', 'mode', ego.color);
      drawEgo();
    };
  });

  // ---------------------------------------------------------------- §8 structure + superposition viewer
  const molC = $('mol');
  const mgl = molC.getContext('webgl2', { alpha: true, premultipliedAlpha: true, antialias: true, depth: true });
  const mol = { chains: [], R: [1, 0, 0, 0, 1, 0, 0, 0, 1], zoom: 1, spin: true, color: 'plddt', focusCore: false, radius: 30, sup: null, lastT: 0, pal: [] };
  let molDirty = true, molOpen = false;
  function sizeMol() {
    if (!molOpen) return;
    const r = molC.getBoundingClientRect();
    molC.width = Math.max(10, Math.round(r.width * DPR)); molC.height = Math.max(10, Math.round(r.height * DPR));
    molDirty = true;
  }
  const mmul = (A, B) => { const C = new Array(9); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j]; return C; };
  const rotX = (a) => [1, 0, 0, 0, Math.cos(a), -Math.sin(a), 0, Math.sin(a), Math.cos(a)];
  const rotY = (a) => [Math.cos(a), 0, Math.sin(a), 0, 1, 0, -Math.sin(a), 0, Math.cos(a)];

  // Catmull-Rom smoothed trace; segments carry residue index for colouring (§8.1)
  function buildChain(ca, plddt, role, pairDist) {
    const n = ca.length / 3, m = n > 1500 ? 2 : 4;
    const P = (i) => { i = clamp(i, 0, n - 1); return [ca[3 * i], ca[3 * i + 1], ca[3 * i + 2]]; };
    const pts = [], segRes = [], segStart = [];
    for (let i = 0; i < n - 1; i++) {
      const p0 = P(i - 1), p1 = P(i), p2 = P(i + 1), p3 = P(i + 2);
      const gap = Math.hypot(p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]) > 4.6;
      for (let k = 0; k <= m; k++) {
        const t = k / m, t2 = t * t, t3 = t2 * t;
        const q = [0, 1, 2].map((d) => 0.5 * ((2 * p1[d]) + (-p0[d] + p2[d]) * t + (2 * p0[d] - 5 * p1[d] + 4 * p2[d] - p3[d]) * t2 + (-p0[d] + 3 * p1[d] - 3 * p2[d] + p3[d]) * t3));
        pts.push(q[0], q[1], q[2]);
        if (k > 0 && !gap) { segStart.push(pts.length / 3 - 2); segRes.push(t <= 0.5 ? i : i + 1); }
      }
    }
    return { role, n, m, ca, plddt, pairDist, pts: new Float32Array(pts), segStart: Int32Array.from(segStart), segRes: Int32Array.from(segRes), pal: null };
  }
  const CHAIN_RGB = { a: [255, 168, 88], b: [86, 208, 255] };
  const AF_RGB = { vh: [0, 83, 214], h: [101, 203, 243], l: [255, 219, 19], vl: [255, 125, 69] };
  const plddtRGB = (p) => (p >= 90 ? AF_RGB.vh : p >= 70 ? AF_RGB.h : p >= 50 ? AF_RGB.l : AF_RGB.vl);
  function distRGB(d) {
    if (!(d >= 0)) return null;
    const stops = [[0, [70, 210, 180]], [2, [150, 220, 140]], [3.5, [240, 210, 100]], [5, [240, 120, 70]], [8, [200, 60, 60]]];
    for (let i = 0; i < stops.length - 1; i++) {
      const [d0, c0] = stops[i], [d1, c1] = stops[i + 1];
      if (d <= d1) { const f = clamp((d - d0) / (d1 - d0), 0, 1); return c0.map((v, j) => Math.round(v + (c1[j] - v) * f)); }
    }
    return stops[stops.length - 1][1];
  }
  function recolor() {
    const fadeBase = S.light ? [208, 206, 200] : [116, 124, 142];
    const pal = [], palIdx = new Map();
    const idxOf = (c) => { const k = c.join(','); if (!palIdx.has(k)) { palIdx.set(k, pal.length); pal.push(c); } return palIdx.get(k); };
    for (const ch of mol.chains) {
      const pi = new Uint16Array(ch.n);
      for (let i = 0; i < ch.n; i++) {
        const d = ch.pairDist ? ch.pairDist[i] : NaN;
        let c;
        if (mol.color === 'chain' && mol.sup) c = CHAIN_RGB[ch.role];
        else if (mol.color === 'dist' && mol.sup) c = distRGB(Math.round(d * 2) / 2) || fadeBase;   // 0.5 Å bins
        else c = plddtRGB(ch.plddt[i] ?? 0);
        if (mol.sup && !(d < 5)) c = c.map((v, j) => Math.round(v * 0.28 + fadeBase[j] * 0.72));        // §8.3 soften unaligned
        pi[i] = idxOf(c);
      }
      ch.pal = pi;
    }
    mol.pal = pal;
    buildMolBuffers();
  }
  function fitMol() {
    let r = 1;
    for (const ch of mol.chains) for (let i = 0; i < ch.ca.length; i += 3) r = Math.max(r, Math.hypot(ch.ca[i], ch.ca[i + 1], ch.ca[i + 2]));
    mol.radius = r; mol.zoom = 1; mol.R = mmul(rotX(-0.35), rotY(0.5)); molDirty = true;
  }
  // §8.1 WebGL2 tube renderer: every spline segment is an instanced screen-space capsule impostor with
  // per-pixel depth (no CPU sorting), studio cylinder shading, depth cue, and per-segment thickness.
  const MOL_VS = `#version 300 es
precision highp float;
layout(location=0) in vec3 a_p0; layout(location=1) in vec3 a_p1; layout(location=2) in vec3 a_col; layout(location=3) in float a_rscale;
uniform mat3 u_R; uniform vec2 u_half; uniform float u_sc, u_f, u_rad, u_zr;
out vec2 v_px; flat out vec2 v_s0; flat out vec2 v_s1; flat out float v_r; flat out float v_rad; flat out float v_z0; flat out float v_z1; flat out vec3 v_col;
void main() {
  vec3 q0 = u_R * a_p0, q1 = u_R * a_p1;
  float k0 = u_f / (u_f - q0.z), k1 = u_f / (u_f - q1.z);
  vec2 s0 = q0.xy * u_sc * k0, s1 = q1.xy * u_sc * k1;            // pixels from the canvas centre
  float radW = u_rad * a_rscale;
  float r = max(1.15, radW * u_sc * 0.5 * (k0 + k1));
  vec2 d = s1 - s0; float L = length(d); d = L > 1e-4 ? d / L : vec2(1.0, 0.0);
  vec2 n = vec2(-d.y, d.x);
  int id = gl_VertexID;                                               // 4-vertex strip
  vec2 p = (id < 2 ? s0 - d * r : s1 + d * r) + n * r * ((id == 0 || id == 2) ? -1.0 : 1.0);
  v_px = p; v_s0 = s0; v_s1 = s1; v_r = r; v_rad = radW; v_z0 = q0.z; v_z1 = q1.z; v_col = a_col;
  gl_Position = vec4(p / u_half, 0.5, 1.0);
}`;
  const MOL_FS = `#version 300 es
precision highp float;
in vec2 v_px; flat in vec2 v_s0; flat in vec2 v_s1; flat in float v_r; flat in float v_rad; flat in float v_z0; flat in float v_z1; flat in vec3 v_col;
uniform float u_zr, u_light; uniform vec3 u_rim;
out vec4 o;
void main() {
  vec2 d = v_s1 - v_s0; float l2 = max(dot(d, d), 1e-6);
  float t = clamp(dot(v_px - v_s0, d) / l2, 0.0, 1.0);
  vec2 off = v_px - (v_s0 + d * t);
  float rr = length(off) / v_r;
  if (rr > 1.0) discard;
  float h = sqrt(1.0 - rr * rr);
  float z = mix(v_z0, v_z1, t) + h * v_rad;
  gl_FragDepth = clamp(0.5 - z / (4.0 * u_zr), 0.0, 1.0);
  vec3 nrm = normalize(vec3(off / v_r, h));
  vec3 L1 = normalize(vec3(-0.42, 0.52, 0.74));
  vec3 L2 = normalize(vec3(0.55, -0.35, 0.45));
  float diff = max(dot(nrm, L1), 0.0) * 0.62 + max(dot(nrm, L2), 0.0) * 0.18;
  float spec = pow(max(dot(reflect(-L1, nrm), vec3(0, 0, 1)), 0.0), 32.0);
  float zn = clamp((z + u_zr) / (2.0 * u_zr), 0.0, 1.0);
  vec3 c = v_col * (0.48 + diff) + spec * 0.24;
  c *= mix(0.68, 1.0, zn);                                            // gentle depth cue
  float rimIn = 1.0 - 0.85 / max(v_r, 1.4);                           // crisp subtle edge separation
  c = mix(c, c * 0.35 + u_rim * 0.25, smoothstep(rimIn - 0.14, rimIn, rr) * 0.38);
  float a = 1.0 - smoothstep(1.0 - 0.9 / max(v_r, 1.2), 1.0, rr);     // alpha-to-coverage edge AA
  o = vec4(c * a, a);
}`;
  const LINE_VS = `#version 300 es
layout(location=0) in vec3 a_p; uniform mat3 u_R; uniform vec2 u_half; uniform float u_sc, u_f, u_zr;
void main() { vec3 q = u_R * a_p; float k = u_f / (u_f - q.z); gl_Position = vec4(q.xy * u_sc * k / u_half, clamp(0.5 - q.z / (4.0 * u_zr), 0.0, 1.0) * 2.0 - 1.0, 1.0); }`;
  const LINE_FS = `#version 300 es
precision highp float; uniform vec4 u_col; out vec4 o; void main() { o = vec4(u_col.rgb * u_col.a, u_col.a); }`;
  function mcompile(vs, fs) {
    const p = mgl.createProgram();
    for (const [ty, src] of [[mgl.VERTEX_SHADER, vs], [mgl.FRAGMENT_SHADER, fs]]) {
      const sh = mgl.createShader(ty); mgl.shaderSource(sh, src); mgl.compileShader(sh);
      if (!mgl.getShaderParameter(sh, mgl.COMPILE_STATUS)) throw new Error(mgl.getShaderInfoLog(sh));
      mgl.attachShader(p, sh);
    }
    mgl.linkProgram(p);
    if (!mgl.getProgramParameter(p, mgl.LINK_STATUS)) throw new Error(mgl.getProgramInfoLog(p));
    const u = {}; const n = mgl.getProgramParameter(p, mgl.ACTIVE_UNIFORMS);
    for (let i = 0; i < n; i++) { const nm = mgl.getActiveUniform(p, i).name; u[nm] = mgl.getUniformLocation(p, nm); }
    return { p, u };
  }
  const molProg = mcompile(MOL_VS, MOL_FS), lineProg = mcompile(LINE_VS, LINE_FS);
  const molVao = mgl.createVertexArray(), lineVao = mgl.createVertexArray();
  const molBuf = mgl.createBuffer(), lineBuf = mgl.createBuffer();
  let molInst = 0, lineN = 0;
  function buildMolBuffers() {             // positions never change; only the rotation uniform does
    let maxSegs = 0; for (const ch of mol.chains) maxSegs += ch.segStart.length;
    const d = new Float32Array(maxSegs * 10); let o = 0, inst = 0;
    for (const ch of mol.chains) {
      if (ch.hidden) continue;
      const P = ch.pts;
      for (let s = 0; s < ch.segStart.length; s++) {
        const res = ch.segRes[s];
        const aligned = !mol.sup || (ch.pairDist && ch.pairDist[res] < 5);
        if (mol.sup && mol.focusCore && !aligned) continue;
        const a = ch.segStart[s], c = mol.pal[ch.pal[res]];
        d[o++] = P[3 * a]; d[o++] = P[3 * a + 1]; d[o++] = P[3 * a + 2];
        d[o++] = P[3 * a + 3]; d[o++] = P[3 * a + 4]; d[o++] = P[3 * a + 5];
        d[o++] = srgb2lin(c[0] / 255); d[o++] = srgb2lin(c[1] / 255); d[o++] = srgb2lin(c[2] / 255);
        d[o++] = mol.sup ? (aligned ? 1.12 : 0.44) : 1.0;
        inst++;
      }
    }
    molInst = inst;
    mgl.bindVertexArray(molVao); mgl.bindBuffer(mgl.ARRAY_BUFFER, molBuf); mgl.bufferData(mgl.ARRAY_BUFFER, d.subarray(0, o), mgl.STATIC_DRAW);
    [[0, 3, 0], [1, 3, 12], [2, 3, 24], [3, 1, 36]].forEach(([loc, sz, off]) => {
      mgl.enableVertexAttribArray(loc); mgl.vertexAttribPointer(loc, sz, mgl.FLOAT, false, 40, off); mgl.vertexAttribDivisor(loc, 1);
    });
    mgl.bindVertexArray(null);
    // superposition rungs between aligned CA pairs (< 5 Å)
    const r = [];
    if (mol.sup && mol.chains.length === 2 && mol.chains.every(ch => !ch.hidden)) {
      const [A, B] = mol.chains;
      mol.sup.pairs.forEach(([i, k], q) => {
        if (q % 2 || !(mol.sup.pair_dist[q] < 5)) return;
        r.push(A.ca[3 * i], A.ca[3 * i + 1], A.ca[3 * i + 2], B.ca[3 * k], B.ca[3 * k + 1], B.ca[3 * k + 2]);
      });
    }
    lineN = r.length / 3;
    mgl.bindVertexArray(lineVao); mgl.bindBuffer(mgl.ARRAY_BUFFER, lineBuf); mgl.bufferData(mgl.ARRAY_BUFFER, new Float32Array(r), mgl.STATIC_DRAW);
    mgl.enableVertexAttribArray(0); mgl.vertexAttribPointer(0, 3, mgl.FLOAT, false, 0, 0);
    mgl.bindVertexArray(null);
    molDirty = true;
  }
  function drawMol(now) {
    if (!molOpen) return;
    const dt = Math.min(64, now - (mol.lastT || now)); mol.lastT = now;
    if (mol.spin) { mol.R = mmul(rotY(dt * 0.00015), mol.R); molDirty = true; }
    if (!molDirty) return;
    molDirty = false;
    const W = molC.width, H = molC.height;
    mgl.viewport(0, 0, W, H);
    mgl.clearColor(0, 0, 0, 0); mgl.clearDepth(1); mgl.clear(mgl.COLOR_BUFFER_BIT | mgl.DEPTH_BUFFER_BIT);
    const R = mol.R, sc = 0.44 * Math.min(W, H) / mol.radius * mol.zoom, f = mol.radius * 4, zr = mol.radius * 1.05;
    // Project the two Cα markers just like MOL_VS, even when a residue is buried.
    for (const ch of mol.chains) {
      if (!ch.marker) continue;
      const i = ch.mark;
      ch.marker.hidden = ch.hidden || i < 0 || (mol.focusCore && !(ch.pairDist[i] < 5));
      if (ch.marker.hidden) continue;
      const dot = k => R[k] * ch.ca[i * 3] + R[k + 1] * ch.ca[i * 3 + 1] + R[k + 2] * ch.ca[i * 3 + 2];
      const scale = sc * f / (f - dot(6));
      ch.marker.style.left = (50 + 100 * dot(0) * scale / W) + '%';
      ch.marker.style.top = (50 - 100 * dot(3) * scale / H) + '%';
    }
    if (!molInst) return;
    // mat3 uniform is column-major: transpose our row-major R
    const Rt = [R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]];
    mgl.enable(mgl.DEPTH_TEST); mgl.depthFunc(mgl.LEQUAL);
    if (lineN) {
      mgl.useProgram(lineProg.p); const u = lineProg.u;
      mgl.uniformMatrix3fv(u.u_R, false, Rt); mgl.uniform2f(u.u_half, W / 2, H / 2);
      mgl.uniform1f(u.u_sc, sc); mgl.uniform1f(u.u_f, f); mgl.uniform1f(u.u_zr, zr);
      mgl.uniform4fv(u.u_col, S.light ? [0.2, 0.2, 0.2, 0.22] : [1, 1, 1, 0.16]);
      mgl.enable(mgl.BLEND); mgl.blendFunc(mgl.ONE, mgl.ONE_MINUS_SRC_ALPHA); mgl.depthMask(false);
      mgl.bindVertexArray(lineVao); mgl.drawArrays(mgl.LINES, 0, lineN);
      mgl.depthMask(true); mgl.disable(mgl.BLEND);
    }
    mgl.useProgram(molProg.p); const u = molProg.u;
    mgl.uniformMatrix3fv(u.u_R, false, Rt); mgl.uniform2f(u.u_half, W / 2, H / 2);
    mgl.uniform1f(u.u_sc, sc); mgl.uniform1f(u.u_f, f); mgl.uniform1f(u.u_zr, zr);
    const maxN = mol.chains.reduce((m, c) => Math.max(m, c.n), 0);
    mgl.uniform1f(u.u_rad, maxN > 1200 ? 0.92 : maxN > 600 ? 1.02 : 1.12);
    mgl.uniform3fv(u.u_rim, S.light ? [0.14, 0.13, 0.12] : [0.02, 0.03, 0.06]);
    mgl.enable(mgl.SAMPLE_ALPHA_TO_COVERAGE);
    mgl.bindVertexArray(molVao); mgl.drawArraysInstanced(mgl.TRIANGLE_STRIP, 0, 4, molInst);
    mgl.disable(mgl.SAMPLE_ALPHA_TO_COVERAGE);
    mgl.bindVertexArray(null);
  }
  let viewerSeq = 0, viewerOpener;  // drops late responses from a viewer the user already replaced
  function openViewerShell(titleHTML) {
    viewerSeq++;
    if (!molOpen) viewerOpener = document.activeElement;
    $('viewer-tracks').replaceChildren();
    $('viewer-method').classList.add('hidden');
    $('viewer-method').onchange = null;
    $('mark-a').hidden = $('mark-b').hidden = true;
    $('mol-stage').classList.remove('both-hidden');
    $('viewer').classList.remove('hidden'); molOpen = true; sizeMol();
    $('viewer-close').focus({ preventScroll: true });
    $('viewer-title').innerHTML = titleHTML; $('viewer-stats').innerHTML = '<span>loading…</span>'; $('viewer-links').innerHTML = '';
    mol.chains = []; mol.sup = null; mol.pal = []; buildMolBuffers();
  }
  function setViewerColorButtons() {
    document.querySelectorAll('#viewer-color button').forEach((b) => {
      b.classList.toggle('active', b.dataset.c === mol.color);
      b.disabled = b.dataset.c !== 'plddt' && !mol.sup;
    });
    const fb = $('viewer-focus');
    if (fb) {
      fb.classList.toggle('hidden', !mol.sup);
      fb.classList.toggle('active', !!mol.focusCore);
      fb.setAttribute('aria-pressed', String(!!mol.focusCore));
    }
  }
  const afLink = (u) => `<a href="https://alphafold.ebi.ac.uk/entry/${esc(u)}" target="_blank" rel="noopener">Open ${esc(u)} in AlphaFold DB ↗</a>`;
  const isExact = (src) => src === 'pdb';
  // binary CA arrives in ~ms with pLDDT decoded from conf_u8 (exact in 50–80, clipped outside); the PDB-exact
  // per-residue pLDDT + title follow from /api/ca?exact=1 and are patched in without rebuilding geometry.
  function refineChain(u, role, seq, onDone) {
    api(`/api/ca/${encodeURIComponent(u)}?exact=1`).then((e) => {
      if (seq !== viewerSeq) return;
      const ch = mol.chains.find((c) => c.role === role);
      if (!ch || e.plddt.length !== ch.n) return;
      ch.plddt = Float32Array.from(e.plddt); ch.plddtExact = true;
      recolor(); onDone(e);
    }).catch(() => {});
  }
  function structStats(j, ch) {
    const mp = ch.plddt.reduce((a, b) => a + b, 0) / Math.max(1, ch.n);
    $('viewer-stats').innerHTML = `<span>Length <b>${fmt(j.L)} aa</b></span><span title="${METRIC.plddt}">Mean confidence (pLDDT) <b>${mp.toFixed(1)}</b>` +
      `${ch.plddtExact ? '' : ` <span class="muted" title="${j.title_pending ? 'Full confidence values are loading' : 'Values are clipped to 50–80'}">(approx.)</span>`}</span>` +
      '<span class="muted">Drag to rotate · scroll to zoom · double-click to reset</span>';
  }
  async function openStructure(u) {
    openViewerShell(`<span>${esc(u)}</span>`);
    const seq = viewerSeq;
    if (mol.color !== 'plddt') mol.color = 'plddt';
    mol.focusCore = false;
    setViewerColorButtons();
    try {
      const j = await api(`/api/ca/${encodeURIComponent(u)}`);
      if (seq !== viewerSeq) return;
      const ch = buildChain(Float32Array.from(j.ca), Float32Array.from(j.plddt), 'a', null);
      ch.plddtExact = isExact(j.plddt_source);
      mol.chains = [ch];
      fitMol(); recolor();
      const title = (t) => { $('viewer-title').innerHTML = `<span>${esc(j.uniprot)}</span> <span class="muted">${esc(t || '')}</span>`; };
      title(j.title); structStats(j, ch);
      $('viewer-links').innerHTML = afLink(j.uniprot) + `<a href="/api/pdb/${esc(j.uniprot)}" download>Download PDB ↓</a>`;
      sizeMol();
      if (j.title_pending && (!ch.plddtExact || !j.title)) refineChain(j.uniprot, 'a', seq, (e) => { title(e.title); structStats(j, ch); });
    } catch { if (seq === viewerSeq) $('viewer-stats').textContent = 'Could not load the structure'; }
  }
  function renderPairTracks(j) {
    const tracks = $('viewer-tracks');
    let pinned = null;
    const mates = mol.chains.map(ch => new Int32Array(ch.n).fill(-1));
    for (const [i, k] of j.pairs) { mates[0][i] = k; mates[1][k] = i; }
    function trace(side, pos) {
      mol.chains.forEach((ch, index) => {
        const i = ch.mark = pos < 0 || side === index ? pos : mates[side][pos];
        const protein = j[ch.role];
        ch.readout.textContent = pos < 0 ? `${ch.n} aa` : i < 0 ? 'Gap' : `${protein.seq?.[i] || ''}${i + 1}`;
        ch.track.style.setProperty('--cursor', `${100 * (i + 0.5) / ch.n}%`);
        ch.track.classList.toggle('tracing', i >= 0);
      });
      molDirty = true;
    }
    mol.chains.forEach((ch, side) => {
      const id = esc(j[ch.role].uniprot);
      const row = document.createElement('div');
      row.className = `pair-track ${ch.role}`;
      row.innerHTML = `<label title="Show or hide ${id} in 3D"><input type="checkbox" checked aria-label="Show ${id} in 3D">${id}</label>
        <div class="pair-strip">${residueBars(mates[side])}
          <input type="range" min="1" max="${ch.n}" value="1" aria-label="${id} residue"
                 title="Colored residues are aligned. Hover or use arrow keys to trace. Click or press Enter to pin or release.">
        </div><span></span>`;
      tracks.append(row);
      ch.track = row.querySelector('.pair-strip');
      ch.readout = row.lastElementChild;
      ch.marker = $('mark-' + ch.role);
      row.querySelector('input[type=checkbox]').onchange = e => {
        ch.hidden = !e.target.checked;
        $('mol-stage').classList.toggle('both-hidden', mol.chains.every(c => c.hidden));
        buildMolBuffers();
      };
      const input = row.querySelector('input[type=range]');
      input.oninput = input.onfocus = () => {
        const i = input.valueAsNumber - 1, k = mates[side][i];
        trace(side, i);
        input.setAttribute('aria-valuetext', `${ch.readout.textContent}, ${k < 0 ? 'unaligned' : 'paired with ' + mol.chains[1 - side].readout.textContent}`);
      };
      function position(e) {
        const rect = input.getBoundingClientRect();
        return clamp(Math.floor((e.clientX - rect.left) * ch.n / rect.width), 0, ch.n - 1);
      }
      input.onpointermove = e => trace(side, position(e));
      function pin(i) {
        pinned = pinned?.[0] === side && pinned[1] === i ? null : [side, i];
        input.value = i + 1;
        input.oninput();
      }
      input.onclick = e => pin(position(e));
      input.onkeydown = e => {
        if (e.key === 'Enter') { e.preventDefault(); pin(input.valueAsNumber - 1); }
      };
      input.onblur = input.onpointerleave = () => trace(...(pinned || [side, -1]));
    });
    trace(0, -1);
  }
  async function openSuperpose(u1, u2, domain = null, realign = false) {
    openViewerShell(`<span class="a">${esc(u1)}</span> ⟷ <span class="b">${esc(u2)}</span>`);
    const seq = viewerSeq;
    const fixed = domain && !realign;
    if (domain) {
      const mode = $('viewer-method');
      mode.classList.remove('hidden');
      mode.value = fixed ? 'domain' : 'full';
      mode.onchange = () => { openSuperpose(u1, u2, domain, mode.value === 'full'); mode.focus(); };
    }
    mol.color = 'chain'; mol.focusCore = false; setViewerColorButtons();
    $('viewer-stats').textContent = 'Aligning structures…';
    try {
      const j = await api(`/api/superpose/${encodeURIComponent(u1)}/${encodeURIComponent(u2)}`, fixed ? {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ target_index: domain.target_index, target_length: domain.L }),
      } : undefined);
      if (seq !== viewerSeq) return;
      const dA = new Float32Array(j.a.L).fill(NaN), dB = new Float32Array(j.b.L).fill(NaN);
      j.pairs.forEach(([i, k], q) => { dA[i] = j.pair_dist[q]; dB[k] = j.pair_dist[q]; });
      mol.sup = j;
      mol.chains = [buildChain(Float32Array.from(j.a.ca), Float32Array.from(j.a.plddt), 'a', dA),
        buildChain(Float32Array.from(j.b.ca), Float32Array.from(j.b.plddt), 'b', dB)];
      fitMol(); recolor(); setViewerColorButtons();
      const supTitle = () => { $('viewer-title').innerHTML = `<span class="a">${esc(j.a.uniprot)}</span> <span class="muted">${esc((j.a.title || '').slice(0, 40))}</span> ⟷ ` +
        `<span class="b">${esc(j.b.uniprot)}</span> <span class="muted">${esc((j.b.title || '').slice(0, 40))}</span>`; };
      supTitle();
      for (const [role, side] of [['a', j.a], ['b', j.b]]) {
        if (side.title_pending && (!isExact(side.plddt_source) || !side.title)) refineChain(side.uniprot, role, seq, (e) => { side.title = e.title; supTitle(); });
      }
      const r = (x, d = 3) => (x == null ? '—' : x.toFixed(d));
      $('viewer-stats').innerHTML = `<span title="${METRIC.tm}">TM-score <b>${r(j.tm_score_norm_a)}</b> (${esc(j.a.uniprot)})</span>` +
        `<span title="${METRIC.tm}">TM-score <b>${r(j.tm_score_norm_b)}</b> (${esc(j.b.uniprot)})</span>` +
        `<span title="Root-mean-square distance for residue pairs within 5 Å">Close-pair distance <b>${r(j.rmsd_close_5A, 2)} Å</b></span>` +
        `<span>Aligned amino acids <b>${fmt(j.n_aligned)}</b></span><span>Sequence identity <b>${(100 * j.seq_identity).toFixed(1)}%</b></span>`;
      $('viewer-links').innerHTML = workbenchLink(`Search ${j.a.uniprot} regions`, { q: j.a.uniprot, panel: 'regions' }) +
        afLink(j.a.uniprot) + afLink(j.b.uniprot) +
        `<a href="/api/pdb/${esc(j.a.uniprot)}" download>PDB ${esc(j.a.uniprot)} ↓</a><a href="/api/pdb/${esc(j.b.uniprot)}" download>PDB ${esc(j.b.uniprot)} ↓</a>`;
      renderPairTracks(j);
      sizeMol();
    } catch {
      if (seq === viewerSeq) $('viewer-stats').textContent = fixed
        ? 'Could not fit the selected domain alignment. Reload the Domain-level results and try again.'
        : 'Could not align the structures';
    }
  }
  function closeViewer() {
    $('viewer').classList.add('hidden'); molOpen = false; viewerSeq++;
    viewerOpener?.focus({ preventScroll: true });
  }
  $('viewer-close').onclick = closeViewer;
  document.querySelectorAll('#viewer-color button').forEach((b) => { b.onclick = () => { mol.color = b.dataset.c; setViewerColorButtons(); recolor(); }; });
  if ($('viewer-focus')) $('viewer-focus').onclick = () => { if (!mol.sup) return; mol.focusCore = !mol.focusCore; setViewerColorButtons(); buildMolBuffers(); };
  let mdrag = null;
  molC.addEventListener('pointerdown', (e) => { molC.setPointerCapture(e.pointerId); mdrag = [e.clientX, e.clientY]; mol.spin = false; });
  molC.addEventListener('pointermove', (e) => {
    if (!mdrag) return;
    const dx = e.clientX - mdrag[0], dy = e.clientY - mdrag[1]; mdrag = [e.clientX, e.clientY];
    mol.R = mmul(rotY(dx * 0.009), mmul(rotX(dy * 0.009), mol.R)); molDirty = true;
  });
  molC.addEventListener('pointerup', () => { mdrag = null; });
  molC.addEventListener('wheel', (e) => { e.preventDefault(); mol.zoom = clamp(mol.zoom * Math.exp(-e.deltaY * 0.0015), 0.3, 8); molDirty = true; }, { passive: false });
  molC.addEventListener('dblclick', () => { fitMol(); });
  (function molLoop(now) { requestAnimationFrame(molLoop); drawMol(now); })(performance.now());

  // ---------------------------------------------------------------- boot (§9): stats ∥ preview → full
  // index.html inlines the content signature, so the 60k-point preview (and everything after it) is requested
  // with ?v=<sig> before /api/stats returns; repeat visits are immutable HTTP-cache hits (0 bytes on the wire).
  const T0 = performance.now();
  S.timing = {};
  function applyStats(st) {
    S.stats = { ...st, clusters: st.clusters.map((cluster, id) => {
      if (!Array.isArray(cluster)) return cluster;
      const [n, x, y] = cluster;
      return { id, n, centroid: [[x, y]] };
    }) };
    S.continents = new Map((st.continents || []).map((c) => [c.id, c]));
    galaxyAnchors = layoutGalaxyAnchors(S.stats.clusters);
    S.nTotal = S.nTotal || st.n_proteins; S.lenMax = st.length.max;
    if (!S.n) S.plddtAvail = st.plddt_status === 'ready';
    $('hud-count').textContent = `${fmt(st.n_proteins)} proteins · ${(st.total_pairs_screened / 1e12).toFixed(1)}T pairs searched`;
    $('hud-count').title = `All-vs-all search across ${(st.n_proteins / 1e6).toFixed(2)}M proteins: ` +
      `${(st.total_pairs_screened / 1e12).toFixed(2)} trillion pairs screened → ` +
      `${Math.round(st.total_local_alignments / 1e9)} billion local alignments`;
    document.querySelectorAll('#color-modes [data-mode="4"], #kingdom-filters button:not([data-kingdom="-1"])').forEach((b) => {
      b.disabled = !st.kingdom_available;
      b.title = st.kingdom_available ? 'Domain of life' : 'Domain of life data is unavailable';
    });
    renderClusters(); renderLegend(); renderSources(); syncPlddtControls();
    if (S.phyloOpen) initPhyloWorkspace();
    if (!S.sel && !network.selected && S.spot >= 0) renderContinentGuide();
    network.layout = null; S.ovDirty = true;
  }
  const loadFull = (sig, onProg) => loader(withSig('/api/points/full_v2', sig), onProg);
  const refreshBookmarks = () => api('/api/bookmarks').then(renderBookmarks).catch(() => {});
  function restoreRoles() {
    if ((S.phyloOpen ? mapView : S.toView) === 1) ensureRoles().catch(() => {
      if (S.phyloOpen) mapView = 0;
      else if (S.toView === 1) setView(0);
    });
  }
  async function boot() {
    if (window.innerWidth < 1100) document.body.classList.add('drawer-closed');
    try { if (localStorage.getItem('atlas-theme') === 'light') toggleTheme(); } catch (e) { /* ignore */ }
    const bar = $('progress-bar');
    // the tiny preview decodes on the main thread (~1 ms): no worker start-up latency before first paint
    const prevP = fetchBuf(withSig('/api/points/preview_v2', SIG0), (f) => { bar.style.width = (8 * f) + '%'; }, 'high');
    const statsP = api(STATS_URL);
    resize();
    renderLegend();
    requestAnimationFrame(frame);
    statsP.then((st) => { S.timing.stats = performance.now() - T0; applyStats(st); bindSliders(); }).catch(() => {});
    fullJob = (async () => {
      const prevRaw = await prevP;
      const onFullProg = (f) => { bar.style.width = (8 + 92 * f) + '%'; };
      // Start streaming full_v2 right after the tiny preview finishes, without blocking on /api/stats.
      const fullSig0 = SIG0 || prevRaw.sig || '';
      let fullP = fullSig0 ? loadFull(fullSig0, onFullProg) : null;
      const prev = codec.decodePoints(prevRaw.buf);
      await uploadPoints(prev); syncPlddtControls();
      S.timing.preview = performance.now() - T0; S.timing.previewDecode = prev.decodeMs;
      // The map's frame is already queued. Defer bookmarks until that draw yields to paint.
      requestAnimationFrame(() => setTimeout(refreshBookmarks, 0));
      if (location.hash.length > 1 && S.toView === 0 && !S.sel) selectFromHash();
      const st = await statsP;
      if (!fullP || (st.content_sig && fullSig0 !== st.content_sig)) {
        fullP = loadFull(st.content_sig, onFullProg);
      }
      const full = await fullP;
      const tUp = performance.now();
      await uploadPoints(full); syncPlddtControls();
      S.timing.fullUploadWall = performance.now() - tUp; S.timing.fullTransfer = full.transfer;
      S.timing.full = performance.now() - T0; S.timing.fullDecode = full.decodeMs;
      bar.style.width = '100%'; setTimeout(() => { bar.style.opacity = 0; }, 400);
    })();
    await fullJob;
    // Follow server data upgrades while each optional taxonomy attribute remains on demand.
    setInterval(async () => {
      try {
        const st2 = await api(STATS_URL);
        if (st2.content_sig !== S.sig) {
          const d = await loadFull(st2.content_sig, null);
          if (d.hdr.content_sig !== st2.content_sig) return;
          await uploadPoints(d); applyStats(st2); restoreRoles(); restoreTaxonomy(); refreshBookmarks();
        } else if (st2.kingdom_sig !== S.stats.kingdom_sig) {
          resetTaxonomyBuffers(); bindAttribs(); S.dirty = true;
          applyStats(st2); restoreTaxonomy(); refreshBookmarks();
        } else if (st2.roles_sig !== S.stats.roles_sig) {
          resetRolesBuffer(); bindAttribs(); clearHover();
          applyStats(st2); restoreRoles();
        } else if (st2.continent_sig !== S.stats.continent_sig) {
          applyStats(st2); refreshBookmarks();
        } else if (st2.plddt_progress) { S.stats.plddt_progress = st2.plddt_progress; renderSources(); }
      } catch (e) { /* server restarting */ }
    }, 60000);
  }
  let inspection = {
    select() {}, clear() {}, metadata() {}, escape: () => false, restore() {}, map() {},
    compare: (id) => S.sel && openSuperpose(S.sel.uniprot, id),
    family: () => S.sel && openProteinPhylo(S.sel.uniprot, S.sel),
  };
  try {
    if (typeof createAtlasInspector === 'function') {
      inspection = createAtlasInspector({
        $, S, api, fmt, parseNewick, leadWithQuery, showFamilyAnalysis, openSuperpose,
        esc, workbenchLink, selectProtein, syncButtons, syncPlotLayout, clearHover,
      });
    }
  } catch (err) {
    console.error('Atlas inspector unavailable:', err);
  }
  window.__atlas = S;          // read-only debugging / perf probes
  gl.bindVertexArray(vaoQuad); gl.bindVertexArray(null);
  boot().catch((e) => { console.error(e); setStatusMsg('Could not load the protein map'); });
})();
