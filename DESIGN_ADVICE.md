# AFDB-2M Protein Universe Atlas — Design Advice

Scope: how to make 2,026,453 AlphaFold DB cluster representatives read as one calm, exact,
beautiful map. Every rule below is implemented in `static/app.js` / `static/style.css`; the
section numbers are cited in code comments as `§n`.

---

## 0. The one-sentence brief

Treat the atlas as an astronomical survey plate, not a scatter plot: light is *accumulated*,
colour is *averaged*, and the interface *gets out of the way*.

---

## 1. Rendering: density-compensated HDR splatting (never naive alpha blending)

The data have a dynamic range problem. On a 512×512 grid the busiest cell of the
Spectral u2–u3 view holds **11,173** proteins while half of the occupied cells hold fewer than
10. Ordinary `SRC_ALPHA, ONE_MINUS_SRC_ALPHA` blending saturates to a white blob at roughly
30 overlapping points and throws away three orders of magnitude.

1. **Accumulate in linear HDR.** Render every point as a Gaussian splat
   (`w = exp(-4 r²)`, cut at r = 1) with additive blending (`ONE, ONE`) into an `RGBA16F`
   off-screen target. RGB accumulates `colour·w·E`, alpha accumulates `w·E` (pure density).
2. **Compensate density in the resolve pass.** Divide RGB by alpha to recover the *mean hue*
   of everything that landed on the pixel, then map *only luminance* through a tone curve:
   `lum = ACES(0.38 · ln(1 + exposure · density))`: log first (four decades of density), then
   the ACES shoulder. Dense cores stay in their continent's hue instead of clipping to white.
   Where several continents overlap, the averaged hue drifts to grey. Push it back out from its
   own luminance by ×1.45 before shading.
3. **Add a white-hot core only at the top 1–2 % of density** (`smoothstep` on luminance,
   ≤ 25 % mix). This is what makes the cores look like stars instead of paint.
4. **Bloom the tone-mapped image, never the linear density.** Write the tone-mapped frame to
   its own mipmapped texture, `generateMipmap`, and add levels 2/4/6 back with an explicit
   `texelFetch` bilinear (5-tap X pattern). If you blur *linear* density and then apply the log
   curve, the whole transition collapses onto coarse-texel edges and the halo shows hard
   16-px stair steps. We hit this and fixed it this way.
5. **Keep brightness invariant under progressive loading and zoom.** Per-point energy is scaled
   by `N_total / N_loaded` (the 250k preview and the 2M full load look the same) and by
   `zoom^1.15` (points spread apart as you zoom; the plate should not dim).
6. **Dither before 8-bit output** (±0.5/255 hash noise) — dark gradients band visibly otherwise.
7. **Clipped outliers are not structure.** The exported projections clip to ±1.25; points sitting
   on that clip line pile up into a bright ruler at the frame edge. Draw them at 10 % energy.
8. **Fallback.** If `EXT_color_buffer_float` is missing, render straight to the canvas with
   low-alpha additive blending and say so in the HUD. Never fail silently.

## 2. Colour: restrained, perceptual, honest

1. **Build the 16 continent hues in OKLCH**, constant L ≈ 0.74, C ≈ 0.11, hue stepped by the
   golden angle (137.5°). Equal lightness means no continent looks "more important" because it
   is yellow. Convert to *linear* sRGB before upload — the splats are summed in linear light.
2. **Chroma is a budget.** Background and UI are achromatic. The only saturated pixels on screen
   are data, the selection, and its arcs.
3. **Continuous attributes get continuous ramps**: length uses a dark-violet→teal→pale-yellow
   ramp on `log L`; hub degree uses an ember ramp (deep red→amber→white). Both are monotone in
   OKLCH lightness so they survive greyscale printing and colour-vision deficiency.
4. **pLDDT uses the AlphaFold convention exactly** (≥ 90 `#0053D6`, 70–90 `#65CBF3`,
   50–70 `#FFDB13`, < 50 `#FF7D45`). Users already read that code; don't invent a new one.
   While the global pLDDT array is still building, the mode is disabled and says why.
5. **Spotlighting dims, it does not hide.** Non-selected continents drop to 6 % energy and lose
   chroma, so the context (where the spotlit continent sits) is never lost.

## 3. Light "scientific atlas" theme

Additive light does not exist on paper. The light theme is a *subtractive* resolve of the same
HDR buffer: `out = paper · (1 − ink · coverage)` with ink = a darkened version of the mean hue.
Same data, same tone curve, printable figure. Paper is warm (`#f3f0e8`), not pure white.

## 4. Motion: morph, don't cut

1. **View changes interpolate every point** between projections on the GPU (`mix(from, to, t)`)
   with a smootherstep ease over 1.4 s.
2. **Stagger by a per-point hash** (≤ 30 % of the duration) so the cloud flows like a fluid
   instead of translating as a rigid sheet. Viewers can then *follow* a continent between the
   continent sphere and the spectral planes — that is the scientific point of the morph.
3. **Labels and arcs morph with the points** (their anchors are interpolated with the same
   ease), so nothing pops.
4. Respect `prefers-reduced-motion`: morph time drops to 0.

## 5. Semantic zoom

| Zoom | What is labelled |
|------|------------------|
| < 2× | 16 continent names: small letter-spaced caps, white text, soft shadow halo (no stroked outlines), a thin continent-coloured tick under the name, collision-culled with *measured* text widths, size ∝ log population |
| 2–6× | + the strongest hubs in the viewport (`/api/labels`, ring marker + UniProt id) |
| > 6× | + more hubs, continent labels fade to 30 % |

Point size grows with `zoom^0.35` so individual proteins resolve into stars when you dive in,
but stay sub-pixel dust at the overview.

## 6. Neighbour arcs: glowing Bézier geodesics

1. Clicking a protein draws its **32 Stage-2 0p SW neighbours** as quadratic Bézier arcs.
   The control point is offset perpendicular to the chord by 22 % of its length, always bending
   the same way (clockwise), so bundles of arcs read as a coherent fan, not a hairball.
2. **Weight encodes evidence.** Width and opacity scale with `S_norm = SW / sqrt(Lq·Lt)`;
   reciprocal top-32 links are solid, one-way links are dashed.
3. **Glow = three strokes** (wide/faint, medium, thin/bright) under `lighter` compositing.
   A travelling pulse runs from source to target to show direction.
4. **Arcs grow in by rank** (rank 1 first, 18 ms stagger), so the strongest neighbour is read first.
5. Arc endpoints are hit targets: click one to open the superposition.

## 7. HUD: 85 % universe, 15 % instrument

1. One collapsible glass drawer (left, 320 px, `backdrop-filter: blur(18px) saturate(140%)`).
   Collapsed, the HUD is a 1-line title, a view switcher, and a legend — < 5 % of the screen.
2. Typography: one sans for UI, one mono for numbers and accessions; tabular figures everywhere
   so counters don't jitter.
3. Every number shown is a real number from the server (counts, sources, timings); provenance
   (`exact:` vs `estimate:` vs `building`) is visible in the drawer, not hidden.
4. Keyboard first: `1/2/3` views, `F` drawer, `T` theme, `/` search, `Esc` clear, `S` spin.

## 8. Structure and superposition viewer

1. **CA trace as a lit tube**, Catmull-Rom smoothed (4 sub-segments per residue, 2 for
   chains > 1500 aa). Render on WebGL2, not Canvas2D: each segment is an instanced
   screen-space capsule impostor that writes per-pixel depth (`gl_FragDepth`). That gives exact
   occlusion with no CPU sort, cylinder shading, a fixed ~1 px dark rim, and alpha-to-coverage
   edges. Depth-cued (far = darker). Measured: Canvas2D strokes took 230–1,300 ms/frame for a
   674 + 825-residue pair under software raster; the impostor path stays at 60 fps. No CDN,
   no external library.
2. **Colour by AlphaFold pLDDT** from the PDB B-factor column by default.
3. **Superposition mode** shows both chains in the reference frame of B: chain A warm, chain B
   cool. Aligned pairs within 5 Å are drawn at full strength and joined by faint rungs;
   unaligned regions fade to 25 %. Toggle colour between *chain*, *pLDDT* and *pair distance*.
4. The numbers sit *on* the canvas, not in a table: TM-score (normalised by both lengths),
   RMSD over pairs < 5 Å, aligned length, sequence identity.
5. Drag rotates (arcball-style), wheel zooms, double-click recentres, idle auto-spin at
   0.15 rad/s stops on first touch.
6. Always offer the exits: *Open in AlphaFold DB*, *UniProt*, *Download PDB*.

## 9. Performance contract

* 2,026,453 points × 1 draw call; all filters are uniforms (no buffer rebuilds). Measured in
  headless Chromium on an RTX 2080 Ti (ANGLE/Vulkan and GL-EGL), 1920×1080, while morphing all
  2M points between views: median 16.7 ms, p95 16.8 ms per frame (vsync-locked 60 fps).
* Preview (≈250k, stratified by continent + top hubs, 5.5 MB) renders before the full
  36 MB buffer streams in with a progress bar.
* Hover picking is a server grid lookup (~3 ms), debounced to one request per frame.
* Server: every endpoint < 20 ms warm. Exceptions: superposition (0.1–2 s, pure numpy), and
  cold PDB reads on the shared ZFS pool (~0.2–1 s). Those reads are off the critical path:
  `/api/protein` waits ≤ 150 ms for the title, then prefetches the top-8 neighbours' PDBs in
  the background. The top-32 table is RAM-resident, because random memmap rows cost
  4–6 s per protein on the loaded pool.
