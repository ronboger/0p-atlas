# 0p-Atlas — Mapping the Universe of Folds

**Live site:** [atlas.0psearch.com](https://atlas.0psearch.com) · **Technical note:** [PDF](0p-Atlas_v1_Technical_Note.pdf) / [Markdown](TECHNICAL_NOTE.md) · **Dataset (Zenodo):** [10.5281/zenodo.25535517](https://doi.org/10.5281/zenodo.25535517)

Interactive web application and data-preparation tools for exploring all **2,026,453** AlphaFold DB cluster representatives (AFDB-2M) aligned all-vs-all with zero-parameter (`0p`) structural search ([ronboger/zerop](https://github.com/ronboger/zerop)).

## What is in the site

- **Fold Map**: WebGL2 density-compensated HDR splatting of all 2,026,453 proteins across 16 structural galaxies, with dark and light ("scientific atlas") themes, progressive Morton-sorted wire streaming (`AFDBPTS2/morton0-v1`), galaxy spotlighting, frosted galaxy labels, color modes (`Galaxy`, `Fold type`, `Kingdom`, `Length`, `Confidence`, `Neighbors`), Bezier neighbor arcs, and per-protein 2-hop neighborhood graphs.
- **Phylogeny & MSAs**: Live MSAs and trees for all 2.03M proteins in two modes — **Full-length** (78,847 strict full-length families with Structure+Seq ML trees plus on-the-fly 3D Homolog MSAs) and **Domain-level** (cross-architecture shared-domain maps, double-affine split-domain MSAs via AVX2-accelerated `libfast_star_msa.so`, and exact balanced minimum-evolution `bmel` trees) — alongside `All Families`, `Dark / Unannotated`, and `Fusion Hubs` browsing.
- **3D Structure & Superposition Viewer**: Instanced WebGL2 Cα tube renderer with per-pixel depth occlusion, aligned-core focus mode, and on-the-fly structural superposition (TM-align-style DP + Kabsch) directly from local binary Cα stores or PDB files.
- **Search & Metadata**: Full-text search over protein titles, genes, organisms, Pfam/PGAP annotations, and UniProt accessions backed by SQLite FTS5, NCBI taxonomy arrays, and lazy UniProt REST lookup.

See [DESIGN_ADVICE.md](DESIGN_ADVICE.md) for the rendering, color, typography, and interaction architecture.

## Quickstart

### 1. Install Python dependencies

```bash
python3 -m pip install -r requirements.txt
```

### 2. Point to the atlas data directories

Configure paths with environment variables (defaults match the local build layout):

| Variable | Purpose |
| --- | --- |
| `AFDB_ROOT` | Base directory containing `db/*.meta`, `db/*.plddt_stats.f32`, and `atlas_data/` |
| `AFDB_ATLAS_DIR` | Directory containing exported binary arrays (`coords_6f32.bin`, `spectral_cluster16.u8`, `top32_*.bin`, `continent_annotations.json`, `protein_meta.sqlite`, etc.). Defaults to `$AFDB_ROOT/atlas_data`. |
| `AFDB_META` | Override path to the `0PDBv4` `.meta` index file |
| `AFDB_PLDDT` | Override path to per-protein `plddt_stats.f32` |
| `AFDB_CA_DB` | Prefix of the binary `0PDBv4` Cα / confidence / sequence store (fast 3D viewer) |
| `AFDB_PDB_DIR` | Directory of `<UNIPROT>.pdb` files (exact pLDDT / header fallback) |
| `AFDB_SHARDS_3D` | Directory of 3D rescore shards (for deep neighbor browsing) |
| `AFDB_PHYLO_DIR` | Phylogeny export root (`atlas_export/`, `placements/`, `profile_drop/`, `discovery/`) |
| `AFDB_TAXONOMY_NPZ` | Per-protein taxonomy `.npz` (`afdb_2m_taxonomy.npz`) |
| `AFDB_TAXDUMP_DIR` | NCBI taxdump directory (`names.dmp`) |
| `AFDB_PROFILE_CACHE` | Optional continent profile cache JSON used to seed metadata |
| `AFDB_CACHE_DIR` | Cache directory for pre-compressed wire buffers and sorted name index (default: `./cache`) |
| `AFDB_BR_QUALITY` | Brotli compression quality for wire buffers (default: `9`) |
| `ATLAS_USER`, `ATLAS_PASSWORD` | Optional HTTP Basic Auth credentials (enables auth middleware when `ATLAS_PASSWORD` is set) |
| `ATLAS_PUBLIC_URL` | Optional canonical public origin used in `robots.txt`, `sitemap.xml`, `llms.txt`, and page metadata (default: `https://atlas.0psearch.com`; HTTPS or loopback HTTP only). |
| `ATLAS_CF_ANALYTICS_TOKEN` | Optional Cloudflare Web Analytics token. Only strict 16–64 character alphanumeric tokens are injected into the page beacon. |
| `ATLAS_STATS_TOKEN` | Optional token (32–256 printable ASCII characters) enabling the aggregate, cookie-free `GET /api/usage` snapshot via `Authorization: Bearer` or `X-Atlas-Stats-Token`. Unset or too short returns 404. |
| `ATLAS_WORKBENCH_URL` | Optional base URL of a separate protein search workbench. Use HTTPS or loopback HTTP, without credentials, a query or a fragment. |

Optional data layers (phylogeny store, 3D shards, network roles, continent network, pLDDT stats, PDB directory) are auto-detected at startup and degrade cleanly if omitted.

Leave `ATLAS_WORKBENCH_URL` unset for a standalone atlas. A configured workbench must accept `?add=1` to open its protein input, `?view=roles&list=1&basis=supported&screen=distinct` to browse proteins with distinct regions, and `?q=<accession>&panel=regions` to choose a region. Links open on demand. The workbench handles files, searches and its own grouping of proteins. Only the accession or view settings travel in the link.

When a query range is selected, the workbench link also includes `range=<start>-<end>` in one-based inclusive query coordinates. The workbench should open with the range selected and wait for the user to start the search.

The pair inspector uses fresh full-chain fits by default. **Check all** loads only the selected protein’s listed neighbors, with up to two requests at once. Stopping prevents new fits from starting. Failed fits are excluded from the count and can be retried.

From the alignment, **Check 3D distances** uses the displayed residue pairs. Once all hits paired at the selected site have been fitted (at least two), show their distances across the query without refitting. The same hits count at every column, including gaps. A shared stretch has at least three consecutive query positions where every fitted Cα distance returned by the server is below 5 Å. Range identity counts identical residues over aligned pairs only, with X treated as a mismatch. These are descriptive measures. Shared links restore the pin and range. The checked fits stay local to the current protein in the tab.

A deployment that already has matching 0p paths can opt in by returning `"graph_paths": true` on the protein response and serving `GET /api/graph-paths/{accession}`. Return `{ "query": "Q", "hits": [{ "uniprot": "H", "pairs": [[0, 2], [2, 3], [3, 4]] }] }` with the same query, sequences and exact neighbor set as the protein endpoint. Indices are zero-based and strictly increasing on both chains. The browser validates the set, uses the stored pairs for residue counts, and sends a selected path to the existing fixed-pair endpoint for display. The default server requires no additional files or service.

### 3. Run the server

```bash
# Foreground on http://localhost:8095/
./scripts/run_atlas.sh

# Background (logs in logs/atlas_8095.log, PID in logs/atlas.pid)
./scripts/run_atlas.sh --bg
./scripts/run_atlas.sh --stop

# Or run uvicorn/FastAPI directly
python3 server.py --host 0.0.0.0 --port 8095
```

To expose a temporary password-protected HTTPS preview via Cloudflare Quick Tunnel:

```bash
./scripts/share_private.sh
```

## Verification

Run the end-to-end FastAPI test suite (in-process via `TestClient`, no open port required):

```bash
python3 tests/test_atlas.py
# Or skip writing a JSON receipt into logs/:
ATLAS_TEST_NO_RECEIPT=1 python3 tests/test_atlas.py
```

Optional Playwright browser smoke and cold/warm boot benchmarks live in `tests/browser/`:

```bash
cd tests/browser && npm install
node smoke.mjs http://127.0.0.1:8095 /tmp/atlas_shots
node boot_perf.mjs http://127.0.0.1:8095 /tmp/atlas_shots
```

## Site data-preparation tools

- **`graph_metrics.py`**: Computes `network_roles_p_u8.bin`, `network_roles_summary.json`, and `continent_network.json`, and provides runtime ego-graph construction for `server.py`.
  ```bash
  python3 graph_metrics.py build --atlas "$AFDB_ATLAS_DIR"
  ```
- **`meta_index.py`**: Builds/updates `protein_meta.sqlite` (SQLite + FTS5) from scanned PDB titles and enriches `continent_annotations.json` with whole-continent taxonomy statistics.
  ```bash
  python3 meta_index.py ingest pdb_titles_2m.tsv --atlas-dir "$AFDB_ATLAS_DIR"
  python3 meta_index.py enrich-continents --atlas-dir "$AFDB_ATLAS_DIR"
  ```
- **`tools/build_pdb_titles.cpp`**: Multithreaded C++17 inode-order PDB header scanner (reads only the first 2 KB per PDB file).
  ```bash
  make scan_pdb_titles
  ./bin/scan_pdb_titles --out pdb_titles_2m.tsv --meta "$AFDB_META" --pdb-dir "$AFDB_PDB_DIR"
  ```
- **`tools/annotate_atlas_continents.py`**: Empirically profiles the 16 spectral continents (length, pLDDT, secondary structure, PDB header terms) and writes `continent_annotations.json`.

## Repository layout

```text
.
├── server.py                      # FastAPI server, binary wire buffers, grid picking, 3D superposition
├── phylo_store.py                 # Structural families, placements, profiles, logos, discovery feeds
├── atlas_export_reader.py         # Self-contained O(1) reader for zstd+msgpack family exports
├── meta_index.py                  # Taxonomy arrays, SQLite FTS5 cache, UniProt fallback
├── graph_metrics.py               # Participation coefficient, continent network, 2-hop ego graphs
├── static/                        # WebGL2 + Canvas2D frontend (index.html, app.js, style.css)
├── tools/                         # Continent annotator & C++ PDB header title scanner
├── scripts/                       # Local launch, private tunnel share, and HPC array sync scripts
├── tests/                         # FastAPI end-to-end test suite & Playwright browser checks
├── DESIGN_ADVICE.md               # Visual & rendering design notes
├── Makefile
├── pyproject.toml
├── requirements.txt
└── LICENSE
```

## Citation

If you use **0p-Atlas**, please cite both the `0p-Atlas v1` dataset release ([1-page Technical Note PDF](0p-Atlas_v1_Technical_Note.pdf)) and the underlying **0p** method preprint. A companion preprint covering `0p-Atlas` and `0p-MSA` is in preparation (expected in the new year) — once posted, please cite that preprint as well:

1. Boger, R. S. & Doudna, J. A. *0p-Atlas v1: All-vs-All Structural Alignment and Phylogeny of 2.03 Million AlphaFold DB Structures.* **Zenodo** (2026). [doi:10.5281/zenodo.25535517](https://doi.org/10.5281/zenodo.25535517)
2. Boger, R. S. & Doudna, J. A. *A zero-parameter biophysical model outperforms learned protein structural alignments.* **bioRxiv** (2026). [doi:10.64898/2026.12.03.771265](https://doi.org/10.64898/2026.12.03.771265)

```bibtex
@dataset{boger2026_0p_atlas_v1,
  author    = {Boger, Ron S. and Doudna, Jennifer A.},
  title     = {{0p-Atlas v1}: All-vs-All Structural Alignment and Phylogeny of 2.03 Million {AlphaFold DB} Structures},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  version   = {v1},
  doi       = {10.5281/zenodo.25535517},
  url       = {https://atlas.0psearch.com}
}

@article{boger2026_0p,
  author  = {Boger, Ron S. and Doudna, Jennifer A.},
  title   = {A zero-parameter biophysical model outperforms learned protein structural alignments},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.03.771265},
  url     = {https://doi.org/10.64898/2026.12.03.771265}
}
```

## License

MIT License — see [LICENSE](LICENSE).
