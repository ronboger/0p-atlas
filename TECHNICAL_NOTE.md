# 0p-Atlas v1: All-vs-All Structural Alignment and Phylogeny of 2.03 Million AlphaFold DB Structures

**Authors:** Ron S. Boger & Jennifer A. Doudna (Innovative Genomics Institute, UC Berkeley; HHMI)  
**Date:** December 2026  
**Dataset DOI:** [10.5281/zenodo.25535517](https://doi.org/10.5281/zenodo.25535517) | **Live Atlas:** [https://atlas.0psearch.com](https://atlas.0psearch.com) | **Code:** [https://github.com/ronboger/0p-atlas](https://github.com/ronboger/0p-atlas)

## Overview

`0p-Atlas v1` provides all-vs-all 3D structural alignments, global fold coordinates, structural multiple sequence alignments (MSAs), and phylogenetic trees across `2,026,453` AlphaFold Protein Structure Database structural cluster representatives (`AFDB-Clusters` / `AFDB-2M`). Built on zero-parameter (`0p`) continuous 3D geometry ([doi:10.64898/2026.12.03.771265](https://doi.org/10.64898/2026.12.03.771265)) and our companion continuous-geometry multiple aligner **`0p-MSA`**, the pipeline represents each residue as a continuous geometric descriptor standardized analytically against a closed-form 3D unfolded-polymer null—with zero trained weights, discrete structural alphabets, or database-derived statistics. Comparing all `4.1 × 10^12` structure pairs and rescoring alignments in 3D Cα coordinates yields a global Fold Map, strict full-length structural families, and cross-architecture domain relationships, released as an open dataset ([10.5281/zenodo.25535517](https://doi.org/10.5281/zenodo.25535517)) alongside an interactive web portal ([https://atlas.0psearch.com](https://atlas.0psearch.com)). Full `0p-MSA` code and the companion preprint will be released in the new year.

## High-Level Pipeline

- *All-vs-all 3D search & bidirectional neighbor graph:* All `2,026,453` `AFDB-Clusters` (`AFDB-2M`) representatives are screened all-vs-all (`4.1 × 10^12` pairs) with `0p` diagonal prefiltering ([ronboger/zerop](https://github.com/ronboger/zerop)); for each query, the **top `100,000` prefilter hits** undergo full `0p` Smith-Waterman alignment and up to **2,000 top hits per query** (`2.70 × 10^9` total edges) are rescored in 3D Cα coordinates. The exported graph retains the top 32 bidirectional structural neighbors per protein (`TM_q`, `TM_t`, `lrLDDT`, aligned length `k`, and raw `0p` score) plus a reverse cross-architecture domain index of `33,280,946` incoming domain edges (up to 24 per target) for domain-level phylogeny.
- *Fold Map layout:* Spectral/SVD embedding of the all-vs-all 3D structural graph produces 6D continuous coordinates (`coords_6f32.bin`, `float32[2,026,453, 6]`) and partitions the `2,026,453` structures into `16` empirically annotated fold galaxies (`spectral_cluster16.u8`), which preserves global fold neighborhoods directly from 3D alignments.
- *Strict structural families, `0p-MSA`, trees & HMMs:* Filtering the bidirectional 3D graph with a strict full-length architectural gate (`min_tm >= 0.55`, `min_len_ratio >= 0.75`, `min_raw_coverage >= 0.75`, `min_lrlddt >= 0.50`, `>= 60` confident aligned residues, and `>= 2` well-folded members) defines `78,847` core structural families covering `318,733` core proteins. Each family is aligned directly in continuous `0p` geometric space with **`0p-MSA`** (pLDDT-weighted continuous-vector profiles without discrete alphabets) to produce structural MSAs, balanced minimum-evolution (`bmel`) and maximum-likelihood (`0p` geometric ML and joint structure+sequence ML) phylogenies, amino-acid frequency and geometric conservation profiles across `16,247,930` alignment columns, and `18,950` HMMER profile HMMs (`10,365` Pfam/InterPro-bridging families and `8,585` dark/unannotated families).
- *Placements, fusions & live on-the-fly phylogenies:* Single-structure domain placement (`afdb_2m_placements.npz`, `248,604` target records) assigns `230,629` additional non-core proteins onto the `78,847` core families for `549,362` placed proteins in total, and catalogs `23,070` multi-domain fusion and repeat architectures. Any protein outside the strict core also receives live full-length homolog or double-affine split-domain MSAs, exact `bmel` trees, and WebGL2 3D Cα superpositions on demand in the browser.

## Access & License

The live web portal is hosted at [https://atlas.0psearch.com](https://atlas.0psearch.com), and the server, WebGL2 viewer, and data-preparation code are released under the MIT License at [https://github.com/ronboger/0p-atlas](https://github.com/ronboger/0p-atlas). The `0p-Atlas v1` dataset (`7.74 GB` uncompressed; `3.52 GB` `.tar.zst` archive with SHA-256 checksums) is archived under CC BY 4.0 on Zenodo ([10.5281/zenodo.25535517](https://doi.org/10.5281/zenodo.25535517)) and pairs over a shared contiguous `dom_id` index (`0..2,026,452`) with the published `0p` AFDB-2M structure store ([10.5281/zenodo.25293491](https://doi.org/10.5281/zenodo.25293491)).

## How to Cite

Cite both the `0p-Atlas v1` dataset release and the `0p` method preprint (a companion preprint covering `0p-Atlas` and `0p-MSA` is in preparation and will replace the interim dataset citation once posted):

```bibtex
@dataset{boger2026_0p_atlas_v1,
  author    = {Boger, Ron S. and Doudna, Jennifer A.},
  title     = {{0p-Atlas v1}: All-vs-All Structural Alignment and Phylogeny of 2.03 Million {AlphaFold DB} Structures},
  year      = {2026},
  month     = dec,
  publisher = {Zenodo},
  version   = {v1},
  doi       = {10.5281/zenodo.25535517},
  url       = {https://doi.org/10.5281/zenodo.25535517}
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
