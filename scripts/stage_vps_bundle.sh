#!/usr/bin/env bash
set -euo pipefail
usage() {
  cat <<'HELP'
Usage: stage_vps_bundle.sh [--compact | --mode compact|full] [--dry-run] TARGET
Stage the atlas bundle to a local directory or rsync target (host:/path).
Default mode is full. Compact skips .feat_u8 and .rscale_f32 (34 GB). The server then computes
the same features from .ca on demand. "minimal" is the old name for compact.
--dry-run lists files and byte totals without copying.
Sources: AFDB_ROOT, AFDB_PHYLO_DIR, AFDB_TAXONOMY_NPZ, AFDB_TAXDUMP_DIR.
A live SQLite database is backed up consistently during an actual transfer.
HELP
}
mode=full; dry=0; target=
while (($#)); do
  case "$1" in
    --help|-h) usage; exit 0 ;;
    --dry-run) dry=1; shift ;;
    --compact) mode=compact; shift ;;
    --mode) (($# >= 2)) || { usage >&2; exit 2; }; mode=$2; shift 2 ;;
    --*) echo "Unknown option: $1" >&2; exit 2 ;;
    *) [[ -z $target ]] || { usage >&2; exit 2; }; target=$1; shift ;;
  esac
done
[[ $mode == minimal ]] && mode=compact
[[ $mode == full || $mode == compact ]] && [[ -n $target ]] || { usage >&2; exit 2; }
root=${AFDB_ROOT:-/data/ron/afdb_cluster_2m_0p_careflect}
phylo=${AFDB_PHYLO_DIR:-/data/ron/afdb_phylo_atlas/prod_bidir3d}
taxonomy=${AFDB_TAXONOMY_NPZ:-/data/ron/afdb_phylo_atlas/meta/afdb_2m_taxonomy.npz}
taxdump=${AFDB_TAXDUMP_DIR:-/data/ron/zerop_phylo_bench/taxdump}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/lists"
# A manifest avoids copying unlisted large indices, raw shards, and SQLite WAL files.
for name in coords_6f32.bin spectral_cluster16.u8 deg_snorm8.u32 u32_full2m_wnorm.npy per_query_quantiles.npz full_2m_svd_topo_receipt.json continent_annotations.json continent_network.json network_roles_p_u8.bin network_roles_summary.json; do
  [[ -f $root/atlas_data/$name ]] || { echo "Missing required file: $root/atlas_data/$name" >&2; exit 1; }
  printf '%s\n' "$name" >> "$tmp/lists/atlas"
done
shopt -s nullglob
for f in "$root"/atlas_data/top32_*.u32 "$root"/atlas_data/top32_*.f32 "$root"/atlas_data/top32_*.u16 \
  "$root"/atlas_data/incoming_domain.*; do
  printf '%s\n' "${f##*/}" >> "$tmp/lists/atlas"
done
missing_neighbor_browse=0
if [[ -f $root/atlas_data/neighbor_browse.bin ]]; then
  printf '%s\n' neighbor_browse.bin >> "$tmp/lists/atlas"
else
  missing_neighbor_browse=1
  echo "Warning: optional neighbor_browse.bin missing in $root/atlas_data; VPS will only serve top-32 hits" >&2
fi
prefix=afdb_cluster_2m_0p_careflect
extensions=(meta plddt_stats.f32 ca conf_u8 aa)
[[ $mode == full ]] && extensions+=(feat_u8 rscale_f32)
for ext in "${extensions[@]}"; do [[ -f $root/db/$prefix.$ext ]] || { echo "Missing required file: $root/db/$prefix.$ext" >&2; exit 1; }; printf '%s\n' "$prefix.$ext" >> "$tmp/lists/db"; done
for name in catalog.tsv.gz manifest.json offsets.u64 lengths.u32 aa_freq.f32 cols_cc_m50.f32; do [[ -f $phylo/profile_drop/afdb_0p_profiles/$name ]] || { echo "Missing profile: $name" >&2; exit 1; }; printf '%s\n' "$name" >> "$tmp/lists/profiles"; done
for name in afdb_3d_novel.sto.zst afdb_3d_bridge.sto.zst; do
  if [[ -f $phylo/profile_drop/$name ]]; then
    printf '%s\n' "$name" >> "$tmp/lists/sto"
  elif [[ -f $phylo/profile_drop/${name%.zst} ]]; then
    printf '%s\n' "${name%.zst}" >> "$tmp/lists/sto"
  else
    echo "Warning: optional Stockholm alignment archive missing: $phylo/profile_drop/$name" >&2
  fi
done
[[ -f $root/atlas_data/protein_meta.sqlite && -f $taxonomy && -f $taxdump/names.dmp ]] || { echo 'Missing database or taxonomy source' >&2; exit 1; }
for name in atlas_export placements discovery; do [[ -d $phylo/$name ]] || { echo "Missing directory: $phylo/$name" >&2; exit 1; }; done
# Dry-run to an empty temporary tree for a complete inventory, even if TARGET does not exist.
if ((dry)); then destination=$tmp/destination; mkdir -p "$destination"; else destination=${target%/}; fi
total_bytes=0
sync_group() {
  local src=$1 dest=$2; shift 2
  if ((dry)); then mkdir -p "$destination/$dest"; else rsync -a --mkpath --dirs "$src/" "$destination/$dest/" --exclude='*'; fi
  echo "--- $dest ---"
  local -a opts=(-avL --stats --exclude='*.sqlite-wal' --exclude='*.sqlite-shm')
  ((dry)) && opts+=(--dry-run)
  local output size
  output=$(rsync "${opts[@]}" "$@" "$src/" "$destination/$dest/")
  printf '%s\n' "$output"
  size=$(printf '%s\n' "$output" | awk '/^Total file size:/ {gsub(/,/, "", $4); print $4}')
  total_bytes=$((total_bytes + ${size:-0}))
}
sync_group "$root/atlas_data" atlas_data --files-from="$tmp/lists/atlas"
sync_group "$root/db" db --files-from="$tmp/lists/db"
for name in atlas_export placements discovery; do sync_group "$phylo/$name" "phylo/$name"; done
sync_group "$phylo/profile_drop/afdb_0p_profiles" phylo/profile_drop/afdb_0p_profiles --files-from="$tmp/lists/profiles"
[[ -s $tmp/lists/sto ]] && sync_group "$phylo/profile_drop" phylo/profile_drop --files-from="$tmp/lists/sto"
printf '%s\n' "${taxonomy##*/}" > "$tmp/lists/taxonomy"
# Force the required output name even if the input has a different basename.
mkdir -p "$tmp/meta" "$tmp/taxdump" "$tmp/sqlite"
ln -s "$taxonomy" "$tmp/meta/afdb_2m_taxonomy.npz"
ln -s "$taxdump/names.dmp" "$tmp/taxdump/names.dmp"
if ((dry)); then
  ln -s "$root/atlas_data/protein_meta.sqlite" "$tmp/sqlite/protein_meta.sqlite"
  echo 'SQLite dry-run size excludes any uncheckpointed WAL; actual backup size may differ.'
else
  python3 - "$root/atlas_data/protein_meta.sqlite" "$tmp/sqlite/protein_meta.sqlite" <<'PY'
import sqlite3, sys
src = sqlite3.connect('file:' + __import__('urllib.parse', fromlist=['quote']).quote(sys.argv[1], safe='/') + '?mode=ro', uri=True)
dst = sqlite3.connect(sys.argv[2])
with dst:
    src.backup(dst)
dst.close()
src.close()
PY
fi
sync_group "$tmp/sqlite" atlas_data
sync_group "$tmp/meta" meta
sync_group "$tmp/taxdump" taxdump
if ((missing_neighbor_browse)); then
  mkdir "$tmp/empty_neighbor_browse"
  sync_group "$tmp/empty_neighbor_browse" atlas_data --delete \
    --include='/neighbor_browse.bin' --include='/neighbor_browse.json' \
    --include='/neighbor_browse.offsets.u64' --include='/neighbor_browse.summary.bin' \
    --include='/neighbor_browse.edges.bin' --exclude='*'
fi
echo "Destination: $target (mode: $mode; dry-run: $dry). Total source file bytes: $total_bytes (see per-group totals above)."
