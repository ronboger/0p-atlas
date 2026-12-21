#!/usr/bin/env bash
# Wait for a remote export receipt and rsync the core atlas binary arrays locally.
# Configure via env vars:
#   ATLAS_REMOTE=bt
#   ATLAS_REMOTE_SRC=/path/to/atlas_export
#   ATLAS_DST=/path/to/local/atlas_data
set -euo pipefail

REMOTE="${ATLAS_REMOTE:?Set ATLAS_REMOTE (SSH host alias)}"
SRC="${ATLAS_REMOTE_SRC:?Set ATLAS_REMOTE_SRC (remote atlas_export directory)}"
DST="${ATLAS_DST:-${AFDB_ATLAS_DIR:?Set ATLAS_DST or AFDB_ATLAS_DIR}}"

mkdir -p "$DST"
for _ in $(seq 1 240); do
  if ssh -o BatchMode=yes "$REMOTE" "test -s $SRC/atlas_export_receipt.json"; then
    echo "[$(date +%T)] receipt present; rsyncing"
    rsync -av --ignore-existing --partial \
      "$REMOTE:$SRC/{top32_tids.u32,top32_scores.f32,deg_snorm8.u32,spectral_cluster16.u8,coords_6f32.bin,atlas_export_receipt.json}" "$DST/"
    ls -la "$DST"
    exit 0
  fi
  sleep 30
done
echo "timed out waiting for remote export" >&2
exit 1
