"""Self-contained O(1) reader for AFDB-2M structural phylogeny atlas exports.

Reads the compact binary export directory produced by the 0p phylogeny pipeline:
  * protein_to_family.u32     uint32[n_proteins] family row index (0xFFFFFFFF = unplaced)
  * protein_phylo_flags.u16   uint16[n_proteins] discovery/outlier flag bitmask
  * family_offsets.u64        uint64[n_families + 1] cumulative byte offsets into family_blobs.zst
  * family_blobs.zst          concatenated independent zstd frames, each a msgpack family dict
  * family_index.json         ordered family IDs and format metadata
"""
from __future__ import annotations

import io
import json
import os
import threading
from collections import OrderedDict
from pathlib import Path
from typing import Any

import msgpack
import numpy as np

try:
    import zstandard as zstd
except ImportError:  # pragma: no cover
    zstd = None

N_PROTEINS_AFDB2M = 2_026_453
UNPLACED_FAMILY = 0xFFFFFFFF
EXPORT_SCHEMA_VERSION = "afdb_phylo_atlas_export_v1"

# Bit order is part of the stable on-disk contract.
FLAG_IN_FAMILY = 1 << 0
FLAG_CROSS_DOMAIN_NESTING = 1 << 1
FLAG_LUCA_CANDIDATE = 1 << 2
FLAG_STRUCTURAL_STASIS = 1 << 3
FLAG_ACCELERATED_BRANCH = 1 << 4
FLAG_HAS_SEQ_INVIS_SITE = 1 << 5
FLAG_LOO_OUTLIER = 1 << 6

PHYLO_FLAG_BITS = {
    "in_family": FLAG_IN_FAMILY,
    "cross_domain_nesting": FLAG_CROSS_DOMAIN_NESTING,
    "luca_candidate": FLAG_LUCA_CANDIDATE,
    "structural_stasis": FLAG_STRUCTURAL_STASIS,
    "accelerated_branch": FLAG_ACCELERATED_BRANCH,
    "has_seq_invis_site": FLAG_HAS_SEQ_INVIS_SITE,
    "loo_outlier": FLAG_LOO_OUTLIER,
}
FLAG_NAMES = {v: k for k, v in PHYLO_FLAG_BITS.items()}

PROTEIN_TO_FAMILY_FILE = "protein_to_family.u32"
PROTEIN_FLAGS_FILE = "protein_phylo_flags.u16"
FAMILY_OFFSETS_FILE = "family_offsets.u64"
FAMILY_BLOBS_FILE = "family_blobs.zst"
FAMILY_INDEX_FILE = "family_index.json"
HIGHLIGHTS_FILE = "discovery_highlights.json"

LUCA_CANDIDATE_CATEGORIES = frozenset({
    "structure_resolves_sequence_scrambles",
    "structure_resolves",
    "both_resolve",
    "struct_resolved_no_seq_tree",
})


def is_luca_candidate(luca: dict | None) -> bool:
    """True when a LUCA comparison supports a structural Bacteria-Archaea split."""
    return bool(luca and luca.get("category") in LUCA_CANDIDATE_CATEGORIES)


def _from_msgpackable(obj: Any) -> Any:
    if isinstance(obj, dict):
        if obj.get("__ndarray__") is True:
            dtype = np.dtype(obj["dtype"])
            shape = tuple(int(x) for x in obj["shape"])
            arr = np.frombuffer(obj["data"], dtype=dtype).reshape(shape)
            return arr.copy() if arr.size else arr
        return {str(k): _from_msgpackable(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_from_msgpackable(v) for v in obj]
    return obj


def decode_family_payload(raw: bytes) -> dict[str, Any]:
    """Decode one msgpack family payload."""
    obj = _from_msgpackable(msgpack.unpackb(raw, raw=False, strict_map_key=False))
    if not isinstance(obj, dict):
        raise ValueError("atlas family payload did not decode to a dictionary")
    return obj


def _decompress_frame(blob: bytes) -> bytes:
    if zstd is None:
        raise RuntimeError("zstandard is required for family_blobs.zst")
    with zstd.ZstdDecompressor().stream_reader(io.BytesIO(blob)) as fh:
        return fh.read()


class AtlasPhyloLookup:
    """Fast read-only reader for an exported Atlas phylogeny directory.

    Per-protein arrays are fully resident in RAM for O(1) lookups. Family payloads
    are read via the cumulative offset table + ``os.pread`` (thread-safe, no shared seek)
    and cached in an LRU dictionary.
    """

    def __init__(self, root: str | Path, *, cache_size: int = 128) -> None:
        self.root = Path(root)
        index_path = self.root / FAMILY_INDEX_FILE
        self.index = json.loads(index_path.read_text(encoding="utf-8"))
        if self.index.get("schema") != EXPORT_SCHEMA_VERSION:
            raise ValueError(f"unsupported atlas export schema in {index_path}")
        self.n_proteins = int(self.index["n_proteins"])
        self.n_families = int(self.index["n_families"])
        expected_bytes = {
            PROTEIN_TO_FAMILY_FILE: self.n_proteins * np.dtype(np.uint32).itemsize,
            PROTEIN_FLAGS_FILE: self.n_proteins * np.dtype(np.uint16).itemsize,
            FAMILY_OFFSETS_FILE: (self.n_families + 1) * np.dtype(np.uint64).itemsize,
        }
        for fname, nbytes in expected_bytes.items():
            actual = int((self.root / fname).stat().st_size)
            if actual != nbytes:
                raise ValueError(f"{fname} has {actual} bytes, expected exactly {nbytes}")
        self.protein_to_family = np.fromfile(self.root / PROTEIN_TO_FAMILY_FILE, dtype="<u4")
        self.protein_flags = np.fromfile(self.root / PROTEIN_FLAGS_FILE, dtype="<u2")
        self.offsets = np.fromfile(self.root / FAMILY_OFFSETS_FILE, dtype="<u8")
        if len(self.protein_to_family) != self.n_proteins:
            raise ValueError("protein_to_family.u32 has wrong length")
        valid_rows = (self.protein_to_family == UNPLACED_FAMILY) | (self.protein_to_family < self.n_families)
        if not bool(valid_rows.all()):
            raise ValueError("protein_to_family.u32 contains a family row outside the index")
        if len(self.protein_flags) != self.n_proteins:
            raise ValueError("protein_phylo_flags.u16 has wrong length")
        if len(self.offsets) != self.n_families + 1:
            raise ValueError("family_offsets.u64 must have length n_families+1")
        if len(self.offsets) and int(self.offsets[0]) != 0:
            raise ValueError("family_offsets.u64 must start at zero")
        if len(self.offsets) and (np.diff(self.offsets.astype(np.int64)) <= 0).any():
            raise ValueError("family_offsets.u64 must be strictly increasing for nonempty frames")
        blob_size = int((self.root / FAMILY_BLOBS_FILE).stat().st_size)
        if int(self.offsets[-1]) != blob_size:
            raise ValueError("family_offsets final offset does not equal family_blobs.zst size")
        self.family_ids = [str(x) for x in self.index["family_ids"]]
        if len(self.family_ids) != self.n_families:
            raise ValueError("family_index family_ids length mismatch")
        self._family_row = {fid: i for i, fid in enumerate(self.family_ids)}
        self._fd = os.open(self.root / FAMILY_BLOBS_FILE, os.O_RDONLY)
        self._cache_size = max(0, int(cache_size))
        self._cache: OrderedDict[int, dict[str, Any]] = OrderedDict()
        self._lock = threading.RLock()
        self._has_pread = hasattr(os, "pread")

    def close(self) -> None:
        if getattr(self, "_fd", None) is not None:
            os.close(self._fd)
            self._fd = None

    def __enter__(self) -> "AtlasPhyloLookup":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    @staticmethod
    def flag_names(bits: int) -> list[str]:
        return [name for name, bit in PHYLO_FLAG_BITS.items() if int(bits) & bit]

    def _check_protein(self, protein_id: int) -> int:
        i = int(protein_id)
        if i < 0 or i >= self.n_proteins:
            raise IndexError(f"protein id {protein_id} outside [0, {self.n_proteins})")
        return i

    def family_row_for_protein(self, protein_id: int) -> int | None:
        i = self._check_protein(protein_id)
        row = int(self.protein_to_family[i])
        return None if row == UNPLACED_FAMILY else row

    def family_id_for_protein(self, protein_id: int) -> str | None:
        row = self.family_row_for_protein(protein_id)
        return None if row is None else self.family_ids[row]

    def flags_for_protein(self, protein_id: int) -> int:
        i = self._check_protein(protein_id)
        return int(self.protein_flags[i])

    def lookup(self, protein_id: int, *, fetch_family: bool = True) -> dict[str, Any]:
        """O(1) protein lookup. Set ``fetch_family=False`` for arrays-only metadata."""
        i = self._check_protein(protein_id)
        row = self.family_row_for_protein(i)
        bits = int(self.protein_flags[i])
        out: dict[str, Any] = {
            "dom_id": i,
            "family_row": row,
            "family_id": None if row is None else self.family_ids[row],
            "placed": row is not None,
            "flags": bits,
            "flag_names": self.flag_names(bits),
        }
        if fetch_family and row is not None:
            out["family"] = self.family_payload(row)
        return out

    def protein(self, protein_id: int, *, fetch_family: bool = True) -> dict[str, Any]:
        return self.lookup(protein_id, fetch_family=fetch_family)

    def _read_exact(self, size: int, offset: int) -> bytes:
        size = int(size)
        offset = int(offset)
        chunks: list[bytes] = []
        got = 0
        if self._has_pread:
            while got < size:
                chunk = os.pread(self._fd, size - got, offset + got)
                if not chunk:
                    break
                chunks.append(chunk)
                got += len(chunk)
            return b"".join(chunks)
        with self._lock:
            os.lseek(self._fd, offset, os.SEEK_SET)
            while got < size:
                chunk = os.read(self._fd, size - got)
                if not chunk:
                    break
                chunks.append(chunk)
                got += len(chunk)
            return b"".join(chunks)

    def family_payload(self, family: int | str) -> dict[str, Any]:
        """Random-access decode of one family blob by row index or family id."""
        if isinstance(family, str):
            if family not in self._family_row:
                raise KeyError(family)
            row = self._family_row[family]
        else:
            row = int(family)
        if row < 0 or row >= self.n_families:
            raise IndexError(f"family row {row} outside [0, {self.n_families})")
        with self._lock:
            if row in self._cache:
                self._cache.move_to_end(row)
                return self._cache[row]
        start = int(self.offsets[row])
        end = int(self.offsets[row + 1])
        blob = self._read_exact(end - start, start)
        if len(blob) != end - start:
            raise IOError(f"short read for family row {row}")
        payload = decode_family_payload(_decompress_frame(blob))
        with self._lock:
            self._cache[row] = payload
            self._cache.move_to_end(row)
            while len(self._cache) > self._cache_size:
                self._cache.popitem(last=False)
        return payload
