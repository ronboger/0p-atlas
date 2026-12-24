"""Read-only structural families, placements, discovery tables and profile tracks."""

from __future__ import annotations

import csv
import ctypes
import gzip
import hashlib
import io
import json
import logging
import math
import os
import re
import struct
import sys
import weakref
import zipfile
from collections import OrderedDict, defaultdict, deque
from concurrent.futures import Future, ThreadPoolExecutor
from copy import deepcopy
from dataclasses import dataclass
from numbers import Integral
from pathlib import Path
from threading import BoundedSemaphore, Lock

import numpy as np

try:
    import zstandard as zstd
except ImportError:  # pragma: no cover
    zstd = None

from atlas_export_reader import (
    AtlasPhyloLookup,
    FLAG_LOO_OUTLIER,
    UNPLACED_FAMILY,
    is_luca_candidate,
)
from meta_index import CAS13_BENCHMARK_REFERENCES, CAS13_REFERENCES, crispr_catalog

# Optional producer discovery helpers (for on-the-fly core-loss annotations when present).
_EXPORT_SRC = os.environ.get("AFDB_PHYLO_SRC", "/data/ron/afdb_phylo_atlas/src")
build_leaf_table = core_site_loss = fisher_one_sided = parse_newick = None
if Path(_EXPORT_SRC).is_dir():
    sys.path.insert(0, _EXPORT_SRC)
    try:
        from discovery import build_leaf_table, core_site_loss, fisher_one_sided, parse_newick
    except ImportError:
        build_leaf_table = core_site_loss = fisher_one_sided = parse_newick = None
    finally:
        sys.path.remove(_EXPORT_SRC)

DEFAULT_PHYLO_DIR = Path(os.environ.get("AFDB_PHYLO_DIR", "/data/ron/afdb_phylo_atlas/prod_bidir3d"))
AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
_AFDB_ROOT = Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect"))
_RESIDUE_DB = str(_AFDB_ROOT / "db" / "afdb_cluster_2m_0p_careflect")
_TOP32_TM_T = Path(os.environ.get("AFDB_ATLAS_DIR", _AFDB_ROOT / "atlas_data")) / "top32_tm_t.f32"
_AA_BYTES = np.frombuffer((AA_ORDER + "X" * (256 - len(AA_ORDER))).encode(), dtype=np.uint8)
_GAP_OPEN, _GAP_EXTEND = np.float32(21.0), np.float32(2.1)
_DEEP_GAP_OPEN1 = 21.0
_DEEP_GAP_EXTEND1 = 2.1
_DEEP_GAP_OPEN2 = 90.0
_DEEP_GAP_EXTEND2 = 0.15
_DEEP_CELL_BUDGET = 40_000_000
_DEEP_CAVEAT = "Structural relatives with shared domains or divergent architectures. Evolutionary direction is unresolved."
_TM_NEIGHBOR_MIN = float(np.float32(0.22))
_SUPERKINGDOMS = ("Bacteria", "Archaea", "Eukaryota", "Viruses", "Unknown")
_STATUS_LABELS = {
    "core_member": "Core family member",
    "multidomain_fusion": "Multi-domain fusion",
    "attached_member": "Attached domain",
    "singleton": "Structural singleton",
    "low_conf": "Low-confidence fold",
}
_BADGES = {
    "luca": "LUCA candidate",
    "nesting": "Cross-domain transfer",
    "invisible_sites": "Sequence-invisible sites",
    "ultra_stasis": "Ultra-stasis",
    "core_loss": "Conserved core loss",
    "fusions": "Fusion hub",
    "novel": "Novel family",
}
_DISCOVERY_SUFFIXES = {
    "luca": "luca", "nesting": "nesting", "invisible_sites": "invisible_sites",
    "ultra_stasis": "clock_families", "core_loss": "core_loss",
}


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def _finite(value, default=None):
    if value is None or (isinstance(value, str) and not value):
        return default
    value = float(value)
    return value if math.isfinite(value) else default


_BRANCH_SUPPORT_TREE_KEYS = ("joint_ml", "struct_ml", "struct_dist")
_NEWICK_TOKEN = re.compile(r"""\s+|'(?:[^']|'')*'|"(?:[^"]|"")*"|[^\s()\[\],:;'"]+|.""")
_NEWICK_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def _inspect_newick_supports(
    newick: str | None, upper: float | None = None, *, root_arity: int | None = None,
) -> tuple[int, int]:
    """Count supported and total unrooted internal splits in a Newick tree."""
    def valid(value):
        return value is not None and math.isfinite(value) and (upper is None or 0.0 <= value <= upper)

    newick = newick or ""
    n_supported = n_internal = depth = pos = root_children = 0
    root_child_labels = []
    label_pending = False
    while pos < len(newick):
        if newick[pos] == "[":
            comment_depth = 1
            pos += 1
            while pos < len(newick) and comment_depth:
                if newick[pos] == "[":
                    comment_depth += 1
                elif newick[pos] == "]":
                    comment_depth -= 1
                pos += 1
            if comment_depth:
                return 0, 0
            continue

        match = _NEWICK_TOKEN.match(newick, pos)
        token = match.group()
        pos = match.end()
        if token.isspace():
            continue
        if token == ";":
            break
        if token in ("'", '"', "]"):
            return 0, 0
        if token == "(":
            if depth == 0:
                root_children = 1
            depth += 1
        elif token == ")":
            depth -= 1
            if depth < 0:
                return 0, 0
            # The outermost close is the serialization root, which has no parent edge.
            label_pending = depth > 0
            if label_pending:
                n_internal += 1
            if depth == 1:
                root_child_labels.append(None)
            continue
        elif token == "," and depth == 1:
            root_children += 1
        elif label_pending and token not in (":", ","):
            label = token[1:-1].strip() if token.startswith(("'", '"')) else token
            value = float(label) if _NEWICK_NUMBER.fullmatch(label) else math.nan
            n_supported += valid(value)
            if depth == 1:
                root_child_labels[-1] = value
        label_pending = False
    if depth or (root_arity is not None and root_children != root_arity):
        return 0, 0
    if root_children == 2 and root_child_labels:
        # Contract the midpoint root. Two internal children share one split;
        # a root next to a leaf divides a terminal edge.
        n_internal -= 1
        n_supported -= sum(map(valid, root_child_labels))
        labels = [value for value in root_child_labels if value is not None]
        if len(root_child_labels) == 2 and labels:
            n_supported += valid(labels[0]) and all(value == labels[0] for value in labels)
    return n_supported, n_internal


def _branch_support_summary(trees: dict, branch_stats: dict | None) -> tuple[bool, dict]:
    sh_meta = (branch_stats or {}).get("sh_alrt") or {}
    dist_meta = (branch_stats or {}).get("distance_bootstrap") or {}
    branch_supports = dict.fromkeys(_BRANCH_SUPPORT_TREE_KEYS)
    for key in _BRANCH_SUPPORT_TREE_KEYS:
        newick = trees.get(key)
        meta = dist_meta if key == "struct_dist" else sh_meta
        if not newick or not isinstance(meta, dict) or not isinstance(meta.get("trees"), dict):
            continue
        tree_meta = meta["trees"].get(key)
        if not isinstance(tree_meta, dict):
            continue
        if any(field in meta and field in tree_meta and tree_meta[field] != meta[field]
               for field in ("method", "newick_scale")):
            continue
        meta = {**meta, **tree_meta}
        method = meta.get("method", "Block bootstrap" if key == "struct_dist" else "SH-aLRT")
        scale = meta.get("newick_scale", "fraction")
        if method not in ("SH-aLRT", "Block bootstrap", "TBE") or scale not in ("fraction", "percent"):
            continue
        if any(field in meta and (type(meta[field]) is not int or meta[field] <= 0)
               for field in ("reps", "block")):
            continue
        if "circular" in meta and not isinstance(meta["circular"], bool):
            continue
        upper = 1.0 if scale == "fraction" else 100.0
        n_supported, n_internal = _inspect_newick_supports(newick, upper, root_arity=3)
        if n_internal > 0 and n_supported == n_internal:
            branch_supports[key] = {
                "method": method,
                "newick_scale": scale,
                "reps": meta.get("reps"),
                "block": meta.get("block"),
                "circular": meta.get("circular"),
                "n_supported": n_supported,
                "n_internal": n_internal,
            }
            if key == "struct_dist":
                branch_supports[key].update({field: meta[field] for field in ("builder", "seed") if field in meta})
    return any(v is not None for v in branch_supports.values()), branch_supports


def _distance_builder_id(builder):
    if isinstance(builder, str):
        builder = builder.strip().lower()
        if builder in ("bme", "bme+nni", "bme+nni+spr"):
            return "bme"
        if builder in ("bionj", "nj"):
            return builder
    return None


def _branch_support_note(tree_supports, fallback):
    groups = defaultdict(list)
    unsupported = []
    for tree, support in tree_supports.items():
        if support is None:
            unsupported.append(tree)
            continue
        method = support["method"]
        notes = [
            "Values are on the fraction scale (0.0000–1.0000). Multiply by 100 for %."
            if support["newick_scale"] == "fraction" else "Values are on the percent scale (0–100)."
        ]
        run_details = []
        if support["reps"] is not None:
            reps = support["reps"]
            rep_count = f"{reps:,}" if isinstance(reps, Integral) else str(reps)
            circular = "circular " if support["circular"] else ""
            run_details.append(f"{rep_count} {circular}block replicates")
        if support["block"] is not None:
            run_details.append(f"block length {support['block']}")
        if run_details:
            notes.append("Support settings were " + ", ".join(run_details) + ".")
        if support.get("builder"):
            notes.append(f"Tree builder used for replicates was {support['builder']}.")
        if support.get("column_grid") == "query":
            notes.append("Each replicate resamples the full query grid with one shared block draw across all pairs. "
                         "Draws missing mapped overlap for any pair are discarded. "
                         "Support is the fraction of valid replicates recovering each unrooted split. "
                         "A split at the midpoint root is labeled once.")
        groups[method, " ".join(notes)].append(tree)
    if not groups:
        return fallback
    parts = [f"{method} branch supports are included in {', '.join(trees)}. {notes}"
             for (method, notes), trees in groups.items()]
    if unsupported:
        verb = "carries" if len(unsupported) == 1 else "carry"
        parts.append(f"{', '.join(unsupported)} {verb} branch lengths only.")
    return " ".join(parts)


def _track(values, digits):
    # Cast before rounding so the serialized floats have the intended precision.
    values = np.asarray(values, dtype=np.float64)
    return np.nan_to_num(values, nan=0, posinf=0, neginf=0).round(digits).tolist()


def _clean_name(name):
    return " ".join(name.replace("_", " ").split())


def _informative_title(title):
    return bool(title and not title.casefold().startswith(
        ("uncharacterized protein", "uncharacterised protein", "hypothetical protein", "unknown protein")
    ))



def _search_name(name):
    return " ".join(re.sub(r"[_-]+", " ", name or "").casefold().split())


_CRYPTIC_CODE_RE = re.compile(
    r"^(?:(?:duf|upf)\d+[a-z]?|[a-z][a-z0-9]{1,8} [nc](?: \d+)?|zf [a-z0-9]+|"
    r"[a-z]{2,4} (?:ribbon|finger|box|motif|repeat|fold|dom|domain))$",
    re.I,
)
_GENERIC_QUAL_RE = re.compile(r"\b(?:domain containing|repeat containing|unknown function|uncharacteri[sz]ed|hypothetical)\b", re.I)
_BARE_CLASS_RE = re.compile(
    r"^(?:(?:putative|probable|predicted)\s+)*"
    r"(?:(?:hnh|ruvc|serine|cysteine|metallo|type [ivx]+)\s+)?"
    r"(?:endonuclease|exonuclease|nuclease|ribonuclease|transposase|hydrolase|transferase|"
    r"kinase|peptidase|protease|oxidoreductase|methyltransferase|atpase|gtpase|helicase|"
    r"ligase|isomerase|lyase|phosphatase|transporter|receptor|protein|enzyme)$",
    re.I,
)


def _name_specificity(name):
    if not name or not name.strip():
        return 0
    text = _search_name(name)
    if not _informative_title(text) or text.startswith(("domain containing protein", "protein of unknown function")):
        return 0
    if _GENERIC_QUAL_RE.search(text) or _CRYPTIC_CODE_RE.match(text):
        return 1
    words = text.split()
    if len(words) == 1:
        return 1
    if _BARE_CLASS_RE.fullmatch(text):
        return 2
    return 2 if len(words) <= 2 else 3


def _choose_family_display_name(pfam_name, pgap_name, rep_title, fid):
    names = (pfam_name, pgap_name, rep_title)
    best = max(names, key=_name_specificity)
    return best if _name_specificity(best) else f"Uncharacterized structural family #{fid}"

def _load_ca_feat():
    """Load the on-the-fly Cα featurizer.

    When ATLAS_FEAT_LIB points to a shared library exporting ``ca_feat_dim`` and
    ``ca_feat``, use that plugin; otherwise load the bundled 55D featurizer.
    The returned callable carries its output dimension on ``.dim``.
    """
    plugin_path = os.environ.get("ATLAS_FEAT_LIB", "").strip()
    try:
        if plugin_path:
            lib = ctypes.CDLL(plugin_path)
            dim_fn = lib.ca_feat_dim
            dim_fn.argtypes = []
            dim_fn.restype = ctypes.c_int
            dim = int(dim_fn())
            if dim <= 0:
                return None
            featurize = lib.ca_feat
        else:
            lib = ctypes.CDLL(str(Path(__file__).resolve().parent / "bin/libfast_ca_feat.so"))
            dim = 55
            featurize = lib.ca_feat55
    except (OSError, AttributeError):
        return None
    featurize.argtypes = [np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS"), ctypes.c_int,
                          np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS"),
                          np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")]
    featurize.restype = ctypes.c_int
    featurize.dim = dim
    return featurize


class _ResidueStore:
    """Per-residue descriptors, amino acids and confidence.

    Descriptors come from .feat_u8 and .rscale_f32 when both files exist. Otherwise, or with
    ATLAS_ONTHEFLY_FEAT=1 / ATLAS_FEAT_LIB, the int8 codes and scales are computed from .ca
    and kept in an LRU cache.
    """

    def __init__(self, prefix, n_proteins, cache_bytes=64 << 20):
        meta = np.memmap(prefix + ".meta", dtype=np.uint8, mode="r")
        magic, n, _, dim, _, total = struct.unpack_from("<8sIIIIQ", meta)
        if magic[:6] != b"0PDBv4" or n != n_proteins or dim <= 0:
            raise ValueError(f"{prefix}: unexpected 0PDBv4 metadata header")
        self.dim = int(dim)
        self.domains = np.frombuffer(meta, dtype=np.dtype({
            "names": ["offset", "length"], "formats": ["<u8", "<u2"], "offsets": [0, 14], "itemsize": 32
        }), count=n, offset=64)
        plugin_set = bool(os.environ.get("ATLAS_FEAT_LIB", "").strip())
        self.on_the_fly = (plugin_set
                           or os.environ.get("ATLAS_ONTHEFLY_FEAT") == "1"
                           or not all(os.path.exists(prefix + ext) for ext in (".feat_u8", ".rscale_f32")))
        self._featurize = _load_ca_feat() if self.on_the_fly else None
        if self.on_the_fly:
            feat_dim = int(getattr(self._featurize, "dim", 55)) if self._featurize is not None else 0
            if self._featurize is None or feat_dim <= 0:
                raise OSError("Computing features from .ca needs bin/libfast_ca_feat.so (run `make`) or a valid ATLAS_FEAT_LIB")
            if not plugin_set and self.dim != feat_dim:
                raise OSError(f"Bundled featurizer expects {feat_dim}D database, found {self.dim}D")
            self.dim = feat_dim
        self._cache_limit = cache_bytes
        self._cache_size = 0
        self._cache = OrderedDict()
        self._cache_lock = Lock()
        sources = ((".ca", 12),) if self.on_the_fly else ((".feat_u8", self.dim), (".rscale_f32", 4))
        self.files = []
        try:
            for suffix, stride in (*sources, (".aa", 1), (".conf_u8", 1)):
                fd = os.open(prefix + suffix, os.O_RDONLY)
                self.files.append((fd, stride))
                if os.fstat(fd).st_size != total * stride:
                    raise ValueError(f"{prefix}{suffix}: unexpected file size")
        except BaseException:
            self.close()
            raise

    def close(self):
        for fd, _ in self.files:
            os.close(fd)
        self.files.clear()
        self._cache.clear()

    @staticmethod
    def _read(fd, size, start):
        # Like the Cα reader, use pread so cold ZFS reads release the GIL.
        block = bytearray()
        while len(block) < size:
            chunk = os.pread(fd, size - len(block), start + len(block))
            if not chunk:
                raise OSError("short read of residue data")
            block.extend(chunk)
        return block

    def _codes(self, dom_id, ca, length):
        """Descriptor codes and scales from planar Cα coordinates. The ctypes call releases the GIL."""
        codes, scale = np.empty((length, self.dim), np.uint8), np.empty(length, np.float32)
        if self._featurize(np.frombuffer(ca, "<f4"), length, codes, scale):
            raise OSError(f"could not compute features for protein {dom_id}")
        return codes, scale

    def chain(self, dom_id, expected_length):
        offset, length = map(int, self.domains[dom_id])
        if length != expected_length:
            raise ValueError(f"Feature store and Atlas lengths disagree for protein {dom_id}")
        entry = None
        if self.on_the_fly:
            with self._cache_lock:
                entry = self._cache.get(dom_id)
                if entry is not None:
                    self._cache.move_to_end(dom_id)
        if entry is None:
            *features, aa, conf = [self._read(fd, length * stride, offset * stride) for fd, stride in self.files]
            aa, conf = np.frombuffer(aa, np.uint8), np.frombuffer(conf, np.uint8)
            if self.on_the_fly:
                entry = *self._codes(dom_id, features[0], length), aa, conf
                size = sum(a.nbytes for a in entry)
                with self._cache_lock:
                    if dom_id not in self._cache and size <= self._cache_limit:
                        self._cache[dom_id] = entry
                        self._cache_size += size
                        while self._cache_size > self._cache_limit:
                            _, old = self._cache.popitem(last=False)
                            self._cache_size -= sum(a.nbytes for a in old)
            else:
                entry = (np.frombuffer(features[0], np.uint8).reshape(length, self.dim),
                         np.frombuffer(features[1], "<f4"), aa, conf)
        codes, scale, aa, conf = entry
        desc = codes.astype(np.float32)
        desc -= 90.0
        desc *= scale[:, None]
        return desc, aa, 50.0 + conf.astype(np.float32) * (30.0 / 255)


class IncomingDomainStore:
    """Resident reverse CSR offsets with on-demand reads of packed edge rows."""

    _dtype = np.dtype([
        ("source_id", "<u4"), ("q_start", "<u2"), ("q_end", "<u2"),
        ("t_start", "<u2"), ("t_end", "<u2"), ("k", "<u2"), ("kh", "<u2"),
        ("tm_q", "u1"), ("tm_t", "u1"), ("lr_q", "u1"), ("lr_t", "u1"),
    ])

    def __init__(self, directory, n_proteins=None):
        directory = Path(directory)
        manifest = _json(directory / "incoming_domain.json")
        if not isinstance(manifest, dict) or manifest.get("schema") != "afdb_incoming_domain_v1":
            raise ValueError("unsupported incoming domain index schema")
        n, self.n_edges = manifest["n_proteins"], manifest["n_edges"]
        if (type(n) is not int or type(self.n_edges) is not int or n < 0
                or not 0 <= self.n_edges <= np.iinfo(np.uint32).max
                or (n_proteins is not None and n != n_proteins)):
            raise ValueError("invalid incoming domain index counts")
        offset_path = directory / "incoming_domain.offsets.u32"
        if offset_path.stat().st_size != (n + 1) * 4:
            raise ValueError("incorrect incoming domain offsets file size")
        self.offsets = np.fromfile(offset_path, dtype="<u4")
        if (len(self.offsets) != n + 1 or self.offsets[0] != 0 or self.offsets[-1] != self.n_edges
                or np.any(self.offsets[1:] < self.offsets[:-1])):
            raise ValueError("invalid incoming domain offsets")
        self._fd = os.open(directory / "incoming_domain.edges.bin", os.O_RDONLY)
        try:
            if os.fstat(self._fd).st_size != self.n_edges * self._dtype.itemsize:
                raise ValueError("incorrect incoming domain edges file size")
        except BaseException:
            self.close()
            raise
        self.signature = object()

    def close(self):
        if self._fd is not None:
            os.close(self._fd)
            self._fd = None

    def incoming_edges(self, target_dom_id: int) -> dict[str, np.ndarray] | None:
        if not 0 <= target_dom_id < len(self.offsets) - 1:
            return None
        start, end = map(int, self.offsets[target_dom_id:target_dom_id + 2])
        if start == end:
            return None
        offset = start * self._dtype.itemsize
        size = (end - start) * self._dtype.itemsize
        raw = bytearray()
        while len(raw) < size:
            chunk = os.pread(self._fd, size - len(raw), offset + len(raw))
            if not chunk:
                raise OSError("short read of incoming domain edges")
            raw.extend(chunk)
        edges = np.frombuffer(raw, dtype=self._dtype)
        return {
            "tids": edges["source_id"], "k": edges["k"], "kh": edges["kh"],
            "q_start": edges["t_start"], "q_end": edges["t_end"],
            "t_start": edges["q_start"], "t_end": edges["q_end"],
            "tm_q": edges["tm_t"].astype(np.float32) / 255,
            "tm_t": edges["tm_q"].astype(np.float32) / 255,
            "lr_q": edges["lr_t"].astype(np.float32) / 255,
            "lr_t": edges["lr_q"].astype(np.float32) / 255,
        }


class DeepResiduesUnavailable(RuntimeError):
    pass


def _load_gotoh(deep=False):
    try:
        lib = ctypes.CDLL(str(Path(__file__).resolve().parent / "bin/libfast_star_msa.so"))
        gotoh = lib.gotoh_local_deep if deep else lib.gotoh_local
    except (OSError, AttributeError):
        return None
    gotoh.argtypes = [np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS"),
                      ctypes.c_int, ctypes.c_int, *([ctypes.c_float] * (4 if deep else 2)),
                      np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")]
    gotoh.restype = ctypes.c_int
    return gotoh


def _local_blas_threads():
    # OpenBLAS can limit threads per caller. Keep the Atlas's other BLAS users
    # on their existing settings while the alignment workers run concurrently.
    try:
        library = ctypes.CDLL(np._core._multiarray_umath.__file__)
        threads = library.openblas_set_num_threads_local
    except (AttributeError, OSError):
        return None
    threads.argtypes = [ctypes.c_int]
    threads.restype = ctypes.c_int
    return threads


def _numpy_gotoh(scores):
    """Affine local alignment with independent DP cells computed on each anti-diagonal."""
    nq, nt = scores.shape
    mapping = np.full(nq, -1, dtype=np.int32)
    if not scores.size:
        return mapping
    shape = nq + 1, nt + 1
    h = np.zeros(shape, np.float32)
    up, left = (np.full(shape, -np.inf, np.float32) for _ in range(2))
    trace = np.zeros(shape, np.uint8)
    for diag in range(2, nq + nt + 1):
        i = np.arange(max(1, diag - nt), min(nq, diag - 1) + 1)
        j = diag - i
        ou, eu = h[i - 1, j] - _GAP_OPEN, up[i - 1, j] - _GAP_EXTEND
        ol, el = h[i, j - 1] - _GAP_OPEN, left[i, j - 1] - _GAP_EXTEND
        u, l = np.maximum(ou, eu), np.maximum(ol, el)
        up[i, j], left[i, j] = u, l
        match = h[i - 1, j - 1] + scores[i - 1, j - 1]
        gap = np.maximum(u, l)
        value = np.maximum(match, gap)
        h[i, j] = np.maximum(0, value)
        trace[i, j] = np.where(value > 0, np.where(match >= gap, 1, np.where(l > u, 3, 2)), 0)
        trace[i, j] |= (4 * (eu > ou) + 8 * (el > ol)).astype(np.uint8)
    i, j = divmod(int(h.argmax()), nt + 1)
    state = 0
    while i and j:
        cell = int(trace[i, j])
        state = state or cell & 3
        if state == 1:
            mapping[i - 1] = j - 1
            i, j, state = i - 1, j - 1, 0
        elif state == 2:
            i, state = i - 1, 2 if cell & 4 else 0
        elif state == 3:
            j, state = j - 1, 3 if cell & 8 else 0
        else:
            break
    return mapping


def _numpy_gotoh_deep(scores, open1=_DEEP_GAP_OPEN1, extend1=_DEEP_GAP_EXTEND1,
                      open2=_DEEP_GAP_OPEN2, extend2=_DEEP_GAP_EXTEND2):
    """Local alignment with two independent affine gap states in each direction."""
    nq, nt = scores.shape
    mapping = np.full(nq, -1, dtype=np.int32)
    if not scores.size:
        return mapping
    # Roll the score states across anti-diagonals and retain one traceback byte per cell.
    h, prev, diag = np.zeros((3, nq + 1), np.float32)
    gaps, old_gaps = np.full((2, 4, nq + 1), -np.inf, np.float32)
    trace = np.empty((nq, nt), dtype=np.uint8)
    opens = np.array([open1, open1, open2, open2], np.float32)[:, None]
    extends = np.array([extend1, extend1, extend2, extend2], np.float32)[:, None]
    step_up = np.array([1, 0, 1, 0], dtype=np.intp)[:, None]
    gap_ids = np.arange(4)[:, None]
    extend_bits = (8 << gap_ids).astype(np.uint8)
    best, best_i, best_j = 0.0, 0, 0
    for d in range(2, nq + nt + 1):
        i = np.arange(max(1, d - nt), min(nq, d - 1) + 1)
        j = d - i
        starts = prev[i - step_up] - opens
        continuations = old_gaps[gap_ids, i - step_up] - extends
        values = np.maximum(starts, continuations)
        gaps[:, i] = values
        match = diag[i - 1] + scores[i - 1, j - 1]
        gap_choice = values.argmax(axis=0)
        gap = np.take_along_axis(values, gap_choice[None, :], axis=0)[0]
        value = np.maximum(match, gap)
        h[i] = np.maximum(0, value)
        directions = np.where(value > 0, np.where(match >= gap, 1, gap_choice + 2), 0).astype(np.uint8)
        trace[i - 1, j - 1] = directions | np.bitwise_or.reduce(
            np.where(continuations > starts, extend_bits, np.uint8(0)), axis=0)
        peak = int(value.argmax())
        if value[peak] > best or (value[peak] == best and i[peak] < best_i):
            best, best_i, best_j = value[peak], int(i[peak]), int(j[peak])
        # An up/left predecessor on the current diagonal's boundary is outside the matrix.
        h[i[0] - 1] = 0
        gaps[:, i[0] - 1] = -np.inf
        if i[-1] < nq:
            h[i[-1] + 1] = 0
            gaps[:, i[-1] + 1] = -np.inf
        h, prev, diag = diag, h, prev
        gaps, old_gaps = old_gaps, gaps

    i, j, state = best_i, best_j, 0
    while i and j:
        cell = int(trace[i - 1, j - 1])
        state = state or (cell & 7)
        if state == 0:
            break
        if state == 1:
            mapping[i - 1] = j - 1
            i, j, state = i - 1, j - 1, 0
        else:
            i -= int(state % 2 == 0)
            j -= int(state % 2 == 1)
            state = state if cell & (8 << (state - 2)) else 0
    return mapping


@dataclass
class _DeepHit:
    dom_id: int
    length: int
    family_id: str | None
    role: str
    direction: str
    q_span: tuple[int, int] | None
    t_span: tuple[int, int] | None
    metrics: dict


@dataclass
class _DeepAlignment:
    hit: _DeepHit
    mapping: np.ndarray
    target: np.ndarray
    aa: np.ndarray
    conf: np.ndarray
    cc: np.ndarray
    blocks: list[dict]


def _top32_deep_edges(s, dom_id):
    columns = {
        "tids": getattr(s, "top_t", None),
        "tm_q": getattr(s, "top_tm_q", None),
        "lr_q": getattr(s, "top_lrlddt_q", getattr(s, "top_lr_q", None)),
        "k": getattr(s, "top_k", getattr(s, "top_k_aln", None)),
        "kh": getattr(s, "top_kh", getattr(s, "top_kh_aln", None)),
    }
    if any(values is None for values in columns.values()):
        return None
    row = {key: values[dom_id] for key, values in columns.items()}
    tm_t = getattr(s, "top_tm_t", None)
    if tm_t is not None:
        row["tm_t"] = tm_t[dom_id]
    else:
        # The server's State leaves target-normalized TM scores on disk.
        dtype = np.dtype("<f4")
        row_bytes = len(row["tids"]) * dtype.itemsize
        try:
            with _TOP32_TM_T.open("rb") as handle:
                if os.fstat(handle.fileno()).st_size != len(s.top_t) * row_bytes:
                    return None
                raw = os.pread(handle.fileno(), row_bytes, dom_id * row_bytes)
        except OSError:
            return None
        if len(raw) != row_bytes:
            return None
        row["tm_t"] = np.frombuffer(raw, dtype=dtype)
    return row


def _eligible_deep_edges(row, dom_id, lengths, *, quantized=False):
    """Yield coherent, gated edge metrics in displayed-query orientation."""
    ids = row["tids"]
    idx = np.flatnonzero((ids != dom_id) & (ids >= 0) & (ids < len(lengths)))
    lq, lt = int(lengths[dom_id]), lengths[ids[idx]]
    short, long = np.minimum(lq, lt), np.maximum(lq, lt)
    k, kh = row["k"][idx], row["kh"][idx]
    tm_q, tm_t, lr_q = (row[key][idx] for key in ("tm_q", "tm_t", "lr_q"))
    target_lr = row.get("lr_t")
    lr_t = lr_q if target_lr is None else target_lr[idx]
    short_tm = np.where(lq <= lt, tm_q, tm_t)
    short_lr = np.where(lq <= lt, lr_q, lr_t)
    min_tm, min_lr = np.minimum(tm_q, tm_t), np.minimum(lr_q, lr_t)
    embedded = short < 0.75 * long
    cov, conf = k / np.maximum(1, short), kh / np.maximum(1, k)
    # Incoming CSR records store lround(255 * score); allow the exact half-ULP tolerance
    # on lower thresholds so boundary-quantized records retained by C++ are not dropped.
    eps = (0.5 / 255.0 + 1e-6) if quantized else 0.0
    common = ((short > 0) & (kh <= k)
              & (k >= np.minimum(60, (4 * short.astype(np.int64) + 4) // 5))
              & (kh >= np.minimum(36, (3 * short.astype(np.int64) + 4) // 5)) & (conf >= 0.50)
              & np.isfinite(tm_q) & np.isfinite(tm_t) & np.isfinite(lr_q) & np.isfinite(lr_t))
    strong = embedded & (short_tm >= 0.36 - eps) & (short_lr >= 0.25 - eps) & (cov >= 0.35)
    rescue = embedded & (short_tm >= 0.28 - eps) & (short_lr >= 0.38 - eps) & (cov >= 0.30)
    multidomain = (embedded & (k >= 220) & (cov >= 0.60) & (conf >= 0.60)
                   & (short_tm >= 0.26 - eps) & (short_lr >= 0.23 - eps)
                   & ((short_tm + short_lr) >= 0.54 - 2.0 * eps))
    peer = ~embedded & (min_tm >= 0.26 - eps) & (min_tm < 0.55) & (min_lr >= 0.28 - eps) & (cov >= 0.40)
    quality = (0.42 * np.where(embedded, short_tm, min_tm)
               + 0.30 * np.where(embedded, short_lr, min_lr) + 0.16 * cov + 0.12 * conf)
    extent = np.where((lt < 0.75 * lq) & (lq >= 300), np.minimum(1.0, k / 100.0), 1.0)
    ranking = quality * extent
    for i in np.flatnonzero(common & (strong | rescue | multidomain | peer)):
        j = idx[i]
        q_span = t_span = None
        if "q_start" in row:
            qs, qe, ts, te = (int(row[key][j]) for key in ("q_start", "q_end", "t_start", "t_end"))
            if not (0 <= qs <= qe < lq and 0 <= ts <= te < lt[i]):
                continue
            q_span, t_span = (qs, qe), (ts, te)
        yield int(ids[j]), q_span, t_span, {
            "tm_q": float(tm_q[i]), "tm_t": float(tm_t[i]), "lr_q": float(lr_q[i]),
            "lr_t": None if target_lr is None else float(lr_t[i]),
            "k": int(k[i]), "kh": int(kh[i]), "cov": float(cov[i]), "conf": float(conf[i]),
            "rank_score": float(ranking[i]),
        }


def _deep_span_clusters(spans_by_row):
    """Assign intervals to the best matching existing cluster representative."""
    representatives, groups = [], []
    for spans in spans_by_row:
        memberships = []
        for start, end in spans:
            best, cluster = 0.60, None
            for i, (lo, hi) in enumerate(representatives):
                overlap = max(0, min(end, hi) - max(start, lo) + 1)
                iou = overlap / (max(end, hi) - min(start, lo) + 1)
                if iou >= best and (cluster is None or iou > best):
                    best, cluster = iou, i
            if cluster is None:
                cluster = len(representatives)
                representatives.append((start, end))
            if cluster not in memberships:
                memberships.append(cluster)
        groups.append(memberships)
    return groups


def _diverse_deep_hits(hits, spans, limit):
    groups = _deep_span_clusters(spans)
    # Balance across architectural roles first (larger_host, compact_domain, distant_homolog),
    # then alternate between outgoing/reciprocal and incoming-only sub-queues inside each
    # role so abundant same-role outgoing fragments cannot starve incoming ancestral domains
    # sharing the same span cluster.
    role_buckets = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for i, (hit, clusters) in enumerate(zip(hits, groups, strict=True)):
        is_incoming = hit.direction == "in"
        for cluster in clusters or [None]:
            role_buckets[hit.role][is_incoming][cluster].append(i)
    selected = {}
    family_counts, span_counts = defaultdict(int), defaultdict(int)
    full_span_cap = max(2, limit // 3)
    for family_cap, compact_cap, full_cap in ((2, 3, full_span_cap), (4, 6, math.inf), (math.inf, math.inf, math.inf)):
        role_queues = deque(
            deque(
                deque(deque(rows) for rows in clusters.values())
                for clusters in source_buckets.values()
            )
            for source_buckets in role_buckets.values()
        )
        while role_queues and len(selected) < limit:
            source_queues = role_queues.popleft()
            picked = False
            while source_queues and not picked:
                cluster_queues = source_queues.popleft()
                while cluster_queues and not picked:
                    rows = cluster_queues.popleft()
                    while rows:
                        i = rows.popleft()
                        hit = hits[i]
                        family = hit.family_id
                        is_incoming = hit.direction == "in"
                        cap = compact_cap if hit.role == "compact_domain" else full_cap
                        if (i in selected or (family is not None and family_counts[family] >= family_cap)
                                or any(span_counts[(hit.role, is_incoming, cluster)] >= cap for cluster in groups[i])):
                            continue
                        selected[i] = None
                        if family is not None:
                            family_counts[family] += 1
                        for cluster in groups[i]:
                            span_counts[(hit.role, is_incoming, cluster)] += 1
                        picked = True
                        break
                    if rows:
                        cluster_queues.append(rows)
                if cluster_queues:
                    source_queues.append(cluster_queues)
            if source_queues:
                role_queues.append(source_queues)
        if len(selected) >= min(limit, len(hits)):
            break
    return list(selected)


def _deep_ca_consistent(query_ca, target_ca, q, t, primary_q, primary_t):
    # Sample along the trace to bound the cost of checking long domains.
    for other_q, other_t, cross_block in ((q, t, False), (primary_q, primary_t, True)):
        a = np.linspace(0, len(q) - 1, min(64, len(q)), dtype=np.intp)
        b = np.linspace(0, len(other_q) - 1, min(64, len(other_q)), dtype=np.intp)
        dq = np.linalg.norm(query_ca[q[a], None] - query_ca[other_q[b]][None, :], axis=2)
        dt = np.linalg.norm(target_ca[t[a], None] - target_ca[other_t[b]][None, :], axis=2)
        nonlocal_pairs = ((np.abs(q[a, None] - other_q[b]) >= 8)
                          & (np.abs(t[a, None] - other_t[b]) >= 8) & np.isfinite(dq) & np.isfinite(dt))
        if not nonlocal_pairs.any():
            return False
        dq, dt = dq[nonlocal_pairs], dt[nonlocal_pairs]
        tolerance = max(8.0, 0.25 * min(dq.mean(), dt.mean())) if cross_block else 4.0
        if np.abs(dq - dt).mean() > tolerance:
            return False
    return True


def _deep_tracks(query_aa, alignments):
    width = len(query_aa)
    hits = len(alignments)
    aligned = np.full((hits, width), -1, dtype=np.int16)
    mapped = np.zeros((hits, width), dtype=bool)
    eligible = np.zeros(width, dtype=np.int32)
    cc_sum = np.zeros(width)
    conf_sum = np.zeros(width)
    families = defaultdict(list)
    for i, a in enumerate(alignments):
        for block in a.blocks:
            eligible[block["q_start"] - 1:block["q_end"]] += 1
        mask = mapped[i] = a.mapping >= 0
        aligned[i, mask] = a.aa[a.mapping[mask]]
        cc_sum += a.cc
        conf_sum[mask] += a.conf[a.mapping[mask]]
        families[(a.hit.family_id, None if a.hit.family_id is not None else a.hit.dom_id)].append(i)
    support = mapped.sum(axis=0)
    occ = support / np.maximum(eligible, 1)
    global_occ = support / max(hits, 1)
    cc = cc_sum / np.maximum(support, 1)
    mean_conf = conf_sum / np.maximum(support, 1)
    counts = np.stack([(aligned == j).sum(axis=0) for j in range(len(AA_ORDER))], axis=1)
    aa_count = counts.sum(axis=1, keepdims=True)
    freq = counts / np.maximum(aa_count, 1)
    logs = np.zeros_like(freq)
    np.log2(freq, out=logs, where=freq > 0)
    entropy = -(freq * logs).sum(axis=1)
    distinct = np.zeros(width, dtype=np.int32)
    for rows in families.values():
        distinct += mapped[rows].any(axis=0)

    step = max(1, (width + 1199) // 1200)
    sites = np.flatnonzero((support >= 8) & (distinct >= 3) & (occ >= 0.70) & (cc >= 0.85) & (entropy >= 2.8))
    sites = sites[np.argsort(-(cc[sites] * entropy[sites]), kind="stable")[:12]]
    invisible_sites = [
        {"col": i + 1, "cc": round(float(cc[i]), 3), "aa_entropy": round(float(entropy[i]), 3),
         "occ": round(float(occ[i]), 3), "support": int(support[i]),
         "note": "Structure remains conserved despite amino-acid variation"}
        for i in sites.tolist()
    ]

    def _pack_tracks(stride):
        packed = {"msa_width": width, "step": stride, "positions": list(range(1, width + 1, stride)),
                  "support": support[::stride].tolist(), "global_occ": _track(global_occ[::stride], 3),
                  "core_loss_cols": [], "invisible_sites": invisible_sites}
        for key, values, valid in (
            ("occ", occ, eligible > 0), ("cc", cc, support > 0),
            ("aa_entropy", entropy, (support >= 2) & (aa_count[:, 0] > 0)),
            ("mean_conf", mean_conf, support > 0),
        ):
            packed[key] = [v if ok else None for v, ok in zip(_track(values[::stride], 3), valid[::stride], strict=True)]
        return packed

    tracks = _pack_tracks(step)
    full_tracks = tracks if step == 1 else _pack_tracks(1)
    consensus, columns = [], []
    for i, ranked in enumerate(np.argsort(-counts, axis=1, kind="stable").tolist()):
        aas = [[AA_ORDER[j], round(float(freq[i, j]), 3)] for j in ranked if counts[i, j]] if support[i] >= 2 else []
        consensus.append(aas[0][0] if aas else "X")
        bits = round(max(0.0, math.log2(len(AA_ORDER)) - float(entropy[i])), 3) if aas else 0.0
        columns.append({"pos": i + 1, "bits": bits, "cc": round(float(cc[i]), 3) if support[i] else None, "aas": aas})

    chars = _AA_BYTES[np.maximum(aligned, 0)]
    chars[~mapped] = ord("-")
    sequences = [_AA_BYTES[query_aa].tobytes().decode("ascii"), *(row.tobytes().decode("ascii") for row in chars)]
    return tracks, full_tracks, {"profile_len": width, "consensus": "".join(consensus), "columns": columns}, sequences


def _deep_domain_trees(query, alignments, names):
    if len(alignments) < 2:
        return []
    mappings = np.stack([np.arange(len(query)), *(a.mapping for a in alignments)])
    features = [query, *(a.target for a in alignments)]
    mapped = (mappings >= 0).astype(np.int32)
    shared = mapped @ mapped.T
    overlap = (shared >= 40) & (2 * shared >= np.minimum.outer(shared.diagonal(), shared.diagonal()))
    spans = [[(b["q_start"], b["q_end"]) for b in a.blocks] for a in alignments]
    clusters = defaultdict(list)
    for i, memberships in enumerate(_deep_span_clusters(spans), start=1):
        for cluster in memberships:
            clusters[cluster].append(i)
    priority = list(dict.fromkeys(i for rows in sorted(clusters.values(), key=len, reverse=True) for i in rows))
    cliques = []
    for seed in priority:
        if not overlap[0, seed]:
            continue
        group = [0, seed]
        for i in priority:
            if i != seed and overlap[i, group].all():
                group.append(i)
        members = frozenset(group)
        if len(members) >= 3 and members not in cliques:
            cliques.append(members)

    candidates = []
    for clique in cliques:
        group = sorted(clique)
        non_q = group[1:]
        need = max(2, (len(non_q) + 1) // 2)
        columns = np.flatnonzero(mapped[non_q].sum(axis=0) >= need)
        if not len(columns):
            columns = np.flatnonzero(mapped[non_q].sum(axis=0) >= 2)
        if not len(columns):
            continue
        lo, hi = int(columns[0]) + 1, int(columns[-1]) + 1
        candidates.append((len(group), hi - lo, lo, hi, group, frozenset(non_q)))
    # Prefer larger cliques, then tighter domain cores; drop redundant overlapping cliques.
    candidates.sort(key=lambda c: (-c[0], c[1], c[2]))
    kept = []
    for _, _, lo, hi, group, mset in candidates:
        redundant = False
        for _, klo, khi, _, kmset in kept:
            jaccard = len(mset & kmset) / max(1, len(mset | kmset))
            inter = max(0, min(hi, khi) - max(lo, klo) + 1)
            union = max(1, max(hi, khi) - min(lo, klo) + 1)
            if jaccard >= 0.55 or (inter / union) >= 0.65:
                redundant = True
                break
        if not redundant:
            kept.append((lo, lo, hi, group, mset))
            if len(kept) >= 4:
                break
    # Show the richest (most-populated) conserved-domain tree first, breaking ties N-to-C.
    kept.sort(key=lambda k: (-len(k[3]), k[1], k[2]))

    trees = []
    pair_cosines = {}
    for _, lo, hi, group, _ in kept:
        n, width = len(group), len(query)
        rows, cols = np.tril_indices(n, k=-1)
        left, right = np.asarray(group)[rows], np.asarray(group)[cols]
        valid = (mapped[left] & mapped[right]).astype(bool)
        matrix = np.zeros((n, n))
        cosines = np.zeros(valid.shape)
        for p, (i, j, columns) in enumerate(zip(left, right, valid, strict=True)):
            if (i, j) not in pair_cosines:
                cos = np.einsum("ij,ij->i", features[i][mappings[i, columns]], features[j][mappings[j, columns]])
                distance = -math.log(max(0.05, min(1.0, float(cos.mean()))))
                pair_cosines[i, j] = cos, distance
            cos, distance = pair_cosines[i, j]
            matrix[rows[p], cols[p]] = matrix[cols[p], rows[p]] = distance
            cosines[p, columns] = cos
        members = [names[i] for i in group]
        (newick, _), build_tree, builder = _distance_tree_with_builder(matrix, members)
        region_id = f"dom_{len(trees) + 1}"
        support = None
        if n >= 4 and width >= 10:
            seed = int.from_bytes(hashlib.sha256(f"{names[0]}\0{region_id}".encode()).digest()[:8], "big")
            newick, support = _deep_tree_support(newick, members, build_tree, builder, cosines, valid, seed)
        trees.append({"id": region_id, "label": f"aa {lo}–{hi}", "q_span": [lo, hi],
                      "n_members": n, "members": members, "newick": newick,
                      "builder": _distance_builder_id(builder), "branch_supports": support})
    return trees


def _distance_tree_splits(newick, leaf_bits):
    """Map unrooted splits to insertion offsets in a generated distance-tree Newick."""
    n = len(leaf_bits)
    full = (1 << n) - 1
    splits, clades = {}, []
    expecting_leaf = False
    for match in _NEWICK_TOKEN.finditer(newick):
        token = match.group()
        if token == "(":
            clades.append(0)
        elif token == ")":
            side = clades.pop()
            if clades:
                clades[-1] |= side
                if 2 <= side.bit_count() <= n - 2:
                    # Canonicalize away the query. The two sides of a split at the
                    # midpoint root encode the same edge, so label only the first.
                    splits.setdefault(full ^ side if side & 1 else side, match.end())
        elif expecting_leaf:
            clades[-1] |= leaf_bits[token]
        expecting_leaf = token in ("(", ",")
    return splits


def _deep_tree_support(newick, members, build_tree, builder, cosines, valid, seed):
    reps, block, extra_draws = 100, 10, 25
    n, width = len(members), cosines.shape[1]
    leaf_bits = {name: 1 << i for i, name in enumerate(members)}
    if len(leaf_bits) != n:
        return newick, None
    splits = _distance_tree_splits(newick, leaf_bits)
    if not splits:
        return newick, None

    rng = np.random.default_rng(seed)
    weights = np.empty((reps + extra_draws, width))
    offsets = np.arange(block)
    for row in weights:
        starts = rng.integers(0, width, size=(width + block - 1) // block)
        columns = ((starts[:, None] + offsets) % width).ravel()[:width]
        row[:] = np.bincount(columns, minlength=width)
    # Every pair uses the same resampled columns. Draws with zero mapped
    # overlap in any pair cannot estimate all entries of the distance matrix.
    overlap = np.einsum("rq,pq->rp", weights, valid.astype(np.float64))
    keep = np.flatnonzero((overlap > 0).all(axis=1))[:reps]
    if len(keep) < reps:
        return newick, None
    means = np.einsum("rq,pq->rp", weights[keep], cosines) / overlap[keep]
    distances = -np.log(np.clip(means, 0.05, 1.0))
    rows, cols = np.tril_indices(n, k=-1)
    matrix = np.zeros((n, n))
    counts = dict.fromkeys(splits, 0)
    for draw in distances:
        matrix[rows, cols] = matrix[cols, rows] = draw
        replicate, _ = build_tree(matrix, members)
        for split in splits.keys() & _distance_tree_splits(replicate, leaf_bits).keys():
            counts[split] += 1

    annotated = newick
    for split, offset in sorted(splits.items(), key=lambda item: item[1], reverse=True):
        annotated = annotated[:offset] + f"{counts[split] / reps:.4f}" + annotated[offset:]
    return annotated, {
        "method": "Block bootstrap", "newick_scale": "fraction", "reps": reps, "block": block,
        "circular": True, "n_supported": len(splits), "n_internal": len(splits),
        "builder": builder, "column_grid": "query",
    }


def _midpoint_root_graph(graph, names):
    n = len(names)
    if n == 1:
        return names[0] + ";", [0]

    def farthest(start):
        stack = [(start, -1, 0.0, 0.0)]
        parents, leaves = {}, {}
        while stack:
            node, parent, distance, edge = stack.pop()
            parents[node] = (parent, edge)
            stack.extend((k, node, distance + length, length) for k, length in graph[node] if k != parent)
            if node < n and node != start:
                leaves[node] = distance
        end = max(leaves, key=leaves.get)
        return end, leaves[end], parents

    end, diameter, parents = farthest(farthest(0)[0])
    remaining = diameter / 2
    other, length = parents[end]
    while remaining > length and parents[other][0] != -1:
        remaining -= length
        end = other
        other, length = parents[end]
    remaining = min(remaining, length)
    order = []

    def render(node, parent, edge):
        if node < n:
            order.append(node)
            subtree = names[node]
        else:
            subtree = "(" + ",".join(render(k, node, length) for k, length in graph[node] if k != parent) + ")"
        return f"{subtree}:{edge:.8f}"

    return f"({render(end, other, remaining)},{render(other, end, length - remaining)});", order


def _neighbor_joining(distances, names):
    n = len(names)
    if n == 1:
        return names[0] + ";", [0]
    graph = [[] for _ in range(2 * n - 2)]

    def connect(a, b, length):
        length = float(length) if length >= 0 else 0.001
        graph[a].append((b, length))
        graph[b].append((a, length))

    active = list(range(n))
    distances = distances.copy()
    for joined in range(n, len(graph)):
        count = len(active)
        totals = distances.sum(axis=1)
        q = (count - 2) * distances - totals[:, None] - totals
        q[np.tril_indices(count)] = np.inf
        i, j = np.unravel_index(q.argmin(), q.shape)
        dij = distances[i, j]
        left = (dij + (totals[i] - totals[j]) / (count - 2)) / 2
        connect(active[i], joined, left)
        connect(active[j], joined, dij - left)
        keep = [k for k in range(count) if k != i and k != j]
        avg = (distances[i, keep] + distances[j, keep] - dij) / 2
        reduced = np.zeros((count - 1, count - 1))
        reduced[:-1, :-1] = distances[np.ix_(keep, keep)]
        reduced[-1, :-1] = reduced[:-1, -1] = avg
        distances, active = reduced, [active[k] for k in keep] + [joined]
    connect(*active, distances[0, 1])
    return _midpoint_root_graph(graph, names)


def _bmel_tree(distances, names, *, spr: bool = True):
    """Exact linear-space BME (+ BNNI, optional BSPR) with midpoint rooting via optional ``bmel``."""
    import bmel

    n = len(names)
    if n < 3:
        return _neighbor_joining(distances, names)
    D = np.array(distances, dtype=np.float64, order="C", copy=True)
    D = np.nan_to_num(0.5 * (D + D.T), nan=0.0, posinf=0.0, neginf=0.0)
    D = np.clip(D, 0.0, None)
    np.fill_diagonal(D, 0.0)
    dm = bmel.LazyDistanceMatrix.from_dense(D, ids=[str(x) for x in names])
    tr = bmel.bme(dm, threads=1)
    tr = bmel.nni(tr, dm, batch=False, threads=1)
    if spr and n <= 64:
        tr = bmel.spr(tr, dm, batch=False, threads=1)

    topo = tr.topology
    lengths = tr.lengths
    graph = [[] for _ in range(2 * n - 2)]
    node_id = {}
    next_internal = n
    for r in range(len(topo)):
        if r > 0 and int(topo[r, 0]) == 0:
            node_id[r] = int(topo[r, 1])
        else:
            node_id[r] = next_internal
            next_internal += 1

    def connect(a, b, length):
        edge = float(length) if length >= 0.0 else 0.0
        graph[a].append((b, edge))
        graph[b].append((a, edge))

    connect(0, node_id[0], lengths[0])
    for r in range(1, len(topo)):
        connect(node_id[r], node_id[int(topo[r, 2])], lengths[r])
    return _midpoint_root_graph(graph, names)


def _distance_tree_with_builder(distances, names):
    if len(names) >= 3:
        try:
            tree = _bmel_tree(distances, names, spr=True)
            return tree, _bmel_tree, "BME+NNI+SPR" if len(names) <= 64 else "BME+NNI"
        except ImportError:
            pass
    return _neighbor_joining(distances, names), _neighbor_joining, "NJ"


class _DistanceTree(tuple):
    """The Newick and leaf order, with the builder that produced them."""

    def __new__(cls, tree, builder=None):
        result = super().__new__(cls, tree)
        result.builder = builder
        return result


def _distance_tree(distances, names):
    """Build a midpoint-rooted structural tree: exact BME+NNI+SPR via ``bmel`` when installed, else NJ."""
    tree, _, builder = _distance_tree_with_builder(distances, names)
    return _DistanceTree(tree, builder)


@dataclass(slots=True)
class _Profile:
    index: int
    n_members: int
    width: int
    n_human: int
    dark_frac: float
    mean_cc: float
    counts: dict[str, int]
    rep: str
    tier: str | None
    pfam: dict | None
    pgap: dict | None
    annotation_name: str | None
    search_text: str

    @classmethod
    def from_row(cls, row):
        def hit(db):
            acc = row[f"{db}_top_acc"]
            if acc:
                return {"acc": acc, "name": row[f"{db}_top_name"], "evalue": _finite(row[f"{db}_evalue"])}
            return None

        pfam, pgap = hit("pfam39"), hit("pgap13")
        pfam_name = _clean_name(row["pfam39_top_name"])
        pgap_name = _clean_name(row["pgap13_top_name"])
        if pfam_name == "Pkinase":
            pfam_name = "Protein kinase (Pkinase)"
        counts = json.loads(row["superkingdom_counts"])
        rep = row["rep_accession"]
        search_text = "\0".join(_search_name(value) for value in
                                (pfam_name, row["pfam39_top_acc"], pgap_name, row["pgap13_top_acc"], rep))
        return cls(
            int(row["profile_idx"]), int(row["n_members"]), int(row["msa_width"]),
            int(row["n_human"]), _finite(row["dark_frac"], 0.0), _finite(row["mean_cc"], 0.0),
            {key: int(counts.get(key, 0)) for key in _SUPERKINGDOMS}, rep, row["novelty_tier"] or None,
            pfam, pgap, max((pfam_name, pgap_name), key=_name_specificity) or None, search_text,
        )


class _StockholmArchive:
    """Lazy O(1) reader for afdb_3d_novel.sto[.zst] and afdb_3d_bridge.sto[.zst]."""

    _TIER_FILES = {
        "novel": ("afdb_3d_novel.sto", "afdb_3d_novel.sto.zst"),
        "bridge": ("afdb_3d_bridge.sto", "afdb_3d_bridge.sto.zst"),
    }
    _TIER_MAP = {
        "strict_novel": "novel",
        "novel": "novel",
        "bridge": "bridge",
    }
    _GF_ID_RE = re.compile(rb"^#=GF ID\s+(?:AFDB3D_FAM_)?(\S+)", re.M)

    def __init__(self, profile_drop_dir: Path) -> None:
        self._dir = Path(profile_drop_dir)
        self._lock = Lock()
        self._closed = False
        self._paths: dict[str, Path] = {}
        for tier, candidates in self._TIER_FILES.items():
            for fname in candidates:
                path = self._dir / fname
                if path.is_file():
                    self._paths[tier] = path
                    break
        # tier -> (source_name, fd_or_None, bytes_or_None, {fid: (start, end)})
        self._loaded: dict[str, tuple[str, int | None, bytes | None, dict[str, tuple[int, int]]]] = {}

    def has_tier(self, novelty_tier: str | None) -> bool:
        tier = self._TIER_MAP.get(novelty_tier or "")
        if not tier or tier not in self._paths:
            return False
        path = self._paths[tier]
        return path.suffix != ".zst" or zstd is not None

    @classmethod
    def _index_buffer(cls, raw: bytes) -> dict[str, tuple[int, int]]:
        offsets: dict[str, tuple[int, int]] = {}
        pos = 0
        n = len(raw)
        while True:
            hdr = raw.find(b"# STOCKHOLM 1.0", pos)
            if hdr < 0:
                break
            end = raw.find(b"\n//", hdr)
            if end < 0:
                rec_end = n
            else:
                rec_end = end + 3
                if rec_end < n and raw[rec_end:rec_end + 1] == b"\n":
                    rec_end += 1
            m = cls._GF_ID_RE.search(raw, hdr, min(rec_end, hdr + 512))
            if m:
                offsets[m.group(1).decode("ascii")] = (hdr, rec_end)
            pos = rec_end
        return offsets

    def _ensure_loaded_unlocked(self, tier: str):
        if self._closed:
            return None
        entry = self._loaded.get(tier)
        if entry is not None:
            return entry
        path = self._paths.get(tier)
        if path is None:
            return None
        if path.suffix == ".zst":
            if zstd is None:
                return None
            with path.open("rb") as fh:
                raw = zstd.ZstdDecompressor().stream_reader(fh, read_across_frames=True).read()
            offsets = self._index_buffer(raw)
            entry = (path.name, None, raw, offsets)
        else:
            raw = path.read_bytes()
            offsets = self._index_buffer(raw)
            fd = os.open(path, os.O_RDONLY)
            entry = (path.name, fd, None, offsets)
        self._loaded[tier] = entry
        return entry

    def get(self, fid: str, novelty_tier: str | None = None) -> tuple[str | None, str | None]:
        if novelty_tier is not None:
            tier = self._TIER_MAP.get(novelty_tier)
            if not tier:
                return None, None
            tiers = (tier,)
        else:
            tiers = ("novel", "bridge")
        with self._lock:
            if self._closed:
                return None, None
            for key in tiers:
                entry = self._ensure_loaded_unlocked(key)
                if entry is None:
                    continue
                source_name, fd, raw, offsets = entry
                span = offsets.get(fid)
                if span is None:
                    continue
                start, end = span
                if raw is not None:
                    chunk = raw[start:end]
                else:
                    size = end - start
                    parts: list[bytes] = []
                    got = 0
                    while got < size:
                        piece = os.pread(fd, size - got, start + got)
                        if not piece:
                            break
                        parts.append(piece)
                        got += len(piece)
                    chunk = b"".join(parts)
                return chunk.decode("utf-8", errors="replace"), source_name
        return None, None

    def close(self) -> None:
        with self._lock:
            self._closed = True
            for _, fd, _, _ in self._loaded.values():
                if fd is not None:
                    try:
                        os.close(fd)
                    except OSError:
                        pass
            self._loaded.clear()


_EXPORT_ZIP_TIME = (2026, 12, 23, 0, 0, 0)
_EXPORT_SAFE_RE = re.compile(r"[^A-Za-z0-9._-]+")


def _safe_export_token(value: str) -> str:
    cleaned = _EXPORT_SAFE_RE.sub("_", str(value).strip()).strip("._-")
    return cleaned or "export"


def _json_clean(obj):
    if isinstance(obj, dict):
        return {str(k): _json_clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _json_clean(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def _tsv_cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return "" if not math.isfinite(value) else f"{value:g}"
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def _tsv_bytes(headers: list[str], rows: list[list]) -> bytes:
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    writer.writerow(headers)
    for row in rows:
        writer.writerow([_tsv_cell(v) for v in row])
    return buf.getvalue().encode("utf-8")


def _wrap_fasta_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def _format_fasta_header(acc: str, meta: dict | None = None, extra: list[str] | None = None) -> str:
    parts = [_tsv_cell(acc)]
    if meta:
        title = _tsv_cell(meta.get("title") or "").strip()
        if title:
            parts.append(title)
        organism = _tsv_cell(meta.get("organism") or "").strip()
        if organism:
            parts.append(f"[{organism}]")
        plddt = _finite(meta.get("plddt"))
        if plddt is not None:
            parts.append(f"pLDDT={plddt:.1f}")
    if extra:
        parts.extend(_tsv_cell(item) for item in extra if item)
    return ">" + " ".join(parts)


def _stockholm_to_fasta(sto_text: str, member_by_acc: dict[str, dict]) -> str:
    seqs: dict[str, list[str]] = {}
    for line in sto_text.splitlines():
        if not line or line.startswith("#") or line.strip() == "//":
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        acc, chunk = parts[0], parts[1].strip()
        seqs.setdefault(acc, []).append(chunk)
    lines: list[str] = []
    for acc, chunks in seqs.items():
        seq = "".join(chunks)
        lines.append(_format_fasta_header(acc, member_by_acc.get(acc)))
        lines.append(_wrap_fasta_seq(seq))
    return "\n".join(lines) + ("\n" if lines else "")


def _make_export_zip(files: list[tuple[str, bytes]]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for name, data in files:
            info = zipfile.ZipInfo(name, date_time=_EXPORT_ZIP_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            zf.writestr(info, data)
    return buf.getvalue()


class PhyloStore:
    def __init__(self, prod_dir: Path | str = DEFAULT_PHYLO_DIR) -> None:
        root = Path(prod_dir)
        self._atlas = AtlasPhyloLookup(root / "atlas_export")
        self._sto = _StockholmArchive(root / "profile_drop")
        self._profile_maps = ()
        self._residues = None
        self._gotoh = _load_gotoh()
        self._gotoh_deep = _load_gotoh(deep=True)
        self._blas_threads = _local_blas_threads()
        # Each worker can hold a score matrix and its traceback, so small hosts run fewer at once.
        cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
        self._align_pool = ThreadPoolExecutor(max_workers=min(12, max(4, 2 * cpus)), thread_name_prefix="atlas-msa",
                                              initializer=self._blas_threads, initargs=(1,))
        self._alignment_slots = BoundedSemaphore(min(6, max(2, cpus)))
        self._residue_pool = ThreadPoolExecutor(max_workers=24, thread_name_prefix="atlas-residues")
        self._neighborhood_lock = Lock()
        self._neighborhood_cache = OrderedDict()
        self._neighborhood_inflight = {}
        self._neighborhood_state = None
        self._deep_lock = Lock()
        self._deep_cache = OrderedDict()
        self._deep_inflight = {}
        try:
            placement_dir = root / "placements"
            with np.load(placement_dir / "afdb_2m_placements.npz", allow_pickle=False) as placements:
                self._targets = placements["target_protein_ids"]
                self._placement_status = placements["placement_status"]
                self._placement_class = placements["placement_class"]
                self._slot_offsets = placements["slot_offsets"]
                self._slots = {key: placements[f"slot_{key}"] for key in (
                    "family_id", "p_start", "p_end", "tm_core", "lrlddt_core", "core_member"
                )}
                if int(placements["n_proteins"]) != self._atlas.n_proteins:
                    raise ValueError("Placement and family exports have different protein counts")
            self._slot_targets = np.repeat(self._targets, np.diff(self._slot_offsets).astype(np.intp))
            family_slots = defaultdict(list)
            for slot, family in enumerate(self._slots["family_id"].tolist()):
                family_slots[family].append(slot)
            self._attached_by_fam = {str(family): slots for family, slots in family_slots.items()}
            hubs = _json(placement_dir / "afdb_2m_fusion_hubs.json")["top_fusion_hub_families"]

            profiles = root / "profile_drop" / "afdb_0p_profiles"
            manifest = _json(profiles / "manifest.json")
            self._catalog = {
                row["family_id"]: _Profile.from_row(row) for row in _tsv(profiles / "catalog.tsv.gz")
            }
            n_families, n_cols = manifest["n_families"], manifest["total_cols"]
            if (manifest["aa_order"] != AA_ORDER or n_families != self._atlas.n_families
                    or self._catalog.keys() != set(self._atlas.family_ids)):
                raise ValueError("Profile catalog and family export disagree")
            cc_path = profiles / "cols_cc_m50.f32"
            self._profile_maps = (
                np.memmap(profiles / "offsets.u64", dtype="<u8", mode="r", shape=(n_families,)),
                np.memmap(profiles / "lengths.u32", dtype="<u4", mode="r", shape=(n_families,)),
                np.memmap(profiles / "aa_freq.f32", dtype="<f4", mode="r", shape=(n_cols, len(AA_ORDER))),
                np.memmap(cc_path, dtype="<f4", mode="r", shape=(n_cols,)),
            )
            # A sequential read warms the small conservation file in the filesystem cache.
            # Its cold random faults otherwise dominate logo latency on the production ZFS pool.
            with cc_path.open("rb") as handle:
                for _ in iter(lambda: handle.read(4 << 20), b""):
                    pass
            self._load_discoveries(root / "discovery", hubs)
            self._load_crispr()
            # The offline core-loss test lazily imports its statistics backend.
            # Initialize it here so the first local alignment has the same latency as later requests.
            try:
                if fisher_one_sided is None:
                    raise ImportError("optional discovery module unavailable")
                fisher_one_sided(1, 1, 1, 1)
                self._core_loss_available = True
            except ImportError:
                self._core_loss_available = False
        except BaseException:
            self.close()
            raise

    def close(self) -> None:
        self._atlas.close()
        if hasattr(self, "_sto") and self._sto is not None:
            self._sto.close()
        # Payloads own their lists, so dropping the store's memmap references releases the mappings.
        self._profile_maps = ()
        self._align_pool.shutdown()
        self._residue_pool.shutdown()
        if self._residues is not None:
            self._residues.close()
        self._residues = None
        self._neighborhood_cache.clear()
        self._deep_cache.clear()

    def _load_discoveries(self, directory, hubs):
        receipts = sorted(directory.glob("afdb_2m_bidir3d_*.receipt.json"))
        if receipts:
            stem = receipts[-1].name.removesuffix(".receipt.json")
        else:
            tables = sorted(directory.glob("afdb_2m_bidir3d_*.nesting.tsv"))
            if not tables:
                raise FileNotFoundError(f"No bidir3d discovery tables in {directory}")
            stem = tables[-1].name.removesuffix(".nesting.tsv")
        filters = {
            "luca": is_luca_candidate,
            "nesting": lambda row: row["status"] != "rejected",
            "invisible_sites": lambda row: True,
            "ultra_stasis": lambda row: row["ultra_stasis"] == "True",
            "core_loss": lambda row: row["status"] == "candidate",
        }
        self._events = {}
        for kind, suffix in _DISCOVERY_SUFFIXES.items():
            by_family = {}
            for row in _tsv(directory / f"{stem}.{suffix}.tsv"):
                fid = row["family_id"]
                if fid in self._catalog and filters[kind](row):
                    by_family.setdefault(fid, []).append(row)
            self._events[kind] = by_family
        self._events["fusions"] = {
            str(row["family_id"]): [row] for row in hubs if str(row["family_id"]) in self._catalog
        }
        largest = sorted(self._catalog, key=lambda fid: (-self._catalog[fid].n_members, fid))
        tier_order = {"strict_novel": 0, "bridge": 1, "unannotated_other": 2}
        novel = sorted(
            (fid for fid, p in self._catalog.items() if p.tier in tier_order and p.pfam is None),
            key=lambda fid: (
                tier_order[self._catalog[fid].tier], -self._catalog[fid].n_members,
                -self._catalog[fid].mean_cc, fid,
            ),
        )
        self._discoveries = {kind: list(rows) for kind, rows in self._events.items() if kind != "core_loss"}
        self._discoveries.update(novel=novel, largest=largest)
        self._search_index = [(fid, self._catalog[fid].search_text) for fid in largest]

    def stats(self) -> dict:
        core = self._atlas.protein_to_family != UNPLACED_FAMILY
        classes = np.bincount(self._placement_class, minlength=4)
        return {
            "n_families": self._atlas.n_families,
            "n_core_members": int(np.count_nonzero(core)),
            "n_placed_total": int(np.count_nonzero(core | (self._placement_class != 0))),
            "n_attached_single": int(classes[1]),
            "n_hetero_fusions": int(classes[2]),
            "n_tandem_repeats": int(classes[3]),
            "n_strict_novel": sum(p.tier == "strict_novel" for p in self._catalog.values()),
            "discovery_counts": {kind: len(fids) for kind, fids in self._discoveries.items()},
        }

    def resolve_family_id(self, fid: str | int) -> str | None:
        """Resolve a canonical ID, an integer atlas row, or an explicit row:<n>."""
        if isinstance(fid, str):
            fid = fid.strip()
            if not fid.startswith("row:"):
                return fid if fid in self._catalog else None
            digits = fid[4:].lstrip("0") or ("0" if fid[4:] else "")
            if not digits.isascii() or not digits.isdecimal() or len(digits) > len(str(self._atlas.n_families)):
                return None
            fid = int(digits)
        if isinstance(fid, Integral) and not isinstance(fid, bool) and 0 <= fid < self._atlas.n_families:
            return self._atlas.family_ids[int(fid)]
        return None

    def _display_name(self, fid, title=None):
        p = self._catalog[fid]
        return _choose_family_display_name(p.annotation_name, None, title, fid)

    def family_display_name(self, fid: str, s=None) -> str:
        p = self._catalog[fid]
        if s is None or _name_specificity(p.annotation_name) >= 3:
            return self._display_name(fid)
        rep_id = s.base.lookup(p.rep)
        title = s.cached_meta([rep_id]).get(rep_id, {}).get("title") if rep_id is not None else None
        return self._display_name(fid, title)

    def _badges(self, fid):
        badges = [label for kind, label in _BADGES.items() if fid in self._events.get(kind, ())]
        if self._catalog[fid].tier == "strict_novel":
            badges.append(_BADGES["novel"])
        return badges

    def _placement_indices(self, dom_id):
        target = int(np.searchsorted(self._targets, np.uint32(dom_id)))
        if target == len(self._targets) or int(self._targets[target]) != dom_id:
            return range(0)
        return range(int(self._slot_offsets[target]), int(self._slot_offsets[target + 1]))

    def _family_ref(self, fid, s):
        return {"family_id": fid, "family_name": self.family_display_name(fid, s),
                "n_members": self._catalog[fid].n_members}

    def _architecture(self, dom_id, s):
        slots = self._slots
        result = []
        refs = {}
        for i in self._placement_indices(dom_id):
            # Despite the uint32 storage, this is a canonical ID from the
            # partition, as verified against each slot's core member.
            fid = str(int(slots["family_id"][i]))
            if fid not in refs:
                refs[fid] = self._family_ref(fid, s)
            result.append({
                **refs[fid], "p_start": int(slots["p_start"][i]), "p_end": int(slots["p_end"][i]),
                "tm_core": _finite(slots["tm_core"][i], 0.0),
                "lrlddt_core": _finite(slots["lrlddt_core"][i], 0.0),
                "core_uniprot": s.base.name(int(slots["core_member"][i])),
            })
        return result

    def _nearest_family(self, dom_id, s):
        neighbors, _ = s.neighbours(dom_id)
        for neighbor in neighbors[:32]:
            other = neighbor["dom_id"]
            fid = self._atlas.family_id_for_protein(other)
            if fid is not None:
                return {**self._family_ref(fid, s), "via_uniprot": s.base.name(other),
                        "tm_q": _finite(neighbor.get("tm_q"))}
        return None

    def protein_phylo_summary(self, dom_id: int, s) -> dict:
        fid = self._atlas.family_id_for_protein(dom_id)
        architecture, nearest, ref = [], None, None
        if fid is not None:
            status, ref = "core_member", self._family_ref(fid, s)
        elif self._placement_class[dom_id]:
            architecture = self._architecture(dom_id, s)
            primary = architecture[0]
            fid = primary["family_id"]
            ref = {key: primary[key] for key in ("family_id", "family_name", "n_members")}
            status = "multidomain_fusion" if self._placement_class[dom_id] >= 2 else "attached_member"
        else:
            status = "low_conf" if self._placement_status[dom_id] == 3 else "singleton"
            nearest = self._nearest_family(dom_id, s)
        homologs, _ = self._neighborhood_members(dom_id, s, limit=24)
        summary = {
            "status": status, "status_label": _STATUS_LABELS[status],
            **(ref or {"family_id": None, "family_name": None, "n_members": None}),
            "n_homologs": len(homologs),
            "novelty_tier": self._catalog[fid].tier if fid is not None else None,
            "badges": self._badges(fid) if fid is not None else [],
            "architecture": architecture, "nearest_family": nearest,
        }
        if fid is not None:
            summary["n_attached"] = len(self._attached_by_fam.get(fid, ()))
        return summary

    def _logo(self, profile):
        offsets, lengths, frequencies, conservation = self._profile_maps
        start, length = int(offsets[profile.index]), int(lengths[profile.index])
        if length == 0:
            return None
        freq = np.asarray(frequencies[start:start + length], dtype=np.float64)
        consensus = "".join(AA_ORDER[i] for i in freq.argmax(axis=1))
        step = max(1, (length + 1999) // 2000)
        freq = freq[::step]
        log_freq = np.zeros_like(freq)
        np.log2(freq, out=log_freq, where=freq > 0)
        bits = np.maximum(0, math.log2(len(AA_ORDER)) + (freq * log_freq).sum(axis=1))
        order = np.argsort(-freq, axis=1, kind="stable")[:, :4]
        top = np.take_along_axis(freq, order, axis=1)
        include = top >= np.float32(0.04)
        cc = _track(conservation[start:start + length:step], 3)
        columns = [
            {"pos": i * step + 1, "bits": info, "cc": c,
             "aas": [[AA_ORDER[j], f] for j, f, keep in zip(indices, freqs, mask) if keep]}
            for i, (info, c, indices, freqs, mask) in enumerate(zip(
                bits.round(2).tolist(), cc, order.tolist(), top.round(3).tolist(), include.tolist()
            ))
        ]
        return {"profile_len": length, "consensus": consensus, "columns": columns}

    def _msa_tracks(self, fid, payload, width):
        step = max(1, (width + 1199) // 1200)
        tracks = {
            "msa_width": width, "step": step, "positions": list(range(1, width + 1, step)),
        }
        for key, source in (("cc", "cols_Cc"), ("occ", "cols_occ"),
                            ("aa_entropy", "cols_aa_entropy"), ("mean_conf", "cols_mean_conf")):
            values = payload.get(source)
            if values is None:
                values = np.zeros(width)
            if key == "occ":
                values = np.clip(values, 0, 1)
            tracks[key] = _track(values[::step], 3)
        # The discovery tables index the full alignment from zero.
        tracks["invisible_sites"] = [
            {"col": int(row["col"]) + 1, "cc": round(float(row["Cc"]), 3),
             "aa_entropy": round(float(row["H_aa"]), 3), "occ": round(float(row["occ"]), 3),
             "note": self._site_note(row)}
            for row in self._events["invisible_sites"].get(fid, ())
        ]
        tracks["core_loss_cols"] = sorted({
            int(col) + 1 for row in self._events["core_loss"].get(fid, ()) for col in row["lost_cols"].split(",")
            if col
        })
        return tracks

    @staticmethod
    def _site_note(row):
        return {
            "polar_enriched": "Polar residues vary at a structurally conserved site",
            "hydrophobic_core_like": "Hydrophobic residues vary at a structurally conserved site",
        }.get(row["category"], "Structure remains conserved despite amino-acid variation")

    def _note(self, kind, fid):
        p = self._catalog[fid]
        rows = self._events.get(kind, {}).get(fid, ())
        row = rows[0] if rows else {}
        if kind == "luca":
            return "Archaeal and bacterial branches form a supported split in the structural tree"
        if kind == "nesting":
            nested, _, host = row["event"].partition("_in_")
            return f"{nested} nested within {host} · {row['clade_size']} members in the nested clade"
        if kind == "invisible_sites":
            return f"{self._site_note(row)} · alignment column {int(row['col']) + 1}"
        if kind == "ultra_stasis":
            return f"Structures remain similar among members with {float(row['identity_median']):.0%} median sequence identity"
        if kind == "core_loss":
            return f"A branch lost or substituted {row['n_lost_cols']} conserved core columns"
        if kind == "fusions":
            return f"Domains from this family occur in {row['n_fusion_proteins']:,} fusions across {row['partner_family_degree']:,} partner families"
        if kind == "novel":
            if p.tier == "strict_novel":
                return "No significant profile match to Pfam 39 or PGAP 13"
            if p.pgap:
                return f"PGAP 13 match to {_clean_name(p.pgap['name']) or p.pgap['acc']}"
            return "No significant Pfam 39 profile match"
        if p.annotation_name and kind != "largest":
            return p.annotation_name
        domains = " + ".join(name for name, count in p.counts.items() if count and name != "Unknown")
        return f"{domains} · {p.n_members:,} members" if domains else f"{p.n_members:,} members"

    def _attached_members(self, fid, s, limit: int | None = 50):
        slots = self._slots
        ranked = sorted(self._attached_by_fam.get(fid, ()),
                        key=lambda i: -_finite(slots["tm_core"][i], 0.0))
        best_by_protein = {}
        for i in ranked:
            best_by_protein.setdefault(int(self._slot_targets[i]), i)
        selected = list(best_by_protein) if limit is None else list(best_by_protein)[:limit]
        cached = s.cached_meta(selected)
        members = []
        for dom_id in selected:
            i = best_by_protein[dom_id]
            members.append({
                **self._member_brief(dom_id, s, cached),
                "p_start": int(slots["p_start"][i]), "p_end": int(slots["p_end"][i]),
                "tm_core": _finite(slots["tm_core"][i], 0.0),
                "lrlddt_core": _finite(slots["lrlddt_core"][i], 0.0),
                "placement_class": int(self._placement_class[dom_id]),
            })
        return len(best_by_protein), members

    @staticmethod
    def _member_brief(dom_id, s, cached):
        brief = s.brief(dom_id, cached.get(dom_id, {}))
        return {
            "dom_id": dom_id, "uniprot": brief["uniprot"], "title": brief["title"],
            "organism": brief["organism"], "superkingdom": brief["superkingdom"],
            "superkingdom_name": brief["superkingdom_name"], "is_human": brief["is_human"],
            "L": brief["L"], "plddt": _finite(brief["plddt"]), "cluster": brief["cluster"],
        }

    @staticmethod
    def _tm_row(dom_id, s):
        top_t = getattr(s, "top_t", None)
        n_proteins = getattr(getattr(s, "base", None), "N", None)
        if top_t is None or n_proteins is None:
            return {}
        top_tm_q = getattr(s, "top_tm_q", None)
        targets = top_t[dom_id].tolist()
        scores = top_tm_q[dom_id] if top_tm_q is not None else [None] * len(targets)
        row = {}
        for target, score in zip(targets, scores, strict=True):
            if 0 <= target < n_proteins and target != dom_id:
                tm = _finite(score)
                if target not in row or (tm is not None and tm > (row[target] or 0)):
                    row[target] = tm
        return row

    def _neighborhood_members(self, dom_id, s, limit):
        row = self._tm_row(dom_id, s)
        scored = [(i, tm) for i, tm in row.items() if tm is not None]
        scored.sort(key=lambda item: -item[1])
        neighbors = [i for i, tm in scored if tm >= _TM_NEIGHBOR_MIN]
        if len(neighbors) < 2:
            # Only relax for true singletons (0-1 hits >= 0.22); never pad real clades with low-TM decoys.
            neighbors = [i for i, tm in scored if tm >= 0.18][:4]
        if not neighbors:
            neighbors = [i for i, _ in scored[:2]] or list(row)[:2]
        return [dom_id, *neighbors[:limit - 1]], row

    def _alignment_scores(self, query, target):
        if self._blas_threads is not None:
            scores = query @ target.T
        else:
            # Keep fallback BLAS calls small on backends without per-thread controls.
            scores = np.empty((len(query), len(target)), dtype=np.float32)
            for start in range(0, len(query), 64):
                block = slice(start, start + 64)
                np.matmul(query[block], target.T, out=scores[block])
        scores *= 55.0
        scores -= 20.0
        return scores

    def _align_neighbor(self, query, target_future):
        target, aa, conf = target_future.result()
        scores = self._alignment_scores(query, target)
        mapping = np.empty(len(query), dtype=np.int32)
        if self._gotoh is None or self._gotoh(scores, *scores.shape, _GAP_OPEN, _GAP_EXTEND, mapping):
            mapping = _numpy_gotoh(scores)
        aligned_aa = np.full(len(query), -1, np.int16)
        aligned_conf = np.zeros(len(query), np.float32)
        cc = np.zeros(len(query), np.float32)
        valid = mapping >= 0
        j = mapping[valid]
        aligned_aa[valid] = aa[j]
        aligned_conf[valid] = conf[j]
        cc[valid] = np.clip(np.einsum("ij,ij->i", query[valid], target[j]), -1, 1)
        return aligned_aa, cc, aligned_conf, mapping

    def _neighborhood_msa(self, ids, members, newick):
        chains = [self._residue_pool.submit(self._residues.chain, i, m["L"])
                  for i, m in zip(ids, members, strict=True)]
        query, aa, conf = chains[0].result()
        query_cc = np.clip(np.einsum("ij,ij->i", query, query), 0, 1)
        rows = [(aa.astype(np.int16), query_cc, conf, None)]
        # Submit the longest jobs first to reduce the tail of the parallel MSA.
        schedule = sorted(range(1, len(chains)), key=lambda i: -members[i]["L"])
        alignments = {i: self._align_pool.submit(self._align_neighbor, query, chains[i]) for i in schedule}
        rows.extend(alignments[i].result() for i in range(1, len(chains)))
        # The projected strings omit target insertions, so counting non-gaps
        # cannot recover target residue numbers. Retain the original DP indices.
        letters, scores, quality, mappings = zip(*rows, strict=True)
        aligned, similarities, confidence = map(np.stack, (letters, scores, quality))
        width = len(query)
        coverage = (aligned >= 0).sum(axis=0)
        occ = coverage / len(rows)
        cc = similarities.sum(axis=0) / coverage
        mean_conf = confidence.sum(axis=0) / coverage
        counts = (aligned[:, :, None] == np.arange(len(AA_ORDER), dtype=np.int16)).sum(axis=0)
        freq = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1)
        logs = np.zeros_like(freq)
        np.log2(freq, out=logs, where=freq > 0)
        entropy = -(freq * logs).sum(axis=1)

        step = max(1, (width + 1199) // 1200)
        candidates = np.flatnonzero((occ >= 0.70) & (cc >= 0.85) & (entropy >= 2.8))
        scores = cc[candidates] * entropy[candidates]
        top_sites = np.sort(candidates[np.argsort(-scores, kind="stable")[:12]])
        invisible_sites = [
            {"col": i + 1, "cc": round(float(cc[i]), 3), "aa_entropy": round(float(entropy[i]), 3),
             "occ": round(float(occ[i]), 3), "note": "Structure remains conserved despite amino-acid variation"}
            for i in top_sites.tolist()
        ]
        core_loss_cols = []
        if self._core_loss_available and len(ids) >= 4 and width:
            tree = parse_newick(newick, unroot=False)
            fam = {"member_names": [m["uniprot"] for m in members], "member_ids": ids,
                   "member_mean_plddt": [m["plddt"] for m in members],
                   "cols_Cc": cc, "cols_occ": occ, "cols_mean_conf": mean_conf}
            aa_codes = np.where(aligned < len(AA_ORDER), aligned, -1)
            leaves = build_leaf_table(tree, fam)
            core_loss_cols = sorted({
                col + 1 for loss in core_site_loss(tree, leaves, fam, aa_codes)
                if loss["status"] == "candidate" for col in loss["lost_cols"]
            })

        def _pack_nb(stride):
            packed = {"msa_width": width, "step": stride, "positions": list(range(1, width + 1, stride)),
                      "invisible_sites": invisible_sites, "core_loss_cols": core_loss_cols}
            for key, values in (("cc", cc), ("occ", occ), ("aa_entropy", entropy), ("mean_conf", mean_conf)):
                packed[key] = _track(values[::stride], 3)
            return packed

        tracks = _pack_nb(step)
        full_tracks = tracks if step == 1 else _pack_nb(1)

        consensus = "".join(AA_ORDER[row.argmax()] if row.any() else "X" for row in counts)
        bits = np.maximum(0, math.log2(len(AA_ORDER)) - entropy)
        order = np.argsort(-counts, axis=1, kind="stable")
        columns = []
        for i, (ranked, row) in enumerate(zip(order.tolist(), freq.tolist(), strict=True)):
            aas = [[AA_ORDER[j], round(row[j], 3)] for j in ranked if row[j] > 0]
            columns.append({"pos": i + 1, "bits": round(float(bits[i]), 3) if aas else 0.0,
                            "cc": round(float(cc[i]), 3), "aas": aas})
        logo = {"profile_len": width, "consensus": consensus, "columns": columns}
        chars = _AA_BYTES[np.maximum(aligned, 0)]
        chars[aligned < 0] = ord("-")
        return tracks, full_tracks, logo, [row.tobytes().decode("ascii") for row in chars], mappings

    def _open_residues(self, n_proteins):
        """Open the residue store on first use. The caller holds _neighborhood_lock."""
        if self._residues is None:
            prefix = os.environ.get("AFDB_CA_DB", _RESIDUE_DB)
            try:
                self._residues = _ResidueStore(prefix, n_proteins)
            except (OSError, ValueError, struct.error) as e:
                raise DeepResiduesUnavailable("Residue features are unavailable") from e

    def build_neighborhood_phylo(self, dom_id: int, s, max_members: int = 24, *,
                                 include_full_tracks: bool = False) -> dict:
        dom_id = int(dom_id)
        if not 0 <= dom_id < s.base.N:
            raise KeyError(dom_id)
        limit = min(24, max(2, int(max_members)))
        key = dom_id, limit
        inflight_key = id(s), dom_id, limit
        with self._neighborhood_lock:
            if self._neighborhood_state is None or self._neighborhood_state() is not s:
                self._neighborhood_cache.clear()
                self._neighborhood_state = weakref.ref(s)
            cached = self._neighborhood_cache.get(key)
            if cached is not None:
                self._neighborhood_cache.move_to_end(key)
            else:
                future = self._neighborhood_inflight.get(inflight_key)
                owner = future is None
                if owner:
                    future = self._neighborhood_inflight[inflight_key] = Future()
        if cached is not None:
            out = deepcopy(cached)
            if not include_full_tracks:
                out.pop("_full_tracks", None)
            return out
        if not owner:
            out = deepcopy(future.result())
            if not include_full_tracks:
                out.pop("_full_tracks", None)
            return out

        try:
            with self._neighborhood_lock:
                self._open_residues(s.base.N)
            with self._alignment_slots:
                result = self._compute_neighborhood_phylo(dom_id, s, limit)
            with self._neighborhood_lock:
                if self._neighborhood_state() is s:
                    self._neighborhood_cache[key] = result
                    self._neighborhood_cache.move_to_end(key)
                    if len(self._neighborhood_cache) > 64:
                        self._neighborhood_cache.popitem(last=False)
            future.set_result(result)
        except BaseException as e:
            future.set_exception(e)
            raise
        finally:
            with self._neighborhood_lock:
                del self._neighborhood_inflight[inflight_key]
        out = deepcopy(result)
        if not include_full_tracks:
            out.pop("_full_tracks", None)
        return out

    def _compute_neighborhood_phylo(self, dom_id: int, s, limit: int) -> dict:
        ids, query_tms = self._neighborhood_members(dom_id, s, limit)
        rows = [query_tms, *(self._tm_row(i, s) for i in ids[1:])]
        tm_q = [1.0, *(query_tms[i] for i in ids[1:])]
        distances = np.zeros((len(ids), len(ids)))
        for a in range(len(ids)):
            for b in range(a + 1, len(ids)):
                ab, ba = rows[a].get(ids[b]), rows[b].get(ids[a])
                if ab is None and ba is None:
                    sim = min(0.95, max(0.08, 0.85 * min(tm_q[a] or 0.0, tm_q[b] or 0.0)))
                else:
                    sim = max(ab or 0.0, ba or 0.0)
                distances[a, b] = distances[b, a] = -math.log(min(1.0, max(0.05, sim)))

        metadata = s.cached_meta(ids)
        members = [self._member_brief(i, s, metadata) for i in ids]
        for m in members:
            m.update(tree_label=m["uniprot"], loo_anomaly=None, is_outlier=False)
        tree = _distance_tree(distances, [m["uniprot"] for m in members])
        newick, order = tree
        tracks, full_tracks, logo, sequences, mappings = self._neighborhood_msa(ids, members, newick)
        aligned = [
            {**{key: members[i][key] for key in ("uniprot", "title", "organism", "superkingdom_name")},
             "is_query": i == 0, "tm_q": tm_q[i], "seq": sequences[i], "L": int(members[i]["L"]),
             **({"target_index": mappings[i].tolist()} if i else {})}
            for i in order
        ]
        counts = dict.fromkeys(_SUPERKINGDOMS, 0)
        for member in members:
            counts[member["superkingdom_name"]] += 1
        acc, title = members[0]["uniprot"], members[0]["title"]
        return {
            "family_id": f"nb:{acc}", "source": "neighborhood_3d", "query_uniprot": acc,
            "display_name": f"3D Homologs of {acc}" + (f" · {title}" if _informative_title(title) else ""),
            "n_members": len(members), "novelty_tier": None, "pfam39": None, "pgap13": None,
            "badges": [], "highlight_dom_id": dom_id, "superkingdom_counts": counts,
            "n_human": sum(m["is_human"] for m in members),
            "dark_frac": sum(not _informative_title(m["title"]) for m in members) / len(members),
            "trees": {"joint_ml": None, "struct_ml": None, "struct_dist": newick, "default_tree": "struct_dist"},
            "builder": _distance_builder_id(getattr(tree, "builder", None)),
            "has_branch_supports": False, "branch_supports": dict.fromkeys(_BRANCH_SUPPORT_TREE_KEYS),
            "members": members, "msa_tracks": tracks, "_full_tracks": full_tracks, "logo": logo, "aligned_seqs": aligned,
            "has_alignment_export": bool(aligned),
            "discovery_notes": [], "n_attached": 0, "attached_members": [],
        }

    def _deep_placements(self, dom_id, s):
        slots = self._slots
        by_family = defaultdict(list)
        for slot in self._placement_indices(dom_id):
            by_family[str(int(slots["family_id"][slot]))].append(slot)

        def placement_span(slot, length):
            start, end = int(slots["p_start"][slot]), int(slots["p_end"][slot])
            return (start - 1, end - 1) if 1 <= start <= end <= length else None

        families = deque()
        for fid, indices in by_family.items():
            ranked = sorted(indices, key=lambda i: -_finite(slots["tm_core"][i], 0.0))
            choices = {}
            for i in ranked:
                choices.setdefault(int(slots["core_member"][i]), i)
            if fid in self._catalog:
                rep = s.base.lookup(self._catalog[fid].rep)
                if rep is not None:
                    choices.setdefault(rep, ranked[0])
                for member in self._atlas.family_payload(fid)["member_ids"][:9]:
                    choices.setdefault(int(member), ranked[0])
            families.append(iter(choices.items()))

        seen = {dom_id}
        while families and len(seen) <= 8:
            choices = families.popleft()
            for tid, slot in choices:
                if tid not in seen:
                    seen.add(tid)
                    yield tid, placement_span(slot, int(s.base.L[dom_id])), None
                    families.append(choices)
                    break

        fid = self._atlas.family_id_for_protein(dom_id)
        ranked = sorted(self._attached_by_fam.get(fid, ()), key=lambda i: -_finite(slots["tm_core"][i], 0.0))
        n_attached = 0
        for slot in ranked:
            tid = int(self._slot_targets[slot])
            if tid in seen:
                continue
            seen.add(tid)
            yield tid, None, placement_span(slot, int(s.base.L[tid]))
            n_attached += 1
            if n_attached >= 8:
                break

    def _deep_candidates(self, dom_id, s, shards, incoming):
        lengths = s.base.L
        lq = int(lengths[dom_id])
        hits = {}

        def add(tid, direction, q_span, t_span, metrics):
            lt = int(lengths[tid])
            role = ("compact_domain" if lt < 0.75 * lq else
                    "larger_host" if lt > 1.35 * lq else "distant_homolog")
            hits[tid] = _DeepHit(tid, lt, self._atlas.family_id_for_protein(tid), role, direction,
                                 q_span, t_span, metrics)

        outgoing = None if shards is None else shards.domain_edges(dom_id)
        top32 = _top32_deep_edges(s, dom_id)
        reverse = None if incoming is None else incoming.incoming_edges(dom_id)
        shard_ids = set() if outgoing is None else set(outgoing["tids"].tolist())
        # Track reciprocity strictly among edges that pass eligibility in each direction,
        # so an ineligible outgoing row cannot relabel a valid incoming hit as "both"
        # and move it out of the incoming diversity sub-queue.
        eligible_out = set()
        for row in (outgoing, top32):
            if row is None:
                continue
            for tid, q_span, t_span, metrics in _eligible_deep_edges(row, dom_id, lengths, quantized=False):
                # A measured shard edge takes precedence over top32's proxy, even if it fails eligibility.
                if row is top32 and tid in shard_ids:
                    continue
                eligible_out.add(tid)
                if tid not in hits or metrics["rank_score"] > hits[tid].metrics["rank_score"]:
                    add(tid, "out", q_span, t_span, metrics)
        if reverse is not None:
            for tid, q_span, t_span, metrics in _eligible_deep_edges(reverse, dom_id, lengths, quantized=True):
                direction = "both" if tid in eligible_out else "in"
                if tid not in hits or metrics["rank_score"] > hits[tid].metrics["rank_score"]:
                    add(tid, direction, q_span, t_span, metrics)
                elif direction == "both":
                    hits[tid].direction = "both"
        for tid, q_span, t_span in self._deep_placements(dom_id, s):
            if tid not in hits:
                add(tid, "placement", q_span, t_span, dict.fromkeys(
                    ("tm_q", "tm_t", "lr_q", "lr_t", "k", "kh", "cov", "conf", "rank_score")))
        outgoing_available = shards is not None or top32 is not None
        return sorted(hits.values(), key=lambda hit: -(hit.metrics["rank_score"] or 0)), outgoing_available

    def _align_deep(self, query, hit, window, chain, ca_store, query_ca):
        target, aa, conf = chain.result()
        scores = self._alignment_scores(query[window], target)
        path = np.empty(scores.shape[0], dtype=np.int32)
        if self._gotoh_deep is None or self._gotoh_deep(
            scores, *scores.shape, _DEEP_GAP_OPEN1, _DEEP_GAP_EXTEND1,
            _DEEP_GAP_OPEN2, _DEEP_GAP_EXTEND2, path,
        ):
            path = _numpy_gotoh_deep(scores)
        del scores
        q = np.flatnonzero(path >= 0)
        t = path[q]
        q += window.start
        if not len(q):
            return None
        similarities = np.clip(np.einsum("ij,ij->i", query[q], target[t]), -1, 1)
        splits = np.flatnonzero((np.diff(q) >= 35) | (np.diff(t) >= 35)) + 1
        blocks = np.split(np.arange(len(q)), splits)
        primary = max(range(len(blocks)), key=lambda i: float(np.maximum(similarities[blocks[i]], 0).sum()))
        p = blocks[primary]
        min_count, min_cos = (40, 0.25) if hit.direction == "placement" else (20, 0.15)
        if len(p) < min_count or not similarities[p].mean() >= min_cos:
            return None
        mapping = np.full(len(query), -1, dtype=np.int32)
        cc = np.zeros(len(query), dtype=np.float32)
        validated = []
        target_ca = None
        for i, block in enumerate(blocks):
            qb, tb = q[block], t[block]
            if i != primary:
                if len(block) < 20 or not similarities[block].mean() >= 0.20:
                    continue
                if ca_store is not None:
                    if target_ca is None:
                        target_ca = ca_store.chain(hit.dom_id)[0]
                    if not _deep_ca_consistent(query_ca.result()[0], target_ca, qb, tb, q[p], t[p]):
                        continue
            mapping[qb] = tb
            cc[qb] = similarities[block]
            validated.append({"q_start": int(qb[0]) + 1, "q_end": int(qb[-1]) + 1,
                              "t_start": int(tb[0]) + 1, "t_end": int(tb[-1]) + 1, "n_aligned": len(block)})
        return _DeepAlignment(hit, mapping, target, aa, conf, cc, validated)

    def _compute_deep_phylo(self, dom_id, s, shards, incoming, ca_store, limit):
        candidates, outgoing_available = self._deep_candidates(dom_id, s, shards, incoming)
        preselection = _diverse_deep_hits(candidates, [[h.q_span] if h.q_span else [] for h in candidates],
                                          min(max(limit + 12, 32), 40))
        width = int(s.base.L[dom_id])
        query, query_aa, _ = self._residue_pool.submit(self._residues.chain, dom_id, width).result()
        query_ca = None
        cells, truncated = 0, False
        jobs = []
        for i in preselection:
            hit = candidates[i]
            window = slice(0, width)
            if cells + width * hit.length > _DEEP_CELL_BUDGET:
                truncated = True
                if hit.q_span is not None:
                    lo, hi = hit.q_span
                    window = slice(max(0, lo - 150), min(width, hi + 151))
            cost = (window.stop - window.start) * hit.length
            if cells + cost > _DEEP_CELL_BUDGET:
                continue
            cells += cost
            if query_ca is None and ca_store is not None:
                query_ca = self._residue_pool.submit(ca_store.chain, dom_id)
            chain = self._residue_pool.submit(self._residues.chain, hit.dom_id, hit.length)
            jobs.append(self._align_pool.submit(self._align_deep, query, hit, window, chain, ca_store, query_ca))
        validated = [alignment for job in jobs if (alignment := job.result()) is not None]
        spans = [[(b["q_start"], b["q_end"]) for b in a.blocks] for a in validated]
        selected = _diverse_deep_hits([a.hit for a in validated], spans, limit)
        alignments = [validated[i] for i in selected]
        ids = [dom_id, *(a.hit.dom_id for a in alignments)]
        metadata = s.cached_meta(ids)
        members = [self._member_brief(i, s, metadata) for i in ids]
        for member in members:
            member.update(tree_label=member["uniprot"], loo_anomaly=None, is_outlier=False)
        tracks, full_tracks, logo, sequences = _deep_tracks(query_aa, alignments)
        aligned = []
        counts = dict.fromkeys(_SUPERKINGDOMS, 0)
        for i, member in enumerate(members):
            counts[member["superkingdom_name"]] += 1
            row = {key: member[key] for key in ("dom_id", "uniprot", "title", "organism", "superkingdom_name", "L")}
            if i == 0:
                row.update(direction=None, role="query", tm_q=1.0, tm_t=1.0, lrlddt_q=None, lrlddt_t=None,
                           k=None, kh=None, edge_q_span=None, edge_t_span=None, blocks=[],
                           family_id=self._atlas.family_id_for_protein(dom_id))
            else:
                a = alignments[i - 1]
                hit = a.hit
                row.update(hit.metrics, lrlddt_q=hit.metrics["lr_q"], lrlddt_t=hit.metrics["lr_t"],
                           direction=hit.direction, role=hit.role, family_id=hit.family_id,
                           blocks=a.blocks, edge_q_span=[x + 1 for x in hit.q_span] if hit.q_span else None,
                           edge_t_span=[x + 1 for x in hit.t_span] if hit.t_span else None)
            member.update(row, is_query=i == 0)
            aligned.append(dict(row, is_query=i == 0, seq=sequences[i]))
            if i:
                # Query columns alone lose insertions in the target. Keep the exact
                # zero-based target index for each column (-1 for a gap).
                aligned[-1]["target_index"] = alignments[i - 1].mapping.tolist()
        acc = members[0]["uniprot"]
        notes = [] if alignments else [{
            "kind": "deep", "title": "Query-only alignment",
            "detail": ("The alignment budget was reached before a match could be validated." if truncated else
                       "No candidates passed the domain eligibility and alignment checks."),
        }]
        return {
            "family_id": f"deep:{acc}", "source": "deep_3d", "query_uniprot": acc,
            "display_name": f"Deep Domain Relatives of {acc}", "highlight_dom_id": dom_id,
            "n_members": len(members), "novelty_tier": None, "pfam39": None, "pgap13": None, "badges": [],
            "superkingdom_counts": counts, "n_human": sum(m["is_human"] for m in members),
            "dark_frac": sum(not _informative_title(m["title"]) for m in members) / len(members),
            "trees": dict.fromkeys(("joint_ml", "struct_ml", "struct_dist", "default_tree")),
            "domain_trees": _deep_domain_trees(query, alignments, [m["uniprot"] for m in members]),
            "members": members, "msa_tracks": tracks, "_full_tracks": full_tracks, "logo": logo, "aligned_seqs": aligned,
            "has_alignment_export": bool(aligned),
            "track_units": {"aa_entropy": "bits", "mean_conf": "clipped_plddt"},
            "retrieval": {"outgoing_available": outgoing_available, "incoming_available": incoming is not None,
                          "placements_available": True, "truncated": truncated,
                          "n_candidates": len(candidates), "n_preselected": len(preselection),
                          "n_aligned": len(jobs), "n_validated": len(validated), "dp_cells": cells},
            "caveat": _DEEP_CAVEAT, "discovery_notes": notes, "n_attached": 0, "attached_members": [],
        }

    def build_deep_phylo(self, dom_id, s, shards=None, incoming=None, ca_store=None, max_hits=24, *,
                         include_full_tracks: bool = False):
        dom_id, limit = int(dom_id), min(32, max(4, int(max_hits)))
        if not 0 <= dom_id < s.base.N:
            raise KeyError(dom_id)
        incoming_sig = None if incoming is None else getattr(incoming, "sig", getattr(incoming, "signature", id(incoming)))
        key = id(s), dom_id, limit, incoming_sig, id(shards), id(ca_store)
        with self._deep_lock:
            cached = self._deep_cache.get(key)
            if cached is not None and cached[0]() is s:
                self._deep_cache.move_to_end(key)
            else:
                cached = None
                future = self._deep_inflight.get(key)
                owner = future is None
                if owner:
                    future = self._deep_inflight[key] = Future()
        if cached is not None:
            out = deepcopy(cached[1])
            if not include_full_tracks:
                out.pop("_full_tracks", None)
            return out
        if not owner:
            out = deepcopy(future.result())
            if not include_full_tracks:
                out.pop("_full_tracks", None)
            return out

        try:
            with self._neighborhood_lock:
                self._open_residues(s.base.N)
            with self._alignment_slots:
                result = self._compute_deep_phylo(dom_id, s, shards, incoming, ca_store, limit)
            result["has_branch_supports"] = any(tree.get("branch_supports") is not None for tree in result["domain_trees"])
            result["branch_supports"] = dict.fromkeys(_BRANCH_SUPPORT_TREE_KEYS)
            try:
                state_ref = weakref.ref(s)
            except TypeError:
                # Some lightweight in-process state objects do not support weak references.
                def state_ref():
                    return s
            with self._deep_lock:
                self._deep_cache[key] = (state_ref, result)
                self._deep_cache.move_to_end(key)
                if len(self._deep_cache) > 32:
                    self._deep_cache.popitem(last=False)
            future.set_result(result)
        except BaseException as e:
            future.set_exception(e)
            raise
        finally:
            with self._deep_lock:
                del self._deep_inflight[key]
        out = deepcopy(result)
        if not include_full_tracks:
            out.pop("_full_tracks", None)
        return out

    def get_family(self, fid: str | int, s, highlight_dom_id: int | None = None, *,
                   shards=None, incoming=None, ca_store=None, max_hits=24) -> dict:
        raw_fid = fid.strip() if isinstance(fid, str) else ""
        if raw_fid.startswith(("deep:", "nb:")):
            source, acc = raw_fid.split(":", 1)
            dom_id = s.base.lookup(acc)
            if dom_id is None:
                raise KeyError(fid)
            if source == "deep":
                result = self.build_deep_phylo(dom_id, s, shards, incoming, ca_store, max_hits)
            else:
                result = self.build_neighborhood_phylo(dom_id, s)
            if highlight_dom_id is not None:
                result["highlight_dom_id"] = int(highlight_dom_id)
            return result
        canonical = self.resolve_family_id(fid)
        if canonical is None:
            raise KeyError(fid)
        fid = canonical
        p = self._catalog[fid]
        blob = self._atlas.family_payload(fid)
        ids = blob["member_ids"].tolist()
        cached = s.cached_meta(ids)
        flags = self._atlas.protein_flags[ids].tolist()
        names = blob.get("member_names")
        anomaly = blob["loo_anomaly"].tolist() if "loo_anomaly" in blob else [None] * len(ids)
        members = []
        for i, (dom_id, bits, score) in enumerate(zip(ids, flags, anomaly, strict=True)):
            member = self._member_brief(dom_id, s, cached)
            members.append({
                **member,
                "tree_label": names[i] if names else member["uniprot"],
                "loo_anomaly": _finite(score),
                "is_outlier": bool(bits & FLAG_LOO_OUTLIER),
            })
        trees = {"joint_ml": blob.get("newick_joint_ml") or None, "struct_ml": blob.get("newick_0p_ml") or None,
                 "struct_dist": blob.get("newick_0p_tree") or None}
        trees["default_tree"] = next((key for key, value in trees.items() if value), "struct_dist")
        branch_stats = blob.get("branch_stats") or {}
        has_supports, branch_supports = _branch_support_summary(trees, branch_stats)
        tree_builders = {}
        if trees["struct_dist"]:
            dist_meta = branch_stats.get("distance_bootstrap")
            bootstrap_builder = dist_meta.get("builder") if isinstance(dist_meta, dict) else None
            tree_builders["struct_dist"] = (_distance_builder_id(branch_stats.get("builder"))
                                            or _distance_builder_id(bootstrap_builder) or "bme")
        notes = [
            {"kind": kind, "title": _BADGES[kind], "detail": self._note(kind, fid)}
            for kind, rows in self._events.items() if fid in rows
        ]
        if p.tier == "strict_novel":
            notes.append({"kind": "novel", "title": _BADGES["novel"], "detail": self._note("novel", fid)})
        rep_id = s.base.lookup(p.rep) if p.rep and _name_specificity(p.annotation_name) < 3 else None
        rep_title = cached.get(rep_id, {}).get("title")
        if rep_id is not None and rep_id not in ids:
            rep_title = s.cached_meta([rep_id]).get(rep_id, {}).get("title")
        n_attached, attached = self._attached_members(fid, s)
        return {
            "family_id": fid, "display_name": self._display_name(fid, rep_title), "n_members": p.n_members,
            "novelty_tier": p.tier, "pfam39": p.pfam.copy() if p.pfam else None,
            "pgap13": p.pgap.copy() if p.pgap else None, "badges": self._badges(fid),
            "highlight_dom_id": int(highlight_dom_id) if highlight_dom_id is not None else None,
            "superkingdom_counts": p.counts.copy(), "n_human": p.n_human, "dark_frac": p.dark_frac,
            "trees": trees, "tree_builders": tree_builders, "members": members,
            "msa_tracks": self._msa_tracks(fid, blob, p.width),
            "has_branch_supports": has_supports, "branch_supports": branch_supports,
            "logo": self._logo(p), "discovery_notes": notes,
            "has_alignment_export": self._sto.has_tier(p.tier),
            "n_attached": n_attached, "attached_members": attached,
        }

    def build_family_export(self, fid: str | int, s, *, shards=None, incoming=None, ca_store=None,
                            max_hits: int = 24) -> tuple[str, bytes]:
        """Build a reproducible ZIP bundle of trees, alignments, per-column scores, and member metadata."""
        raw_fid = fid.strip() if isinstance(fid, str) else str(fid)
        if raw_fid.startswith("deep:"):
            dom_id = s.base.lookup(raw_fid[5:])
            if dom_id is None:
                raise KeyError(fid)
            family = self.build_deep_phylo(
                dom_id, s, shards, incoming, ca_store, max_hits, include_full_tracks=True
            )
            return self._build_live_export(family)
        if raw_fid.startswith("nb:"):
            dom_id = s.base.lookup(raw_fid[3:])
            if dom_id is None:
                raise KeyError(fid)
            family = self.build_neighborhood_phylo(dom_id, s, max_members=max_hits, include_full_tracks=True)
            return self._build_live_export(family)
        canonical = self.resolve_family_id(fid)
        if canonical is None:
            raise KeyError(fid)
        family = self.get_family(canonical, s)
        blob = self._atlas.family_payload(canonical)
        p = self._catalog[canonical]
        _, all_attached = self._attached_members(canonical, s, limit=None)
        return self._build_core_export(canonical, family, blob, p, all_attached)

    def _build_core_export(self, fid: str, family: dict, blob: dict, profile: _Profile,
                           all_attached: list[dict] | None = None) -> tuple[str, bytes]:
        files: list[tuple[str, bytes]] = []
        trees_included: list[str] = []
        for key in _BRANCH_SUPPORT_TREE_KEYS:
            newick = (family["trees"] or {}).get(key)
            if newick and str(newick).strip():
                text = str(newick).strip()
                if not text.endswith(";"):
                    text += ";"
                files.append((f"trees/{key}.nwk", (text + "\n").encode("utf-8")))
                trees_included.append(key)

        member_by_acc = {m["uniprot"]: m for m in family["members"]}
        sto_text, sto_source = self._sto.get(fid, profile.tier)
        alignment_files: list[str] = []
        if sto_text:
            files.append(("alignment.sto", sto_text.encode("utf-8")))
            alignment_files.append("alignment.sto")
            fasta = _stockholm_to_fasta(sto_text, member_by_acc)
            if fasta:
                files.append(("alignment.fasta", fasta.encode("utf-8")))
                alignment_files.append("alignment.fasta")
        elif profile.tier in ("strict_novel", "bridge"):
            logging.getLogger("atlas").warning(
                "Stockholm alignment missing for %s family %s (archive_present=%s)",
                profile.tier, fid, self._sto.has_tier(profile.tier),
            )
        consensus = (family.get("logo") or {}).get("consensus")
        if consensus:
            cons_fasta = f">AFDB3D_FAM_{fid}_consensus {family['display_name']}\n{_wrap_fasta_seq(consensus)}\n"
            files.append(("profile_consensus.fasta", cons_fasta.encode("utf-8")))

        width = int(profile.width)
        empty = np.empty(0, dtype=np.float64)
        cc = np.asarray(blob["cols_Cc"], dtype=np.float64) if blob.get("cols_Cc") is not None else empty
        occ = np.clip(np.asarray(blob["cols_occ"], dtype=np.float64), 0.0, 1.0) if blob.get("cols_occ") is not None else empty
        ent = np.asarray(blob["cols_aa_entropy"], dtype=np.float64) if blob.get("cols_aa_entropy") is not None else empty
        conf = np.asarray(blob["cols_mean_conf"], dtype=np.float64) if blob.get("cols_mean_conf") is not None else empty
        n_cols = max(width, len(cc), len(occ), len(ent), len(conf))
        inv_cols = {int(row["col"]) + 1 for row in self._events["invisible_sites"].get(fid, ())}
        loss_cols = {
            int(col) + 1
            for row in self._events["core_loss"].get(fid, ())
            for col in row["lost_cols"].split(",")
            if col
        }
        col_rows: list[list] = []
        inv_ln2 = 1.0 / math.log(2.0)
        for idx in range(n_cols):
            col = idx + 1
            cc_v = _finite(cc[idx]) if idx < len(cc) else None
            occ_v = _finite(occ[idx]) if idx < len(occ) else None
            ent_v = _finite(ent[idx]) if idx < len(ent) else None
            ent_bits = round(ent_v * inv_ln2, 4) if ent_v is not None else None
            conf_v = _finite(conf[idx]) if idx < len(conf) else None
            clipped_plddt = (
                round(50.0 + 30.0 * conf_v, 2)
                if conf_v is not None and (occ_v is None or occ_v > 0.0)
                else None
            )
            col_rows.append([
                col,
                round(cc_v, 4) if cc_v is not None else None,
                round(occ_v, 4) if occ_v is not None else None,
                round(ent_v, 4) if ent_v is not None else None,
                ent_bits,
                round(conf_v, 4) if conf_v is not None else None,
                clipped_plddt,
                1 if col in inv_cols else 0,
                1 if col in loss_cols else 0,
            ])
        files.append((
            "columns.tsv",
            _tsv_bytes(
                ["col", "cc", "occ", "aa_entropy_nats", "aa_entropy_bits",
                 "mean_conf_norm", "mean_clipped_plddt", "is_invisible_site", "is_core_loss_col"],
                col_rows,
            ),
        ))

        member_rows = [
            [
                m.get("uniprot"), m.get("dom_id"), m.get("tree_label"), m.get("L"),
                round(m["plddt"], 2) if _finite(m.get("plddt")) is not None else None,
                round(m["loo_anomaly"], 4) if _finite(m.get("loo_anomaly")) is not None else None,
                1 if m.get("is_outlier") else 0,
                m.get("superkingdom_name"), m.get("organism"), m.get("title"),
                1 if m.get("is_human") else 0,
            ]
            for m in family["members"]
        ]
        files.append((
            "members.tsv",
            _tsv_bytes(
                ["uniprot", "dom_id", "tree_label", "length_aa", "plddt", "loo_anomaly",
                 "is_outlier", "superkingdom", "organism", "title", "is_human"],
                member_rows,
            ),
        ))

        attached = family.get("attached_members") or [] if all_attached is None else all_attached
        if attached:
            att_rows = [
                [
                    m.get("uniprot"), m.get("dom_id"), m.get("p_start"), m.get("p_end"),
                    round(m["tm_core"], 4) if _finite(m.get("tm_core")) is not None else None,
                    round(m["lrlddt_core"], 4) if _finite(m.get("lrlddt_core")) is not None else None,
                    m.get("L"),
                    round(m["plddt"], 2) if _finite(m.get("plddt")) is not None else None,
                    m.get("superkingdom_name"), m.get("organism"), m.get("title"),
                ]
                for m in attached
            ]
            files.append((
                "attached_members.tsv",
                _tsv_bytes(
                    ["uniprot", "dom_id", "p_start", "p_end", "tm_core", "lrlddt_core",
                     "length_aa", "plddt", "superkingdom", "organism", "title"],
                    att_rows,
                ),
            ))

        branch_stats = blob.get("branch_stats")
        has_supports, branch_supports = _branch_support_summary(family["trees"] or {}, branch_stats)
        branch_support_note = _branch_support_note(
            {key: branch_supports[key] for key in trees_included},
            "Families with fewer than 4 members have no nontrivial internal unrooted splits to test."
            if family["n_members"] < 4 else "Newick trees for this family carry branch lengths only.",
        )

        meta = _json_clean({
            "export_schema": "0p_atlas_family_export_v1",
            "mode": "core_family",
            "family_id": fid,
            "display_name": family["display_name"],
            "novelty_tier": family["novelty_tier"],
            "n_members": family["n_members"],
            "n_attached": family["n_attached"],
            "msa_width": n_cols,
            "superkingdom_counts": family["superkingdom_counts"],
            "n_human": family["n_human"],
            "dark_frac": family["dark_frac"],
            "pfam39": family["pfam39"],
            "pgap13": family["pgap13"],
            "badges": family["badges"],
            "discovery_notes": family["discovery_notes"],
            "trees_included": trees_included,
            "default_tree": family["trees"].get("default_tree"),
            "tree_builders": family.get("tree_builders", {}),
            "has_branch_supports": has_supports,
            "branch_supports": branch_supports,
            "branch_support_note": branch_support_note,
            "alignment_included": bool(sto_text),
            "alignment_files": alignment_files,
            "alignment_source": sto_source,
            "branch_stats": branch_stats or {},
            "discovery": blob.get("discovery") or {},
            "citation": {
                "dataset_doi": "10.5281/zenodo.25535517",
                "method_doi": "10.64898/2026.12.03.771265",
                "url": "https://atlas.0psearch.com",
            },
        })
        files.append(("metadata.json", (json.dumps(meta, indent=2, allow_nan=False) + "\n").encode("utf-8")))

        if sto_text:
            alignment_readme = [
                "  - alignment.sto : Full 0p-MSA structural alignment (Stockholm 1.0 with #=GC RF & Cc_cons)",
                "  - alignment.fasta : Aligned sequences in standard FASTA format",
            ]
        elif profile.tier == "known":
            alignment_readme = [
                "  - (Per-sequence Stockholm MSA is not bundled for annotated 'known' families in v1; "
                "profile_consensus.fasta and full column tracks are provided.)"
            ]
        elif profile.tier in ("strict_novel", "bridge"):
            alignment_readme = [
                f"  - (Per-sequence Stockholm MSA for this '{profile.tier}' family was unavailable on this server; "
                "see Zenodo 10.5281/zenodo.25535517. profile_consensus.fasta and full column tracks are provided.)"
            ]
        else:
            alignment_readme = [
                f"  - (Per-sequence Stockholm MSA is not bundled for tier '{profile.tier or 'unknown'}' in v1; "
                "profile_consensus.fasta and full column tracks are provided.)"
            ]
        readme_lines = [
            f"0p-Atlas v1 Export — Family #{fid} ({family['display_name']})",
            "=" * 72,
            "",
            f"Novelty tier: {family['novelty_tier'] or 'unknown'}",
            f"Core members: {family['n_members']}  |  Attached domains: {family['n_attached']}  |  MSA columns: {n_cols}",
            "",
            "Files included:",
            *[f"  - trees/{k}.nwk : Newick tree ({k})" for k in trees_included],
            *alignment_readme,
            *(["  - profile_consensus.fasta : Consensus sequence from the family AA frequency profile"] if consensus else []),
            "  - columns.tsv : Full-resolution per-column 3D conservation (Cc), occupancy, sequence entropy, and mean clipped pLDDT",
            "  - members.tsv : Core member accessions, taxonomy, length, AlphaFold pLDDT, and leave-one-out anomaly scores",
            *(["  - attached_members.tsv : Single-structure / multi-domain placements onto this family"] if attached else []),
            "  - metadata.json : Family metadata, branch support and model fit statistics, and discovery records",
            "",
            "Notes on confidence scores:",
            "  - AlphaFold pLDDT: per-member mean pLDDT is in members.tsv; per-column mean_conf_norm averages",
            "    clamp((pLDDT - 50) / 30, 0, 1) across aligned residues, with mean_clipped_plddt = 50 + 30 * mean_conf_norm.",
            "  - 3D conservation (Cc): continuous geometric conservation per alignment column (in columns.tsv and #=GC Cc_cons).",
            "  - Leave-one-out anomaly (loo_anomaly): structural outlier score per member in members.tsv.",
            f"  - {branch_support_note}",
            "",
            "Citation:",
            "  Boger, R. S. & Doudna, J. A. 0p-Atlas v1 (Zenodo, 2026) doi:10.5281/zenodo.25535517",
            "  Boger, R. S. & Doudna, J. A. bioRxiv (2026) doi:10.64898/2026.12.03.771265",
            "  Portal: https://atlas.0psearch.com",
            "",
        ]
        files.insert(0, ("README.txt", "\n".join(readme_lines).encode("utf-8")))
        return f"0p-atlas-family-{_safe_export_token(fid)}.zip", _make_export_zip(files)

    def _build_live_export(self, family: dict) -> tuple[str, bytes]:
        deep = family.get("source") == "deep_3d"
        acc = _safe_export_token(family.get("query_uniprot") or family.get("family_id") or "query")
        files: list[tuple[str, bytes]] = []
        tree_supports = {}
        domain_trees = []
        if deep:
            for tree in family.get("domain_trees") or []:
                newick = (tree.get("newick") or "").strip()
                if not newick:
                    continue
                if not newick.endswith(";"):
                    newick += ";"
                tid = _safe_export_token(tree.get("id") or tree.get("label") or str(len(tree_supports) + 1))
                fname = f"trees/region_{tid}.nwk"
                files.append((fname, (newick + "\n").encode("utf-8")))
                tree_supports[fname] = tree.get("branch_supports")
                domain_trees.append({k: v for k, v in tree.items() if k != "newick"})
        else:
            for key in ("joint_ml", "struct_ml", "struct_dist"):
                newick = ((family.get("trees") or {}).get(key) or "").strip()
                if not newick:
                    continue
                if not newick.endswith(";"):
                    newick += ";"
                fname = f"trees/{key}.nwk"
                files.append((fname, (newick + "\n").encode("utf-8")))
                tree_supports[fname] = None

        member_by_acc = {m["uniprot"]: m for m in family.get("members") or []}
        aligned_seqs = family.get("aligned_seqs") or []
        alignment_files: list[str] = []
        if aligned_seqs:
            fasta_lines: list[str] = []
            for row in aligned_seqs:
                extra = []
                if row.get("is_query"):
                    extra.append("query")
                if row.get("role"):
                    extra.append(f"role={row['role']}")
                tm_q = _finite(row.get("tm_q"))
                if tm_q is not None:
                    extra.append(f"TM_q={tm_q:.3f}")
                fasta_lines.append(_format_fasta_header(row["uniprot"], member_by_acc.get(row["uniprot"]) or row, extra))
                fasta_lines.append(_wrap_fasta_seq(row["seq"]))
            files.append(("alignment.fasta", ("\n".join(fasta_lines) + "\n").encode("utf-8")))
            alignment_files.append("alignment.fasta")

        tracks = family.get("_full_tracks") or family.get("msa_tracks") or {}
        positions = tracks.get("positions") or []
        cc = tracks.get("cc") or []
        occ = tracks.get("occ") or []
        ent = tracks.get("aa_entropy") or []
        conf = tracks.get("mean_conf") or []
        support = tracks.get("support") or []
        global_occ = tracks.get("global_occ") or []
        inv_cols = {int(s["col"]) for s in tracks.get("invisible_sites") or [] if "col" in s}
        loss_cols = {int(c) for c in tracks.get("core_loss_cols") or []}
        col_headers = ["col", "cc", "occ", "aa_entropy_bits", "mean_clipped_plddt"]
        if deep:
            col_headers.extend(["support", "global_occ"])
        col_headers.extend(["is_invisible_site", "is_core_loss_col"])
        col_rows: list[list] = []
        for idx, pos in enumerate(positions):
            row = [
                int(pos),
                cc[idx] if idx < len(cc) else None,
                occ[idx] if idx < len(occ) else None,
                ent[idx] if idx < len(ent) else None,
                conf[idx] if idx < len(conf) else None,
            ]
            if deep:
                row.extend([
                    support[idx] if idx < len(support) else None,
                    global_occ[idx] if idx < len(global_occ) else None,
                ])
            row.extend([1 if int(pos) in inv_cols else 0, 1 if int(pos) in loss_cols else 0])
            col_rows.append(row)
        files.append(("columns.tsv", _tsv_bytes(col_headers, col_rows)))

        if deep:
            mem_headers = [
                "uniprot", "dom_id", "is_query", "role", "direction", "family_id",
                "tm_q", "tm_t", "lrlddt_q", "lrlddt_t", "k", "kh",
                "length_aa", "plddt", "superkingdom", "organism", "title", "blocks",
            ]
            mem_rows = [
                [
                    m.get("uniprot"), m.get("dom_id"), 1 if m.get("is_query") else 0,
                    m.get("role"), m.get("direction"), m.get("family_id"),
                    m.get("tm_q"), m.get("tm_t"), m.get("lrlddt_q"), m.get("lrlddt_t"),
                    m.get("k"), m.get("kh"), m.get("L"),
                    round(m["plddt"], 2) if _finite(m.get("plddt")) is not None else None,
                    m.get("superkingdom_name"), m.get("organism"), m.get("title"),
                    ";".join(f"q{b['q_start']}-{b['q_end']}:t{b['t_start']}-{b['t_end']}" for b in (m.get("blocks") or [])),
                ]
                for m in family.get("members") or []
            ]
        else:
            tm_by_acc = {row["uniprot"]: row.get("tm_q") for row in aligned_seqs}
            mem_headers = [
                "uniprot", "dom_id", "is_query", "tm_q", "length_aa", "plddt",
                "superkingdom", "organism", "title", "is_human",
            ]
            mem_rows = [
                [
                    m.get("uniprot"), m.get("dom_id"),
                    1 if m.get("uniprot") == family.get("query_uniprot") else 0,
                    tm_by_acc.get(m.get("uniprot")), m.get("L"),
                    round(m["plddt"], 2) if _finite(m.get("plddt")) is not None else None,
                    m.get("superkingdom_name"), m.get("organism"), m.get("title"),
                    1 if m.get("is_human") else 0,
                ]
                for m in family.get("members") or []
            ]
        files.append(("members.tsv", _tsv_bytes(mem_headers, mem_rows)))

        branch_support_note = _branch_support_note(
            tree_supports, "Newick trees for this family carry branch lengths only." if tree_supports else
            "No region tree met the overlap threshold.",
        )
        meta = _json_clean({
            "export_schema": "0p_atlas_family_export_v1",
            "mode": "deep_3d" if deep else "neighborhood_3d",
            "family_id": family.get("family_id"),
            "query_uniprot": family.get("query_uniprot"),
            "display_name": family.get("display_name"),
            "n_members": family.get("n_members"),
            "msa_width": tracks.get("msa_width"),
            "track_step": tracks.get("step", 1),
            "superkingdom_counts": family.get("superkingdom_counts"),
            "n_human": family.get("n_human"),
            "dark_frac": family.get("dark_frac"),
            "trees_included": list(tree_supports),
            "domain_trees": domain_trees if deep else None,
            **({"builder": family.get("builder")} if not deep else {}),
            "has_branch_supports": any(support is not None for support in tree_supports.values()),
            "branch_support_note": branch_support_note,
            "alignment_included": bool(alignment_files),
            "alignment_files": alignment_files,
            "retrieval": family.get("retrieval"),
            "caveat": family.get("caveat"),
            "discovery_notes": family.get("discovery_notes") or [],
            "citation": {
                "dataset_doi": "10.5281/zenodo.25535517",
                "method_doi": "10.64898/2026.12.03.771265",
                "url": "https://atlas.0psearch.com",
            },
        })
        files.append(("metadata.json", (json.dumps(meta, indent=2, allow_nan=False) + "\n").encode("utf-8")))

        mode_label = "Shared Domains (deep_3d)" if deep else "3D Homologs (neighborhood_3d)"
        readme_lines = [
            f"0p-Atlas v1 Export — {family.get('display_name')} ({mode_label})",
            "=" * 72,
            "",
            f"Query: {family.get('query_uniprot')}  |  Members: {family.get('n_members')}  |  Columns: {tracks.get('msa_width')}",
            "",
            "Files included:",
            *[f"  - {name} : Newick structural distance tree" for name in tree_supports],
            *(["  - alignment.fasta : Query-projected structural MSA in FASTA format"] if alignment_files else []),
            "  - columns.tsv : Per-column 3D conservation (Cc), occupancy, sequence entropy (bits), and mean clipped pLDDT",
            "  - members.tsv : Member accessions, structural similarity metrics, taxonomy, length, and AlphaFold pLDDT",
            "  - metadata.json : Retrieval diagnostics, region tree spans, branch supports, and provenance",
            "",
            f"  - {branch_support_note}",
            "",
            "Citation:",
            "  Boger, R. S. & Doudna, J. A. 0p-Atlas v1 (Zenodo, 2026) doi:10.5281/zenodo.25535517",
            "  Boger, R. S. & Doudna, J. A. bioRxiv (2026) doi:10.64898/2026.12.03.771265",
            "  Portal: https://atlas.0psearch.com",
            "",
        ]
        files.insert(0, ("README.txt", "\n".join(readme_lines).encode("utf-8")))
        prefix = "0p-atlas-domains" if deep else "0p-atlas-homologs"
        return f"{prefix}-{acc}.zip", _make_export_zip(files)

    def _items(self, fids, kind, s):
        lookup = getattr(getattr(s, "base", None), "lookup", None)
        representatives = {fid: lookup(self._catalog[fid].rep) for fid in fids} if lookup else {}
        ids = list(dict.fromkeys(i for i in representatives.values() if i is not None))
        cached = s.cached_meta(ids) if ids and hasattr(s, "cached_meta") else {}
        out = []
        for fid in fids:
            p = self._catalog[fid]
            title = cached.get(representatives.get(fid), {}).get("title") or None
            out.append({
                "family_id": fid, "display_name": self._display_name(fid, title), "n_members": p.n_members,
                "novelty_tier": p.tier, "badges": self._badges(fid), "superkingdom_counts": p.counts.copy(),
                "n_human": p.n_human, "rep_uniprot": p.rep or None, "rep_title": title,
                "note": self._note(kind, fid),
            })
        return out

    def _load_crispr(self):
        seeds, benchmark = crispr_catalog()
        self._crispr = {}

        def add(fid, label, acc=None, title=None, note=None):
            self._crispr.setdefault(fid, (label, acc, title, note or "Curated CRISPR-associated structural family"))

        def effector(acc, label, title=None, benchmark_hit=False):
            seed = seeds.get(acc, {})
            dom_id = seed.get("dom_id")
            strict = (self._atlas.family_id_for_protein(dom_id)
                      if dom_id is not None and 0 <= dom_id < self._atlas.n_proteins else None)
            fid = strict if strict is not None and self._catalog[strict].n_members >= 6 else f"nb:{acc}"
            note = ("Cas13/HEPN structural benchmark entry" if benchmark_hit else
                    "Curated CRISPR effector" + (" · 3D structural neighborhood" if fid.startswith("nb:") else ""))
            add(fid, label, acc, title or seed.get("protein_name"), note)

        effector("Q99ZW2", "Cas9 · SpyCas9")
        for acc in CAS13_REFERENCES:
            effector(acc, f"Cas13a · {acc}")
        effector("U2UMQ6", "Cas12a · AsCpf1")
        for fid, label in (("25203", "Cas9 structural family"), ("46316", "Cas9/Csn1 structural family"),
                           ("42331", "Cas12a/Cpf1-associated domain family"), ("46312", "Cas12a/Cpf1 structural family")):
            if fid in self._catalog:
                add(fid, label)
        for acc in CAS13_BENCHMARK_REFERENCES:
            if acc in benchmark:
                effector(acc, f"Cas13/HEPN structural benchmark · {acc}", benchmark[acc], benchmark_hit=True)

        for tag in ("Cas1", "Cas2", "Cas3", "Cas5", "Cas6", "Cas7", "Cas8", "Cas10", "CARF/Csm6/Csx1"):
            families = defaultdict(list)
            for seed in seeds.values():
                dom_id = seed.get("dom_id")
                if seed["cas_tag"] == tag and dom_id is not None and 0 <= dom_id < self._atlas.n_proteins:
                    fid = self._atlas.family_id_for_protein(dom_id)
                    if fid is not None and fid not in self._crispr:
                        families[fid].append(seed)
            ranked = sorted(families, key=lambda fid: (-len(families[fid]), -self._catalog[fid].n_members, fid))
            for fid in ranked[:2]:
                seed = max(families[fid], key=lambda row: (row["reviewed"] == "reviewed", row["mean_plddt"] or 0))
                add(fid, f"{tag} · {self._display_name(fid, seed['protein_name'])}")
        self._discoveries["crispr"] = list(self._crispr)

    def _crispr_items(self, fids, s):
        regular = iter(self._items([fid for fid in fids if fid in self._catalog], "crispr", s))
        for fid in fids:
            label, acc, title, note = self._crispr[fid]
            if fid in self._catalog:
                item = next(regular)
                if acc is not None:
                    item.update(rep_uniprot=acc, rep_title=title)
            else:
                dom_id = s.base.lookup(acc) if s is not None else None
                ids = self._neighborhood_members(dom_id, s, 24)[0] if dom_id is not None else []
                counts = dict.fromkeys(_SUPERKINGDOMS, 0)
                if ids and s.meta is not None:
                    taxonomy = [s.meta.taxonomy_brief(i) for i in ids]
                    for tax in taxonomy:
                        counts[tax["superkingdom_name"]] += 1
                    n_human = sum(tax["is_human"] for tax in taxonomy)
                else:
                    counts["Unknown"] = len(ids)
                    n_human = 0
                if dom_id is not None:
                    title = s.cached_meta([dom_id]).get(dom_id, {}).get("title") or title
                item = {"family_id": fid, "rep_uniprot": acc, "rep_title": title,
                        "n_members": len(ids), "novelty_tier": None, "badges": [],
                        "superkingdom_counts": counts, "n_human": n_human}
            yield {**item, "display_name": label, "note": note}

    def list_discoveries(self, kind: str = "luca", limit: int = 40, offset: int = 0, s=None) -> dict:
        fids = self._discoveries[kind]
        start = max(0, offset)
        page = fids[start:start + max(0, limit)]
        items = list(self._crispr_items(page, s)) if kind == "crispr" else self._items(page, kind, s)
        return {"kind": kind, "total": len(fids), "items": items}

    def _live_protein_item(self, dom_id, acc, title, organism, s):
        ids, _ = self._neighborhood_members(dom_id, s, 24)
        counts = dict.fromkeys(_SUPERKINGDOMS, 0)
        n_human = 0
        taxonomy_brief = getattr(s.meta, "taxonomy_brief", None)
        if taxonomy_brief is None:
            counts["Unknown"] = len(ids)
        else:
            for i in ids:
                tax = taxonomy_brief(i)
                counts[tax["superkingdom_name"]] += 1
                n_human += tax["is_human"]
        return {
            "family_id": f"nb:{acc}", "display_name": title or acc, "rep_uniprot": acc, "rep_title": title,
            "n_members": len(ids), "novelty_tier": None, "badges": ["Live 3D tree"],
            "superkingdom_counts": counts, "n_human": n_human,
            "note": " · ".join(p for p in ("Live 3D tree", acc, organism) if p), "is_live": True,
        }

    def search_families(self, query: str, limit: int = 25, s=None) -> list[dict]:
        query = query.strip()
        if not query or limit <= 0:
            return []
        exact_family = self.resolve_family_id(query)
        exact = [exact_family] if exact_family is not None else []
        max_live = 10
        direct, tiny = [], []
        accession_substrings = set()
        needle = _search_name(query)
        if needle:
            matches = ((fid, text) for fid, text in self._search_index if needle in text and fid != exact_family)
            for fid, text in matches:
                if self._catalog[fid].n_members >= 5:
                    direct.append(fid)
                    if len(direct) >= limit:
                        break
                else:
                    tiny.append(fid)
                    annotations, separator, rep = text.rpartition("\0")
                    if separator and needle not in annotations and not rep.startswith(needle):
                        accession_substrings.add(fid)

        relevant, other_live = [], []
        live = {}
        live_accessions = set()
        if getattr(s, "meta", None) is not None:
            hits = s.meta.search(query, limit=30, allow_remote=False)
            query_upper = query.upper()
            exact_rep = self._catalog[exact_family].rep.upper() if exact_family is not None else ""
            for hit in sorted(hits, key=lambda hit: (hit.get("uniprot") or "").upper() != query_upper):
                acc = hit.get("uniprot") or ""
                acc_upper = acc.upper()
                is_exact = acc_upper == query_upper
                if len(direct) >= limit and not is_exact:
                    break
                dom_id = hit["dom_id"]
                fid = self._atlas.family_id_for_protein(dom_id)
                if fid is not None and self._catalog[fid].n_members >= 5:
                    (exact if is_exact else relevant).append(fid)
                elif acc and acc_upper != exact_rep and len(live) < max_live:
                    if acc_upper in live_accessions:
                        continue
                    item = self._live_protein_item(dom_id, acc, hit.get("title"), hit.get("organism"), s)
                    key = item["family_id"]
                    live[key] = item
                    live_accessions.add(acc_upper)
                    curated = hit.get("match_source") in ("crispr_curated", "cas13_curated", "curated")
                    exact_gene = (hit.get("gene") or "").upper() == query_upper
                    if is_exact:
                        exact.append(key)
                    elif curated or exact_gene or item["n_members"] >= 5:
                        relevant.append(key)
                    else:
                        other_live.append(key)
                elif fid is not None:
                    tiny.append(fid)

        if live:
            # A name can also appear by chance inside an unrelated representative accession.
            tiny = [fid for fid in tiny if fid not in accession_substrings
                    and self._catalog[fid].rep.upper() not in live_accessions]
        ordered = list(dict.fromkeys(exact + direct + relevant + other_live + tiny))[:limit]
        strict = iter(self._items([fid for fid in ordered if fid not in live], "search", s))
        return [live[fid] if fid in live else next(strict) for fid in ordered]
