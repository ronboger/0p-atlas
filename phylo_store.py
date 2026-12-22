"""Read-only structural families, placements, discovery tables and profile tracks."""

from __future__ import annotations

import csv
import ctypes
import gzip
import json
import math
import os
import struct
import sys
import weakref
from collections import OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from dataclasses import dataclass
from numbers import Integral
from pathlib import Path
from threading import Lock

import numpy as np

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
_RESIDUE_DB = str(Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect")) / "db" / "afdb_cluster_2m_0p_careflect")
_AA_BYTES = np.frombuffer((AA_ORDER + "X" * (256 - len(AA_ORDER))).encode(), dtype=np.uint8)
_GAP_OPEN, _GAP_EXTEND = np.float32(21.0), np.float32(2.1)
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


class _ResidueStore:
    def __init__(self, prefix, n_proteins):
        meta = np.memmap(prefix + ".meta", dtype=np.uint8, mode="r")
        magic, n, _, dim, _, total = struct.unpack_from("<8sIIIIQ", meta)
        if magic[:6] != b"0PDBv4" or n != n_proteins or dim <= 0:
            raise ValueError(f"{prefix}: unexpected 0PDBv4 metadata header")
        self.dim = int(dim)
        self.domains = np.frombuffer(meta, dtype=np.dtype({
            "names": ["offset", "length"], "formats": ["<u8", "<u2"], "offsets": [0, 14], "itemsize": 32
        }), count=n, offset=64)
        self.files = []
        try:
            for suffix, stride in ((".feat_u8", self.dim), (".rscale_f32", 4), (".aa", 1), (".conf_u8", 1)):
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

    def chain(self, dom_id, expected_length):
        offset, length = map(int, self.domains[dom_id])
        if length != expected_length:
            raise ValueError(f"Feature store and Atlas lengths disagree for protein {dom_id}")
        # Like the Cα reader, use pread so cold ZFS reads release the GIL.
        data = []
        for fd, stride in self.files:
            size, start = length * stride, offset * stride
            block = bytearray()
            while len(block) < size:
                chunk = os.pread(fd, size - len(block), start + len(block))
                if not chunk:
                    raise OSError(f"short read of residue data for protein {dom_id}")
                block.extend(chunk)
            data.append(block)
        features, scale, aa, conf = data
        desc = np.frombuffer(features, np.uint8).reshape(length, self.dim).astype(np.float32)
        desc -= 90.0
        desc *= np.frombuffer(scale, "<f4")[:, None]
        return desc, np.frombuffer(aa, np.uint8), 50.0 + np.frombuffer(conf, np.uint8).astype(np.float32) * (30.0 / 255)


def _load_gotoh():
    try:
        gotoh = ctypes.CDLL(str(Path(__file__).resolve().parent / "bin/libfast_star_msa.so")).gotoh_local
    except (OSError, AttributeError):
        return None
    gotoh.argtypes = [np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS"),
                      ctypes.c_int, ctypes.c_int, ctypes.c_float, ctypes.c_float,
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
        search_text = "\0".join((pfam_name, row["pfam39_top_acc"], pgap_name, row["pgap13_top_acc"], rep))
        return cls(
            int(row["profile_idx"]), int(row["n_members"]), int(row["msa_width"]),
            int(row["n_human"]), _finite(row["dark_frac"], 0.0), _finite(row["mean_cc"], 0.0),
            {key: int(counts.get(key, 0)) for key in _SUPERKINGDOMS}, rep, row["novelty_tier"] or None,
            pfam, pgap, pfam_name or pgap_name or None, search_text.casefold(),
        )


class PhyloStore:
    def __init__(self, prod_dir: Path | str = DEFAULT_PHYLO_DIR) -> None:
        root = Path(prod_dir)
        self._atlas = AtlasPhyloLookup(root / "atlas_export")
        self._profile_maps = ()
        self._residues = None
        self._gotoh = _load_gotoh()
        self._blas_threads = _local_blas_threads()
        self._align_pool = ThreadPoolExecutor(max_workers=12, thread_name_prefix="atlas-msa",
                                              initializer=self._blas_threads, initargs=(1,))
        self._residue_pool = ThreadPoolExecutor(max_workers=24, thread_name_prefix="atlas-residues")
        self._neighborhood_lock = Lock()
        self._neighborhood_cache = OrderedDict()
        self._neighborhood_state = None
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
        # Payloads own their lists, so dropping the store's memmap references releases the mappings.
        self._profile_maps = ()
        self._align_pool.shutdown()
        self._residue_pool.shutdown()
        if self._residues is not None:
            self._residues.close()
        self._residues = None
        self._neighborhood_cache.clear()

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
        return (self._catalog[fid].annotation_name
                or (title if _informative_title(title) else f"Uncharacterized structural family #{fid}"))

    def family_display_name(self, fid: str, s=None) -> str:
        p = self._catalog[fid]
        if p.annotation_name or s is None:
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

    def _attached_members(self, fid, s):
        slots = self._slots
        ranked = sorted(self._attached_by_fam.get(fid, ()),
                        key=lambda i: -_finite(slots["tm_core"][i], 0.0))
        best_by_protein = {}
        for i in ranked:
            best_by_protein.setdefault(int(self._slot_targets[i]), i)
        selected = list(best_by_protein)[:50]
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
        if s.top_t is None:
            return {}
        scores = s.top_tm_q[dom_id] if s.top_tm_q is not None else [None] * len(s.top_t[dom_id])
        row = {}
        for target, score in zip(s.top_t[dom_id].tolist(), scores, strict=True):
            if 0 <= target < s.base.N and target != dom_id:
                tm = _finite(score)
                if target not in row or (tm is not None and tm > (row[target] or 0)):
                    row[target] = tm
        return row

    def _neighborhood_members(self, dom_id, s, limit):
        row = self._tm_row(dom_id, s)
        neighbors = [i for i, tm in row.items() if tm is not None and tm >= _TM_NEIGHBOR_MIN]
        if len(neighbors) < 8:
            neighbors = list(row)[:12]
        return [dom_id, *neighbors[:limit - 1]], row

    def _align_neighbor(self, query, target_future):
        target, aa, conf = target_future.result()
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
        return aligned_aa, cc, aligned_conf

    def _neighborhood_msa(self, ids, members, newick):
        chains = [self._residue_pool.submit(self._residues.chain, i, m["L"])
                  for i, m in zip(ids, members, strict=True)]
        query, aa, conf = chains[0].result()
        query_cc = np.clip(np.einsum("ij,ij->i", query, query), 0, 1)
        rows = [(aa.astype(np.int16), query_cc, conf)]
        # Submit the longest jobs first to reduce the tail of the parallel MSA.
        schedule = sorted(range(1, len(chains)), key=lambda i: -members[i]["L"])
        alignments = {i: self._align_pool.submit(self._align_neighbor, query, chains[i]) for i in schedule}
        rows.extend(alignments[i].result() for i in range(1, len(chains)))
        aligned, similarities, confidence = map(np.stack, zip(*rows, strict=True))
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
        tracks = {"msa_width": width, "step": step, "positions": list(range(1, width + 1, step))}
        for key, values in (("cc", cc), ("occ", occ), ("aa_entropy", entropy), ("mean_conf", mean_conf)):
            tracks[key] = _track(values[::step], 3)
        candidates = np.flatnonzero((occ >= 0.70) & (cc >= 0.85) & (entropy >= 2.8))
        scores = cc[candidates] * entropy[candidates]
        top_sites = np.sort(candidates[np.argsort(-scores, kind="stable")[:12]])
        tracks["invisible_sites"] = [
            {"col": i + 1, "cc": round(float(cc[i]), 3), "aa_entropy": round(float(entropy[i]), 3),
             "occ": round(float(occ[i]), 3), "note": "Structure remains conserved despite amino-acid variation"}
            for i in top_sites.tolist()
        ]
        tracks["core_loss_cols"] = []
        if self._core_loss_available and len(ids) >= 4 and width:
            tree = parse_newick(newick, unroot=False)
            fam = {"member_names": [m["uniprot"] for m in members], "member_ids": ids,
                   "member_mean_plddt": [m["plddt"] for m in members],
                   "cols_Cc": cc, "cols_occ": occ, "cols_mean_conf": mean_conf}
            aa_codes = np.where(aligned < len(AA_ORDER), aligned, -1)
            leaves = build_leaf_table(tree, fam)
            tracks["core_loss_cols"] = sorted({
                col + 1 for loss in core_site_loss(tree, leaves, fam, aa_codes)
                if loss["status"] == "candidate" for col in loss["lost_cols"]
            })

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
        return tracks, logo, [row.tobytes().decode("ascii") for row in chars]

    def build_neighborhood_phylo(self, dom_id: int, s, max_members: int = 24) -> dict:
        dom_id = int(dom_id)
        if not 0 <= dom_id < s.base.N:
            raise KeyError(dom_id)
        limit = min(24, max(2, int(max_members)))
        key = dom_id, limit
        with self._neighborhood_lock:
            if self._neighborhood_state is None or self._neighborhood_state() is not s:
                self._neighborhood_cache.clear()
                self._neighborhood_state = weakref.ref(s)
            cached = self._neighborhood_cache.get(key)
            if cached is not None:
                self._neighborhood_cache.move_to_end(key)
            elif self._residues is None:
                prefix = os.environ.get("AFDB_CA_DB", _RESIDUE_DB)
                self._residues = _ResidueStore(prefix, s.base.N)
        if cached is not None:
            return deepcopy(cached)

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
        newick, order = _neighbor_joining(distances, [m["uniprot"] for m in members])
        tracks, logo, sequences = self._neighborhood_msa(ids, members, newick)
        aligned = [
            {**{key: members[i][key] for key in ("uniprot", "title", "organism", "superkingdom_name")},
             "is_query": i == 0, "tm_q": tm_q[i], "seq": sequences[i]}
            for i in order
        ]
        counts = dict.fromkeys(_SUPERKINGDOMS, 0)
        for member in members:
            counts[member["superkingdom_name"]] += 1
        acc, title = members[0]["uniprot"], members[0]["title"]
        result = {
            "family_id": f"nb:{acc}", "source": "neighborhood_3d", "query_uniprot": acc,
            "display_name": f"3D Homologs of {acc}" + (f" · {title}" if _informative_title(title) else ""),
            "n_members": len(members), "novelty_tier": None, "pfam39": None, "pgap13": None,
            "badges": [], "highlight_dom_id": dom_id, "superkingdom_counts": counts,
            "n_human": sum(m["is_human"] for m in members),
            "dark_frac": sum(not _informative_title(m["title"]) for m in members) / len(members),
            "trees": {"joint_ml": None, "struct_ml": None, "struct_dist": newick, "default_tree": "struct_dist"},
            "members": members, "msa_tracks": tracks, "logo": logo, "aligned_seqs": aligned,
            "discovery_notes": [], "n_attached": 0, "attached_members": [],
        }
        with self._neighborhood_lock:
            if self._neighborhood_state() is s:
                self._neighborhood_cache[key] = result
                self._neighborhood_cache.move_to_end(key)
                if len(self._neighborhood_cache) > 64:
                    self._neighborhood_cache.popitem(last=False)
        return deepcopy(result)

    def get_family(self, fid: str | int, s, highlight_dom_id: int | None = None) -> dict:
        if isinstance(fid, str) and fid.strip().startswith("nb:"):
            dom_id = s.base.lookup(fid.strip()[3:])
            if dom_id is None:
                raise KeyError(fid)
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
        notes = [
            {"kind": kind, "title": _BADGES[kind], "detail": self._note(kind, fid)}
            for kind, rows in self._events.items() if fid in rows
        ]
        if p.tier == "strict_novel":
            notes.append({"kind": "novel", "title": _BADGES["novel"], "detail": self._note("novel", fid)})
        rep_id = s.base.lookup(p.rep) if p.rep and not p.annotation_name else None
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
            "trees": trees, "members": members, "msa_tracks": self._msa_tracks(fid, blob, p.width),
            "logo": self._logo(p), "discovery_notes": notes,
            "n_attached": n_attached, "attached_members": attached,
        }

    def _items(self, fids, kind, s):
        representatives = {fid: s.base.lookup(self._catalog[fid].rep) for fid in fids} if s is not None else {}
        ids = list(dict.fromkeys(i for i in representatives.values() if i is not None))
        cached = s.cached_meta(ids) if ids else {}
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

    def search_families(self, query: str, limit: int = 25, s=None) -> list[dict]:
        query = query.strip()
        needle = _clean_name(query).casefold()
        if not query or limit <= 0:
            return []
        fid = self.resolve_family_id(query)
        fids = {fid: None} if fid is not None else {}
        if needle:
            for fid, text in self._search_index:
                if len(fids) >= limit:
                    break
                if needle in text:
                    fids[fid] = None
        if len(fids) < limit and s is not None and s.meta is not None:
            for hit in s.meta.search(query, limit=30, allow_remote=False):
                dom_id = hit["dom_id"]
                fid = self._atlas.family_id_for_protein(dom_id)
                if fid is not None:
                    fids[fid] = None
                elif self._placement_class[dom_id]:
                    for i in self._placement_indices(dom_id):
                        fids[str(int(self._slots["family_id"][i]))] = None
                if len(fids) >= limit:
                    break
        return self._items(list(fids)[:limit], "search", s)
