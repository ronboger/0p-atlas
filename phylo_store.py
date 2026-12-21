"""Read-only structural families, placements, discovery tables and profile tracks."""

from __future__ import annotations

import csv
import gzip
import json
import math
import os
from dataclasses import dataclass
from numbers import Integral
from pathlib import Path

import numpy as np

from atlas_export_reader import (
    AtlasPhyloLookup,
    FLAG_LOO_OUTLIER,
    UNPLACED_FAMILY,
    is_luca_candidate,
)

DEFAULT_PHYLO_DIR = Path(os.environ.get("AFDB_PHYLO_DIR", "/data/ron/afdb_phylo_atlas/prod_bidir3d"))

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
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
    def __init__(self, prod_dir: Path | str | None = None) -> None:
        root = Path(DEFAULT_PHYLO_DIR if prod_dir is None else prod_dir)
        self._atlas = AtlasPhyloLookup(root / "atlas_export")
        self._profile_maps = ()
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
        except BaseException:
            self.close()
            raise

    def close(self) -> None:
        self._atlas.close()
        # Payloads own their lists, so dropping the store's memmap references releases the mappings.
        self._profile_maps = ()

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
        return {
            "status": status, "status_label": _STATUS_LABELS[status],
            **(ref or {"family_id": None, "family_name": None, "n_members": None}),
            "novelty_tier": self._catalog[fid].tier if fid is not None else None,
            "badges": self._badges(fid) if fid is not None else [],
            "architecture": architecture, "nearest_family": nearest,
        }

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

    def get_family(self, fid: str | int, s, highlight_dom_id: int | None = None) -> dict:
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
            member = s.brief(dom_id, cached.get(dom_id, {}))
            members.append({
                "dom_id": dom_id, "uniprot": member["uniprot"],
                "tree_label": names[i] if names else member["uniprot"],
                "title": member["title"], "organism": member["organism"],
                "superkingdom": member["superkingdom"], "superkingdom_name": member["superkingdom_name"],
                "is_human": member["is_human"], "L": member["L"], "plddt": _finite(member["plddt"]),
                "cluster": member["cluster"], "loo_anomaly": _finite(score),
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
        return {
            "family_id": fid, "display_name": self._display_name(fid, rep_title), "n_members": p.n_members,
            "novelty_tier": p.tier, "pfam39": p.pfam.copy() if p.pfam else None,
            "pgap13": p.pgap.copy() if p.pgap else None, "badges": self._badges(fid),
            "highlight_dom_id": int(highlight_dom_id) if highlight_dom_id is not None else None,
            "superkingdom_counts": p.counts.copy(), "n_human": p.n_human, "dark_frac": p.dark_frac,
            "trees": trees, "members": members, "msa_tracks": self._msa_tracks(fid, blob, p.width),
            "logo": self._logo(p), "discovery_notes": notes,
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

    def list_discoveries(self, kind: str = "luca", limit: int = 40, offset: int = 0, s=None) -> dict:
        fids = self._discoveries[kind]
        start = max(0, offset)
        return {"kind": kind, "total": len(fids), "items": self._items(fids[start:start + max(0, limit)], kind, s)}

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
