#!/usr/bin/env python3
"""End-to-end benchmark of the AFDB-2M all-vs-all and 0p-Atlas against Cas remote homologs.

Evaluates all five retrieval stages:
  1. Stage-2 SW top-100k (optional; pass --sw-shards or set AFDB_SW_SHARDS)
  2. Stage-3 3D rescore top-2000 (shards_3d)
  3. Exported top-32 bidirectional graph (top32_tids.u32)
  4. Reverse cross-architecture domain index (incoming_domain.edges.bin)
  5. Live 0p-Atlas Domain-level phylogeny (PhyloStore.build_deep_phylo)
     tested BOTH with full 3D shards AND in VPS mode (shards=None).

Covers:
  - RuvC superfamily (Class 2 CRISPR-Cas + OMEGA + RuvC resolvases) mapped from
    curated experimental PDBs into AFDB-2M cluster representatives.
  - HEPN superfamily (Cas13an / Cas13a / AbiD/F).
  - Cross-origin negative controls (RuvC superfamily vs HEPN superfamily).
  - Verified non-Cas multi-domain controls (Protein kinase, RdRp, P450 reductase).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

# Curated AFDB-2M cluster representatives verified by 0p 3D search against
# experimental RuvC-superfamily and HEPN-superfamily PDBs.
GROUPS: dict[str, list[str]] = {
    "Cas9": ["Q99ZW2", "A0A380JD47", "R7KAN2", "A0A2S3U2K5", "A0A389M5Z5", "A0A5M4D410", "A0A1X9SVS1", "A0A7Y3XCD8"],
    "IscB": ["B9MNK9", "A0A415HVH3", "A0A4Y3VUQ8", "A0A496AXD4", "B5W0T1", "D6XY15"],
    "IsrB": ["A0A838RR12", "A0A0P9E2G0"],
    "Cas12a": ["U2UMQ6", "A0A413QB63", "A0A378PH00", "A0A3A5R7B9"],
    "Cas12b": ["A0A1I7F1U9", "A0A1W9NAD3"],
    "Cas12c": ["A0A6J5DIX5", "A0A1L9GZ17"],
    "Cas12f": ["X1FWE6", "A0A7V3MZH0"],
    "Cas12g": ["A0A7V1Q1B6"],
    "Cas12k": ["A0A0D6ACB2", "B7JWD4", "A0A7Y3TUB6"],
    "TnpB": ["A0A2V9Z0H5", "A0A1V3XAU5", "A0A7Y6I922", "A0A0D8FUB2", "A0A1G8UB62", "A0A850ME32", "T0YZB1", "A0A7X4HNF2"],
    "Fanzor1": ["A0A367JXA4", "A0A1Y1IP18", "A0A077X2E7", "A0A1X2GTV0"],
    "Fanzor2": ["A0A6C0EA64", "A0A6C0C5G4"],
    "RuvC": ["A0A1Q4GU41", "A0A1Q8KRM5", "A0A2M7FYF1"],
    "Cas13a": ["A0A4R1YWY2", "A0A2M8UBK0"],
    "Cas13an": ["A0A7C5SD50", "A0A5M8P998"],
    "AbiDF": ["A0A3S5XYX8"],
}

POSITIVE_PAIRS: list[tuple[str, str]] = [
    ("Cas9", "IscB"), ("IscB", "Cas9"),
    ("Cas9", "IsrB"), ("IsrB", "Cas9"),
    ("IscB", "IsrB"), ("IsrB", "IscB"),
    ("IscB", "TnpB"), ("TnpB", "IscB"),
    ("Cas9", "Cas12a"), ("Cas12a", "Cas9"),
    ("Cas9", "Cas12b"), ("Cas12b", "Cas9"),
    ("Cas12a", "TnpB"), ("TnpB", "Cas12a"),
    ("Cas12b", "TnpB"), ("TnpB", "Cas12b"),
    ("Cas12f", "TnpB"), ("TnpB", "Cas12f"),
    ("Cas12g", "TnpB"), ("TnpB", "Cas12g"),
    ("Cas12k", "TnpB"), ("TnpB", "Cas12k"),
    ("Fanzor1", "TnpB"), ("TnpB", "Fanzor1"),
    ("Fanzor2", "TnpB"), ("TnpB", "Fanzor2"),
    ("Fanzor1", "Cas12a"), ("Cas12a", "Fanzor1"),
    ("Fanzor1", "Cas12b"), ("Cas12b", "Fanzor1"),
    ("IscB", "RuvC"), ("RuvC", "IscB"),
    ("TnpB", "RuvC"), ("RuvC", "TnpB"),
    ("Cas13an", "Cas13a"), ("Cas13a", "Cas13an"),
    ("AbiDF", "Cas13an"), ("Cas13an", "AbiDF"),
]

DEEP_BENCH_QUERIES: list[tuple[str, str, list[str]]] = [
    ("SpCas9", "Q99ZW2", ["IscB", "IsrB"]),
    ("Cas9_A0A5M4D410", "A0A5M4D410", ["IscB", "IsrB"]),
    ("Cas9_A0A389M5Z5", "A0A389M5Z5", ["IscB", "IsrB"]),
    ("FnCas9_A0A1X9SVS1", "A0A1X9SVS1", ["IscB", "IsrB"]),
    ("IscB_B9MNK9", "B9MNK9", ["Cas9"]),
    ("IscB_A0A496AXD4", "A0A496AXD4", ["Cas9"]),
    ("IscB_B5W0T1", "B5W0T1", ["Cas9"]),
    ("IscB_A0A415HVH3", "A0A415HVH3", ["Cas9"]),
    ("IscB_A0A4Y3VUQ8", "A0A4Y3VUQ8", ["Cas9"]),
    ("IsrB_A0A838RR12", "A0A838RR12", ["Cas9", "IscB"]),
    ("AsCas12a", "U2UMQ6", ["TnpB", "Fanzor1"]),
    ("AacCas12b", "A0A1I7F1U9", ["TnpB", "Fanzor1"]),
    ("TnpB_A0A1V3XAU5", "A0A1V3XAU5", ["Cas12a", "Cas12b", "Cas12f", "Cas12g", "Cas12k", "Fanzor1"]),
    ("TnpB_A0A7Y6I922", "A0A7Y6I922", ["Cas12a", "Cas12b", "Cas12f", "Cas12g", "Cas12k", "Fanzor1", "Fanzor2"]),
    ("Fanzor1_A0A367JXA4", "A0A367JXA4", ["TnpB", "Cas12b"]),
    ("Cas13an13", "A0A7C5SD50", ["Cas13a"]),
    ("Cas13a_A0A4R1YWY2", "A0A4R1YWY2", ["Cas13an"]),
]

# Verified multi-domain non-Cas controls in AFDB-2M with expected domain title keywords.
NON_CAS_CONTROLS: list[tuple[str, str, list[str]]] = [
    ("Protein_kinase", "A0A2T4VBW0", ["kinase"]),
    ("RdRp_Morus", "W9RM10", ["polymerase"]),
    ("P450_reductase", "K1QHU4", ["reductase", "flavodoxin", "fad", "cytochrome", "oxidoreductase"]),
]


def load_sw_edges(shards_sw: Path | None, all_dids: set[int]) -> tuple[set[int], dict[tuple[int, int], tuple[int, float]], dict]:
    meta: dict = {"present": False, "n_shards": 0, "files": []}
    if shards_sw is None or not shards_sw.is_dir():
        return set(), {}, meta
    out: dict[tuple[int, int], tuple[int, float]] = {}
    covered_dids: set[int] = set()
    t_arr = np.fromiter(all_dids, dtype=np.uint32)
    for sid in range(32):
        qids_path = shards_sw / f"shard_{sid:02d}.qids.u32"
        offs_path = shards_sw / f"shard_{sid:02d}.offsets.u64"
        tids_path = shards_sw / f"shard_{sid:02d}.tids.u32"
        scs_path = shards_sw / f"shard_{sid:02d}.scores.f32"
        if not qids_path.exists():
            continue
        meta["present"] = True
        meta["n_shards"] += 1
        meta["files"].append({
            "shard": sid,
            "qids": _file_stat_id(qids_path),
            "offsets": _file_stat_id(offs_path),
            "tids": _file_stat_id(tids_path),
            "scores": _file_stat_id(scs_path),
        })
        if not (offs_path.exists() and tids_path.exists() and scs_path.exists()):
            continue
        qids = np.fromfile(qids_path, dtype=np.uint32)
        rows = {r: int(q) for r, q in enumerate(qids) if int(q) in all_dids}
        if not rows:
            continue
        offs = np.fromfile(offs_path, dtype=np.uint64)
        if len(offs) != len(qids) + 1:
            continue
        tids_size = tids_path.stat().st_size
        scs_size = scs_path.stat().st_size
        if int(offs[-1]) * 4 > tids_size or int(offs[-1]) * 4 > scs_size:
            continue
        with open(tids_path, "rb") as ft, open(scs_path, "rb") as fs:
            for r, qi in sorted(rows.items()):
                start = int(offs[r])
                end = int(offs[r + 1])
                if end < start or end * 4 > tids_size or end * 4 > scs_size:
                    continue
                n_row = end - start
                if n_row == 0:
                    covered_dids.add(qi)
                    continue
                ft.seek(start * 4)
                fs.seek(start * 4)
                raw_t = ft.read(n_row * 4)
                raw_s = fs.read(n_row * 4)
                if len(raw_t) != n_row * 4 or len(raw_s) != n_row * 4:
                    continue
                tids = np.frombuffer(raw_t, dtype=np.uint32)
                scs = np.frombuffer(raw_s, dtype=np.float32)
                covered_dids.add(qi)
                for idx in np.flatnonzero(np.isin(tids, t_arr)):
                    ti = int(tids[idx])
                    if ti != qi:
                        out[(qi, ti)] = (int(idx) + 1, float(scs[idx]))
    return covered_dids, out, meta


def _file_stat_id(path: Path | None) -> dict | None:
    if path is None or not path.exists():
        return None
    st = path.stat()
    return {"name": path.name, "bytes": st.st_size, "mtime_ns": st.st_mtime_ns}


def _manifest_summary(incoming_dir: Path) -> dict | None:
    manifest_path = incoming_dir / "incoming_domain.json"
    if not manifest_path.exists():
        return None
    data = json.loads(manifest_path.read_text())
    return {
        "path": str(manifest_path),
        "schema": data.get("schema"),
        "n_proteins": data.get("n_proteins"),
        "n_edges": data.get("n_edges"),
        "files": data.get("files"),
        "thresholds": data.get("thresholds"),
    }


def main() -> None:
    env_sw = os.environ.get("AFDB_SW_SHARDS")
    ap = argparse.ArgumentParser()
    ap.add_argument("--incoming-dir", type=Path, default=None,
                    help="Override directory for incoming_domain.{offsets.u32,edges.bin,json}")
    ap.add_argument("--sw-shards", type=Path, default=(Path(env_sw) if env_sw else None),
                    help="Optional Stage-2 SW shard directory (or set AFDB_SW_SHARDS)")
    ap.add_argument("--skip-sw", action="store_true", help="Skip scanning Stage-2 SW shards")
    ap.add_argument("--out", type=Path, default=None, help="Write JSON receipt to path")
    args = ap.parse_args()

    t0 = time.time()
    import server
    import phylo_store

    server.BASE = server.Base()
    server.META_IDX = server.MetaIndex(server.ATLAS, server.PDB_DIR, server.BASE)
    server._open_ca_store()
    server._open_shard3d_store()
    incoming_dir = args.incoming_dir or server.ATLAS
    if args.incoming_dir is not None:
        incoming = phylo_store.IncomingDomainStore(args.incoming_dir, server.BASE.N)
    else:
        server._open_incoming_domain_store()
        incoming = server.INCOMING_DOMAIN
    phylo = server.PhyloStore(server.PHYLO_DIR)
    st = server.State(server.BASE, 1, server.META_IDX)
    shards = server.SHARD3D
    ca = server.CA

    missing_accessions: dict[str, list[str]] = {"groups": [], "deep_queries": [], "non_cas_controls": []}
    grp_dids: dict[str, list[int]] = {}
    all_dids: set[int] = set()
    for g, accs in GROUPS.items():
        dids = []
        for a in accs:
            d = st.base.lookup(a)
            if d is None:
                missing_accessions["groups"].append(f"{g}:{a}")
            else:
                dids.append(d)
        grp_dids[g] = dids
        all_dids.update(dids)

    if args.skip_sw:
        sw_covered_dids, sw_edges, sw_meta = set(), {}, {"present": False, "n_shards": 0, "total_qids_bytes": 0}
    else:
        sw_covered_dids, sw_edges, sw_meta = load_sw_edges(args.sw_shards, all_dids)
    sw_evaluated = bool(sw_covered_dids)

    # Load 3D rescore, top32, incoming_domain edges among all_dids
    all_dids_arr = np.fromiter(all_dids, dtype=np.uint32)
    r3d_edges: dict[tuple[int, int], dict] = {}
    top32_set: set[tuple[int, int]] = set()
    inc_set: set[tuple[int, int]] = set()
    for qi in all_dids:
        row = shards.domain_edges(qi) if shards is not None else None
        if row is not None:
            tids = row["tids"]
            for idx in np.flatnonzero(np.isin(tids, all_dids_arr)):
                ti = int(tids[idx])
                if ti != qi:
                    r3d_edges[(qi, ti)] = {
                        "rk": int(idx) + 1, "n_row": len(tids),
                        "tm_q": float(row["tm_q"][idx]), "tm_t": float(row["tm_t"][idx]),
                        "lr_q": float(row["lr_q"][idx]), "lr_t": float(row["lr_t"][idx]),
                        "k": int(row["k"][idx]), "kh": int(row["kh"][idx]),
                    }
        for t in st.top_t[qi]:
            if int(t) in all_dids and int(t) != qi:
                top32_set.add((qi, int(t)))
        if incoming is not None:
            inc = incoming.incoming_edges(qi)
            if inc is not None:
                for src in inc["tids"]:
                    if int(src) in all_dids:
                        inc_set.add((int(src), qi))

    funnel_rows = []
    print("\n=== STAGE 1-4 ALL-VS-ALL FUNNEL ===")
    print(f"{'Pair':18s} | {'N':3s} | {'SW100k':6s} {'medRk':6s} | {'3D_2k':5s} {'bestTM':6s} {'bestLR':6s} | {'top32':5s} | {'incDom':6s}")
    print("-" * 82)
    for g1, g2 in POSITIVE_PAIRS:
        d1s, d2s = grp_dids[g1], grp_dids[g2]
        n = len(d1s) * len(d2s)
        pair_sw_covered = bool(d1s) and all(q in sw_covered_dids for q in d1s)
        sw_rks = [sw_edges[(q, t)][0] for q in d1s for t in d2s if (q, t) in sw_edges] if pair_sw_covered else None
        r3ds = [r3d_edges[(q, t)] for q in d1s for t in d2s if (q, t) in r3d_edges]
        n_t32 = sum(1 for q in d1s for t in d2s if (q, t) in top32_set)
        n_inc = sum(1 for q in d1s for t in d2s if (q, t) in inc_set)
        med_rk = int(np.median(sw_rks)) if sw_rks else None
        best_tm = round(max(max(e["tm_q"], e["tm_t"]) for e in r3ds), 3) if r3ds else None
        best_lr = round(max(max(e["lr_q"], e["lr_t"]) for e in r3ds), 3) if r3ds else None
        funnel_rows.append({
            "pair": f"{g1}->{g2}", "n": n,
            "sw100k": len(sw_rks) if sw_rks is not None else None,
            "sw_med_rank": med_rk,
            "r3d_2k": len(r3ds), "best_tm": best_tm, "best_lr": best_lr,
            "top32": n_t32, "incoming_domain": n_inc,
        })
        sw_s = f"{len(sw_rks):2d}/{n:<3d}" if sw_rks is not None else "  n/a "
        med_s = f"{med_rk:6d}" if med_rk is not None else "     -"
        tm_s = f"{best_tm:.3f}" if best_tm is not None else "    -"
        lr_s = f"{best_lr:.3f}" if best_lr is not None else "    -"
        print(f"{g1+'->'+g2:18s} | {n:3d} | {sw_s} {med_s} | {len(r3ds):2d}/{n:<2d} {tm_s:6s} {lr_s:6s} | {n_t32:2d}/{n:<2d} | {n_inc:2d}/{n:<3d}")

    # Negative controls: RuvC superfamily vs HEPN superfamily (directed and unordered)
    ruvc_all = {d for g in ("Cas9", "IscB", "IsrB", "Cas12a", "Cas12b", "Cas12c", "Cas12f", "Cas12g", "Cas12k", "TnpB", "Fanzor1", "Fanzor2", "RuvC") for d in grp_dids[g]}
    hepn_all = {d for g in ("Cas13a", "Cas13an", "AbiDF") for d in grp_dids[g]}
    n_unord = len(ruvc_all) * len(hepn_all)
    neg_summary = {
        "n_directed_pairs": 2 * n_unord,
        "n_unordered_pairs": n_unord,
        "r3d_2k_directed": sum(
            (1 if (q, t) in r3d_edges else 0) + (1 if (t, q) in r3d_edges else 0)
            for q in ruvc_all for t in hepn_all
        ),
        "r3d_2k_unordered": sum(1 for q in ruvc_all for t in hepn_all if (q, t) in r3d_edges or (t, q) in r3d_edges),
        "top32_directed": sum(
            (1 if (q, t) in top32_set else 0) + (1 if (t, q) in top32_set else 0)
            for q in ruvc_all for t in hepn_all
        ),
        "top32_unordered": sum(1 for q in ruvc_all for t in hepn_all if (q, t) in top32_set or (t, q) in top32_set),
        "incoming_domain_directed": sum(
            (1 if (q, t) in inc_set else 0) + (1 if (t, q) in inc_set else 0)
            for q in ruvc_all for t in hepn_all
        ),
        "incoming_domain_unordered": sum(1 for q in ruvc_all for t in hepn_all if (q, t) in inc_set or (t, q) in inc_set),
    }

    # Stage 5: Live build_deep_phylo on all benchmark queries (WITH_SHARDS + VPS_NO_SHARDS)
    print("\n=== STAGE 5: LIVE 0p-ATLAS DOMAIN-LEVEL PHYLOGENY ===")
    deep_results = []
    neg_deep_fp = 0
    for label, acc, target_groups in DEEP_BENCH_QUERIES:
        did = st.base.lookup(acc)
        if did is None:
            missing_accessions["deep_queries"].append(f"{label}:{acc}")
            continue
        target_dids = {d for g in target_groups for d in grp_dids[g]}
        neg_dids = hepn_all if did in ruvc_all else ruvc_all
        rec = {"label": label, "uniprot": acc, "L": int(st.base.L[did]), "target_groups": target_groups}
        for mode_name, sh in (("with_shards", shards), ("vps_no_shards", None)):
            cands, _ = phylo._deep_candidates(did, st, sh, incoming)
            deep = phylo.build_deep_phylo(did, st, shards=sh, incoming=incoming, ca_store=ca, max_hits=24)
            mems = deep["members"][1:]
            cand_hits = [st.base.name(c.dom_id) for c in cands if c.dom_id in target_dids]
            final_hits = [m["uniprot"] for m in mems if m["dom_id"] in target_dids]
            final_negs = [m["uniprot"] for m in mems if m["dom_id"] in neg_dids]
            neg_deep_fp += len(final_negs)
            roles = defaultdict(int)
            med_L = int(np.median([m["L"] for m in mems])) if mems else 0
            tiny_lt80 = sum(1 for m in mems if m["L"] < 80)
            for m in mems:
                roles[m["role"]] += 1
            rec[mode_name] = {
                "n_cands": len(cands), "n_final": len(mems),
                "target_in_cands": len(cand_hits), "target_in_final": len(final_hits),
                "target_final_accs": final_hits,
                "cross_origin_fp": len(final_negs),
                "roles": dict(roles), "median_member_L": med_L, "tiny_lt80": tiny_lt80,
            }
        deep_results.append(rec)
        ws = rec["with_shards"]
        vp = rec["vps_no_shards"]
        print(f"  {label:18s} ({acc:10s}, L={rec['L']:4d}) -> {','.join(target_groups):18s} | "
              f"SHARDS: {ws['target_in_final']:2d} (cands={ws['target_in_cands']:2d}, tot={ws['n_final']:2d}, <80aa={ws['tiny_lt80']:2d}, medL={ws['median_member_L']:4d}) | "
              f"VPS: {vp['target_in_final']:2d} (cands={vp['target_in_cands']:2d}, tot={vp['n_final']:2d}, <80aa={vp['tiny_lt80']:2d}, medL={vp['median_member_L']:4d})")

    neg_summary["deep_phylo_cross_origin_fp"] = neg_deep_fp
    print(f"\nCross-origin negative controls (RuvC <-> HEPN): {neg_summary}")

    # Verified non-Cas multi-domain controls
    non_cas = []
    print("\n=== NON-CAS MULTI-DOMAIN CONTROLS ===")
    for label, acc, expected_kws in NON_CAS_CONTROLS:
        did = st.base.lookup(acc)
        if did is None:
            missing_accessions["non_cas_controls"].append(f"{label}:{acc}")
            continue
        q_meta = st.cached_meta([did]).get(did, {})
        rec = {
            "label": label, "uniprot": acc, "L": int(st.base.L[did]),
            "query_title": q_meta.get("title"), "expected_keywords": expected_kws,
        }
        for mode_name, sh in (("with_shards", shards), ("vps_no_shards", None)):
            deep = phylo.build_deep_phylo(did, st, shards=sh, incoming=incoming, ca_store=ca, max_hits=24)
            mems = deep["members"][1:]
            roles = defaultdict(int)
            kw_matches = 0
            for m in mems:
                roles[m["role"]] += 1
                title_l = (m.get("title") or "").lower()
                if any(kw in title_l for kw in expected_kws):
                    kw_matches += 1
            rec[mode_name] = {
                "n_final": len(mems), "roles": dict(roles),
                "expected_keyword_matches": kw_matches,
                "median_member_L": int(np.median([m["L"] for m in mems])) if mems else 0,
                "tiny_lt80": sum(1 for m in mems if m["L"] < 80),
                "top5": [(m["uniprot"], m["L"], m["role"], (m.get("title") or "")[:40]) for m in mems[:5]],
            }
        non_cas.append(rec)
        ws, vp = rec["with_shards"], rec["vps_no_shards"]
        print(f"  {label:18s} ({acc}, L={rec['L']}, title={rec['query_title']!r}): "
              f"SHARDS n={ws['n_final']} kw_hits={ws['expected_keyword_matches']} roles={ws['roles']} <80aa={ws['tiny_lt80']} | "
              f"VPS n={vp['n_final']} kw_hits={vp['expected_keyword_matches']} roles={vp['roles']} <80aa={vp['tiny_lt80']}")

    receipt = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "incoming_dir": str(incoming_dir),
        "sw_stage_evaluated": sw_evaluated,
        "sw_queries_covered": len(sw_covered_dids),
        "sw_queries_total": len(all_dids),
        "missing_accessions": missing_accessions,
        "input_manifests": {
            "incoming_domain": _manifest_summary(incoming_dir),
            "shards_3d_available": shards is not None,
            "shard3d_index": _file_stat_id(server.ATLAS / "shard3d_index.npz"),
            "top32_tids": _file_stat_id(server.TOP_TIDS),
            "sw_shards": sw_meta,
        },
        "elapsed_s": round(time.time() - t0, 2),
        "funnel": funnel_rows,
        "deep_phylo": deep_results,
        "negative_controls": neg_summary,
        "non_cas_controls": non_cas,
    }
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(receipt, indent=2) + "\n")
        print(f"\nWrote receipt: {args.out}")


if __name__ == "__main__":
    main()
