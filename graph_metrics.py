#!/usr/bin/env python3
"""Graph-theory metrics for the AFDB-2M atlas.

Library (imported by server.py):
    load_network_roles(atlas_dir, n_proteins) -> uint8[N] | None
    load_continent_network(atlas_dir)         -> dict | None
    build_ego_graph(dom_id, s, max_nodes=32)  -> dict   (2-hop ego subgraph from RAM arrays)

CLI builder:
    python3 graph_metrics.py build [--atlas DIR]
        writes network_roles_p_u8.bin, network_roles_summary.json, continent_network.json

Definitions
-----------
Participation coefficient (Guimera-Amaral, TM-weighted) of protein i over its top-32 3D neighbours j:
    w_ij = max(0, TM_q(i,j) - 0.30)^2  if TM_q(i,j) >= 0.35 else 0
    P_i  = 1 - sum_c (W_ic / W_i)^2    (W_ic = weight into continent c), in [0, 15/16]
    P_i  = 0 if fewer than 2 neighbours have TM_q >= 0.35 or W_i <= 1e-8.
Stored as uint8 rint(P * 255).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sqlite3
import sys
import time
from pathlib import Path

import numpy as np

ROLES_FILE = "network_roles_p_u8.bin"
ROLES_SUMMARY_FILE = "network_roles_summary.json"
CONTINENT_NET_FILE = "continent_network.json"

DEFAULT_ATLAS = Path(
    os.environ.get(
        "AFDB_ATLAS_DIR",
        str(Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect")) / "atlas_data"),
    )
)
K_TOP = 32
N_CONT = 16
TM_GOOD = 0.35
TM_OFFSET = 0.30
DEG_THRESH = 10
P_THRESH = 0.45
N_TOP_BRIDGES = 8
LAYOUT_LIM = 0.82
LAYOUT_MIN_DIST = 0.26          # target; verified >= 0.24


# ============================================================================================
# Loaders (server side)
# ============================================================================================
def load_network_roles(atlas_dir: Path, n_proteins: int) -> np.ndarray | None:
    """Returns uint8[n_proteins] participation coefficient array (0..255 -> 0..1), or None if absent/wrong size."""
    p = Path(atlas_dir) / ROLES_FILE
    try:
        if not p.is_file() or p.stat().st_size != int(n_proteins):
            return None
        a = np.fromfile(p, dtype=np.uint8)
    except OSError:
        return None
    return a if a.shape[0] == int(n_proteins) else None


def load_continent_network(atlas_dir: Path) -> dict | None:
    """Returns parsed continent_network.json dict, or None if absent."""
    p = Path(atlas_dir) / CONTINENT_NET_FILE
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


# ============================================================================================
# Ego graph (server side, per request)
# ============================================================================================
def _r3(x) -> float | None:
    if x is None:
        return None
    x = float(x)
    return None if x != x else round(x, 3)


def build_ego_graph(dom_id: int, s, max_nodes: int = 32) -> dict:
    """Exact 2-hop ego structural-similarity subgraph around `dom_id` from the RAM arrays on State `s`.

    Nodes: the centre (index 0) + its top-k neighbours (from s.neighbours, k <= max_nodes).
    Edges: centre->neighbour (k of them) + every neighbour-neighbour pair where one lists the other in its
    top-32 (undirected, deduplicated; tm_q/lrlddt_q = max over the directions present; reciprocal = both).
    """
    dom_id = int(dom_id)
    nb_list, _mode = s.neighbours(dom_id)
    nb_list = list(nb_list)[:max(0, int(max_nodes))]
    nb_ids = np.array([int(e["dom_id"]) for e in nb_list], dtype=np.int64)
    k = int(nb_ids.size)

    top_t = getattr(s, "top_t", None)
    top_tm = getattr(s, "top_tm_q", None)
    top_lr = getattr(s, "top_lrlddt_q", None)
    if top_lr is None:
        top_lr = getattr(s, "top_lr_q", None)
    roles = getattr(s, "roles_p", None)

    # ---- neighbour-neighbour edges (vectorised over the k x 32 block) ----
    # Undirected pairs (lo, hi) as key lo*k+hi; dirs bit 1 = lo->hi listed, bit 2 = hi->lo listed.
    e_lo = e_hi = np.zeros(0, dtype=np.int64)
    e_tm = e_lr = None
    e_rec = np.zeros(0, dtype=bool)
    if k >= 2 and top_t is not None:
        T = np.asarray(top_t[nb_ids], dtype=np.int64)                      # [k, 32]
        order = np.argsort(nb_ids, kind="stable")
        sorted_ids = nb_ids[order]
        pos_c = np.minimum(np.searchsorted(sorted_ids, T), k - 1)
        rows, cols = np.nonzero(sorted_ids[pos_c] == T)
        if rows.size:
            dst = order[pos_c[rows, cols]]                                 # neighbour index 0..k-1
            keep = dst != rows
            rows, cols, dst = rows[keep], cols[keep], dst[keep]
            lo, hi = np.minimum(rows, dst), np.maximum(rows, dst)
            key = lo * k + hi
            bit = np.where(rows < dst, 1, 2)
            nk = k * k
            dirs = np.zeros(nk, dtype=np.int64)
            np.bitwise_or.at(dirs, key, bit)
            uk = np.flatnonzero(dirs)
            e_lo, e_hi = uk // k, uk % k
            e_rec = dirs[uk] == 3
            if top_tm is not None:
                acc = np.full(nk, -np.inf)
                np.maximum.at(acc, key, np.asarray(top_tm[nb_ids[rows], cols], dtype=np.float64))
                e_tm = acc[uk]
            if top_lr is not None:
                acc = np.full(nk, -np.inf)
                np.maximum.at(acc, key, np.asarray(top_lr[nb_ids[rows], cols], dtype=np.float64))
                e_lr = acc[uk]
    n_nb_edges = int(e_lo.size)

    # ---- connected components among neighbours (union-find) ----
    parent = list(range(k))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    intra_deg = (np.bincount(e_lo, minlength=k) + np.bincount(e_hi, minlength=k)).tolist() if k else []
    for a, b in zip(e_lo.tolist(), e_hi.tolist()):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    comp_members: dict[int, list[int]] = {}
    for x in range(k):
        comp_members.setdefault(find(x), []).append(x)
    # communities numbered 1..C: larger first, ties by best (lowest) neighbour rank
    comps = sorted(comp_members.values(), key=lambda m: (-len(m), min(m)))
    community = [0] * k
    for cid, members in enumerate(comps, start=1):
        for x in members:
            community[x] = cid
    n_isolated = sum(1 for m in comps if len(m) == 1)

    # ---- node payloads ----
    all_ids = [dom_id] + [int(x) for x in nb_ids]
    cached = s.cached_meta(all_ids) or {}

    def node(i: int, rank: int, e: dict | None) -> dict:
        b = s.brief(i, cached.get(i, {}))
        return {
            "id": int(i), "uniprot": b.get("uniprot"), "title": b.get("title"), "organism": b.get("organism"),
            "cluster": int(b.get("cluster", 0)), "L": int(b.get("L", 0)), "plddt": b.get("plddt"),
            "deg_snorm8": int(b.get("deg_snorm8", 0)),
            "bridge_p": None if roles is None else round(float(roles[i]) / 255.0, 3),
            "is_center": rank == 0, "rank": rank,
            "tm_q": None if e is None else _r3(e.get("tm_q")),
            "lrlddt_q": None if e is None else _r3(e.get("lrlddt_q")),
            "reciprocal": None if e is None else e.get("reciprocal"),
            "community": 0 if rank == 0 else community[rank - 1],
            "intra_deg": 0 if rank == 0 else intra_deg[rank - 1],
        }

    nodes = [node(dom_id, 0, None)]
    nodes += [node(int(nb_ids[r]), r + 1, nb_list[r]) for r in range(k)]

    edges = []
    for r, e in enumerate(nb_list):
        rec = e.get("reciprocal")
        edges.append({"source": 0, "target": r + 1, "tm_q": _r3(e.get("tm_q")), "lrlddt_q": _r3(e.get("lrlddt_q")),
                      "is_center": True, "reciprocal": bool(rec) if rec is not None else False})
    tm_l = np.round(e_tm, 3).tolist() if e_tm is not None else [None] * n_nb_edges
    lr_l = np.round(e_lr, 3).tolist() if e_lr is not None else [None] * n_nb_edges
    for a, b, t, l, rc in zip(e_lo.tolist(), e_hi.tolist(), tm_l, lr_l, e_rec.tolist()):
        edges.append({"source": a + 1, "target": b + 1, "tm_q": t, "lrlddt_q": l, "is_center": False,
                      "reciprocal": rc})

    n_pairs = k * (k - 1) // 2
    return {
        "center_id": dom_id,
        "nodes": nodes,
        "edges": edges,
        "stats": {
            "n_neighbors": k,
            "n_neighbor_edges": n_nb_edges,
            "local_clustering": round(n_nb_edges / n_pairs, 4) if n_pairs else 0.0,
            "n_communities": len(comps),
            "n_isolated_neighbors": n_isolated,
            "bridge_p": nodes[0]["bridge_p"],
        },
    }


# ============================================================================================
# Builder (offline)
# ============================================================================================
def _log(msg: str) -> None:
    print(f"[graph_metrics {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _sha8(paths: list[Path]) -> str:
    h = hashlib.sha1()
    for p in paths:
        st = p.stat()
        h.update(f"{p.name}:{st.st_size}:{int(st.st_mtime)}".encode())
    return h.hexdigest()[:8]


def compute_participation(top_t: np.ndarray, top_tm: np.ndarray, cl: np.ndarray, chunk: int = 262144) -> np.ndarray:
    """float64[N] TM-weighted participation coefficient (exact definition in the module docstring)."""
    N = top_t.shape[0]
    P = np.zeros(N, dtype=np.float64)
    for s0 in range(0, N, chunk):
        s1 = min(N, s0 + chunk)
        t = top_t[s0:s1].astype(np.int64)
        tm = top_tm[s0:s1].astype(np.float64)
        rows = np.arange(s0, s1, dtype=np.int64)[:, None]
        valid = (t < N) & (t != rows)
        good = valid & (tm >= TM_GOOD)
        w = np.where(good, np.maximum(0.0, tm - TM_OFFSET) ** 2, 0.0)
        n_good = good.sum(1)
        W = w.sum(1)
        dst_cl = np.where(valid, cl[np.minimum(t, N - 1)], 0).astype(np.int64)
        n = s1 - s0
        key = (np.arange(n, dtype=np.int64)[:, None] * N_CONT + dst_cl).ravel()
        Wc = np.bincount(key, weights=w.ravel(), minlength=n * N_CONT).reshape(n, N_CONT)
        ok = (n_good >= 2) & (W > 1e-8)
        frac = Wc[ok] / W[ok, None]
        P[s0:s1][ok] = 1.0 - (frac * frac).sum(1)
    return np.clip(P, 0.0, 1.0)


_UNINFORMATIVE = re.compile(r"^\s*(putative\s+)?(uncharacteri[sz]ed|hypothetical|unknown|predicted protein)", re.I)


def informative_title(t: str | None) -> bool:
    return bool(t) and not _UNINFORMATIVE.match(t)


def _meta_lookup(sqlite_path: Path, ids: list[int]) -> dict[int, dict]:
    out: dict[int, dict] = {}
    con = sqlite3.connect(f"file:{sqlite_path}?mode=ro", uri=True)
    try:
        for k in range(0, len(ids), 900):
            part = ids[k:k + 900]
            q = f"SELECT dom_id, uniprot, title, organism FROM proteins WHERE dom_id IN ({','.join('?' * len(part))})"
            for d, u, t, o in con.execute(q, part):
                out[int(d)] = {"uniprot": u, "title": t, "organism": o}
    finally:
        con.close()
    return out


def _layout(sim: np.ndarray, centroids: np.ndarray, lim: float = LAYOUT_LIM, min_dist: float = LAYOUT_MIN_DIST,
            seed: int = 0) -> np.ndarray:
    """Classical MDS of the bridge-affinity distance, Procrustes-rotated onto the Fold Map centroids
    (so the macro graph keeps the map's orientation), scaled into [-lim, lim], then pushed apart until
    every pair is >= min_dist."""
    n = sim.shape[0]
    a = sim / max(sim.max(), 1e-12)
    D = 1.0 - np.sqrt(np.clip(a, 0, 1))                  # 0 = strongly bridged, 1 = no bridges
    np.fill_diagonal(D, 0.0)
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    idx = np.argsort(vals)[::-1][:2]
    X = vecs[:, idx] * np.sqrt(np.maximum(vals[idx], 1e-12))
    # blend with the map centroids so isolated continents still sit near where they are on the map
    C = centroids - centroids.mean(0)
    Xc = X - X.mean(0)
    U, _, Vt = np.linalg.svd(Xc.T @ C)
    R = U @ Vt
    Xr = Xc @ R
    Xr /= max(np.abs(Xr).max(), 1e-12)
    Cn = C / max(np.abs(C).max(), 1e-12)
    X = 0.6 * Xr + 0.4 * Cn
    X = X / max(np.abs(X).max(), 1e-12) * lim
    # repulsion: pairwise overlap removal + box clamp
    rng = np.random.default_rng(seed)
    X = X + rng.normal(0, 1e-4, X.shape)
    for _ in range(4000):
        diff = X[:, None, :] - X[None, :, :]
        dist = np.sqrt((diff ** 2).sum(-1)) + np.eye(n)
        over = np.clip(min_dist * 1.02 - dist, 0, None)
        np.fill_diagonal(over, 0.0)
        if over.max() <= 0:
            break
        X = X + 0.5 * (diff / dist[..., None] * over[..., None]).sum(1)
        X = np.clip(X, -lim, lim)
    return X


def build(atlas: Path) -> dict:
    t_all = time.time()
    files = {k: atlas / f for k, f in {
        "tids": "top32_tids.u32", "tm": "top32_tm_q.f32", "lr": "top32_lrlddt_q.f32",
        "cl": "spectral_cluster16.u8", "deg": "deg_snorm8.u32", "coords": "coords_6f32.bin",
        "ann": "continent_annotations.json", "meta": "protein_meta.sqlite"}.items()}
    cl = np.fromfile(files["cl"], dtype=np.uint8)
    N = int(cl.size)
    deg = np.fromfile(files["deg"], dtype=np.uint32)
    assert deg.size == N
    top_t = np.fromfile(files["tids"], dtype=np.uint32).reshape(N, K_TOP)
    top_tm = np.fromfile(files["tm"], dtype=np.float32).reshape(N, K_TOP)
    top_lr = np.fromfile(files["lr"], dtype=np.float32).reshape(N, K_TOP)
    coords = np.fromfile(files["coords"], dtype=np.float32).reshape(N, 6)
    ann = json.loads(files["ann"].read_text(encoding="utf-8"))
    sha8 = _sha8([files["tids"], files["tm"], files["cl"], files["deg"]])
    _log(f"loaded N={N:,} in {time.time() - t_all:.1f}s (input sha8 {sha8})")

    # ---------------- A. participation coefficient ----------------
    t0 = time.time()
    P = compute_participation(top_t, top_tm, cl)
    p_u8 = np.clip(np.rint(P * 255.0), 0, 255).astype(np.uint8)
    out_roles = atlas / ROLES_FILE
    tmp = out_roles.with_suffix(".bin.tmp")
    p_u8.tofile(tmp)
    tmp.replace(out_roles)
    assert out_roles.stat().st_size == N
    _log(f"participation: {time.time() - t0:.1f}s -> {out_roles} ({N:,} bytes)")

    hi_deg = deg >= DEG_THRESH
    hi_p = P >= P_THRESH
    quad = {
        "orphans": int((~hi_deg & ~hi_p).sum()),
        "core_hubs": int((hi_deg & ~hi_p).sum()),
        "super_bridges": int((hi_deg & hi_p).sum()),
        "rare_bridges": int((~hi_deg & hi_p).sum()),
    }
    qs = np.quantile(P, [0.10, 0.25, 0.50, 0.75, 0.90])
    # example proteins per quadrant (deterministic): strongest representatives
    examples_idx = {
        "core_hubs": np.argsort(-(deg.astype(np.float64) * (1 - P) * (~hi_p & hi_deg)), kind="stable")[:6],
        "super_bridges": np.argsort(-(P * np.log1p(deg) * (hi_p & hi_deg)), kind="stable")[:6],
        "rare_bridges": np.argsort(-(P * (hi_p & ~hi_deg)), kind="stable")[:6],
        "orphans": np.flatnonzero((deg == 0) & (P == 0))[:6],
    }
    ex_ids = sorted({int(i) for v in examples_idx.values() for i in v})
    ex_meta = _meta_lookup(files["meta"], ex_ids)
    examples = {q: [{"dom_id": int(i), "uniprot": ex_meta.get(int(i), {}).get("uniprot"),
                     "title": ex_meta.get(int(i), {}).get("title"),
                     "organism": ex_meta.get(int(i), {}).get("organism"),
                     "cluster": int(cl[i]), "deg_snorm8": int(deg[i]), "bridge_p": round(float(P[i]), 3)}
                    for i in v] for q, v in examples_idx.items()}
    summary = {
        "version": f"network_roles_{time.strftime('%Y%m%d')}_{sha8}",
        "definition": ("TM-weighted Guimera-Amaral participation over top-32 3D neighbours: "
                       "w=max(0,TM_q-0.30)^2 if TM_q>=0.35 else 0; P=1-sum_c(W_c/W)^2; P=0 if n_good<2 or W<=1e-8; "
                       "uint8 = rint(P*255)"),
        "n_proteins": N,
        "quantiles": {"p10": round(float(qs[0]), 4), "p25": round(float(qs[1]), 4), "p50": round(float(qs[2]), 4),
                      "p75": round(float(qs[3]), 4), "p90": round(float(qs[4]), 4), "max": round(float(P.max()), 4)},
        "pct_zero": round(100.0 * float((p_u8 == 0).mean()), 3),
        "mean": round(float(P.mean()), 4),
        "thresholds": {"deg_thresh": DEG_THRESH, "p_thresh": P_THRESH},
        "quadrants": quad,
        "quadrant_pct": {k: round(100.0 * v / N, 3) for k, v in quad.items()},
        "examples": examples,
        "inputs_sha8": sha8,
    }
    (atlas / ROLES_SUMMARY_FILE).write_text(json.dumps(summary, indent=1), encoding="utf-8")
    _log(f"summary: quadrants {quad}; quantiles {summary['quantiles']}; pct_zero {summary['pct_zero']}")

    # ---------------- B. continent bridge network ----------------
    t0 = time.time()
    src = np.repeat(np.arange(N, dtype=np.int64), K_TOP)
    dst = top_t.ravel().astype(np.int64)
    tm = top_tm.ravel()
    valid = (dst < N) & (dst != src)
    src, dst, tm = src[valid], dst[valid], tm[valid]
    lr = top_lr.ravel()[valid]
    sc = cl[src].astype(np.int64)
    dc = cl[dst].astype(np.int64)
    pk = sc * N_CONT + dc
    M_all = np.bincount(pk, minlength=N_CONT * N_CONT).reshape(N_CONT, N_CONT)
    m05 = tm >= 0.5
    m04 = tm >= 0.4
    M05 = np.bincount(pk[m05], minlength=N_CONT * N_CONT).reshape(N_CONT, N_CONT)
    M04 = np.bincount(pk[m04], minlength=N_CONT * N_CONT).reshape(N_CONT, N_CONT)
    S05 = np.bincount(pk[m05], weights=tm[m05].astype(np.float64), minlength=N_CONT ** 2).reshape(N_CONT, N_CONT)
    S04 = np.bincount(pk[m04], weights=tm[m04].astype(np.float64), minlength=N_CONT ** 2).reshape(N_CONT, N_CONT)
    _log(f"edge matrices over {src.size:,} directed edges in {time.time() - t0:.1f}s")

    counts = np.bincount(cl, minlength=N_CONT)
    psum = np.bincount(cl, weights=P, minlength=N_CONT)
    cont_ann = {c["id"]: c for c in ann["continents"]}
    U05 = M05 + M05.T
    sim = U05 / np.sqrt(np.outer(counts, counts).astype(np.float64))
    np.fill_diagonal(sim, 0.0)
    cent = np.stack([np.bincount(cl, weights=coords[:, 4].astype(np.float64), minlength=N_CONT),
                     np.bincount(cl, weights=coords[:, 5].astype(np.float64), minlength=N_CONT)], 1) / counts[:, None]
    XY = _layout(sim, cent)
    dmin = min(float(np.hypot(*(XY[a] - XY[b]))) for a in range(N_CONT) for b in range(a + 1, N_CONT))

    nodes = []
    for c in range(N_CONT):
        a = cont_ann.get(c, {})
        nodes.append({
            "id": c, "short_name": a.get("short_name", f"Continent {c}"), "arch_class": a.get("arch_class"),
            "count": int(counts[c]), "pct": round(100.0 * counts[c] / N, 2),
            "within_tm05": int(M05[c, c]), "cross_tm05": int(M05[c].sum() - M05[c, c]),
            "mean_bridge_p": round(float(psum[c] / max(counts[c], 1)), 3),
            "fold_map_centroid": [round(float(cent[c, 0]), 4), round(float(cent[c, 1]), 4)],
            "x": round(float(XY[c, 0]), 4), "y": round(float(XY[c, 1]), 4),
        })

    # candidate bridge edges: cross-continent, tm >= 0.5, grouped by unordered pair, best tm first
    t0 = time.time()
    cross = m05 & (sc != dc)
    cs, cd, ctm, clr = src[cross], dst[cross], tm[cross], lr[cross]
    lo = np.minimum(sc[cross], dc[cross])
    hi = np.maximum(sc[cross], dc[cross])
    upk = lo * N_CONT + hi
    order = np.lexsort((-ctm, upk))
    cs, cd, ctm, clr, upk = cs[order], cd[order], ctm[order], clr[order], upk[order]
    starts = np.searchsorted(upk, np.arange(N_CONT * N_CONT))
    ends = np.searchsorted(upk, np.arange(N_CONT * N_CONT), side="right")
    POOL = 400
    cand: dict[int, np.ndarray] = {}
    need: set[int] = set()
    for key in range(N_CONT * N_CONT):
        s0, s1 = starts[key], ends[key]
        if s1 <= s0:
            continue
        # distinct src (first occurrence = best tm for that src), then keep the top POOL
        seg_src = cs[s0:s1]
        _, first = np.unique(seg_src, return_index=True)
        first = np.sort(first)[:POOL] + s0
        cand[key] = first
        need.update(cs[first].tolist())
        need.update(cd[first].tolist())
    meta = _meta_lookup(files["meta"], sorted(need))
    _log(f"bridge candidates: {len(cand)} pairs, {len(need):,} proteins looked up in {time.time() - t0:.1f}s")

    def mrow(i: int) -> dict:
        return meta.get(int(i), {})

    edges = []
    max05 = 0
    for a in range(N_CONT):
        for b in range(a + 1, N_CONT):
            max05 = max(max05, int(U05[a, b]))
    for a in range(N_CONT):
        for b in range(a + 1, N_CONT):
            n05 = int(U05[a, b])
            if n05 <= 0:
                continue
            n04 = int(M04[a, b] + M04[b, a])
            mean_tm = float((S05[a, b] + S05[b, a]) / n05) if n05 else (
                float((S04[a, b] + S04[b, a]) / n04) if n04 else None)
            rows = cand.get(a * N_CONT + b, np.array([], dtype=np.int64))
            scored = []
            for r in rows:
                i, j = int(cs[r]), int(cd[r])
                inf = informative_title(mrow(i).get("title")) or informative_title(mrow(j).get("title"))
                both = informative_title(mrow(i).get("title")) and informative_title(mrow(j).get("title"))
                score = float(ctm[r]) * (1.0 + 0.15 * inf + 0.05 * both)
                scored.append((score, r))
            scored.sort(key=lambda z: -z[0])
            picked, seen_src, seen_pair = [], set(), set()
            for _, r in scored:
                i, j = int(cs[r]), int(cd[r])
                pair = (min(i, j), max(i, j))
                if i in seen_src or pair in seen_pair:
                    continue
                seen_src.add(i)
                seen_pair.add(pair)
                mi, mj = mrow(i), mrow(j)
                picked.append({
                    "src_dom_id": i, "src_uniprot": mi.get("uniprot"), "src_title": mi.get("title"),
                    "src_organism": mi.get("organism"), "src_cluster": int(cl[i]),
                    "dst_dom_id": j, "dst_uniprot": mj.get("uniprot"), "dst_title": mj.get("title"),
                    "dst_organism": mj.get("organism"), "dst_cluster": int(cl[j]),
                    "tm_q": round(float(ctm[r]), 4), "lrlddt_q": round(float(clr[r]), 4),
                })
                if len(picked) >= N_TOP_BRIDGES:
                    break
            edges.append({
                "source": a, "target": b, "n_tm05": n05, "n_tm04": n04, "n_all32": int(M_all[a, b] + M_all[b, a]),
                "mean_tm": None if mean_tm is None else round(mean_tm, 4),
                "weight": round(n05 / max05, 4) if max05 else 0.0,
                "top_bridges": picked,
            })
    edges.sort(key=lambda e: -e["n_tm05"])
    total_within = int(np.trace(M05))
    total_cross = int(M05.sum() - total_within)
    net = {
        "version": f"continent_network_{time.strftime('%Y%m%d')}_{sha8}",
        "definition": ("Directed top-32 3D edges (query-normalised TM_ms). within/cross counts use TM_q>=0.5; "
                       "pair counts sum both directions; weight = n_tm05 / max pair n_tm05; node x,y = classical MDS "
                       "of 1-sqrt(affinity) (affinity = n_tm05/sqrt(count_a*count_b)), Procrustes-aligned to Fold Map "
                       "centroids, 0.6/0.4 blend, overlap-removed."),
        "n_proteins": N, "n_directed_edges": int(src.size),
        "total_within_tm05": total_within, "total_cross_tm05": total_cross,
        "layout_min_pairwise_dist": round(dmin, 4),
        "nodes": nodes, "edges": edges, "inputs_sha8": sha8,
    }
    (atlas / CONTINENT_NET_FILE).write_text(json.dumps(net, indent=1), encoding="utf-8")
    _log(f"continent network: {len(edges)} pairs, within {total_within:,} cross {total_cross:,}, "
         f"min node dist {dmin:.3f}; total {time.time() - t_all:.1f}s")
    return {"summary": summary, "network": net}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="build network_roles_p_u8.bin, network_roles_summary.json, continent_network.json")
    b.add_argument("--atlas", type=Path, default=DEFAULT_ATLAS)
    args = ap.parse_args(argv)
    if args.cmd == "build":
        build(args.atlas)
    return 0


if __name__ == "__main__":
    sys.exit(main())
