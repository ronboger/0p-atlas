#!/usr/bin/env python3
"""End-to-end checks for the AFDB-2M Protein Universe Atlas on the real 2,026,453-protein data.

Runs the FastAPI app in-process (fastapi.testclient.TestClient — no server, no open ports), checks every
endpoint and both binary point buffers against the on-disk arrays, and writes a JSON receipt to
logs/atlas_test_<YYYYMMDD>_<sha8>.json (sha8 = hash of server.py + static/*).

Usage:  python3 tests/test_atlas.py
"""
from __future__ import annotations

import asyncio
import hashlib
import json
import os
import socket
import struct
import sys
import tempfile
import time
import traceback
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np

HERE = Path(__file__).resolve().parent.parent
(HERE / "cache").mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import server as S  # noqa: E402
from fastapi import FastAPI  # noqa: E402
from fastapi.testclient import TestClient  # noqa: E402

N_EXPECTED = 2_026_453
RESULTS: list[dict] = []


class LocalTestLoop(asyncio.SelectorEventLoop):
    """Wake the in-process TestClient over a pipe when the workspace blocks socket writes."""

    def _make_self_pipe(self):
        self._wake_read, self._wake_write = os.pipe2(os.O_NONBLOCK | os.O_CLOEXEC)
        self._add_reader(self._wake_read, self._read_from_self)

    def _close_self_pipe(self):
        self._remove_reader(self._wake_read)
        fd, self._wake_write = self._wake_write, None
        os.close(fd)
        os.close(self._wake_read)

    def _read_from_self(self):
        try:
            os.read(self._wake_read, 4096)
        except BlockingIOError:
            pass

    def _write_to_self(self):
        fd = self._wake_write
        if fd is not None:
            try:
                os.write(fd, b"\0")
            except OSError:
                pass


def test_client(app):
    reader, writer = socket.socketpair()
    with reader, writer:
        try:
            writer.send(b"\0")
        except PermissionError:
            return TestClient(app, backend_options={"loop_factory": LocalTestLoop})
    return TestClient(app)


def check(name: str, budget_ms: float | None = None):
    def deco(fn):
        def run(c):
            t0 = time.perf_counter()
            try:
                info = fn(c) or {}
                ms = (time.perf_counter() - t0) * 1000
                ok = True
                if budget_ms is not None and ms > budget_ms:
                    ok, info = False, {**info, "error": f"took {ms:.0f} ms > budget {budget_ms:.0f} ms"}
            except Exception as e:  # noqa: BLE001
                ms = (time.perf_counter() - t0) * 1000
                ok, info = False, {"error": f"{type(e).__name__}: {e}", "trace": traceback.format_exc(limit=3)}
            RESULTS.append({"name": name, "ok": ok, "ms": round(ms, 1), **info})
            print(f"  {'PASS' if ok else 'FAIL'}  {name:<44s} {ms:8.1f} ms  "
                  f"{info.get('error') or info.get('note', '')}", flush=True)
        run.__name__ = fn.__name__
        TESTS.append(run)
        return run
    return deco


TESTS = []


def parse_points(b: bytes) -> tuple[dict, dict]:
    assert b[:8] == b"AFDBPTS1", b[:8]
    (hlen,) = struct.unpack_from("<I", b, 8)
    hdr = json.loads(b[12:12 + hlen])
    dt = {"i16": np.int16, "u16": np.uint16, "u8": np.uint8, "u32": np.uint32}
    arr = {}
    for k, s in hdr["sections"].items():
        assert s["offset"] % 8 == 0, f"{k} misaligned"
        assert s["offset"] + s["bytes"] <= len(b), f"{k} overruns buffer"
        a = np.frombuffer(b, dtype=dt[s["dtype"]], count=s["bytes"] // np.dtype(dt[s["dtype"]]).itemsize, offset=s["offset"])
        arr[k] = a.reshape(-1, s["comps"]) if s["comps"] > 1 else a
    return hdr, arr


def disk():
    A = S.ATLAS
    return {"coords": np.fromfile(A / "coords_6f32.bin", np.float32).reshape(-1, 6),
            "cluster": np.fromfile(A / "spectral_cluster16.u8", np.uint8),
            "deg": np.fromfile(A / "deg_snorm8.u32", np.uint32),
            "tids": np.memmap(A / "top32_tids.u32", np.uint32, mode="r").reshape(-1, 32),
            "L": S.BASE.L}


D: dict = {}


@check("startup + /api/stats", 50)
def t_stats(c):
    j = c.get("/api/stats").json()
    assert j["n_proteins"] == N_EXPECTED, j["n_proteins"]
    assert j["total_pairs_screened"] == N_EXPECTED ** 2
    assert j["total_local_alignments"] == N_EXPECTED * 100_000
    assert j["roles_available"] is (S.STATE.roles_p is not None)
    assert j["roles_sig"] == S.STATE.roles_sig
    assert j["continent_network_available"] is (S.STATE.continent_net is not None)
    assert j["phylo_available"] is (S.PHYLO is not None)
    assert (j["phylo_stats"] is None) == (S.PHYLO is None)
    assert "roles_v2" not in S.STATE.blobs and S.STATE._roles_grid is None
    for k in ("coords", "cluster16", "deg_snorm8", "top32"):
        assert j["sources"][k].startswith("exact:"), (k, j["sources"][k])
    assert len(j["clusters"]) == 16 and sum(cl["n"] for cl in j["clusters"]) == N_EXPECTED
    assert all(len(cl["centroid"]) == 3 for cl in j["clusters"])
    assert [v["name"] for v in j["views"]] == ["Continent Sphere", "Spectral u2-u3", "Spectral u4-u5"]
    D["stats"] = j
    return {"note": f"plddt={j['plddt_status']} deg.max={j['deg']['max']} L.max={j['length']['max']}"}


@check("/api/stats compact continent annotations")
def t_stats_continents(c):
    r = c.get("/api/stats", headers={"Accept-Encoding": "gzip"})
    assert r.status_code == 200 and r.headers["content-encoding"] == "gzip"
    j = r.json()
    assert len(j["continents"]) == 16 and {a["id"] for a in j["continents"]} == set(range(16))
    assert j["continent_method"]
    counts = {cl["id"]: cl["n"] for cl in j["clusters"]}
    full = {a["id"]: a["stats"] for a in json.loads(S.CONTINENTS.read_text())["continents"]}
    for a in j["continents"]:
        assert a["short_name"] and a["summary"] and a["arch_class"] and a["top_families"]
        optional = {k: full[a["id"]][k] for k in S.CONTINENT_TAXONOMY if k in full[a["id"]]}
        assert set(a["stats"]) == set(S.CONTINENT_STATS) | set(optional)
        assert a["stats"]["count"] == counts[a["id"]] and all(a["stats"][k] == v for k, v in optional.items())
        assert len(a["landmarks"]) == 3 and len({l["uniprot"] for l in a["landmarks"]}) == 3
        assert all(l["title"] and l["L"] > 0 and 0 <= l["plddt"] <= 100 for l in a["landmarks"])
    compact = c.get("/api/stats?compact=true", headers={"Accept-Encoding": "gzip"})
    assert compact.status_code == 200 and compact.headers["content-encoding"] == "gzip"
    browser = compact.json()
    assert browser["phylo_available"] is (S.PHYLO is not None)
    compact_phylo = browser["phylo_stats"]
    if S.PHYLO is None:
        assert compact_phylo is None
    else:
        assert compact_phylo == {k: D["stats"]["phylo_stats"][k] for k in
                                 ("n_families", "n_placed_total", "discovery_counts")}
        assert len(json.dumps(compact_phylo, separators=(",", ":"))) <= 240
    assert browser["continents"] == j["continents"]
    assert browser["continent_method"] == j["continent_method"]
    assert browser["clusters"] == [[cl["n"], *[round(v, 6) for v in cl["centroid"][0]]] for cl in j["clusters"]]
    # Keep the core annotation budget. The existing taxonomy and Pfam/EC extras
    # are data-dependent, so constrain the total bytes sent to the browser separately.
    for a in browser["continents"]:
        a.pop("top_pfam", None)
        a.pop("top_ec", None)
        for key in S.CONTINENT_TAXONOMY:
            a["stats"].pop(key, None)
    core = json.dumps(browser, separators=(",", ":"), ensure_ascii=False).encode()
    assert len(core) <= 20 * 1024, len(core)
    assert wire_bytes(compact) <= 10 * 1024, wire_bytes(compact)
    return {"note": f"browser stats {len(compact.content):,} B raw, {wire_bytes(compact):,} B gzip"}


@check("/api/continents full annotation document")
def t_continents(c):
    r = c.get("/api/continents", headers={"Accept-Encoding": "gzip"})
    assert r.status_code == 200 and r.headers["content-type"] == "application/json"
    assert r.headers["content-encoding"] == "gzip"
    j = r.json()
    assert j == json.loads(S.CONTINENTS.read_text(encoding="utf-8"))
    assert j["n_continents"] == len(j["continents"]) == 16
    assert {a["id"] for a in j["continents"]} == set(range(16))
    galaxy = next(a for a in j["continents"] if a["id"] == 7)
    assert galaxy["short_name"] == "Large α-Helical & Membrane Folds"


@check("Continent hot reload preserves point buffers")
def t_continent_reload(c):
    data = json.loads(S.CONTINENTS.read_text(encoding="utf-8"))
    sig = S.STATE.content_sig
    blob = S.STATE.blob("full_v2")
    try:
        with tempfile.TemporaryDirectory(dir=HERE / "cache") as directory:
            path = Path(directory) / "continent_annotations.json"
            with patch.object(S, "CONTINENTS", path):
                assert S.maybe_reload()
                assert c.get("/api/continents").status_code == 404
                assert c.get("/api/stats").json()["continents"] == []
                path.write_text(json.dumps(data), encoding="utf-8")
                assert S.maybe_reload()
                original = c.get("/api/stats").json()
                data["continents"][0]["short_name"] += " (updated)"
                path.write_text(json.dumps(data), encoding="utf-8")
                assert S.maybe_reload()
                updated = c.get("/api/stats").json()
                assert updated["continents"][0]["short_name"] == data["continents"][0]["short_name"]
                assert updated["continent_sig"] != original["continent_sig"]
                assert updated["content_sig"] == sig and S.STATE.blob("full_v2") is blob
                assert not S.maybe_reload()
    finally:
        S.maybe_reload()


@check("/api/points/full  (2,026,453-pt buffer)", 8000)
def t_full(c):
    t0 = time.perf_counter()
    r = c.get("/api/points/full")
    ep_ms = (time.perf_counter() - t0) * 1000
    assert r.status_code == 200 and r.headers["content-type"] == "application/octet-stream"
    hdr, a = parse_points(r.content)
    d = D.setdefault("disk", disk())
    N = hdr["n"]
    assert N == hdr["n_total"] == N_EXPECTED, (N, hdr["n_total"])
    assert a["pos"].shape == (N, 6) and a["len"].shape == (N,) and a["deg"].shape == (N,) and a["cat"].shape == (N, 2)
    assert "idx" not in a
    # every view's pos_comp must decode back to that view's coords columns
    for v in hdr["views"]:
        cols = S.VIEWS[v["id"]]["cols"]
        assert v["pos_comp"] == list(cols), (v, cols)
        for comp, col in zip(v["pos_comp"], cols):
            dec = a["pos"][:, comp].astype(np.float32) / 32767.0 * hdr["coord_lim"]
            err = float(np.abs(dec - d["coords"][:, col]).max())
            assert err < 1e-4 + hdr["coord_lim"] / 32767, (v["key"], col, err)
    assert np.array_equal(a["len"], d["L"])
    assert np.array_equal(a["deg"], np.minimum(d["deg"], 65535).astype(np.uint16))
    assert np.array_equal(a["cat"][:, 0], d["cluster"])
    assert a["cat"][:, 0].max() < 16
    return {"note": f"{len(r.content):,} B, all 6 coord comps + L/deg/cluster match disk exactly; request {ep_ms:.0f} ms",
            "bytes": len(r.content)}


@check("/api/points/preview (stratified + hubs)", 500)
def t_preview(c):
    hdr, a = parse_points(c.get("/api/points/preview").content)
    d = D.setdefault("disk", disk())
    idx = a["idx"].astype(np.int64)
    n = hdr["n"]
    assert 200_000 <= n <= 300_000, n
    assert len(idx) == n and np.all(np.diff(idx) > 0) and idx[-1] < N_EXPECTED
    assert np.array_equal(a["len"], d["L"][idx]) and np.array_equal(a["cat"][:, 0], d["cluster"][idx])
    # the 2,000 strongest hubs are forced in (ties at the cut are broken arbitrarily)
    cut = np.sort(np.minimum(d["deg"], 65535))[-2000]
    n_top = int((a["deg"] >= cut).sum())
    assert n_top >= 2000, (n_top, cut)
    assert set(np.unique(a["cat"][:, 0])) == set(range(16))
    return {"note": f"{n:,} pts, all 16 continents, top hubs included"}


def sample_ids(k=6):
    rng = np.random.default_rng(0)
    return rng.choice(N_EXPECTED, size=k, replace=False).tolist()


@check("/api/pick exact hits in all 3 views", 300)
def t_pick(c):
    d = D.setdefault("disk", disk())
    n_ok, worst = 0, 0.0
    for i in sample_ids(6):
        for v in S.VIEWS:
            x, y = (float(d["coords"][i, k]) for k in v["cols"])
            t0 = time.perf_counter()
            j = c.get(f"/api/pick?view={v['id']}&x={x}&y={y}&r=0.004").json()
            worst = max(worst, (time.perf_counter() - t0) * 1000)
            h = j["hit"]
            assert h is not None and h["dist"] < 1e-6, (i, v, j)
            # exact coincident points can exist; the hit must sit exactly on the query point
            hx, hy = h["coords"][v["id"]]
            assert abs(hx - x) < 1e-6 and abs(hy - y) < 1e-6
            n_ok += 1
    # filters are honoured
    i = sample_ids(1)[0]
    x, y = (float(d["coords"][i, k]) for k in S.VIEWS[0]["cols"])
    L = int(d["L"][i])
    j = c.get(f"/api/pick?view=0&x={x}&y={y}&r=0.05&min_len={L + 1}").json()
    assert j["hit"] is None or j["hit"]["L"] >= L + 1
    j = c.get(f"/api/pick?view=0&x={x}&y={y}&r=0.05&cluster=99").json()
    assert j["hit"] is None
    assert c.get("/api/pick?view=7").status_code == 400
    return {"note": f"{n_ok}/18 exact, worst {worst:.1f} ms"}


@check("/api/labels wide (hub scan) + narrow (grid)", 400)
def t_labels(c):
    d = D.setdefault("disk", disk())
    j = c.get("/api/labels?view=0&limit=24").json()
    labs = j["labels"]
    assert len(labs) == 24 and j.get("mode") == "hub_scan"
    degs = [h["deg_snorm8"] for h in labs]
    assert degs == sorted(degs, reverse=True) and degs[0] == int(d["deg"].max())
    x0, x1, y0, y1 = -0.1, 0.1, -0.1, 0.1
    for v in (1, 2):
        j = c.get(f"/api/labels?view={v}&x0={x0}&x1={x1}&y0={y0}&y1={y1}&limit=24&min_len=300").json()
        for h in j["labels"]:
            hx, hy = h["coords"][v]
            assert x0 <= hx <= x1 and y0 <= hy <= y1 and h["L"] >= 300
    return {"note": "degree-ordered, in-bbox, filters honoured"}


@check("/api/protein/{q} (acc, index, AF- id, 404)", 1500)
def t_protein(c):
    d = D.setdefault("disk", disk())
    for i in sample_ids(4):
        acc = S.BASE.name(i)
        j = c.get(f"/api/protein/{acc}").json()
        assert j["dom_id"] == i and j["uniprot"] == acc and j["L"] == int(d["L"][i])
        score = None if S.STATE.roles_p is None else round(int(S.STATE.roles_p[i]) / 255, 3)
        assert j["bridge_p"] == score
        assert j["neighbor_mode"] in ("exact", "exact_3d"), j["neighbor_mode"]
        nb = j["neighbors"]
        assert 1 <= len(nb) <= 32 and [n["rank"] for n in nb] == list(range(1, len(nb) + 1))
        tids = [int(t) for t in d["tids"][i] if t < N_EXPECTED and t != i]
        assert [n["dom_id"] for n in nb] == tids[:len(nb)]
        assert all(isinstance(n["reciprocal"], bool) and n["s_norm"] > 0 and len(n["coords"]) == 3 for n in nb)
        sw = [n["sw_score"] for n in nb]
        assert sw == sorted(sw, reverse=True), "neighbours not sorted by SW"
        assert j["has_pdb"] and j["afdb_url"].endswith(acc)
        assert {"title", "gene", "organism", "superkingdom", "superkingdom_name", "cluster_size", "is_human",
                "function_note", "phylo"} <= j.keys()
        assert (j["phylo"] is None) == (S.PHYLO is None)
        assert all({"title", "organism"} <= n.keys() for n in nb)
        if j["neighbor_mode"] == "exact_3d":
            assert all(0 <= n["tm_q"] <= 1.0 + 1e-6 and "lrlddt_q" in n for n in nb)
    i = sample_ids(1)[0]
    assert c.get(f"/api/protein/{i}").json()["dom_id"] == i
    acc = S.BASE.name(i)
    assert c.get(f"/api/protein/AF-{acc}-F1").json()["dom_id"] == i
    assert c.get(f"/api/protein/{acc.lower()}").json()["dom_id"] == i
    assert c.get("/api/protein/NOTAPROTEIN9").status_code == 404
    return {"note": f"neighbours == top32_tids.u32 row order, SW-sorted ({j['neighbor_mode']})"}


@check("Phylogeny API and protein-to-family bridge")
def t_phylo(c):
    def get(path):
        response = c.get(f"/api/phylo/{path}")
        assert response.status_code == 200, (path, response.status_code, response.text[:200])
        result = response.json()
        json.dumps(result, allow_nan=False)
        return result

    def check_family(family):
        trees = family["trees"]
        assert trees[trees["default_tree"]].strip().endswith(";")
        assert family["members"] and all(m["tree_label"] and m["uniprot"] for m in family["members"])
        tracks = family["msa_tracks"]
        positions = tracks["positions"]
        assert positions and positions == sorted(positions) and positions[-1] <= tracks["msa_width"]
        assert all(len(tracks[k]) == len(positions) for k in ("cc", "occ", "aa_entropy", "mean_conf"))
        logo = family["logo"]
        assert logo["profile_len"] > 0 and logo["columns"]
        assert all({"pos", "bits", "cc", "aas"} <= col.keys() for col in logo["columns"])

    paths = ("discoveries?kind=luca", "search?q=kinase", "protein/Q99ZW2", "family/1",
             "discoveries?kind=crispr", "neighborhood/Q99ZW2", "family/nb:Q99ZW2", "family/46316")
    if S.PHYLO is None:
        assert all(c.get(f"/api/phylo/{path}").status_code == 503 for path in paths)
        return {"note": "Production data checks skipped because PHYLO is unavailable. All routes return 503."}

    assert D["stats"]["phylo_stats"] == S.PHYLO.stats()
    feed, search, protein = (get(path) for path in paths[:3])
    assert feed["kind"] == "luca" and 0 < len(feed["items"]) <= 40
    assert feed["total"] >= len(feed["items"])
    assert 0 < len(search) <= 25
    assert len(get("discoveries?kind=luca&limit=0")["items"]) == 1
    assert len(get("discoveries?kind=largest&limit=999")["items"]) == 100
    assert len(get("search?q=kinase&limit=0")) == 1
    assert len(get("search?q=kinase&limit=999")) <= 60
    assert c.get("/api/phylo/discoveries?kind=invalid").status_code == 422
    assert c.get("/api/phylo/search?q=").status_code == 422
    assert c.get("/api/phylo/family/unknown-family").status_code == 404
    assert c.get("/api/phylo/protein/NOTAPROTEIN9").status_code == 404

    assert protein["protein"]["uniprot"] == "Q99ZW2"
    summary = protein["phylo"]
    assert summary == c.get("/api/protein/Q99ZW2").json()["phylo"]
    assert summary["n_homologs"] >= 15
    assert summary["n_attached"] >= 2
    target = summary["family_id"]
    has_neighborhoods = hasattr(S.PHYLO, "build_neighborhood_phylo")
    if not has_neighborhoods:
        target = target or (summary.get("nearest_family") or {}).get("family_id")
    if target is None:
        assert protein["family"] is None
    else:
        assert protein["family"]["family_id"] == target
        assert protein["family"]["highlight_dom_id"] == protein["protein"]["dom_id"]
        check_family(protein["family"])

    if "crispr" in S.PHYLO.stats()["discovery_counts"]:
        crispr = get("discoveries?kind=crispr")
        assert crispr["kind"] == "crispr" and 0 < len(crispr["items"]) <= 40
        assert crispr["total"] >= len(crispr["items"])
        assert all({"family_id", "display_name"} <= item.keys() for item in crispr["items"])
    else:
        assert c.get("/api/phylo/discoveries?kind=crispr").status_code == 503

    attached = get("family/46316")
    if has_neighborhoods or "n_attached" in attached:
        assert attached["n_attached"] >= len(attached["attached_members"]) > 0
        for member in attached["attached_members"]:
            assert {"dom_id", "uniprot", "title", "organism", "superkingdom", "superkingdom_name", "is_human",
                    "L", "plddt", "cluster", "p_start", "p_end", "tm_core", "lrlddt_core", "placement_class"} <= member.keys()
            assert 1 <= member["p_start"] <= member["p_end"] <= member["L"]

    if has_neighborhoods:
        assert protein["default_mode"] == "neighborhood"
        for neighborhood in (protein["neighborhood"], get("neighborhood/Q99ZW2"), get("family/nb:Q99ZW2")):
            check_family(neighborhood)
            assert neighborhood["source"] == "neighborhood_3d" and 15 <= neighborhood["n_members"] <= 24
            assert neighborhood["n_members"] == summary["n_homologs"]
            sites = neighborhood["msa_tracks"]["invisible_sites"]
            assert len(sites) <= 12
            cols = [site["col"] for site in sites]
            assert cols == sorted(set(cols))
            assert all(site["occ"] >= 0.70 and site["cc"] >= 0.85 and site["aa_entropy"] >= 2.8 for site in sites)
            rows = neighborhood["aligned_seqs"]
            assert len(rows) == neighborhood["n_members"]
            assert [r["uniprot"] for r in rows if r["is_query"]] == ["Q99ZW2"]
            assert {len(r["seq"]) for r in rows} == {neighborhood["msa_tracks"]["msa_width"]}
        assert c.get("/api/phylo/neighborhood/NOTAPROTEIN9").status_code == 404
        with patch.object(S.PHYLO, "build_neighborhood_phylo", return_value=protein["neighborhood"]) as build:
            for param, expected in (("-1", 4), ("100", 32)):
                get(f"neighborhood/Q99ZW2?limit={param}")
                build.assert_called_once_with(protein["protein"]["dom_id"], S.STATE, max_members=expected)
                build.reset_mock()
            with patch.object(S.PHYLO, "protein_phylo_summary", return_value={**summary, "family_id": "46316"}), \
                 patch.object(S.PHYLO, "get_family", return_value={**attached, "n_members": 8}), \
                 patch.object(S, "_json_cache", S._CachedJsonResponse()):      # the real response is cached
                large = get("protein/Q99ZW2")
                assert large["default_mode"] == "family" and large["neighborhood"] is None
                build.assert_not_called()
    else:
        assert protein["default_mode"] == "family" and protein["neighborhood"] is None
        assert c.get("/api/phylo/neighborhood/Q99ZW2").status_code == 503
    family = get(f"family/{feed['items'][0]['family_id']}")
    check_family(family)
    member = family["members"][0]
    for query in (member["uniprot"], member["dom_id"]):
        result = get(f"family/{family['family_id']}?highlight={query}")
        assert result["family_id"] == family["family_id"] and result["highlight_dom_id"] == member["dom_id"]
    return {"note": f"{feed['total']} LUCA families, {len(search)} kinase results, SpyCas9 mode {protein['default_mode']}"}


@check("neighbor browsing stays inside the top 100")
def t_neighbors_browse(c):
    root = "/api/protein/Q99ZW2"
    assert c.get(f"{root}/alignments.tsv").status_code == 404
    r = c.get(f"{root}/neighbors?offset=32&limit=100")
    assert r.status_code == 200
    page = r.json()
    assert page["browse_cap"] == 100 and page["offset"] == 32 and page["has_more"] is False
    rows = page["neighbors"]
    assert len(rows) == min(68, max(0, page["total"] - 32))
    assert [row["rank"] for row in rows] == list(range(33, 33 + len(rows)))
    for offset in (100, 1000):
        page = c.get(f"{root}/neighbors?offset={offset}").json()
        assert page["offset"] == 100 and page["neighbors"] == [] and page["has_more"] is False
    first = c.get(f"{root}/neighbors?offset=0&limit=1").json()
    assert first["has_more"] is (first["total"] > 1)


@check("/api/continent_network counts and bridge examples")
def t_continent_network(c):
    r = c.get("/api/continent_network")
    path = S.ATLAS / "continent_network.json"
    if not path.exists():
        assert r.status_code == 404
        return {"note": "optional continent network file absent; 404 verified"}
    assert r.status_code == 200
    graph = r.json()
    assert graph == json.loads(path.read_text())
    nodes, edges = graph["nodes"], graph["edges"]
    assert len(nodes) == 16 and {n["id"] for n in nodes} == set(range(16))
    assert sum(n["count"] for n in nodes) == N_EXPECTED
    assert sum(n["within_tm05"] for n in nodes) == graph["total_within_tm05"]
    assert sum(n["cross_tm05"] for n in nodes) == graph["total_cross_tm05"]
    for n in nodes:
        assert n["short_name"] and 0 <= n["pct"] <= 100
        assert all(np.isfinite(n[k]) for k in ("x", "y"))
    assert edges and sum(e["n_tm05"] for e in edges) == graph["total_cross_tm05"]
    node_ids = {n["id"] for n in nodes}
    assert len({(e["source"], e["target"]) for e in edges}) == len(edges)
    for e in edges:
        assert {e["source"], e["target"]} <= node_ids and e["source"] < e["target"]
        assert e["n_all32"] >= e["n_tm05"] > 0 and 0.5 <= e["mean_tm"] <= 1
        assert 1 <= len(e["top_bridges"]) <= 8
        for example in e["top_bridges"]:
            assert 0.5 <= example["tm_q"] <= 1 and 0 <= example["lrlddt_q"] <= 1
            for side in ("src", "dst"):
                assert 0 <= example[f"{side}_dom_id"] < N_EXPECTED
                assert example[f"{side}_cluster"] in (e["source"], e["target"])
                assert all(example[f"{side}_{k}"] is None or isinstance(example[f"{side}_{k}"], str)
                           for k in ("uniprot", "title", "organism"))
    return {"note": f"16 continents, {len(edges)} linked pairs, example metadata"}


@check("/api/protein/{q}/ego_graph links and limits")
def t_ego_graph(c):
    path = "/api/protein/Q99ZW2/ego_graph"
    r = c.get(path)
    if S.graph_metrics is None or S.STATE.top_tm_q is None:
        assert r.status_code == 404
        return {"note": "optional graph builder or 3D arrays absent; 404 verified"}
    assert r.status_code == 200
    graph = r.json()
    center = S.BASE.resolve("Q99ZW2")
    assert graph["center_id"] == center
    nodes, edges, stats = graph["nodes"], graph["edges"], graph["stats"]
    k = stats["n_neighbors"]
    assert 0 < k <= 32 and len(nodes) == k + 1 and nodes[0]["id"] == center
    assert [n["rank"] for n in nodes] == list(range(k + 1))
    for i, n in enumerate(nodes):
        assert n["uniprot"] == S.BASE.name(n["id"]) and n["is_center"] is (i == 0)
        assert n["cluster"] == int(S.STATE.cluster[n["id"]])
        assert n["bridge_p"] == S.STATE.bridge_score(n["id"])
        assert {"title", "organism", "L", "plddt", "deg_snorm8", "intra_deg", "reciprocal", "tm_q", "lrlddt_q"} <= n.keys()
    assert {n["community"] for n in nodes} == set(range(stats["n_communities"] + 1))
    assert {(e["source"], e["target"]) for e in edges if e["is_center"]} == {(0, i) for i in range(1, k + 1)}
    cross = [(e["source"], e["target"]) for e in edges if not e["is_center"]]
    assert len(set(cross)) == len(cross) == stats["n_neighbor_edges"]
    assert all(0 < a < b <= k and nodes[a]["community"] == nodes[b]["community"] for a, b in cross)
    assert all(0 <= e["tm_q"] <= 1 and 0 <= e["lrlddt_q"] <= 1 and isinstance(e["reciprocal"], bool) for e in edges)
    assert sum(n["intra_deg"] for n in nodes) == 2 * len(cross)
    assert stats["local_clustering"] == (round(2 * len(cross) / (k * (k - 1)), 4) if k > 1 else 0)
    assert stats["n_isolated_neighbors"] == sum(n["intra_deg"] == 0 for n in nodes[1:])
    assert stats["bridge_p"] == nodes[0]["bridge_p"]
    assert c.get(path + "?limit=1").json()["stats"]["n_neighbors"] == min(k, 8)
    assert c.get(path + "?limit=999").json()["stats"]["n_neighbors"] == k
    assert c.get("/api/protein/NOTAPROTEIN9/ego_graph").status_code == 404
    with patch.object(S, "graph_metrics", None):
        assert c.get(path).status_code == 404
    return {"note": f"{k} neighbors, {len(cross)} links among neighbors"}


@check("/api/search prefix", 100)
def t_search(c):
    with patch.object(S.STATE, "meta", None):
        for q in ("A0A0", "P0", "Q9"):
            j = c.get(f"/api/search?q={q}&limit=20").json()
            assert 1 <= len(j["results"]) <= 20 and all(r["uniprot"].startswith(q) for r in j["results"])
        assert c.get("/api/search?q=12345").json()["results"][0]["dom_id"] == 12345
        assert c.get("/api/search?q=ZZZZZZZ").json()["results"] == []
    return {}


@check("/api/search term (Cas9) and accession")
def t_term_search(c):
    if S.META_IDX is None:
        assert c.get("/api/search?q=cas9").json()["results"] == []
        return {"note": "Optional metadata index absent; prefix search active"}
    with patch("urllib.request.urlopen", side_effect=OSError("test runs offline")):
        r = c.get("/api/search", params={"q": "cas9", "limit": 12})
        assert r.status_code == 200
        hits = r.json()["results"]
    assert hits and len(hits) <= 12
    hit = next(h for h in hits if 'cas9' in (h.get('title') or '').lower())
    assert hit["match_source"] and hit["L"] > 0 and len(hit["coords"]) == 3
    assert S.BASE.name(hit["dom_id"]) == hit["uniprot"] and "superkingdom_name" in hit
    if (i := S.BASE.lookup("Q99ZW2")) is not None:
        assert any(h["dom_id"] == i for h in hits)
    results = c.get("/api/search", params={"q": hit["uniprot"], "limit": 1}).json()["results"]
    assert results[0]["dom_id"] == hit["dom_id"]
    return {"note": f"{len(hits)} matching proteins with atlas coordinates"}


@check("Protein descriptions and lazy UniProt function")
def t_descriptions(c):
    i, j = sample_ids(2)
    acc_i, acc_j = S.BASE.name(i), S.BASE.name(j)
    url = f"/api/descriptions?ids={i},{acc_j.lower()},{acc_i},UNKNOWN123"
    assert c.get("/api/descriptions?ids=" + ",".join(map(str, range(41)))).status_code == 400
    assert c.get("/api/uniprot/UNKNOWN123").status_code == 404
    title = {"title": "Protein description", "organism": "Example organism", "gene": "example",
             "superkingdom_name": "Bacteria", "function_note": "Biological function."}
    with patch.object(S.STATE, "meta", None), patch.object(S, "read_pdb_title", return_value=title["title"]) as read:
        fallback = c.get(url).json()["items"]
        assert set(fallback) == {acc_i, acc_j} and read.call_count == 2
        assert all(v["title"] == title["title"] for v in fallback.values())
        assert c.get(f"/api/uniprot/{acc_i}").json()["function_note"] is None
    cached = {i: title, int(S.STATE.top_t[i, 0]): {"title": "Cached neighbor", "organism": "Another organism"}}
    meta = Mock(wraps=S.STATE.meta)
    meta.get_cached_meta.return_value = cached
    meta.taxonomy_brief.return_value = {"organism": None, "superkingdom": 1, "superkingdom_name": "Bacteria",
                                       "is_human": False, "cluster_size": 4}
    meta.get_descriptions.return_value = {i: title, j: title}
    meta.fetch_uniprot_entry.return_value = {**title, "source": "uniprot"}
    with patch.object(S.STATE, "meta", meta), patch.object(S, "parse_ca", side_effect=AssertionError("PDB read")):
        p = c.get(f"/api/protein/{acc_i}").json()
        assert p["title"] == title["title"] and p["gene"] == title["gene"] and p["function_note"] == title["function_note"]
        assert p["organism"] == title["organism"] and p["cluster_size"] == 4
        assert p["neighbors"][0]["title"] == "Cached neighbor" and p["neighbors"][0]["organism"] == "Another organism"
        meta.get_cached_meta.assert_called_once_with([i, *[n["dom_id"] for n in p["neighbors"]]])
        meta.get_descriptions.assert_not_called()
        meta.fetch_uniprot_entry.assert_not_called()
        assert c.get(url).json()["items"] == {acc_i: title, acc_j: title}
        meta.get_descriptions.assert_called_once_with([i, j], max_pdb_reads=36, timeout_s=0.6)
        assert c.get(f"/api/uniprot/{acc_i.lower()}").json() == {**title, "source": "uniprot"}
        meta.fetch_uniprot_entry.assert_called_once_with(i, acc_i, timeout_s=2.5)
    return {"note": f"Mixed IDs, fallback PDB titles, one cached lookup for the inspector ({p['ms']:.2f} ms)"}


@check("/api/bookmarks", 5000)
def t_bookmarks(c):
    j = c.get("/api/bookmarks").json()
    groups = {}
    for b in j["bookmarks"]:
        groups.setdefault(b["group"], []).append(b)
        assert 0 <= b["dom_id"] < N_EXPECTED and S.BASE.name(b["dom_id"]) == b["uniprot"]
    reps = groups["Galaxy landmarks"]
    assert len(reps) == 16 and [b["cluster"] for b in reps] == list(range(16))
    assert [b["label"] for b in reps] == [a["short_name"] for a in sorted(S.STATE.continents, key=lambda a: a["id"])]
    assert len(groups["Most common fold hubs"]) == 6
    assert all(b["note"] == f"{b['deg_snorm8']:,} structural neighbors · {b['L']:,} aa"
               for b in groups["Most common fold hubs"])
    if S.STATE.plddt is not None:
        assert len(groups["Well-modeled large proteins"]) == 4
        assert all(b["L"] >= 600 and b["plddt"] >= 90 for b in groups["Well-modeled large proteins"])
    if S.BASE.lookup("Q99ZW2") is not None:
        assert any(b["uniprot"] == "Q99ZW2" for b in groups["Examples"])
    t0 = time.perf_counter()
    c.get("/api/bookmarks")
    cached = (time.perf_counter() - t0) * 1000
    assert cached < 50, cached
    return {"note": f"{len(j['bookmarks'])} landmarks in {len(groups)} groups; cas13 found={j['cas13_found']}; cached {cached:.1f} ms"}


@check("/api/pdb/{u} + /api/ca/{u} (cold ZFS reads)", 4000)
def t_pdb(c):
    for i in sample_ids(3):
        acc = S.BASE.name(i)
        r = c.get(f"/api/pdb/{acc}")
        assert r.status_code == 200 and b"ATOM" in r.content[:20000]
        ca = c.get(f"/api/ca/{acc}").json()
        assert ca["L"] == int(S.BASE.L[i]) == len(ca["plddt"]) == len(ca["ca"]) // 3, (acc, ca["L"], int(S.BASE.L[i]))
        assert 0 <= min(ca["plddt"]) and max(ca["plddt"]) <= 100
        assert abs(np.mean(np.array(ca["ca"]).reshape(-1, 3), axis=0)).max() < 0.01  # centred
    assert c.get("/api/pdb/..%2Fetc%2Fpasswd").status_code in (400, 404)
    assert c.get("/api/pdb/BAD$ACC").status_code == 400
    assert c.get("/api/pdb/ZZZZZZ9").status_code == 404
    return {"note": "CA count == meta L; path traversal rejected"}


@check("/api/superpose self + top neighbour", 8000)
def t_superpose(c):
    i = sample_ids(1)[0]
    acc = S.BASE.name(i)
    j = c.get(f"/api/superpose/{acc}/{acc}").json()
    assert j["tm_score_norm_min"] > 0.999 and j["rmsd_aligned"] < 1e-3 and j["n_aligned"] == j["a"]["L"], j["tm_score_norm_min"]
    nb = c.get(f"/api/protein/{acc}").json()["neighbors"][0]["uniprot"]
    j = c.get(f"/api/superpose/{acc}/{nb}").json()
    p = np.array(j["pairs"])
    assert len(p) == j["n_aligned"] >= 3 and np.all(np.diff(p[:, 0]) > 0) and np.all(np.diff(p[:, 1]) > 0)
    assert 0 < j["tm_score_norm_min"] <= 1 and 0 <= j["seq_identity"] <= 1
    assert len(j["a"]["ca"]) == 3 * j["a"]["L"] and len(j["b"]["ca"]) == 3 * j["b"]["L"]
    D["sp"] = {"pair": [acc, nb], "tm": j["tm_score_norm_min"], "ms": j["elapsed_ms"]}
    return {"note": f"self TM=1.000; {acc}->{nb} TM={j['tm_score_norm_min']:.3f} "
                    f"RMSD<5A={j['rmsd_close_5A'] or 0:.2f} n={j['n_aligned']} in {j['elapsed_ms']:.0f} ms"}


@check("static frontend served", 200)
def t_static(c):
    r = c.get("/")
    assert r.status_code == 200 and b'id="gl"' in r.content and b"/static/app.js" in r.content
    assert all(name in r.content for name in (b"Fold Map", b"Galaxies",
                                               b"Phylogeny &amp; MSAs", b'id="phylo-workspace"', b'id="ego-modal"'))
    assert all(old not in r.content for old in (b"Spectral u2", b"Network Roles", b"Galaxy Network", b'data-view="1"', b'data-view="2"'))
    for f, needle in (("app.js", b"webgl2"), ("style.css", b"backdrop-filter")):
        r = c.get(f"/static/{f}")
        assert r.status_code == 200 and needle in r.content, f
    assert (HERE / "DESIGN_ADVICE.md").exists()
    return {}


@check("Optional workbench links")
def t_workbench(c):
    for url in ("", "javascript:alert(1)", "https://user:secret@example.org", "https://example.org/?token=value"):
        with patch.dict(os.environ, ATLAS_WORKBENCH_URL=url):
            assert b'atlas-workbench' not in c.get("/").content
    with patch.dict(os.environ, ATLAS_WORKBENCH_URL="https://example.org/tools/"):
        assert b'<meta name="atlas-workbench" content="https://example.org/tools/">' in c.get("/").content


# ------------------------------------------------------------------------------------------------ v2 wire format
GZ = {"Accept-Encoding": "gzip, deflate"}          # what browsers send over plain http://


def wire_bytes(r) -> int:
    return int(r.headers["content-length"])


def disk_morton(d):
    q = S.quantize(d["coords"])
    key = S.morton_key(q[:, 4], q[:, 5])
    return q, np.argsort(key, kind="stable")


@check("/api/points/preview_v2 (60k + hubs, Morton, gzip)", 1500)
def t_preview_v2(c):
    t0 = time.perf_counter()
    r = c.get("/api/points/preview_v2", headers=GZ)
    ep_ms = (time.perf_counter() - t0) * 1000
    assert r.status_code == 200 and r.headers["content-encoding"] == "gzip", r.headers
    assert "accept-encoding" in r.headers["vary"].lower() and r.headers["etag"]
    assert int(r.headers["x-raw-bytes"]) == len(r.content)
    hdr, a = S.decode_points_v2(r.content)
    d = D.setdefault("disk", disk())
    n = hdr["n"]
    assert 60_000 <= n <= 64_000, n
    idx = S.STATE.preview_v2_indices()
    q = S.quantize(d["coords"][idx])
    sh = hdr["sections"]["pos0"]["pos_shift"]
    err = int(np.abs(a["pos0"].astype(np.int32) - q[:, 4:6].astype(np.int32)).max())
    assert err <= (1 << max(sh - 1, 0)), (err, sh)
    assert np.array_equal(a["len"], d["L"][idx]) and np.array_equal(a["cat"][:, 0], d["cluster"][idx])
    assert np.array_equal(a["deg"], np.minimum(d["deg"][idx], 65535))
    key = S.morton_key(q[:, 4], q[:, 5])
    assert np.all(np.diff(key.astype(np.int64)) >= 0), "preview not Morton-sorted"
    hubs = np.argsort(-d["deg"].astype(np.int64), kind="stable")[:2000]
    assert np.isin(hubs, idx).all() and set(np.unique(a["cat"][:, 0])) == set(range(16))
    wb = wire_bytes(r)
    assert wb <= 300_000, wb
    D["wire"] = {"preview_v2": {"raw": len(r.content), "gzip": wb}}
    assert ep_ms < 300, ep_ms
    return {"note": f"{n:,} pts; {len(r.content):,} B raw -> {wb:,} B gzip; pos err <= {err} (shift {sh}); "
                    f"request {ep_ms:.0f} ms"}


@check("/api/points/full_v2 exact Morton decode (2,026,453)", 3000)
def t_full_v2(c):
    t0 = time.perf_counter()
    r = c.get("/api/points/full_v2", headers=GZ)
    ms = (time.perf_counter() - t0) * 1000
    assert r.status_code == 200 and r.headers["content-encoding"] == "gzip"
    hdr, a = S.decode_points_v2(r.content)
    d = D.setdefault("disk", disk())
    q, order = disk_morton(d)          # recomputed independently from coords_6f32.bin
    D["order"] = order
    D["quantized_coords"] = q
    assert hdr["n"] == hdr["n_total"] == N_EXPECTED and hdr["sections"]["pos0"]["pos_shift"] == 0
    assert np.array_equal(a["pos0"], q[order][:, 4:6]), "pos0 Morton/delta decode is not exact"
    assert np.array_equal(a["len"], d["L"][order])
    assert np.array_equal(a["deg"], np.minimum(d["deg"][order], 65535).astype(np.uint16))
    assert np.array_equal(a["cat"][:, 0], d["cluster"][order])
    assert np.array_equal(np.sort(order), np.arange(N_EXPECTED))
    wb = wire_bytes(r)
    assert wb <= 10_000_000, wb
    D["wire"]["full_v2"] = {"raw": len(r.content), "gzip": wb}
    D["full_v2_raw"] = r.content
    return {"note": f"exact; {len(r.content):,} B raw -> {wb:,} B gzip; server+client {ms:.0f} ms"}


@check("/api/points/roles_v2 and live Network Roles picking")
def t_roles_v2(c):
    path = "/api/points/roles_v2"
    if not S.NETWORK_ROLES.exists():
        assert c.get(path).status_code == 404
        assert c.get("/api/pick_roles").status_code == 404
        return {"note": "optional roles file absent; 404s verified"}
    sig = D["stats"]["roles_sig"]
    assert sig and D["stats"]["roles_available"]
    assert "roles_v2" not in S.STATE.blobs
    url = f"{path}?v={sig}"
    with tempfile.TemporaryDirectory(dir=HERE / "cache") as directory, patch.object(S, "WIRE", Path(directory)):
        r = c.get(url, headers=GZ)
        assert r.status_code == 200 and r.headers["content-encoding"] == "gzip"
        assert len(r.content) == N_EXPECTED and int(r.headers["x-raw-bytes"]) == N_EXPECTED
        roles = np.fromfile(S.NETWORK_ROLES, dtype=np.uint8)
        assert r.content == roles[D["order"]].tobytes()
        assert r.headers["cache-control"] == S.IMMUTABLE and r.headers["x-content-sig"] == sig
        again = c.get(url, headers={**GZ, "If-None-Match": r.headers["etag"]})
        assert again.status_code == 304 and not again.content
        assert c.get(f"{path}?v=stale", headers=GZ).headers["cache-control"] == "no-cache"
    state = S.STATE
    times = []
    for index, i in enumerate([S.BASE.resolve("Q99ZW2"), int(np.argmax(state.deg)), int(np.argmax(roles)), 0]):
        x = np.log1p(min(500, int(state.deg[i]))) / np.log1p(500)
        y = int(roles[i]) / 255
        filters = {"min_len": int(S.BASE.L[i]), "max_len": int(S.BASE.L[i]), "cluster": int(state.cluster[i])}
        if state.meta is not None:
            filters["kingdom"] = int(state.meta.superkingdom[i])
        pick = c.get("/api/pick_roles", params={"x": x, "y": y, "r": 0.00001, **filters})
        assert pick.status_code == 200
        data = pick.json()
        hit = data["hit"]
        assert hit and hit["dist"] <= 1e-6 and hit["bridge_p"] == round(y, 3)
        assert hit["uniprot"] == S.BASE.name(hit["dom_id"]) and hit["cluster"] == filters["cluster"]
        assert hit["L"] == filters["min_len"] and hit["deg_snorm8"] >= min(500, int(state.deg[i]))
        if index:
            times.append(data["ms"])
    assert c.get("/api/pick_roles?x=0&y=0&r=.01&min_deg=1000").json()["hit"] is None
    assert c.get("/api/pick_roles?x=nan").status_code == 400
    return {"note": f"{wire_bytes(r):,} B gzip; exact Morton order; warm pick median {np.median(times):.2f} ms"}


@check("/api/points/kingdom_v2, Human mask, pick and labels")
def t_kingdom_v2(c):
    s = S.STATE
    sig = c.get("/api/stats?compact=true").json()["kingdom_sig"]
    order = D["order"]
    url = f"/api/points/kingdom_v2?v={sig}"
    assert "kingdom_v2" not in s.blobs and "human_v2" not in s.blobs
    taxonomy = s.meta
    expected = np.zeros(N_EXPECTED, np.uint8) if taxonomy is None else taxonomy.superkingdom[order]
    r = c.get(url, headers=GZ)
    assert r.headers["content-encoding"] == "gzip" and r.headers["x-content-sig"] == sig
    assert r.headers["cache-control"] == S.IMMUTABLE and wire_bytes(r) <= 500_000
    assert len(r.content) == int(r.headers["x-raw-bytes"]) == N_EXPECTED
    assert np.array_equal(np.frombuffer(r.content, np.uint8), expected) and expected.max() <= 4
    same = c.get(url, headers={**GZ, "If-None-Match": r.headers["etag"]})
    assert same.status_code == 304 and same.content == b""
    assert c.get("/api/points/kingdom_v2?v=stale", headers=GZ).headers["cache-control"] == "no-cache"
    human = c.get(url + "&human=true", headers=GZ)
    expected_human = np.zeros(N_EXPECTED, bool) if taxonomy is None else taxonomy.is_human[order]
    assert len(human.content) == N_EXPECTED and np.array_equal(np.frombuffer(human.content, np.uint8), expected_human)
    assert human.headers["cache-control"] == S.IMMUTABLE
    for k in (1, 2, 3, 9):
        labels = c.get(f"/api/labels?kingdom={k}&limit=2").json()["labels"]
        matching = any(expected_human) if k == 9 else (expected == k).any()
        if not matching:
            assert labels == []
            continue
        assert labels
        x, y = labels[0]["coords"][0]
        hit = c.get(f"/api/pick?x={x}&y={y}&r=0.004&kingdom={k}").json()["hit"]
        narrow = c.get(f"/api/labels?x0={x - 0.001}&x1={x + 0.001}&y0={y - 0.001}&y1={y + 0.001}&kingdom={k}").json()["labels"]
        assert hit is not None and narrow
        assert all(h["is_human"] if k == 9 else h["superkingdom"] == k for h in [hit, *labels, *narrow])
    return {"note": f"Morton-aligned domain bytes {wire_bytes(r):,} B gzip; human mask {wire_bytes(human):,} B"}


@check("/api/points/view_v2/{1,2} aligned to full_v2 order", 2000)
def t_view_v2(c):
    if "quantized_coords" in D:
        q, order = D.pop("quantized_coords"), D["order"]
    else:
        q, order = disk_morton(disk())
    notes = []
    for v in (1, 2):
        r = c.get(f"/api/points/view_v2/{v}", headers=GZ)
        assert r.status_code == 200 and r.headers["content-encoding"] == "gzip"
        hdr, a = S.decode_points_v2(r.content)
        cols = list(S.VIEWS[v]["cols"])
        assert hdr["view"] == v and np.array_equal(a["pos"], q[order[:, None], cols]), f"view {v} misaligned"
        D["wire"][f"view_v2_{v}"] = {"raw": len(r.content), "gzip": wire_bytes(r)}
        notes.append(f"v{v} {wire_bytes(r):,} B")
    assert c.get("/api/points/view_v2/0").status_code == 400
    assert c.get("/api/points/view_v2/3").status_code == 400
    return {"note": "exact, same vertex order as full_v2; gzip " + ", ".join(notes)}


@check("app.js decoder == Python reference (node)", 15000)
def t_js_decode(c):
    """Runs the decode functions copied verbatim out of static/app.js on the real buffers."""
    import shutil
    import subprocess
    import tempfile
    node = shutil.which("node")
    if node is None:
        return {"note": "SKIPPED: node not on PATH"}
    js = (HERE / "static" / "app.js").read_text()
    a, b = js.index("  function wireCodec() {"), js.index("  // end wireCodec")
    with tempfile.TemporaryDirectory(dir=HERE / "cache") as td:
        td = Path(td)
        (td / "full.bin").write_bytes(D["full_v2_raw"])
        (td / "prev.bin").write_bytes(c.get("/api/points/preview_v2").content)
        (td / "v1.bin").write_bytes(c.get("/api/points/view_v2/1").content)
        (td / "run.js").write_text(js[a:b] + r"""
const { decodePoints, decodeView } = wireCodec();
const fs = require('fs'), crypto = require('crypto');
const h = (ta) => crypto.createHash('sha1').update(Buffer.from(ta.buffer, ta.byteOffset, ta.byteLength)).digest('hex');
const ab = (f) => { const b = fs.readFileSync(f); return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength); };
const out = {};
for (const k of ['full', 'prev']) {
  const buf = ab(process.argv[2] + '/' + k + '.bin');
  decodePoints(buf); decodePoints(buf); const t0 = performance.now(); const d = decodePoints(buf); const ms = performance.now() - t0;
  out[k] = { n: d.n, ms, pos0: h(d.pos0), len: h(d.len), deg: h(d.deg), cat: h(d.cat) };
}
const t1 = performance.now(); const v = decodeView(ab(process.argv[2] + '/v1.bin'));
out.v1 = { n: v.n, ms: performance.now() - t1, pos: h(v.pos) };
console.log(JSON.stringify(out));
""")
        res = subprocess.run([node, str(td / "run.js"), str(td)], capture_output=True, text=True, timeout=60)
    assert res.returncode == 0, res.stderr[-800:]
    out = json.loads(res.stdout)
    sha = lambda x: hashlib.sha1(np.ascontiguousarray(x).tobytes()).hexdigest()
    for k, url in (("full", None), ("prev", "/api/points/preview_v2")):
        hdr, ref = S.decode_points_v2(D["full_v2_raw"] if url is None else c.get(url).content)
        assert out[k]["pos0"] == sha(ref["pos0"]), f"{k}: JS pos0 decode differs from Python"
        assert out[k]["len"] == sha(ref["len"]) and out[k]["deg"] == sha(ref["deg"]) and out[k]["cat"] == sha(ref["cat"]), k
    _, v1 = S.decode_points_v2(c.get("/api/points/view_v2/1").content)
    assert out["v1"]["pos"] == sha(v1["pos"])
    D["js_decode_ms"] = {"full_v2": round(out["full"]["ms"], 1), "preview_v2": round(out["prev"]["ms"], 2),
                         "view_v2_1": round(out["v1"]["ms"], 1)}
    return {"note": f"byte-identical; node decode full {out['full']['ms']:.1f} ms, preview {out['prev']['ms']:.2f} ms, "
                    f"view {out['v1']['ms']:.1f} ms"}


@check("Morton / delta / byte-shuffle round trips", 2000)
def t_roundtrip(c):
    rng = np.random.default_rng(3)
    q = rng.integers(-32767, 32768, size=(200_000, 2)).astype(np.int16)
    q[:4] = [[-32767, -32767], [32767, 32767], [0, 0], [-1, 1]]
    key = S.morton_key(q[:, 0], q[:, 1])
    assert np.array_equal(S.morton_unkey(key), q)
    for sh in (1, 4):
        e = np.abs(S.morton_unkey(key >> np.uint32(2 * sh), sh).astype(np.int32) - q.astype(np.int32)).max()
        assert e <= 1 << (sh - 1), (sh, e)
    o = np.argsort(key, kind="stable")
    dd = np.diff(key[o].astype(np.int64), prepend=0).astype(np.uint32)
    back = np.cumsum(S.unshuffle_bytes(S.shuffle_bytes(dd), "u32", len(dd), 1), dtype=np.uint64).astype(np.uint32)
    assert np.array_equal(back, key[o])
    for dt, comps in (("u16", 1), ("i16", 2), ("u8", 2), ("u32", 1)):
        x = rng.integers(0, 1 << 15, size=(1001, comps)).astype(S.WIRE_DTYPES[dt])
        x = x if comps > 1 else x[:, 0]
        assert np.array_equal(S.unshuffle_bytes(S.shuffle_bytes(x), dt, 1001, comps), x), dt
    return {"note": "exact for 200k random int16 pairs + extremes; shifted keys within half a cell"}


@check("HTTP: gzip/br, ETag/304, immutable ?v=sig", 20000)
def t_http(c):
    sig = c.get("/api/stats").json()["content_sig"]
    for path in ("/api/points/preview_v2", "/api/points/full_v2", "/api/points/view_v2/1", "/api/points/preview"):
        r = c.get(f"{path}?v={sig}", headers=GZ)
        assert r.headers["cache-control"] == S.IMMUTABLE and r.headers["x-content-sig"] == sig, (path, r.headers)
        et = r.headers["etag"]
        r304 = c.get(f"{path}?v={sig}", headers={**GZ, "If-None-Match": et})
        assert r304.status_code == 304 and r304.content == b"", path
        assert c.get(path, headers=GZ).headers["cache-control"] == "no-cache"
        assert c.get(f"{path}?v=stale000", headers=GZ).headers["cache-control"] == "no-cache"
    r = c.get("/api/points/preview_v2", headers={"Accept-Encoding": "identity"})
    assert "content-encoding" not in r.headers and int(r.headers["content-length"]) == len(r.content)
    note = ""
    if S.brotli is not None:
        t0 = time.time()
        while "br" not in S.STATE.blob("full_v2").enc and time.time() - t0 < 15:
            time.sleep(0.25)
        for path in ("/api/points/preview_v2", "/api/points/full_v2"):
            r = c.get(path, headers={"Accept-Encoding": "gzip, deflate, br"})
            assert r.headers["content-encoding"] == "br", (path, r.headers.get("content-encoding"))
            D["wire"].setdefault(path.rsplit("/", 1)[1], {})["br"] = wire_bytes(r)
        note = "br served when accepted; "
    for path in ("/api/stats", "/api/bookmarks", f"/api/protein/{S.BASE.name(12345)}", "/static/app.js",
                 "/static/style.css", f"/api/ca/{S.BASE.name(12345)}"):
        r = c.get(path, headers=GZ)
        assert r.status_code == 200 and r.headers.get("content-encoding") == "gzip", (path, r.headers)
    html = c.get("/").text
    assert f'name="atlas-sig" content="{sig}"' in html and "/static/app.js?v=" in html
    assert f"/api/points/preview_v2?v={sig}" in html
    r = c.get("/static/app.js?v=abc")
    assert r.headers["cache-control"] == S.IMMUTABLE
    assert c.get("/static/app.js").headers["cache-control"] == "no-cache"
    return {"note": note + "304 on If-None-Match; JSON/static gzip via middleware; index inlines sig"}


@check("public cache headers for the CDN")
def t_edge_cache(c):
    day = "public, max-age=300, s-maxage=86400"
    for path in ("/api/protein/Q99ZW2", "/api/ca/Q99ZW2", "/api/phylo/protein/Q99ZW2",
                 "/api/phylo/neighborhood/Q99ZW2", "/api/phylo/deep/U2UMQ6"):
        r = c.get(path)
        assert r.status_code == 200 and r.headers["cache-control"] == day, (path, r.status_code, r.headers)
        assert "stale-while-revalidate" in r.headers["cloudflare-cdn-cache-control"]
        private = c.get(path, headers={"Authorization": "Basic eDp5"})
        assert "public" not in private.headers["cache-control"], path
        assert "cloudflare-cdn-cache-control" not in private.headers, path
    r = c.get("/api/phylo/deep/U2UMQ6")
    assert c.get("/api/phylo/deep/U2UMQ6", headers={"If-None-Match": r.headers["etag"]}).status_code == 304
    for path in ("/api/protein/NOTAPROTEIN", "/api/phylo/family/none", "/api/pick?x=0&y=0", "/api/stats"):
        assert c.get(path).headers["cache-control"] == "no-store", path
    index = c.get("/").headers
    assert index["cache-control"] == "no-cache" and "cloudflare-cdn-cache-control" not in index
    assert "/static/app.js?v=" in index["link"]
    return {"note": "dataset routes public for one day at the edge; errors, picks and authenticated requests are not"}


@check("ATLAS_PASSWORD optional Basic Auth")
def t_auth(c):
    assert c.get("/").status_code == 200
    challenge = 'Basic realm="AFDB-2M Protein Universe Atlas"'
    for username in (None, "atlas-reader"):
        protected = FastAPI()
        protected.mount("/", S.app)
        env = {"ATLAS_PASSWORD": "a:test-password"}
        if username is not None:
            env["ATLAS_USER"] = username
        with patch.dict("os.environ", env, clear=True):
            S.configure_private_auth(protected)
        with test_client(protected) as client:
            for path in ("/", "/api/stats", "/static/app.js?v=abc", "/api/phylo/discoveries",
                         "/api/phylo/search?q=kinase", "/api/phylo/family/1", "/api/phylo/protein/Q99ZW2",
                         "/api/phylo/neighborhood/Q99ZW2"):
                denied = client.get(path)
                assert denied.status_code == 401 and denied.headers["www-authenticate"] == challenge
                assert denied.headers["cache-control"] == "no-store"
            assert client.get("/", headers={"Authorization": "Basic !!!"}).status_code == 401
            assert client.get("/", auth=(username or "anything", "wrong")).status_code == 401
            test = client.get("/", auth=("anything", env["ATLAS_PASSWORD"]))
            assert test.status_code == (200 if username is None else 401)
            passed = client.get("/static/app.js?v=abc", auth=(username or "another-reader", env["ATLAS_PASSWORD"]))
            assert passed.status_code == 200 and "private, " in passed.headers["cache-control"]
            assert "authorization" in passed.headers["vary"].lower()
    assert c.get("/static/app.js?v=abc").headers["cache-control"] == S.IMMUTABLE
    return {"note": "HTML, API and static files protected; optional username; private cache policy"}


@check("/api/ca binary fast path (no PDB read)", 15000)
def t_ca_fast(c):
    assert S.CA is not None, "binary CA store did not open"
    rng = np.random.default_rng(int(time.time()))     # fresh ids each run -> genuinely cold first reads
    ids = rng.choice(N_EXPECTED, size=30, replace=False).tolist()
    cold, warm, wall = [], [], []
    for i in ids:
        acc = S.BASE.name(i)
        t0 = time.perf_counter()
        j = c.get(f"/api/ca/{acc}").json()
        wall.append((time.perf_counter() - t0) * 1000)
        cold.append(j["ms"])
        assert j["L"] == int(S.BASE.L[i]) == len(j["plddt"]) == len(j["ca"]) // 3 == len(j["seq"])
        assert j["coord_source"].startswith("binary:")
        assert 0 <= min(j["plddt"]) and max(j["plddt"]) <= 100
        warm.append(c.get(f"/api/ca/{acc}").json()["ms"])
    # coordinates + sequence must equal the PDB; pLDDT from conf_u8 must equal clip(pLDDT, 50, 80)
    for i in ids[:3]:
        acc = S.BASE.name(i)
        fast = c.get(f"/api/ca/{acc}").json()
        ex = c.get(f"/api/ca/{acc}?exact=1").json()
        assert ex["plddt_source"] == "pdb" and ex["L"] == fast["L"]
        assert np.abs(np.array(fast["ca"]) - np.array(ex["ca"])).max() < 2e-3
        assert fast["seq"] == ex["seq"], acc
        if fast["plddt_source"] != "pdb":
            err = np.abs(np.array(fast["plddt"]) - np.clip(np.array(ex["plddt"]), 50, 80)).max()
            assert err <= 0.11, err
        again = c.get(f"/api/ca/{acc}").json()           # PDB now cached -> exact pLDDT + title, still fast
        assert again["plddt_source"] == "pdb" and again["title"] == ex["title"]
    # selecting a protein warms the binary CA of it + its 32 neighbours in the background
    q = ids[-1] ^ 1
    nb = c.get(f"/api/protein/{q}").json()["neighbors"]
    time.sleep(1.0)
    pre = [c.get(f"/api/ca/{n['uniprot']}").json()["ms"] for n in nb]
    cold, warm, pre, wall = (np.array(x) for x in (cold, warm, pre, wall))
    assert np.median(warm) < 2.0, np.median(warm)
    assert np.median(pre) < 2.0, np.median(pre)
    assert np.median(cold) < 1000, np.median(cold)       # HDD seek bound; varies with ZFS pool contention
    D["ca_ms"] = {"cold_server_median": round(float(np.median(cold)), 2), "cold_server_max": round(float(cold.max()), 2),
                  "warm_server_median": round(float(np.median(warm)), 3),
                  "prefetched_neighbours_median": round(float(np.median(pre)), 3),
                  "cold_wall_median": round(float(np.median(wall)), 2)}
    return {"note": f"server ms: cold median {np.median(cold):.1f} (max {cold.max():.0f}), warm {np.median(warm):.2f}, "
                    f"prefetched neighbours {np.median(pre):.2f}; CA/seq == PDB"}

def main() -> int:
    sig = hashlib.sha256()
    for p in [HERE / "server.py", *sorted((HERE / "static").glob("*"))]:
        if p.is_file():
            sig.update(p.read_bytes())
    sha8 = sig.hexdigest()[:8]
    print(f"AFDB-2M atlas tests  (code sha8 {sha8})")
    t0 = time.time()
    # The index writes SQLite cache rows during startup and descriptions. Keep test writes in the workspace.
    meta_type = S.MetaIndex
    with tempfile.TemporaryDirectory(dir=HERE / "cache") as directory, patch.object(
        S, "MetaIndex", None if meta_type is None else lambda _atlas, pdb, base: meta_type(Path(directory), pdb, base),
    ), test_client(S.app) as c:
        print(f"  startup (Base + State + buffers) {time.time() - t0:.2f} s")
        for t in TESTS:
            t(c)
    n_ok = sum(r["ok"] for r in RESULTS)
    if os.environ.get("ATLAS_TEST_NO_RECEIPT") == "1":
        print(f"\n{n_ok}/{len(RESULTS)} checks passed in {time.time() - t0:.1f} s")
        return 0 if n_ok == len(RESULTS) else 1
    out = HERE / "logs" / f"atlas_test_{time.strftime('%Y%m%d')}_{sha8}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"code_sha8": sha8, "n_proteins": N_EXPECTED, "passed": n_ok, "total": len(RESULTS),
                               "elapsed_s": round(time.time() - t0, 2), "results": RESULTS,
                               "superpose": D.get("sp"), "wire": D.get("wire"), "ca_ms": D.get("ca_ms"),
                               "js_decode_ms": D.get("js_decode_ms")}, indent=1))
    print(f"\n{n_ok}/{len(RESULTS)} checks passed in {time.time() - t0:.1f} s  → {out}")
    return 0 if n_ok == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
