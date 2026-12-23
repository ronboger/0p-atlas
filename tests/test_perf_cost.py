"""On-the-fly residue features and public cache headers. Data checks skip when the AFDB-2M files are absent."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from fastapi import FastAPI, Response
from fastapi.testclient import TestClient
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import phylo_store as P  # noqa: E402
import server as S  # noqa: E402

import scripts.warm_edge_cache as WARM  # noqa: E402

PREFIX = os.environ.get("AFDB_CA_DB", P._RESIDUE_DB)
N = 2_026_453
native = pytest.mark.skipif(P._load_ca_feat() is None, reason="run `make fast_ca_feat`")
has_ca = pytest.mark.skipif(not os.path.exists(PREFIX + ".ca"), reason="AFDB-2M .ca is unavailable")
has_features = pytest.mark.skipif(
    not all(os.path.exists(PREFIX + ext) for ext in (".ca", ".feat_u8", ".rscale_f32")),
    reason="stored AFDB-2M features are unavailable")


def dom_id(accession):
    from meta_index import MetaBase
    return MetaBase(Path(PREFIX + ".meta")).lookup(accession)


@native
@has_features
def test_on_the_fly_features_equal_stored_files(monkeypatch):
    monkeypatch.delenv("ATLAS_ONTHEFLY_FEAT", raising=False)
    stored = P._ResidueStore(PREFIX, N)
    monkeypatch.setenv("ATLAS_ONTHEFLY_FEAT", "1")
    computed = P._ResidueStore(PREFIX, N)
    assert not stored.on_the_fly and computed.on_the_fly
    lengths = stored.domains["length"]
    ids = [dom_id("Q99ZW2"), dom_id("U2UMQ6"), int(lengths.argmin()), int(lengths.argmax()),
           *np.random.default_rng(55).choice(N, 40, replace=False).tolist()]
    try:
        for i in ids:
            length = int(lengths[i])
            for a, b in zip(stored.chain(i, length), computed.chain(i, length), strict=True):
                np.testing.assert_array_equal(a, b)
            codes, scale, _, _ = computed._cache[i]
            offset = int(stored.domains["offset"][i])
            assert codes.tobytes() == stored._read(stored.files[0][0], 55 * length, 55 * offset)
            assert scale.tobytes() == stored._read(stored.files[1][0], 4 * length, 4 * offset)
    finally:
        stored.close()
        computed.close()


@native
@has_ca
def test_missing_feature_files_fall_back_with_a_bounded_cache(monkeypatch, tmp_path):
    monkeypatch.delenv("ATLAS_ONTHEFLY_FEAT", raising=False)
    prefix = str(tmp_path / "db")
    for ext in (".meta", ".ca", ".aa", ".conf_u8"):
        os.symlink(PREFIX + ext, prefix + ext)
    store = P._ResidueStore(prefix, N, cache_bytes=100_000)
    try:
        assert store.on_the_fly
        for i in range(30):
            length = int(store.domains["length"][i])
            first = store.chain(i, length)
            for a, b in zip(first, store.chain(i, length), strict=True):
                np.testing.assert_array_equal(a, b)
            held = sum(a.nbytes for entry in store._cache.values() for a in entry)
            assert held == store._cache_size <= 100_000
        assert 0 < len(store._cache) < 30
    finally:
        store.close()


@native
def test_featurizer_edge_cases():
    featurize = P._load_ca_feat()

    def run(xyz):
        n = len(xyz)
        codes, scale = np.empty((n, 55), np.uint8), np.empty(n, np.float32)
        assert featurize(np.ascontiguousarray(xyz.T, dtype=np.float32).ravel(), n, codes, scale) == 0
        return codes, scale

    for n in (1, 2, 3):                                     # too short for any neighbour
        codes, scale = run(np.arange(3 * n).reshape(n, 3) * 2.2)
        assert (codes == 90).all() and (scale == 0).all()
    t = np.arange(40)
    helix = np.stack([2.3 * np.cos(1.745 * t), 2.3 * np.sin(1.745 * t), 1.5 * t], 1)
    codes, scale = run(helix)
    assert (scale[1:-1] > 0).all() and scale[0] == scale[-1] == 0
    np.testing.assert_allclose(np.linalg.norm((codes[1:-1] - 90.0) * scale[1:-1, None], axis=1), 1, atol=0.02)
    helix[20] = np.nan                                      # a missing residue breaks the chain, not the call
    codes, scale = run(helix)
    assert (scale[19:22] == 0).all() and np.isfinite(scale).all() and scale[5] > 0


def test_missing_library_reports_unavailable_features(monkeypatch):
    monkeypatch.setenv("ATLAS_ONTHEFLY_FEAT", "1")
    monkeypatch.setattr(P, "_load_ca_feat", lambda: None)
    if not os.path.exists(PREFIX + ".meta"):
        pytest.skip("AFDB-2M metadata is unavailable")
    with pytest.raises(OSError, match="make"):
        P._ResidueStore(PREFIX, N)


@pytest.fixture
def cache_client(monkeypatch):
    monkeypatch.delenv("ATLAS_PASSWORD", raising=False)
    app = FastAPI()
    app.add_middleware(S.EdgeCacheMiddleware)

    @app.get("/{path:path}")
    def any_route(path: str, status: int = 200, cc: str | None = None):
        return Response(b"{}", status_code=status, headers={"Cache-Control": cc} if cc else {})

    return TestClient(app)


@pytest.mark.parametrize("path, browser, edge", [
    ("/api/phylo/deep/U2UMQ6?limit=24", 300, 86400), ("/api/protein/Q99ZW2", 300, 86400),
    ("/api/ca/Q99ZW2", 300, 86400), ("/api/superpose/Q99ZW2/U2UMQ6", 300, 86400),
    ("/api/search?q=Cas9", 60, 86400), ("/api/phylo/search?q=kinase", 60, 86400), ("/api/stats?compact=1", 0, 86400)])
def test_public_lifetimes(cache_client, monkeypatch, path, browser, edge):
    public = cache_client.get(path).headers
    assert public["cache-control"] == f"public, max-age={browser}, s-maxage={edge}"
    assert public["cloudflare-cdn-cache-control"].startswith(f"public, max-age={edge}, stale-while-revalidate=")
    # Credentials of any kind, or a password-protected deployment, must never yield a shared response.
    for headers in ({"Authorization": "Basic eDp5"}, {"Authorization": "Bearer x"}):
        r = cache_client.get(path, headers=headers).headers
        assert r["cache-control"] == "no-store" and "cloudflare-cdn-cache-control" not in r
    monkeypatch.setenv("ATLAS_PASSWORD", "secret")
    r = cache_client.get(path).headers
    assert r["cache-control"] == "no-store" and "cloudflare-cdn-cache-control" not in r


def test_uncacheable_responses(cache_client):
    for path in ("/api/pick?x=0", "/api/stats", "/api/descriptions?ids=Q99ZW2", "/api/uniprot/Q99ZW2",
                 "/api/reload", "/api/protein/none?status=404", "/api/phylo/deep/U2UMQ6?status=503"):
        r = cache_client.get(path).headers
        assert r["cache-control"] == "no-store" and "cloudflare-cdn-cache-control" not in r, path
    immutable = f"/api/points/full_v2?cc={S.IMMUTABLE}"
    assert cache_client.get(immutable).headers["cache-control"] == S.IMMUTABLE
    private = cache_client.get(immutable, headers={"Authorization": "Basic eDp5"}).headers["cache-control"]
    assert private == S.IMMUTABLE.replace("public", "private")


def test_json_etag_revalidates():
    app = FastAPI()

    @app.get("/x")
    def x(request: S.Request):
        raw = json.dumps({"a": 1}).encode()
        return S._json_cached_response(request, raw, S.gzip.compress(raw))

    client = TestClient(app)
    first = client.get("/x")
    assert first.json() == {"a": 1}
    again = client.get("/x", headers={"If-None-Match": first.headers["etag"]})
    assert again.status_code == 304 and not again.content


def test_mapped_tables_equal_loaded_tables(monkeypatch, tmp_path):
    want = np.arange(64, dtype=np.uint32).reshape(2, 32)
    path = tmp_path / "t.u32"
    want.tofile(path)
    for flag in ("0", "1"):
        monkeypatch.setenv("ATLAS_MMAP", flag)
        got = S.load_table(path, np.uint32, (2, 32))
        assert type(got) is np.ndarray
        np.testing.assert_array_equal(got, want)


@pytest.mark.skipif(shutil.which("node") is None, reason="node is unavailable")
def test_app_js_parses():
    for name in ("app.js", "ribbon.js", "alignment.js", "inspector.js"):
        result = subprocess.run(["node", "--check", str(ROOT / "static" / name)], capture_output=True, text=True)
        assert result.returncode == 0, (name, result.stderr)


def test_index_hashes_all_static_assets_and_compresses_inspector_bundle():
    client = TestClient(S.app)
    r = client.get("/")
    assert r.status_code == 200
    html = r.text
    for asset in ("style.css", "inspector.css", "ribbon.js", "alignment.js", "inspector.js", "app.js"):
        expected = f"/static/{asset}?v={S.asset_hash(asset)}"
        assert f'"{expected}"' in html, asset
        ar = client.get(expected, headers={"Accept-Encoding": "gzip"})
        assert ar.status_code == 200, asset
        assert ar.headers.get("content-encoding") in ("gzip", "br"), (asset, ar.headers)
        assert ar.headers.get("cache-control") == S.IMMUTABLE, asset
    link = r.headers.get("link", "")
    for asset in ("style.css", "inspector.css", "app.js"):
        assert f"</static/{asset}?v={S.asset_hash(asset)}>" in link


def test_superpose_fixed_caches_by_content_sig_and_mapping(monkeypatch):
    xyz = np.array([[0., 0, 0], [1, 0, 0], [1, 1, 0], [2, 1, 0], [2, 1, 1], [2, 2, 1]])
    calls = []

    def fake_chain(acc, exact=False):
        calls.append(acc)
        return dict(uniprot=acc, ca=xyz.copy(), seq="ACDEFG", plddt=np.ones(6), title="",
                    plddt_source="pdb", coord_source="pdb", title_pending=False)

    monkeypatch.setattr(S, "load_chain", fake_chain)
    monkeypatch.setattr(S, "STATE", type("State", (), {"content_sig": "sig_cache_test"})())
    S._superpose_fixed_cache._entries.clear()
    client = TestClient(S.app)
    payload = {"target_index": [0, -1, 1, 3, -1, 5], "target_length": 6}
    r1 = client.post("/api/superpose/A/B", json=payload)
    r2 = client.post("/api/superpose/A/B", json=payload)
    assert r1.status_code == 200 and r2.status_code == 200
    assert r1.json() == r2.json()
    assert len(calls) == 2, f"expected single build (2 load_chain calls), got {len(calls)}"


def test_stats_preload_matches_the_app_request():
    html_source = (ROOT / "server.py").read_text()
    url = (ROOT / "static/app.js").read_text().split("const STATS_URL = '", 1)[1].split("'", 1)[0]
    assert f'rel="preload" href="{url}" as="fetch" crossorigin="anonymous"' in html_source


def test_forced_reload_is_local_only(monkeypatch):
    calls = []
    monkeypatch.setattr(S, "maybe_reload", lambda force=False: calls.append(force) or False)
    monkeypatch.setattr(S, "STATE", type("State", (), {"version": 1, "sources": {}})())
    assert TestClient(S.app, client=("203.0.113.9", 1)).get("/api/reload?force=true").status_code == 403
    assert not calls
    assert TestClient(S.app, client=("127.0.0.1", 1)).get("/api/reload?force=true").status_code == 200
    assert calls == [True]


def test_pdb_fallback_synthesizes_ca_pdb(monkeypatch, tmp_path):
    monkeypatch.setattr(S, "PDB_DIR", tmp_path / "missing_pdbs")
    monkeypatch.setattr(S, "load_chain", lambda acc, exact=False: {
        "uniprot": acc,
        "title": "Synthetic test protein",
        "ca": np.array([[1.0, 2.0, 3.0], [4.8, 2.0, 3.0], [8.6, 2.0, 3.0]], dtype=np.float32),
        "seq": "ACD",
        "plddt": np.array([92.5, 88.0, 74.2], dtype=np.float32),
    })
    r = TestClient(S.app).get("/api/pdb/Q99ZW2")
    assert r.status_code == 200
    assert "chemical/x-pdb" in r.headers["content-type"]
    text = r.text
    assert "ATOM      1  CA  ALA A   1" in text
    assert "ATOM      3  CA  ASP A   3" in text
    assert text.rstrip().endswith("END")


def test_edge_warmer_extracts_hashed_static_assets():
    html = """
    <meta property="og:image" content="https://atlas.0psearch.com/static/og-preview.png?v=og123">
    <link rel="icon" href="/static/favicon.png">
    <link rel="stylesheet" href="/static/style.css?v=css123">
    <script defer src="/static/app.js?v=js123"></script>
    <meta property="og:image" content="https://atlas.0psearch.com/static/og-preview.png?v=og123">
    <script src="/static/unversioned.js"></script>
    """
    assert WARM.extract_static_asset_paths(html) == [
        "/static/og-preview.png?v=og123",
        "/static/style.css?v=css123",
        "/static/app.js?v=js123",
    ]


def test_edge_warmer_parses_bookmark_accessions():
    payload = {"bookmarks": [
        {"group": "Examples", "uniprot": "Q99ZW2"},
        {"group": "Galaxy landmarks", "uniprot": "A0A5B8XTI0"},
        {"group": "Most common fold hubs", "uniprot": "Q99ZW2"},
        {"group": "Galaxy landmarks", "uniprot": "not an accession!"},
        {"group": "Examples", "uniprot": "u2umq6"},
    ]}
    assert WARM.bookmark_accessions(payload) == ["Q99ZW2", "A0A5B8XTI0", "U2UMQ6"]
    with pytest.raises(ValueError, match="bookmarks"):
        WARM.bookmark_accessions({"version": 1})


def test_edge_warmer_combines_bookmark_and_stats_landmarks():
    stats = {"continents": [
        {"landmarks": [{"uniprot": "A0A388TCA3"}, {"uniprot": "Q99ZW2"}, {"uniprot": "bad acc!"}]},
        {"landmarks": [{"uniprot": "u5q7j3"}]},
    ]}
    bookmarks = {"bookmarks": [{"group": "Examples", "uniprot": "Q99ZW2"}]}
    assert WARM.continent_landmark_accessions(stats) == ["A0A388TCA3", "Q99ZW2", "U5Q7J3"]
    assert WARM.featured_accessions(bookmarks, stats) == ["Q99ZW2", "A0A388TCA3", "U5Q7J3"]
    assert WARM.featured_accessions({"version": 1}, stats) == ["A0A388TCA3", "Q99ZW2", "U5Q7J3"]


def test_edge_warmer_point_cloud_urls_use_live_signatures():
    stats = {
        "content_sig": "content123",
        "kingdom_sig": "kingdom456",
        "roles_sig": "roles789",
        "roles_available": True,
    }
    assert WARM.point_cloud_paths(stats) == [
        "/api/points/preview_v2?v=content123",
        "/api/points/full_v2?v=content123",
        "/api/points/kingdom_v2?v=kingdom456",
        "/api/points/roles_v2?v=roles789",
    ]


def test_edge_warmer_builds_complete_url_list():
    html = '<link href="/static/style.css?v=css123"><script src="/static/app.js?v=js123"></script>'
    stats = {
        "content_sig": "content123",
        "kingdom_sig": "kingdom456",
        "roles_sig": "roles789",
        "roles_available": True,
        "continent_network_available": True,
        "continents": [{"landmarks": [{"uniprot": "A0A388TCA3"}]}],
    }
    bookmarks = {"bookmarks": [{"group": "Examples", "uniprot": "Q99ZW2"}]}
    paths = WARM.build_warm_paths(html, stats, bookmarks)
    assert paths[:3] == ["/", "/api/stats?compact=1", "/api/bookmarks"]
    assert "/static/style.css?v=css123" in paths
    assert "/static/app.js?v=js123" in paths
    assert "/api/points/full_v2?v=content123" in paths
    assert "/api/continent_network" in paths
    assert "/sitemap.xml" in paths
    for endpoint in ("protein", "phylo/protein", "phylo/deep", "phylo/neighborhood", "pdb"):
        assert f"/api/{endpoint}/Q99ZW2" in paths
        assert f"/api/{endpoint}/A0A388TCA3" in paths
    assert "/api/phylo/discoveries?kind=largest&offset=0" in paths
    assert "/api/search?q=Cas9&limit=12" in paths
    assert len(paths) == len(set(paths))


def test_uniprot_conditional_cache_headers(monkeypatch):
    monkeypatch.delenv("ATLAS_PASSWORD", raising=False)
    fake_base = type("Base", (), {"lookup": lambda self, acc: 0 if acc == "Q99ZW2" else None})()
    ok_meta = type("Meta", (), {"fetch_uniprot_entry": lambda self, i, acc, timeout_s=2.5: {
        "title": "Cas9", "gene": "cas9", "organism": "S. pyogenes", "function_note": "Endonuclease", "source": "uniprot"
    }})()
    err_meta = type("Meta", (), {"fetch_uniprot_entry": lambda self, i, acc, timeout_s=2.5: {
        "title": None, "gene": None, "organism": None, "function_note": None, "source": "unavailable"
    }})()
    monkeypatch.setattr(S, "STATE", type("State", (), {"base": fake_base, "meta": ok_meta})())
    r_ok = TestClient(S.app).get("/api/uniprot/Q99ZW2")
    assert r_ok.status_code == 200
    assert r_ok.headers["cache-control"] == "public, max-age=300, s-maxage=86400"
    monkeypatch.setattr(S, "STATE", type("State", (), {"base": fake_base, "meta": err_meta})())
    r_err = TestClient(S.app).get("/api/uniprot/Q99ZW2")
    assert r_err.status_code == 200
    assert r_err.headers["cache-control"] == "no-store"


def test_edge_warmer_pass_reporting_with_mocked_fetch():
    calls = []

    def fake_fetch(url, timeout, accept_encoding):
        calls.append((url, timeout, accept_encoding))
        path = url.removeprefix("https://edge.test")
        if path == "/api/bad":
            return WARM.FetchResult(path, 500, 17, 4.2, "-", "br")
        if path == "/api/error":
            return WARM.FetchResult(path, 0, 0, 1.2, "-", "-", error="connection failed")
        if path == "/api/miss":
            return WARM.FetchResult(path, 200, 101, 3.0, "MISS", "gzip")
        return WARM.FetchResult(path, 200, 99, 2.5, "HIT", "br")

    paths = ["/api/hit", "/api/miss", "/api/bad", "/api/error"]
    results = WARM.warm_paths("https://edge.test", paths, 2, 30, fetch=fake_fetch)
    assert [result.path for result in results] == paths
    assert set(calls) == {("https://edge.test" + path, 30, "br, gzip") for path in paths}
    assert len(calls) == len(paths)
    assert [result.status for result in results] == [200, 200, 500, 0]
    assert [result.path for result in results if WARM.result_failed(result)] == ["/api/bad", "/api/error"]
    assert WARM.cache_status_counts(results) == {"HIT": 1, "MISS": 1, "-": 2}

    report = WARM.format_pass_report(2, 2, results)
    assert report.startswith("pass 2/2\n")
    assert "path" in report and "status" in report and "size" in report
    assert "latency_ms" in report and "cf-cache-status" in report and "content-encoding" in report
    assert "/api/hit" in report and "HIT" in report and "br" in report
    assert "summary: 2/4 ok, 2 failed" in report
    assert "HIT=1" in report and "MISS=1" in report
    assert "error /api/error: connection failed" in report
