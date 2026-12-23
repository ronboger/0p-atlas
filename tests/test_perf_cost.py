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
    ("/api/search?q=Cas9", 60, 600), ("/api/phylo/search?q=kinase", 60, 600), ("/api/stats?compact=1", 0, 60)])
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
    result = subprocess.run(["node", "--check", str(ROOT / "static/app.js")], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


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
