"""Fast tests for SEO metadata, crawler routes, security headers, and privacy-safe usage counters.

These tests exercise the real server.app without entering its lifespan, so the 2,026,453-protein
production dataset is never loaded.
"""
from __future__ import annotations

import asyncio
import collections
import json
import os
import re
import socket
import sys
from pathlib import Path
from unittest.mock import patch

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))
import server as S  # noqa: E402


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


def make_client(app, **kwargs):
    reader, writer = socket.socketpair()
    with reader, writer:
        try:
            writer.send(b"\0")
        except PermissionError:
            return TestClient(app, backend_options={"loop_factory": LocalTestLoop}, **kwargs)
    return TestClient(app, **kwargs)


@pytest.fixture(autouse=True)
def clean_seo_env(monkeypatch):
    for key in ("ATLAS_PUBLIC_URL", "ATLAS_CF_ANALYTICS_TOKEN", "ATLAS_STATS_TOKEN", "ATLAS_WORKBENCH_URL"):
        monkeypatch.delenv(key, raising=False)
    S.USAGE_STATS.reset()
    yield
    S.USAGE_STATS.reset()


@pytest.fixture(scope="module")
def client():
    # Not a context manager: entering the lifespan would load the full 2M-protein dataset.
    return make_client(S.app)


def json_ld() -> dict:
    html = (HERE / "static" / "index.html").read_text(encoding="utf-8")
    match = re.search(r'<script type="application/ld\+json">\s*(.*?)\s*</script>', html, re.S)
    assert match, "JSON-LD script missing"
    return json.loads(match.group(1))


def test_normalize_public_url():
    default = S.DEFAULT_PUBLIC_URL
    assert S.normalize_public_url(None) == default
    assert S.normalize_public_url("") == default
    assert S.normalize_public_url("   ") == default
    assert S.normalize_public_url("https://atlas.example.org/") == "https://atlas.example.org"
    assert S.normalize_public_url("https://atlas.example.org:444/") == "https://atlas.example.org:444"
    assert S.normalize_public_url("http://localhost:8095/") == "http://localhost:8095"
    assert S.normalize_public_url("http://127.0.0.1:8095") == "http://127.0.0.1:8095"
    assert S.normalize_public_url("http://[::1]:8095") == "http://[::1]:8095"
    for bad in (
        "http://atlas.example.org",
        "javascript:alert(1)",
        "ftp://atlas.example.org",
        "https://user:secret@atlas.example.org",
        "https://atlas.example.org/path",
        "https://atlas.example.org/?x=1",
        "https://atlas.example.org/#fragment",
        "https://atlas.example.org:0",
        "https://atlas.example.org:65536",
        "https://bad host.example.org",
    ):
        assert S.normalize_public_url(bad) == default, bad


def test_crawler_text_renderers():
    assert S.render_robots_txt().decode() == (
        "User-agent: *\n"
        "Allow: /\n"
        "Disallow: /api/\n"
        "Disallow: /healthz\n\n"
        "Sitemap: https://atlas.0psearch.com/sitemap.xml\n"
    )
    custom = S.render_robots_txt("https://atlas.example.org/").decode()
    assert "Sitemap: https://atlas.example.org/sitemap.xml\n" in custom

    sitemap = S.render_sitemap_xml("https://atlas.example.org").decode()
    assert sitemap.startswith('<?xml version="1.0" encoding="UTF-8"?>\n')
    assert '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">' in sitemap
    assert "<loc>https://atlas.example.org/</loc>" in sitemap
    assert "<changefreq>weekly</changefreq>" in sitemap
    assert "<priority>1.0</priority>" in sitemap

    llms = S.render_llms_txt().decode()
    for needle in (
        "2,026,453 AlphaFold DB cluster representatives",
        "no learned weights and no discrete structural alphabet",
        "16 structural galaxies",
        "78,847 strict full-length structural families",
        "3D Homolog and double-affine split-domain MSAs",
        "Balanced minimum-evolution phylogenies",
        "WebGL2 3D Cα superposition viewer",
        "https://doi.org/10.5281/zenodo.25535517",
        "https://doi.org/10.64898/2026.12.03.771265",
        "https://github.com/ronboger/0p-atlas",
        "https://0psearch.com/",
        "Aggregate, cookie-free counters",
    ):
        assert needle in llms
    assert "MIT" not in llms
    assert "[0p-Atlas](https://atlas.example.org/)" in S.render_llms_txt("https://atlas.example.org").decode()


def test_static_head_metadata_json_ld_and_noscript():
    html = (HERE / "static" / "index.html").read_text(encoding="utf-8")
    for needle in (
        '<meta name="robots" content="index, follow, max-image-preview:large, max-snippet:-1">',
        '<link rel="canonical" href="https://atlas.0psearch.com/">',
        '<meta name="theme-color" content="#04060a">',
        '<meta property="og:site_name" content="0p-Atlas">',
        '<meta property="og:locale" content="en_US">',
        '<meta property="og:image:type" content="image/png">',
        '<meta property="og:image:alt" content="0p-Atlas interactive fold map of 2.03 million AlphaFold DB protein structures across 16 structural galaxies">',
        '<meta name="twitter:image:alt" content="0p-Atlas interactive fold map of 2.03 million AlphaFold DB protein structures across 16 structural galaxies">',
        '<link rel="icon" href="/favicon.ico" sizes="any">',
        '<link rel="icon" type="image/png" href="/static/favicon.png">',
        '<link rel="manifest" href="/site.webmanifest">',
        '<link rel="describedby" href="/llms.txt" type="text/plain">',
    ):
        assert needle in html

    data = json_ld()
    graph = data["@graph"]
    assert data["@context"] == "https://schema.org"
    assert [node["@type"] for node in graph] == [
        "WebSite", "WebApplication", "SoftwareSourceCode", "Dataset", "ScholarlyArticle",
    ]
    website, app, source, dataset, paper = graph
    assert website["@id"] == "https://atlas.0psearch.com/#website"
    assert website["alternateName"] == ["0p Atlas", "AFDB-2M Protein Universe Atlas", "zerop atlas"]
    assert app["@id"] == "https://atlas.0psearch.com/#app"
    assert app["applicationCategory"] == "ScienceApplication"
    assert app["applicationSubCategory"] == "Bioinformatics"
    assert app["operatingSystem"] == "Any"
    assert app["softwareVersion"] == "1.0"
    assert app["isAccessibleForFree"] is True
    assert app["offers"] == {"@type": "Offer", "price": "0", "priceCurrency": "USD"}
    assert app["isBasedOn"] == {"@id": "https://atlas.0psearch.com/#source"}
    assert app["citation"] == {"@id": "https://atlas.0psearch.com/#paper"}
    assert [a["name"] for a in app["author"]] == ["Ron S. Boger", "Jennifer A. Doudna"]
    assert len(app["featureList"]) == 5
    assert source["codeRepository"] == "https://github.com/ronboger/0p-atlas"
    assert source["programmingLanguage"] == ["Python", "JavaScript", "C", "C++"]
    assert dataset["@id"] == "https://atlas.0psearch.com/#dataset"
    assert len(dataset["description"]) >= 50
    assert dataset["url"] == "https://doi.org/10.5281/zenodo.25535517"
    assert dataset["sameAs"] == dataset["url"]
    assert paper["headline"] == "A zero-parameter biophysical model outperforms learned protein structural alignments"
    assert paper["url"] == "https://www.biorxiv.org/content/10.64898/2026.12.03.771265v1"
    assert paper["sameAs"] == "https://doi.org/10.64898/2026.12.03.771265"
    assert paper["datePublished"] == "2026-12-07"
    assert paper["publisher"] == {"@type": "Organization", "name": "bioRxiv"}

    assert "#about-btn" in html
    assert "<noscript>\n<style>" in html
    assert "overflow: auto" in html
    noscript = re.findall(r"<noscript>(.*?)</noscript>", html, re.S)[-1]
    assert 'class="noscript-fallback"' in noscript
    assert "2,026,453 AlphaFold DB cluster representatives" in noscript
    assert "78,847 strict full-length structural families" in noscript
    for url in (
        "https://doi.org/10.5281/zenodo.25535517",
        "https://doi.org/10.64898/2026.12.03.771265",
        "https://github.com/ronboger/0p-atlas",
        "https://0psearch.com/",
    ):
        assert url in noscript
    assert "MIT" not in noscript


def test_render_index_html_public_url_og_cache_bust_and_cf_injection():
    source = (HERE / "static" / "index.html").read_text(encoding="utf-8")
    token = "a" * 32
    out = S.render_index_html(
        source,
        cf_analytics_token=token,
        public_url="https://atlas.example.org/",
        og_version="abc123",
    )
    assert '<link rel="canonical" href="https://atlas.example.org/">' in out
    assert "https://atlas.0psearch.com" not in out
    assert out.count("https://atlas.example.org/static/og-preview.png?v=abc123") == 2
    beacon = (
        '<script defer src="https://static.cloudflareinsights.com/beacon.min.js" '
        f'data-cf-beacon=\'{{"token": "{token}"}}\'></script>\n</head>'
    )
    assert beacon in out

    for invalid in ("", "short", "a" * 65, "bad_token!", '"><script>alert(1)</script>'):
        rendered = S.render_index_html(
            source,
            cf_analytics_token=invalid,
            public_url="https://atlas.example.org",
            og_version="abc123",
        )
        assert "cloudflareinsights" not in rendered
        assert "beacon.min.js" not in rendered


def test_index_route_rewrites_url_cache_busts_and_supports_head(client):
    token = "c" * 32
    with patch.dict(os.environ, {
        "ATLAS_PUBLIC_URL": "https://atlas.example.org/",
        "ATLAS_CF_ANALYTICS_TOKEN": token,
        "ATLAS_WORKBENCH_URL": "https://atlas.0psearch.com/workbench",
    }):
        r = client.get("/", headers={"Accept-Encoding": "identity"})
        assert r.status_code == 200
        html = r.text
        assert '<link rel="canonical" href="https://atlas.example.org/">' in html
        assert '<meta name="atlas-workbench" content="https://atlas.0psearch.com/workbench">' in html
        og_hash = S.asset_hash("og-preview.png")
        assert html.count(f"https://atlas.example.org/static/og-preview.png?v={og_hash}") == 2
        beacon = (
            '<script defer src="https://static.cloudflareinsights.com/beacon.min.js" '
            f'data-cf-beacon=\'{{"token": "{token}"}}\'></script>'
        )
        assert beacon in html.split("</head>", 1)[0]
        head = client.head("/", headers={"Accept-Encoding": "identity"})
        assert head.status_code == 200 and head.content == b""
        assert head.headers["cache-control"] == "no-cache"
        assert head.headers["content-length"] == r.headers["content-length"]

        rgz = client.get("/", headers={"Accept-Encoding": "gzip"})
        hgz = client.head("/", headers={"Accept-Encoding": "gzip"})
        assert rgz.headers["content-encoding"] == "gzip"
        assert hgz.headers["content-encoding"] == "gzip"
        assert hgz.headers["content-length"] == rgz.headers["content-length"]
        assert hgz.content == b""

    with patch.dict(os.environ, {"ATLAS_CF_ANALYTICS_TOKEN": '"><script>alert(1)</script>'}):
        assert "cloudflareinsights" not in client.get("/", headers={"Accept-Encoding": "identity"}).text

    with patch.object(S, "optional_asset_hash", return_value=None):
        no_og = client.get("/", headers={"Accept-Encoding": "identity"})
        assert no_og.status_code == 200
        assert "og:image" not in no_og.text
        assert "twitter:image" not in no_og.text


@pytest.mark.parametrize(
    ("path", "content_type"),
    (
        ("/robots.txt", "text/plain; charset=utf-8"),
        ("/sitemap.xml", "application/xml; charset=utf-8"),
        ("/llms.txt", "text/plain; charset=utf-8"),
        ("/favicon.ico", "image/x-icon"),
        ("/apple-touch-icon.png", "image/png"),
        ("/site.webmanifest", "application/manifest+json; charset=utf-8"),
    ),
)
def test_crawler_and_root_asset_routes_get_head_etag(client, path, content_type):
    r = client.get(path, headers={"Accept-Encoding": "identity"})
    assert r.status_code == 200
    assert r.headers["content-type"] == content_type
    assert r.headers["cache-control"] == "public, max-age=86400"
    assert re.fullmatch(r'W/"[0-9a-f]{8}"', r.headers["etag"])
    assert "accept-encoding" in r.headers.get("vary", "").lower()
    assert int(r.headers["content-length"]) == len(r.content) > 0

    head = client.head(path, headers={"Accept-Encoding": "identity"})
    assert head.status_code == 200 and head.content == b""
    assert head.headers["content-type"] == content_type
    assert head.headers["cache-control"] == "public, max-age=86400"
    assert head.headers["etag"] == r.headers["etag"]
    assert head.headers["content-length"] == r.headers["content-length"]
    assert "accept-encoding" in head.headers.get("vary", "").lower()

    rgz = client.get(path, headers={"Accept-Encoding": "gzip"})
    hgz = client.head(path, headers={"Accept-Encoding": "gzip"})
    assert rgz.status_code == 200 and hgz.status_code == 200 and hgz.content == b""
    assert hgz.headers.get("content-encoding") == rgz.headers.get("content-encoding")
    assert hgz.headers["content-length"] == rgz.headers["content-length"]
    assert hgz.headers["etag"] == rgz.headers["etag"] == r.headers["etag"]

    r304 = client.get(path, headers={"Accept-Encoding": "identity", "If-None-Match": r.headers["etag"]})
    assert r304.status_code == 304 and r304.content == b""
    assert "accept-encoding" in r304.headers.get("vary", "").lower()
    strong_inm = r.headers["etag"].removeprefix("W/")
    strong = client.get(path, headers={"Accept-Encoding": "identity", "If-None-Match": strong_inm})
    assert strong.status_code == 304
    assert "accept-encoding" in strong.headers.get("vary", "").lower()


def test_healthz_get_head_and_excluded_from_usage(client):
    S.USAGE_STATS.reset()
    r = client.get("/healthz", headers={"Accept-Encoding": "identity"})
    assert r.status_code == 200 and r.json() == {"ok": True}
    assert r.headers["cache-control"] == "no-store"
    assert r.headers["x-robots-tag"] == "noindex, nofollow"
    head = client.head("/healthz", headers={"Accept-Encoding": "identity"})
    assert head.status_code == 200 and head.content == b""
    assert head.headers["content-type"] == r.headers["content-type"]
    assert head.headers["content-length"] == r.headers["content-length"]
    assert S.USAGE_STATS.snapshot()["api_requests"] == 0


def test_security_and_crawler_headers_on_public_and_private_responses(client):
    root = client.get("/", headers={"Accept-Encoding": "identity"})
    assert root.headers["x-content-type-options"] == "nosniff"
    assert root.headers["referrer-policy"] == "strict-origin-when-cross-origin"
    assert "x-robots-tag" not in root.headers

    api = client.get("/api/search", headers={"Accept-Encoding": "identity"})
    assert api.status_code == 422
    assert api.headers["x-content-type-options"] == "nosniff"
    assert api.headers["referrer-policy"] == "strict-origin-when-cross-origin"
    assert api.headers["x-robots-tag"] == "noindex, nofollow"

    usage_tok = "u" * 32
    protected = FastAPI()
    protected.mount("/", S.app)
    with patch.dict(os.environ, {"ATLAS_PASSWORD": "secret-password", "ATLAS_STATS_TOKEN": usage_tok}):
        S.configure_private_auth(protected)
        pc = make_client(protected)
        denied = pc.get("/")
        assert denied.status_code == 401
        assert denied.headers["x-robots-tag"] == "noindex, nofollow"
        denied_head = pc.head("/")
        assert denied_head.status_code == 401 and denied_head.content == b""
        authed = pc.get("/", auth=("reader", "secret-password"), headers={"Accept-Encoding": "identity"})
        assert authed.status_code == 200
        assert authed.headers["x-robots-tag"] == "noindex, nofollow"
        assert "authorization" in authed.headers["vary"].lower()
        denied_usage = pc.get("/api/usage")
        assert denied_usage.status_code == 401
        assert denied_usage.headers["referrer-policy"] == "no-referrer"
        assert denied_usage.headers["x-robots-tag"] == "noindex, nofollow"
        denied_usage_slash = pc.get("/api/usage/")
        assert denied_usage_slash.status_code == 401
        assert denied_usage_slash.headers["referrer-policy"] == "no-referrer"
        usage_hdr = pc.get(
            "/api/usage",
            auth=("reader", "secret-password"),
            headers={"X-Atlas-Stats-Token": usage_tok},
        )
        assert usage_hdr.status_code == 200
        assert usage_hdr.headers["cache-control"] == "no-store"
        assert usage_hdr.headers["referrer-policy"] == "no-referrer"
        # Query tokens are rejected even alongside Basic Auth so secrets never enter URLs/logs.
        assert pc.get(f"/api/usage?token={usage_tok}", auth=("reader", "secret-password")).status_code == 401


def test_api_usage_token_gate_and_snapshot_contract(client):
    usage_tok = "t" * 32
    for disabled in ("", "short-token", "a" * 31, "x" * 16 + " " + "y" * 16):
        with patch.dict(os.environ, {"ATLAS_STATS_TOKEN": disabled}):
            missing = client.get("/api/usage")
            assert missing.status_code == 404
            assert missing.headers["cache-control"] == "no-store"
            assert missing.headers["x-robots-tag"] == "noindex, nofollow"
            assert missing.headers["referrer-policy"] == "no-referrer"

    with patch.dict(os.environ, {"ATLAS_STATS_TOKEN": usage_tok}):
        assert client.get("/api/usage").status_code == 401
        assert client.get("/api/usage", headers={"Authorization": "Bearer wrong"}).status_code == 401
        assert client.get("/api/usage", headers={"X-Atlas-Stats-Token": "wrong"}).status_code == 401
        # Query-string tokens are rejected (even with a forged Basic header) and /api/usage/ does not redirect.
        assert client.get(f"/api/usage?token={usage_tok}").status_code == 401
        assert client.get(f"/api/usage?token={usage_tok}", headers={"Authorization": "Basic ZmFrZTpmYWtl"}).status_code == 401
        slash = client.get(f"/api/usage/?token={usage_tok}", follow_redirects=False)
        assert slash.status_code == 401
        assert slash.headers["cache-control"] == "no-store"
        assert slash.headers["referrer-policy"] == "no-referrer"
        slash_ok = client.get("/api/usage/", headers={"Authorization": f"Bearer {usage_tok}"}, follow_redirects=False)
        assert slash_ok.status_code == 200
        assert slash_ok.headers["cache-control"] == "no-store"

        bearer = client.get("/api/usage", headers={"Authorization": f"Bearer {usage_tok}", "Accept-Encoding": "identity"})
        assert bearer.status_code == 200
        assert bearer.headers["cache-control"] == "no-store"
        assert bearer.headers["x-robots-tag"] == "noindex, nofollow"
        assert bearer.headers["referrer-policy"] == "no-referrer"
        snap = bearer.json()
        by_header = client.get("/api/usage", headers={"X-Atlas-Stats-Token": usage_tok})
        assert by_header.status_code == 200
        head_id = client.head("/api/usage", headers={"Authorization": f"Bearer {usage_tok}", "Accept-Encoding": "identity"})
        assert head_id.status_code == 200 and head_id.content == b""
        assert head_id.headers["content-length"] == bearer.headers["content-length"]
        get_gz = client.get("/api/usage", headers={"Authorization": f"Bearer {usage_tok}", "Accept-Encoding": "gzip"})
        head_gz = client.head("/api/usage", headers={"Authorization": f"Bearer {usage_tok}", "Accept-Encoding": "gzip"})
        assert head_gz.status_code == 200 and head_gz.content == b""
        assert head_gz.headers.get("content-encoding") == get_gz.headers.get("content-encoding")
        assert head_gz.headers["content-length"] == get_gz.headers["content-length"]

    assert set(snap) == {
        "started_at", "uptime_s", "page_views", "api_requests", "errors_4xx", "errors_5xx",
        "in_flight", "categories", "by_hour_utc", "referrer_hosts", "cf_analytics_enabled",
    }
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", snap["started_at"])
    assert snap["cf_analytics_enabled"] is False
    assert set(snap["categories"]) == set(S.USAGE_CATEGORIES)
    for row in snap["categories"].values():
        assert set(row) == {"requests", "errors_4xx", "errors_5xx", "in_flight", "latency"}
        assert set(row["latency"]) == {"n", "p50_ms", "p95_ms", "max_ms"}

    with patch.dict(os.environ, {
        "ATLAS_STATS_TOKEN": usage_tok,
        "ATLAS_CF_ANALYTICS_TOKEN": "d" * 32,
    }):
        r_cf = client.get("/api/usage", headers={"Authorization": f"Bearer {usage_tok}"})
        assert r_cf.json()["cf_analytics_enabled"] is True

    S.USAGE_STATS.reset()
    with patch.dict(os.environ, {"ATLAS_STATS_TOKEN": usage_tok}):
        assert client.get("/api/usage", headers={"Authorization": f"Bearer {usage_tok}"}).status_code == 200
        assert client.get("/api/usage/", headers={"Authorization": f"Bearer {usage_tok}"}).status_code == 200
    assert S.USAGE_STATS.snapshot()["api_requests"] == 0


def test_page_views_get_only_head_excluded_and_referrer_hosts_sanitized(client):
    S.USAGE_STATS.reset()
    r = client.get("/", headers={
        "Accept-Encoding": "identity",
        "Referer": "https://EXAMPLE.com/some/path?query=secret#fragment",
    })
    assert r.status_code == 200
    assert client.head("/", headers={"Accept-Encoding": "identity"}).status_code == 200
    assert client.get("/", headers={"Accept-Encoding": "identity"}).status_code == 200
    snap = S.USAGE_STATS.snapshot()
    assert snap["page_views"] == 2
    assert snap["referrer_hosts"] == {"example.com": 1, "direct": 1}
    assert "secret" not in json.dumps(snap)
    assert "fragment" not in json.dumps(snap)


def test_referrer_host_length_cardinality_and_overflow():
    # Verify IP literals (including alternate IPv4 spellings) and private/reserved hosts are
    # rejected BEFORE the hostname cap fills, not merely overflowed.
    usage = S.UsageStats(max_referrers=10)
    private_refs = (
        "http://192.0.2.1/page",
        "http://127.1/page",
        "http://192.0.002.1/page",
        "https://[2001:db8::1]/page",
        "http://localhost:8095/",
        "http://intranet/portal",
        "https://lab-box.local/atlas",
        "https://app.internal/home",
        "https://gateway.test/portal",
        "https://bad.invalid/x",
    )
    for private_ref in private_refs:
        usage.record_page_view(private_ref)
    refs_pre = usage.snapshot()["referrer_hosts"]
    assert refs_pre == {"other": len(private_refs)}

    usage = S.UsageStats(max_referrers=2)
    usage.record_page_view("https://One.example/path?q=secret")
    usage.record_page_view("https://two.example/")
    usage.record_page_view("not a URL")
    usage.record_page_view("https://three.example/")
    long_host = ("a" * 100) + ".example"
    usage.record_page_view(f"https://{long_host}/x")
    refs = usage.snapshot()["referrer_hosts"]
    assert refs["one.example"] == 1
    assert refs["two.example"] == 1
    assert refs["direct"] == 1
    assert refs["other"] == 2
    assert "three.example" not in refs
    assert long_host not in refs
    assert all(len(k) <= 80 for k in refs)

    usage = S.UsageStats(max_referrers=64)
    for i in range(70):
        usage.record_page_view(f"https://host{i}.example/")
    refs = usage.snapshot()["referrer_hosts"]
    external = [k for k in refs if k not in ("direct", "other")]
    assert len(external) == 64
    assert refs["other"] == 6


def test_usage_category_mapping_is_coarse_and_exact():
    expected = {
        "/api/search": "search",
        "/api/phylo/search": "search",
        "/api/protein/Q99ZW2": "protein",
        "/api/protein/Q99ZW2/neighbors": "protein",
        "/api/protein/Q99ZW2/ego_graph": "protein",
        "/api/descriptions": "protein",
        "/api/uniprot/Q99ZW2": "protein",
        "/api/phylo/family/1": "phylo",
        "/api/phylo/protein/Q99ZW2": "phylo",
        "/api/phylo/neighborhood/Q99ZW2": "phylo",
        "/api/superpose/A/B": "superpose",
        "/api/points/full": "points",
        "/api/points/view_v2/1": "points",
        "/api/pick": "pick",
        "/api/pick_roles": "pick",
        "/api/pdb/Q99ZW2": "structure",
        "/api/ca/Q99ZW2": "structure",
        "/api/stats": "stats",
        "/api/labels": "stats",
        "/api/bookmarks": "stats",
        "/api/continents": "stats",
        "/api/continent_network": "stats",
    }
    for path, category in expected.items():
        assert S.usage_category(path) == category, path
    for path in ("/api/usage", "/healthz", "/api/reload", "/", "/robots.txt"):
        assert S.usage_category(path) is None, path


def test_usage_stats_latency_error_totals_bounded_deques_and_hours():
    usage = S.UsageStats(max_latencies=3, max_hours=2)
    for status in (200, 404, 500):
        t0 = usage.start_api("search")
        assert usage.snapshot()["in_flight"]["search"] == 1
        usage.finish_api("search", t0, status)
    snap = usage.snapshot()
    row = snap["categories"]["search"]
    assert snap["api_requests"] == 3
    assert snap["errors_4xx"] == 1 and snap["errors_5xx"] == 1
    assert row["requests"] == 3 and row["errors_4xx"] == 1 and row["errors_5xx"] == 1
    assert row["in_flight"] == 0 and snap["in_flight"]["search"] == 0
    assert row["latency"]["n"] == 3
    assert 0 <= row["latency"]["p50_ms"] <= row["latency"]["p95_ms"] <= row["latency"]["max_ms"]
    for _ in range(3):
        t0 = usage.start_api("search")
        usage.finish_api("search", t0, 200)
    assert usage.snapshot()["categories"]["search"]["latency"]["n"] == 3

    exact = S.UsageStats._summarize_latencies(collections.deque([10.0, 20.0, 30.0, 40.0], maxlen=500))
    assert exact == {"n": 4, "p50_ms": 20.0, "p95_ms": 30.0, "max_ms": 40.0}

    usage = S.UsageStats(max_hours=2)
    usage._by_hour["2026-01-01T00:00Z"] = {"page_views": 1, "api_requests": 0}
    usage._by_hour["2026-01-01T01:00Z"] = {"page_views": 0, "api_requests": 1}
    usage.record_page_view(None)
    hours = usage.snapshot()["by_hour_utc"]
    assert len(hours) <= 2
    assert all(set(row) == {"hour", "page_views", "api_requests"} for row in hours)


def test_usage_middleware_counts_real_api_categories_without_identifier_leakage(client):
    S.USAGE_STATS.reset()
    assert client.get("/api/search").status_code == 422
    assert client.get("/api/search?q=SECRETQUERY").status_code == 503
    assert client.get("/api/protein/SECRETID").status_code == 503
    snap = S.USAGE_STATS.snapshot()
    assert snap["api_requests"] == 3
    assert snap["errors_4xx"] == 1 and snap["errors_5xx"] == 2
    assert all(v == 0 for v in snap["in_flight"].values())
    search = snap["categories"]["search"]
    protein = snap["categories"]["protein"]
    assert search["requests"] == 2 and search["errors_4xx"] == 1 and search["errors_5xx"] == 1
    assert protein["requests"] == 1 and protein["errors_5xx"] == 1
    assert search["latency"]["n"] == 2 and protein["latency"]["n"] == 1
    encoded = json.dumps(snap)
    assert "SECRETQUERY" not in encoded and "SECRETID" not in encoded
    assert "q=SECRETQUERY" not in encoded
    hour = snap["by_hour_utc"][-1]
    assert hour["api_requests"] == 3


def test_usage_middleware_releases_in_flight_on_application_exception():
    usage = S.UsageStats()
    mini = FastAPI()

    @mini.get("/api/search")
    def boom():
        raise RuntimeError("synthetic failure")

    mini.add_middleware(S.UsageStatsMiddleware, stats=usage)
    mc = make_client(mini, raise_server_exceptions=False)
    assert mc.get("/api/search").status_code == 500
    snap = usage.snapshot()
    assert snap["categories"]["search"]["requests"] == 1
    assert snap["categories"]["search"]["errors_5xx"] == 1
    assert snap["categories"]["search"]["in_flight"] == 0
    assert snap["in_flight"]["search"] == 0


def test_site_webmanifest_route_content(client):
    data = client.get("/site.webmanifest").json()
    assert data["name"] == "0p-Atlas · Mapping the Universe of Folds"
    assert data["short_name"] == "0p-Atlas"
    assert data["theme_color"] == "#04060a"
    assert data["background_color"] == "#04060a"
    assert data["display"] == "standalone"
    assert {icon["src"] for icon in data["icons"]} == {"/static/favicon.png", "/static/apple-touch-icon.png"}
