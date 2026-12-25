#!/usr/bin/env python3
"""AFDB-2M Protein Universe Atlas server.

Serves all 2,026,453 AlphaFold DB cluster representatives from the 0p careflect DB:
  * packed binary point buffers for a WebGL2 renderer (preview + full),
  * exact grid-indexed nearest-point picking,
  * per-protein metadata + top-32 Stage-2 0p SW neighbours,
  * protein term search, curated landmarks, local PDB streaming,
  * pure-numpy structural superposition (TM-align-style DP + Kabsch).

Optional arrays (coords, clusters, degree, top-32, pLDDT) are auto-detected. When an array is
missing the server uses a clearly labelled fallback and keeps polling; the moment the real file
lands (complete size, mtime settled) it swaps it in and bumps `data_version` so clients reload.

Run:  python3 server.py --host 0.0.0.0 --port 8095
"""
from __future__ import annotations

import argparse
import base64
import collections
import ctypes
import datetime
import gzip
import hashlib
import hmac
import ipaddress
import json
import math
import mmap
import os
import re
import struct
import threading
import time
import zlib
from collections import OrderedDict
from concurrent.futures import Future, ThreadPoolExecutor, wait
from copy import copy
from functools import lru_cache, partial
from html import escape
from pathlib import Path
from typing import Literal
from urllib.parse import urlsplit

import numpy as np
from anyio import CapacityLimiter, to_thread
from fastapi import BackgroundTasks, Body, FastAPI, HTTPException, Query, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import StrictInt
from starlette.datastructures import Headers, MutableHeaders
from starlette.middleware.gzip import GZipMiddleware

try:
    import graph_metrics
except Exception:
    graph_metrics = None

try:
    from phylo_store import DeepResiduesUnavailable, IncomingDomainStore, PhyloStore
except Exception:
    PhyloStore = None
    IncomingDomainStore = None

try:
    from meta_index import MetaIndex, SUPERKINGDOM_NAMES
except Exception:
    MetaIndex = None
    SUPERKINGDOM_NAMES = {0: "Unknown", 1: "Bacteria", 2: "Archaea", 3: "Eukaryota", 4: "Viruses"}

try:  # optional: brotli is only advertised by browsers over HTTPS / localhost, gzip is the workhorse
    import brotli
except ImportError:  # pragma: no cover
    brotli = None

# --------------------------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------------------------
ROOT = Path(os.environ.get("AFDB_ROOT", "/data/ron/afdb_cluster_2m_0p_careflect"))
META = Path(os.environ.get("AFDB_META", str(ROOT / "db" / "afdb_cluster_2m_0p_careflect.meta")))
PLDDT = Path(os.environ.get("AFDB_PLDDT", str(ROOT / "db" / "afdb_cluster_2m_0p_careflect.plddt_stats.f32")))
ATLAS = Path(os.environ.get("AFDB_ATLAS_DIR", str(ROOT / "atlas_data")))
U32 = ATLAS / "u32_full2m_wnorm.npy"
QUANT = ATLAS / "per_query_quantiles.npz"
TOPO_RECEIPT = ATLAS / "full_2m_svd_topo_receipt.json"
COORDS = ATLAS / "coords_6f32.bin"
CLUSTERS = ATLAS / "spectral_cluster16.u8"
CONTINENTS = ATLAS / "continent_annotations.json"
DEG = ATLAS / "deg_snorm8.u32"
TOP_TIDS = ATLAS / "top32_tids.u32"
TOP_SCORES = ATLAS / "top32_scores.f32"
TOP_TM_Q = ATLAS / "top32_tm_q.f32"
TOP_LRLDDT_Q = ATLAS / "top32_lrlddt_q.f32"
TOP_K_ALN = ATLAS / "top32_k.u16"
TOP_KH_ALN = ATLAS / "top32_kh.u16"
CONF_LOG = ROOT / "build_conf_u8.log"
PDB_DIR = Path(os.environ.get("AFDB_PDB_DIR", "/data/ron/nsa_aligner/data/afdb_dalivec/pdb"))
# Binary 0PDBv4 residue arrays (same 2,026,453 proteins, same order): planar [3, L] float32 CA per protein at
# res_off*3 floats, 1 B/residue conf_u8 (ramp: clip((pLDDT-50)/30, 0, 1)*255) and 1 B/residue .aa (ARNDCQEGHILKMFPSTWYV).
CA_DB = Path(os.environ.get("AFDB_CA_DB", str(ROOT / "db" / "afdb_cluster_2m_0p_careflect")))
SHARDS_3D = Path(os.environ.get("AFDB_SHARDS_3D", str(ATLAS / "shards_3d")))
PHYLO_DIR = Path(os.environ.get("AFDB_PHYLO_DIR", "/data/ron/afdb_phylo_atlas/prod_bidir3d"))
SHARD3D_IDX = ATLAS / "shard3d_index.npz"
NETWORK_ROLES = ATLAS / "network_roles_p_u8.bin"

HERE = Path(__file__).resolve().parent
STATIC = HERE / "static"
CACHE = Path(os.environ.get("AFDB_CACHE_DIR", str(HERE / "cache")))
CACHE.mkdir(parents=True, exist_ok=True)
WIRE = CACHE / "wire"          # pre-compressed point buffers, content-addressed by raw-bytes hash
WIRE.mkdir(exist_ok=True)
GZIP_LEVEL = 6
BR_QUALITY = int(os.environ.get("AFDB_BR_QUALITY", "9"))
WIRE_FORMAT = "AFDBPTS2/morton0-v1"   # bump to invalidate every content_sig
PREVIEW_V2_N = 60000
PREVIEW_V2_HUBS = 2000
PREVIEW_V2_SHIFT = 4      # preview positions on a 4096^2 grid (<= 0.25 px at boot zoom): 345 -> 283 KB gzip
IMMUTABLE = "public, max-age=31536000, immutable"
CONTINENT_STATS = ("count", "pct", "median_L", "mean_plddt", "pct_helix", "pct_strand", "pct_coil",
                   "pct_tm_ge2", "median_top1_tm", "pct_uncharacterized")
CONTINENT_TAXONOMY = ("pct_bacteria", "pct_archaea", "pct_eukaryota", "n_human", "median_cluster_size",
                      "top_organisms", "pct_with_pfam", "pct_with_ec")

# --------------------------------------------------------------------------------------------
# SEO, crawler hygiene, and privacy-safe aggregate usage counters
# --------------------------------------------------------------------------------------------
DEFAULT_PUBLIC_URL = "https://atlas.0psearch.com"
_PUBLIC_ORIGIN_RE = re.compile(r"^https?://(?:[A-Za-z0-9.-]+|\[[0-9A-Fa-f:.]+\])(?::\d{1,5})?$")
_CF_TOKEN_RE = re.compile(r"^[A-Za-z0-9]{16,64}$")
_STATS_TOKEN_RE = re.compile(r"^[\x21-\x7e]{32,256}$")
_PUBLIC_DNS_HOST_RE = re.compile(
    r"^[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?(?:\.[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?)*\.(?:[a-z]{2,63}|xn--[a-z0-9-]{2,59})$"
)
_PRIVATE_HOST_SUFFIXES = (
    ".localhost", ".local", ".internal", ".lan", ".home", ".home.arpa",
    ".corp", ".intranet", ".localdomain", ".test", ".invalid",
)
_OG_IMAGE_META_RE = re.compile(
    r'^[ \t]*<meta\s+(?:property="og:image(?::[^"]*)?"|name="twitter:image(?::[^"]*)?")[^>]*>\r?\n?',
    re.MULTILINE,
)
_UNSET = object()
ROOT_ASSETS = {
    "favicon.ico": "image/x-icon",
    "apple-touch-icon.png": "image/png",
    "site.webmanifest": "application/manifest+json; charset=utf-8",
}


def _sha8(body: bytes) -> str:
    return hashlib.sha256(body).hexdigest()[:8]


def _is_loopback_host(host: str | None) -> bool:
    h = (host or "").strip().lower().rstrip(".")
    if h == "localhost":
        return True
    try:
        return ipaddress.ip_address(h).is_loopback
    except ValueError:
        return False


def normalize_public_url(raw: str | None) -> str:
    """Normalize a host-only public origin, accepting HTTPS or loopback HTTP."""
    val = (raw or "").strip().rstrip("/")
    if not val or not _PUBLIC_ORIGIN_RE.fullmatch(val):
        return DEFAULT_PUBLIC_URL
    try:
        parts = urlsplit(val)
        port = parts.port
    except ValueError:
        return DEFAULT_PUBLIC_URL
    if not parts.hostname or port is not None and not 1 <= port <= 65535:
        return DEFAULT_PUBLIC_URL
    if parts.scheme == "https":
        return val
    if parts.scheme == "http" and _is_loopback_host(parts.hostname):
        return val
    return DEFAULT_PUBLIC_URL


def valid_cf_analytics_token(raw: str | None) -> str:
    tok = (raw or "").strip()
    return tok if _CF_TOKEN_RE.fullmatch(tok) else ""


def valid_stats_token(raw: str | None) -> str:
    tok = (raw or "").strip()
    return tok if _STATS_TOKEN_RE.fullmatch(tok) else ""


def render_index_html(
    html: str,
    cf_analytics_token: str = "",
    public_url: str = DEFAULT_PUBLIC_URL,
    og_version: str | None | object = _UNSET,
) -> str:
    """Apply the canonical origin, cache-busted Open Graph image, and optional Cloudflare beacon."""
    base_url = normalize_public_url(public_url)
    if base_url != DEFAULT_PUBLIC_URL:
        html = html.replace(DEFAULT_PUBLIC_URL, base_url)
    og_url = f"{base_url}/static/og-preview.png"
    if og_url in html:
        version = optional_asset_hash("og-preview.png") if og_version is _UNSET else og_version
        if version:
            html = html.replace(og_url, f"{og_url}?v={version}")
        else:
            html = _OG_IMAGE_META_RE.sub("", html)
    tok = valid_cf_analytics_token(cf_analytics_token)
    if tok:
        tag = (
            '<script defer src="https://static.cloudflareinsights.com/beacon.min.js" '
            f'data-cf-beacon=\'{{"token": "{tok}"}}\'></script>\n</head>'
        )
        html = html.replace("</head>", tag, 1)
    return html


def render_robots_txt(public_url: str = DEFAULT_PUBLIC_URL) -> bytes:
    base_url = normalize_public_url(public_url)
    return (
        "User-agent: *\n"
        "Allow: /\n"
        "Disallow: /api/\n"
        "Disallow: /healthz\n\n"
        f"Sitemap: {base_url}/sitemap.xml\n"
    ).encode("utf-8")


def render_sitemap_xml(public_url: str = DEFAULT_PUBLIC_URL) -> bytes:
    base_url = normalize_public_url(public_url)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        "  <url>\n"
        f"    <loc>{base_url}/</loc>\n"
        "    <changefreq>weekly</changefreq>\n"
        "    <priority>1.0</priority>\n"
        "  </url>\n"
        "</urlset>\n"
    ).encode("utf-8")


def render_llms_txt(public_url: str = DEFAULT_PUBLIC_URL) -> bytes:
    base_url = normalize_public_url(public_url)
    return (
        "# 0p-Atlas\n\n"
        "> Interactive atlas of 2,026,453 AlphaFold DB cluster representatives (AFDB-2M), aligned "
        "all-vs-all with zero-parameter (0p) structural alignment. The alignment model uses no learned "
        "weights and no discrete structural alphabet.\n\n"
        "## What the site provides\n\n"
        "- Interactive Fold Map across 16 structural galaxies.\n"
        "- 78,847 strict full-length structural families.\n"
        "- Live 3D Homolog and double-affine split-domain MSAs.\n"
        "- Balanced minimum-evolution phylogenies.\n"
        "- WebGL2 3D Cα superposition viewer.\n\n"
        "## Resources\n\n"
        f"- [0p-Atlas]({base_url}/)\n"
        "- [Zenodo v1 dataset](https://doi.org/10.5281/zenodo.25535517)\n"
        "- [0p bioRxiv preprint](https://doi.org/10.64898/2026.12.03.771265)\n"
        "- [Source code](https://github.com/ronboger/0p-atlas)\n"
        "- [Companion 0p structure search server](https://0psearch.com/)\n\n"
        "## Privacy\n\n"
        "Aggregate, cookie-free counters monitor server health; queries and browsing history are not tracked.\n"
    ).encode("utf-8")


def load_hashed_asset(path: Path, media_type: str) -> tuple[bytes, str, str]:
    body = path.read_bytes()
    return body, media_type, _sha8(body)


def load_root_assets(static_dir: Path) -> dict[str, tuple[bytes, str, str]]:
    out = {}
    base = Path(static_dir)
    for name, media_type in ROOT_ASSETS.items():
        p = base / name
        if p.is_file():
            out[name] = load_hashed_asset(p, media_type)
    return out


ROOT_ASSET_DATA = load_root_assets(STATIC)


def _etag_matches(request: Request, etag: str) -> bool:
    inm = request.headers.get("if-none-match", "")
    if not inm:
        return False
    strong = f'"{etag}"'
    weak = f'W/{strong}'
    for part in inm.split(","):
        tok = part.strip()
        if tok == "*" or tok == strong or tok == weak:
            return True
    return False


def bytes_response(
    request: Request,
    body: bytes,
    media_type: str,
    headers: dict[str, str],
    etag: str | None = None,
) -> Response:
    out_headers = dict(headers)
    if "vary" not in {k.lower() for k in out_headers}:
        out_headers["Vary"] = "Accept-Encoding"
    if etag is not None:
        out_headers["ETag"] = f'W/"{etag}"'
        if _etag_matches(request, etag):
            return Response(status_code=304, headers=out_headers)
    out_headers["Content-Length"] = str(len(body))
    return Response(body, media_type=media_type, headers=out_headers)


class SeoHeadersMiddleware:
    """Attach baseline security and crawler-hygiene headers without buffering response bodies."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        path = scope.get("path", "")
        is_noindex = path.startswith("/api/") or path == "/healthz"

        async def send_with_headers(message):
            if message["type"] == "http.response.start":
                headers = list(message.get("headers", []))
                existing = {k.lower() for k, _ in headers}
                if b"x-content-type-options" not in existing:
                    headers.append((b"x-content-type-options", b"nosniff"))
                if b"referrer-policy" not in existing:
                    headers.append((b"referrer-policy", b"strict-origin-when-cross-origin"))
                if is_noindex and b"x-robots-tag" not in existing:
                    headers.append((b"x-robots-tag", b"noindex, nofollow"))
                message = {**message, "headers": headers}
            await send(message)

        await self.app(scope, receive, send_with_headers)


# (browser, edge, stale-while-revalidate) seconds. The data changes only on deployment, when the edge is purged.
_CACHE_DATASET = (300, 86400, 604800)
_CACHE_SHORT = (60, 86400, 604800)
_CACHE_STATS = (0, 86400, 604800)


def edge_cache_policy(path: str, query: str) -> tuple[int, int, int] | None:
    """Cache lifetimes for a public GET response, or None when it must not be stored."""
    if path == "/api/stats":
        return _CACHE_STATS if query in ("compact=1", "compact=true") else None
    if path in ("/api/search", "/api/phylo/search", "/api/labels", "/api/bookmarks", "/api/continent_network"):
        return _CACHE_SHORT
    if path.startswith(("/api/phylo/", "/api/protein/", "/api/ca/", "/api/pdb/", "/api/superpose/")):
        return _CACHE_DATASET
    return None


def cache_headers(policy: tuple[int, int, int]) -> dict[str, str]:
    """Browsers and generic proxies read Cache-Control. Cloudflare prefers its own header, which also
    permits serving stale content while it revalidates (s-maxage alone forbids that)."""
    browser, edge, stale = policy
    return {"Cache-Control": f"public, max-age={browser}, s-maxage={edge}",
            "Cloudflare-CDN-Cache-Control": f"public, max-age={edge}, stale-while-revalidate={stale}"}


class EdgeCacheMiddleware:
    """Decide which responses a shared cache may store.

    Only successful GET responses to anonymous requests on a deployment without ATLAS_PASSWORD are public.
    API responses without a policy get an explicit no-store, so no CDN default lifetime can apply to them.
    """

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        path = scope.get("path", "")
        private = bool(os.environ.get("ATLAS_PASSWORD")) or "authorization" in Headers(scope=scope)
        policy = None
        if scope.get("method") == "GET" and not private:
            policy = edge_cache_policy(path, scope.get("query_string", b"").decode("latin-1"))

        async def send_with_policy(message):
            if message["type"] == "http.response.start":
                headers = MutableHeaders(scope=message)
                current = headers.get("cache-control")
                if private:
                    if current and current.startswith("public"):
                        headers["Cache-Control"] = "private" + current.removeprefix("public")
                    if "cloudflare-cdn-cache-control" in headers:
                        del headers["cloudflare-cdn-cache-control"]
                if current is None and path.startswith("/api/"):
                    if policy is not None and message["status"] in (200, 304):
                        for key, value in cache_headers(policy).items():
                            headers[key] = value
                    else:
                        headers["Cache-Control"] = "no-store"
            await send(message)

        await self.app(scope, receive, send_with_policy)


USAGE_CATEGORIES = ("search", "protein", "phylo", "superpose", "points", "pick", "structure", "stats")


def usage_category(path: str) -> str | None:
    """Map an API route path to its coarse privacy-safe category, or None when untracked."""
    if path in ("/api/search", "/api/phylo/search"):
        return "search"
    if path.startswith("/api/protein/") or path == "/api/descriptions" or path.startswith("/api/uniprot/"):
        return "protein"
    if path.startswith("/api/phylo/"):
        return "phylo"
    if path.startswith("/api/superpose/"):
        return "superpose"
    if path.startswith("/api/points/"):
        return "points"
    if path in ("/api/pick", "/api/pick_roles"):
        return "pick"
    if path.startswith("/api/pdb/") or path.startswith("/api/ca/"):
        return "structure"
    if path in ("/api/stats", "/api/labels", "/api/bookmarks", "/api/continents", "/api/continent_network"):
        return "stats"
    return None


class UsageStats:
    """Thread-safe aggregate counters with bounded cardinality and no identifiers, queries, URLs, or IPs."""

    def __init__(self, max_latencies: int = 500, max_hours: int = 72, max_referrers: int = 64):
        self._lock = threading.Lock()
        self._max_lat = max_latencies
        self._max_hours = max_hours
        self._max_refs = max_referrers
        self._reset_unlocked()

    def _reset_unlocked(self) -> None:
        self._started_wall = time.time()
        self._started_mono = time.monotonic()
        self._page_views = 0
        self._api_requests = 0
        self._errors_4xx = 0
        self._errors_5xx = 0
        self._categories = {cat: self._new_category() for cat in USAGE_CATEGORIES}
        self._by_hour: collections.OrderedDict[str, dict[str, int]] = collections.OrderedDict()
        self._referrers: dict[str, int] = {}

    def reset(self) -> None:
        with self._lock:
            self._reset_unlocked()

    def _new_category(self) -> dict:
        return {
            "requests": 0,
            "errors_4xx": 0,
            "errors_5xx": 0,
            "in_flight": 0,
            "latencies": collections.deque(maxlen=self._max_lat),
        }

    @staticmethod
    def _hour_key() -> str:
        return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:00Z")

    def _bump_hour(self, field: str) -> None:
        hk = self._hour_key()
        row = self._by_hour.get(hk)
        if row is None:
            row = {"page_views": 0, "api_requests": 0}
            self._by_hour[hk] = row
        row[field] += 1
        while len(self._by_hour) > self._max_hours:
            self._by_hour.popitem(last=False)

    @staticmethod
    def _referrer_host(referer: str | None) -> str:
        if not referer:
            return "direct"
        try:
            parts = urlsplit(referer)
        except (TypeError, ValueError):
            return "direct"
        if parts.scheme not in ("http", "https") or not parts.hostname:
            return "direct"
        host = parts.hostname.strip().lower().rstrip(".")
        if not host:
            return "direct"
        ip_candidate = host.split("%", 1)[0]
        try:
            ipaddress.ip_address(ip_candidate)
            return "other"
        except ValueError:
            pass
        if (
            "." not in host
            or len(host) > 80
            or host.endswith(_PRIVATE_HOST_SUFFIXES)
            or not _PUBLIC_DNS_HOST_RE.fullmatch(host)
        ):
            return "other"
        return host

    def record_page_view(self, referer: str | None) -> None:
        host = self._referrer_host(referer)
        with self._lock:
            self._page_views += 1
            self._bump_hour("page_views")
            n_hosts = sum(1 for k in self._referrers if k not in ("direct", "other"))
            if host in ("direct", "other") or host in self._referrers or n_hosts < self._max_refs:
                self._referrers[host] = self._referrers.get(host, 0) + 1
            else:
                self._referrers["other"] = self._referrers.get("other", 0) + 1

    def start_api(self, category: str) -> float:
        with self._lock:
            self._categories[category]["in_flight"] += 1
        return time.monotonic()

    def finish_api(self, category: str, t0: float, status: int | None) -> None:
        dt_ms = round((time.monotonic() - t0) * 1000.0, 1)
        code = int(status or 500)
        with self._lock:
            row = self._categories[category]
            row["in_flight"] = max(0, row["in_flight"] - 1)
            row["requests"] += 1
            row["latencies"].append(dt_ms)
            self._api_requests += 1
            self._bump_hour("api_requests")
            if 400 <= code < 500:
                row["errors_4xx"] += 1
                self._errors_4xx += 1
            elif code >= 500:
                row["errors_5xx"] += 1
                self._errors_5xx += 1

    @staticmethod
    def _summarize_latencies(vals: collections.deque[float]) -> dict:
        if not vals:
            return {"n": 0, "p50_ms": None, "p95_ms": None, "max_ms": None}
        s = sorted(vals)
        n = len(s)
        return {
            "n": n,
            "p50_ms": s[int(0.50 * (n - 1))],
            "p95_ms": s[int(0.95 * (n - 1))],
            "max_ms": s[-1],
        }

    def snapshot(self) -> dict:
        with self._lock:
            categories = {}
            for cat in USAGE_CATEGORIES:
                row = self._categories[cat]
                categories[cat] = {
                    "requests": row["requests"],
                    "errors_4xx": row["errors_4xx"],
                    "errors_5xx": row["errors_5xx"],
                    "in_flight": row["in_flight"],
                    "latency": self._summarize_latencies(row["latencies"]),
                }
            refs = sorted(self._referrers.items(), key=lambda kv: (-kv[1], kv[0]))
            return {
                "started_at": datetime.datetime.fromtimestamp(
                    self._started_wall, tz=datetime.timezone.utc
                ).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "uptime_s": round(time.monotonic() - self._started_mono, 1),
                "page_views": self._page_views,
                "api_requests": self._api_requests,
                "errors_4xx": self._errors_4xx,
                "errors_5xx": self._errors_5xx,
                "in_flight": {cat: self._categories[cat]["in_flight"] for cat in USAGE_CATEGORIES},
                "categories": categories,
                "by_hour_utc": [{"hour": h, **counts} for h, counts in self._by_hour.items()],
                "referrer_hosts": dict(refs),
            }


class UsageStatsMiddleware:
    """Pure-ASGI observer; it never inspects bodies, query strings, identifiers, cookies, or client IPs."""

    def __init__(self, app, stats: UsageStats):
        self.app = app
        self.stats = stats

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        path = scope.get("path", "")
        method = scope.get("method", "")
        category = usage_category(path)
        track_page = path == "/" and method == "GET"
        if category is None and not track_page:
            await self.app(scope, receive, send)
            return

        t0 = self.stats.start_api(category) if category is not None else 0.0
        status = None

        async def send_capture(message):
            nonlocal status
            if message["type"] == "http.response.start":
                status = int(message.get("status", 500))
            await send(message)

        try:
            await self.app(scope, receive, send_capture)
        finally:
            if category is not None:
                self.stats.finish_api(category, t0, status)
            if track_page and status is not None and 200 <= status < 400:
                headers = Headers(scope=scope)
                self.stats.record_page_view(headers.get("referer"))

K_TOP = 32
GRID = 256
ROLES_GRID = 64
COORD_LIM = 1.25          # all projections live in [-1.25, 1.25]
SETTLE_S = 15.0           # a newly landed file must be unmodified this long before we trust it
POLL_S = 20.0

# view index -> (x column, y column) in coords_6f32.bin = [u2, u3, u4, u5, sphere_pc1, sphere_pc2]
VIEWS = [
    {"id": 0, "key": "sphere", "name": "Continent Sphere", "cols": (4, 5)},
    {"id": 1, "key": "u23", "name": "Spectral u2-u3", "cols": (0, 1)},
    {"id": 2, "key": "u45", "name": "Spectral u4-u5", "cols": (2, 3)},
]

# Well-known Cas13 accessions (LbuCas13a, LshCas13a, LwaCas13a, PbuCas13b, RfxCas13d/CasRx, ...).
# Bookmarked only if present in this DB.
CAS13_CANDIDATES = {
    "C7NBY4": "LbuCas13a (Leptotrichia buccalis)",
    "P0DOC6": "LshCas13a (Leptotrichia shahii)",
    "U2PSH1": "LwaCas13a (Leptotrichia wadei)",
    "A0A1C7NBY4": "Cas13a homolog",
    "A0A2K8WZB6": "Cas13b homolog",
    "A0A1I3RA49": "Cas13b homolog",
    "A0A6M3QIB2": "RfxCas13d homolog",
}
ICONIC_PROTEINS = {
    "Q99ZW2": "CRISPR-associated endonuclease Cas9 (SpCas9)",
    **CAS13_CANDIDATES,
    "P69905": "Hemoglobin subunit alpha",
    "P68871": "Hemoglobin subunit beta",
    "P01308": "Insulin",
    "P02768": "Serum albumin",
    "P61626": "Lysozyme C",
}


def log(msg: str) -> None:
    print(f"[atlas {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _max_neighbors_browse() -> int:
    value = os.environ.get("ATLAS_MAX_NEIGHBORS_BROWSE", "100")
    try:
        return max(K_TOP, int(value))
    except ValueError:
        log(f"Warning: invalid ATLAS_MAX_NEIGHBORS_BROWSE={value!r}; using 100")
        return 100


MAX_NEIGHBORS_BROWSE = _max_neighbors_browse()


def file_ready(path: Path, nbytes: int) -> bool:
    """True if `path` has exactly `nbytes` and has not been modified for SETTLE_S seconds."""
    try:
        st = path.stat()
    except OSError:
        return False
    return st.st_size == nbytes and (time.time() - st.st_mtime) >= SETTLE_S


def load_table(path: Path, dtype, shape: tuple[int, ...]) -> np.ndarray:
    """Read a large table into RAM, or map it with ATLAS_MMAP=1.

    Mapped pages live in the page cache, so the kernel can evict them on small hosts. Keep the default
    on spinning disks, where a cold random row can cost 100 ms or more.
    """
    if os.environ.get("ATLAS_MMAP") != "1":
        return np.fromfile(path, dtype=dtype).reshape(shape)
    table = np.memmap(path, dtype=dtype, mode="r", shape=shape)
    if hasattr(mmap, "MADV_RANDOM"):
        table._mmap.madvise(mmap.MADV_RANDOM)       # rows are 128 bytes: skip readahead
    return np.asarray(table)


def file_sig(path: Path) -> str:
    st = path.stat()
    return f"{st.st_size}-{int(st.st_mtime)}"


def continent_sig() -> str | None:
    try:
        st = CONTINENTS.stat()
    except OSError:
        return None
    return f"{st.st_ino}-{st.st_size}-{st.st_mtime_ns}"


# --------------------------------------------------------------------------------------------
# Static (never changes while running): meta, names, quantiles, spectral basis
# --------------------------------------------------------------------------------------------
class Base:
    def __init__(self) -> None:
        t0 = time.time()
        mm = np.memmap(META, dtype=np.uint8, mode="r")
        hdr = bytes(mm[:64])
        (magic, n, n_align, dim, tier0_dim, total_res, max_L, hash_cap, names_bytes) = struct.unpack_from(
            "<8sIIIIQIIQ", hdr, 0)
        if magic[:6] != b"0PDBv4":
            raise RuntimeError(f"bad meta magic {magic!r}")
        self.N = int(n)
        self.header = dict(magic=magic.rstrip(b"\0").decode(), n_doms=int(n), n_alignable=int(n_align), dim=int(dim),
                           tier0_dim=int(tier0_dim), total_res=int(total_res), max_L=int(max_L),
                           hash_cap=int(hash_cap), names_bytes=int(names_bytes))
        dom_dt = np.dtype([("res_off", "<u8"), ("name_off", "<u4"), ("name_len", "<u2"), ("L", "<u2"),
                           ("flags", "<u4"), ("pad0", "<u4"), ("pad1", "<u4"), ("pad2", "<u4")])
        doms = np.frombuffer(mm, dtype=dom_dt, count=self.N, offset=64)
        self.L = doms["L"].astype(np.uint16)
        names_off = 64 + self.N * 32 + int(hash_cap) * 8
        blob = np.asarray(mm[names_off:names_off + int(names_bytes)])
        name_off = doms["name_off"].astype(np.int64)
        name_len = doms["name_len"].astype(np.int64)
        W = int(name_len.max())
        self.name_width = W
        # Vectorised gather of every name into a fixed-width (N, W) byte matrix -> 'S{W}' view.
        cols = np.arange(W, dtype=np.int64)
        idx = name_off[:, None] + cols[None, :]
        valid = cols[None, :] < name_len[:, None]
        idx = np.where(valid, np.minimum(idx, len(blob) - 1), 0)
        mat = np.where(valid, blob[idx], 0).astype(np.uint8)
        self.names = np.ascontiguousarray(mat).view(f"S{W}").reshape(self.N)
        del mat, idx, valid
        # Sorted prefix index (cached on disk keyed by meta signature).
        sig = hashlib.sha1(f"{META}:{file_sig(META)}".encode()).hexdigest()[:12]
        order_path = CACHE / f"name_order_{sig}.u32"
        if order_path.exists() and order_path.stat().st_size == self.N * 4:
            self.name_order = np.fromfile(order_path, dtype=np.uint32)
        else:
            self.name_order = np.argsort(self.names, kind="stable").astype(np.uint32)
            self.name_order.tofile(order_path)
        self.names_sorted = self.names[self.name_order]
        # Per-query SW quantiles (uncompressed npz -> fast).
        q = np.load(QUANT)
        self.q = {k: np.asarray(q[k]) for k in q.files}
        for k, v in self.q.items():
            if len(v) != self.N:
                raise RuntimeError(f"quantile {k} has length {len(v)} != {self.N}")
        self.u32 = np.load(U32, mmap_mode="r")
        self.topo = json.loads(TOPO_RECEIPT.read_text()) if TOPO_RECEIPT.exists() else {}
        self.load_s = time.time() - t0
        log(f"base: N={self.N:,} names W={W} in {self.load_s:.2f}s")

    def name(self, i: int) -> str:
        return self.names[i].decode()

    def lookup(self, acc: str) -> int | None:
        key = acc.strip().upper().encode()
        pos = int(np.searchsorted(self.names_sorted, key))
        if pos < self.N and self.names_sorted[pos] == key:
            return int(self.name_order[pos])
        return None

    def prefix(self, pre: str, limit: int) -> np.ndarray:
        key = pre.strip().upper().encode()
        if not key:
            return np.zeros(0, dtype=np.int64)
        lo = int(np.searchsorted(self.names_sorted, key, side="left"))
        hi = int(np.searchsorted(self.names_sorted, key + b"\xff", side="left"))
        return self.name_order[lo:min(hi, lo + limit)].astype(np.int64)

    def resolve(self, query: str) -> int:
        s = query.strip()
        if s.isdigit():
            i = int(s)
            if 0 <= i < self.N:
                return i
        i = self.lookup(s)
        if i is None:
            # tolerate AF-<acc>-F1 style ids
            s2 = s.upper()
            if s2.startswith("AF-"):
                s2 = s2[3:].split("-")[0]
                i = self.lookup(s2)
        if i is None:
            raise HTTPException(404, f"protein '{query}' not found among {self.N:,} representatives")
        return i


# --------------------------------------------------------------------------------------------
# Fallbacks (exact replicas of bt analyses/atlas_export/export_top32_atlas.py where possible)
# --------------------------------------------------------------------------------------------
def unit16(base: Base) -> np.ndarray:
    X = np.array(base.u32[:, :16], dtype=np.float32, copy=True)  # memmap view is read-only
    X /= np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-8)
    return X


def fallback_clusters_coords(base: Base) -> tuple[np.ndarray, np.ndarray]:
    """Same seeds / steps as the bt export job, so fallback ~= the file that will land."""
    sig = hashlib.sha1(f"{U32}:{file_sig(U32)}:v1".encode()).hexdigest()[:12]
    cpath, lpath = CACHE / f"coords_fallback_{sig}.f32", CACHE / f"cluster16_fallback_{sig}.u8"
    N = base.N
    if cpath.exists() and lpath.exists() and cpath.stat().st_size == N * 24 and lpath.stat().st_size == N:
        return np.fromfile(cpath, dtype=np.float32).reshape(N, 6), np.fromfile(lpath, dtype=np.uint8)
    from scipy.cluster.vq import kmeans2
    t0 = time.time()
    log("fallback: computing k=16 spectral continents + 3 projections from u32 (one-time, cached)")
    U = np.asarray(base.u32, dtype=np.float32)
    X16 = unit16(base)
    rng = np.random.default_rng(42)
    sub = rng.choice(N, size=min(200000, N), replace=False)
    cent, _ = kmeans2(X16[sub], 16, minit="points", iter=30, seed=42)
    cent /= np.maximum(np.linalg.norm(cent, axis=1, keepdims=True), 1e-8)
    labels = np.empty(N, dtype=np.uint8)
    for i0 in range(0, N, 200000):
        labels[i0:i0 + 200000] = np.argmax(X16[i0:i0 + 200000] @ cent.T, axis=1).astype(np.uint8)

    def signed_log_norm(v):
        s = np.sign(v) * np.log1p(np.abs(v) / (np.std(v) * 0.25 + 1e-9))
        p995 = np.quantile(np.abs(s), 0.995) + 1e-9
        return np.clip(s / p995, -COORD_LIM, COORD_LIM).astype(np.float32)

    Xs = X16[sub]
    _, _, Vt = np.linalg.svd(Xs - Xs.mean(0, keepdims=True), full_matrices=False)
    pc2 = (X16 @ Vt[:2].T).astype(np.float32)
    pc2 /= (np.quantile(np.abs(pc2), 0.995, axis=0, keepdims=True) + 1e-9)
    pc2 = np.clip(pc2, -COORD_LIM, COORD_LIM)
    coords = np.stack([signed_log_norm(U[:, 1]), signed_log_norm(U[:, 2]), signed_log_norm(U[:, 3]),
                       signed_log_norm(U[:, 4]), pc2[:, 0], pc2[:, 1]], axis=1).astype(np.float32)
    coords.tofile(cpath)
    labels.tofile(lpath)
    log(f"fallback: coords + clusters in {time.time() - t0:.1f}s -> {cpath.name}")
    return coords, labels


def fallback_degree(base: Base) -> np.ndarray:
    """Estimate #neighbours with S_norm = SW/sqrt(Lq*Lt) >= 8 inside top-500 from the per-row SW
    quantiles at ranks 1/10/100/1k/10k/100k, assuming L_t ~ L_q (threshold 8*L_q) and
    log-rank-linear interpolation between quantile knots. Capped at 500 like the exact export."""
    L = base.L.astype(np.float64)
    T = 8.0 * L
    ranks = np.log10(np.array([1, 10, 100, 1000, 10000, 100000], dtype=np.float64))
    S = np.stack([base.q[k].astype(np.float64) for k in ("q_max", "q_r10", "q_r100", "q_r1000", "q_r10k", "q_min")], 1)
    lr = np.zeros(base.N)
    for a in range(5):
        s0, s1 = S[:, a], S[:, a + 1]
        inside = (s0 >= T) & (s1 < T)
        frac = np.where(inside, (s0 - T) / np.maximum(s0 - s1, 1e-9), 0.0)
        lr = np.where(inside, ranks[a] + frac * (ranks[a + 1] - ranks[a]), lr)
    lr = np.where(S[:, -1] >= T, ranks[-1], lr)
    deg = np.where(S[:, 0] >= T, np.floor(10 ** lr), 0.0)
    return np.minimum(deg, 500).astype(np.uint32)


# --------------------------------------------------------------------------------------------
# Wire format v2: Morton-ordered, delta/byte-shuffled sections that gzip 3-4x better than raw
# --------------------------------------------------------------------------------------------
def quantize(coords: np.ndarray) -> np.ndarray:
    """float coords in [-COORD_LIM, COORD_LIM] -> int16 (the exact formula of the v1 buffers)."""
    return np.clip(np.rint(coords / COORD_LIM * 32767.0), -32767, 32767).astype(np.int16)


def _part1by1(v: np.ndarray) -> np.ndarray:
    x = v.astype(np.uint32) & np.uint32(0xFFFF)
    x = (x | (x << 8)) & np.uint32(0x00FF00FF)
    x = (x | (x << 4)) & np.uint32(0x0F0F0F0F)
    x = (x | (x << 2)) & np.uint32(0x33333333)
    x = (x | (x << 1)) & np.uint32(0x55555555)
    return x


def _compact1by1(x: np.ndarray) -> np.ndarray:
    x = x.astype(np.uint32) & np.uint32(0x55555555)
    x = (x | (x >> 1)) & np.uint32(0x33333333)
    x = (x | (x >> 2)) & np.uint32(0x0F0F0F0F)
    x = (x | (x >> 4)) & np.uint32(0x00FF00FF)
    x = (x | (x >> 8)) & np.uint32(0x0000FFFF)
    return x


def morton_key(qx: np.ndarray, qy: np.ndarray) -> np.ndarray:
    """2-D Z-order key of int16 coords (offset to uint16): x on even bits, y on odd bits."""
    return _part1by1(qx.astype(np.int32) + 32768) | (_part1by1(qy.astype(np.int32) + 32768) << np.uint32(1))


def morton_unkey(key: np.ndarray, shift: int = 0) -> np.ndarray:
    """Inverse of morton_key; with `shift` s the key was coarsened by >> 2s and decodes to cell centres."""
    k = key.astype(np.uint32)
    half = (1 << (shift - 1)) if shift else 0
    x = (_compact1by1(k).astype(np.int32) << shift) - 32768 + half
    y = (_compact1by1(k >> np.uint32(1)).astype(np.int32) << shift) - 32768 + half
    return np.stack([x, y], axis=1).astype(np.int16)


def shuffle_bytes(a: np.ndarray) -> bytes:
    """[n, ...] array -> byte planes (all byte-0s, all byte-1s, ...) for each trailing component."""
    a = np.ascontiguousarray(a)
    n = a.shape[0]
    comps = int(np.prod(a.shape[1:])) if a.ndim > 1 else 1
    v = a.reshape(n, comps).view(np.uint8).reshape(n, comps, a.dtype.itemsize)
    return np.ascontiguousarray(v.transpose(1, 2, 0)).tobytes()   # comp-major, then byte plane


WIRE_DTYPES = {"i16": np.int16, "u16": np.uint16, "u8": np.uint8, "u32": np.uint32}


def unshuffle_bytes(b: bytes | memoryview, dtype, n: int, comps: int) -> np.ndarray:
    dtype = WIRE_DTYPES.get(dtype, dtype)
    it = np.dtype(dtype).itemsize
    v = np.frombuffer(b, dtype=np.uint8, count=n * comps * it).reshape(comps, it, n)
    out = np.ascontiguousarray(v.transpose(2, 0, 1)).view(dtype).reshape(n, comps)
    return out if comps > 1 else out.reshape(n)


def container(magic: bytes, meta: dict, sections: list[tuple[str, bytes, dict]]) -> bytes:
    """magic(8) | u32 header_len | JSON header | 8-byte-aligned sections (offsets in header)."""
    meta = dict(meta, sections={})
    for _ in range(2):        # two-pass: header length depends on the offsets it contains
        off = (12 + len(json.dumps(meta).encode()) + 7) // 8 * 8
        for name, b, info in sections:
            meta["sections"][name] = dict(info, offset=off, bytes=len(b))
            off += (len(b) + 7) // 8 * 8
    hdr = json.dumps(meta).encode()
    head = magic + struct.pack("<I", len(hdr)) + hdr
    parts = [head, b"\0" * ((8 - len(head) % 8) % 8)]
    for _, b, _ in sections:
        parts += [b, b"\0" * ((8 - len(b) % 8) % 8)]
    first = next(iter(meta["sections"].values()))
    assert first["offset"] == len(parts[0]) + len(parts[1]), "header offset mismatch"
    return b"".join(parts)


def read_container(buf: bytes) -> tuple[dict, dict]:
    (hlen,) = struct.unpack_from("<I", buf, 8)
    hdr = json.loads(buf[12:12 + hlen])
    mv = memoryview(buf)
    return hdr, {k: mv[s["offset"]:s["offset"] + s["bytes"]] for k, s in hdr["sections"].items()}


def decode_points_v2(buf: bytes) -> tuple[dict, dict]:
    """Reference decoder for AFDBPTS2 buffers (static/app.js implements the same transforms)."""
    assert buf[:8] == b"AFDBPTS2", buf[:8]
    hdr, raw = read_container(buf)
    n = hdr["n"]
    out = {}
    for k, s in hdr["sections"].items():
        enc = s["enc"]
        if enc == "morton_delta_u32_shuffle4":
            d = unshuffle_bytes(raw[k], np.uint32, n, 1)
            key = np.cumsum(d, dtype=np.uint64).astype(np.uint32)  # wraps mod 2^32 exactly like JS >>> 0
            out[k] = morton_unkey(key, s.get("pos_shift", 0))
        elif enc == "shuffle":
            out[k] = unshuffle_bytes(raw[k], s["dtype"], n, s["comps"])
        else:
            raise ValueError(f"unknown section encoding {enc}")
    return hdr, out


def parse_accept_encoding(h: str | None) -> set[str]:
    ok = set()
    for part in (h or "").split(","):
        bits = [b.strip() for b in part.split(";")]
        if not bits[0]:
            continue
        q = 1.0
        for b in bits[1:]:
            if b.startswith("q="):
                try:
                    q = float(b[2:])
                except ValueError:
                    q = 0.0
        if q > 0:
            ok.add(bits[0].lower())
    return ok


class _CachedJsonResponse:
    """LRU of paired identity and gzip bodies with one producer per key."""

    def __init__(self, max_bytes: int = 64 << 20) -> None:
        self.max_bytes = max_bytes
        self._bytes = 0
        self._entries: OrderedDict[tuple, tuple[bytes, bytes]] = OrderedDict()
        self._pending: dict[tuple, Future] = {}
        self._lock = threading.Lock()

    def get(self, key: tuple) -> tuple[bytes, bytes] | None:
        with self._lock:
            if key in self._entries:
                self._entries.move_to_end(key)
                return self._entries[key]
        return None

    def get_or_build(self, key: tuple, build, sem: threading.Semaphore | None = None) -> tuple[bytes, bytes]:
        with self._lock:
            if key in self._entries:
                self._entries.move_to_end(key)
                return self._entries[key]
            pending = self._pending.get(key)
            owner = pending is None
            if owner:
                pending = self._pending[key] = Future()
        if not owner:
            return pending.result()

        try:
            if sem is not None:
                with sem:
                    payload = build()
            else:
                payload = build()
            raw = json.dumps(payload, separators=(",", ":"), allow_nan=False).encode("utf-8")
            bodies = raw, gzip.compress(raw, compresslevel=5)
            size = sum(map(len, bodies))
            if size <= self.max_bytes:
                with self._lock:
                    while self._bytes + size > self.max_bytes:
                        _, old = self._entries.popitem(last=False)
                        self._bytes -= sum(map(len, old))
                    self._entries[key] = bodies
                    self._bytes += size
            pending.set_result(bodies)
            return bodies
        except BaseException as e:
            pending.set_exception(e)
            raise
        finally:
            with self._lock:
                del self._pending[key]


class _CachedExportResponse:
    """Byte-bounded LRU of binary export payloads with single-producer request coalescing."""

    def __init__(self, max_bytes: int = 32 << 20) -> None:
        self.max_bytes = max_bytes
        self._bytes = 0
        self._entries: OrderedDict[tuple, tuple[str, bytes, str]] = OrderedDict()
        self._pending: dict[tuple, Future] = {}
        self._lock = threading.Lock()

    def get(self, key: tuple) -> tuple[str, bytes, str] | None:
        with self._lock:
            if key in self._entries:
                self._entries.move_to_end(key)
                return self._entries[key]
        return None

    def get_or_build(self, key: tuple, build, sem: threading.Semaphore | None = None) -> tuple[str, bytes, str]:
        with self._lock:
            if key in self._entries:
                self._entries.move_to_end(key)
                return self._entries[key]
            pending = self._pending.get(key)
            owner = pending is None
            if owner:
                pending = self._pending[key] = Future()
        if not owner:
            return pending.result()
        try:
            if sem is None:
                filename, payload = build()
            else:
                with sem:
                    filename, payload = build()
            etag = f'"{hashlib.sha256(payload).hexdigest()[:16]}"'
            entry = (filename, payload, etag)
            size = len(payload)
            if size <= self.max_bytes:
                with self._lock:
                    while self._bytes + size > self.max_bytes and self._entries:
                        _, old = self._entries.popitem(last=False)
                        self._bytes -= len(old[1])
                    self._entries[key] = entry
                    self._bytes += size
            pending.set_result(entry)
            return entry
        except BaseException as e:
            pending.set_exception(e)
            raise
        finally:
            with self._lock:
                del self._pending[key]


_json_cache = _CachedJsonResponse()
_export_cache = _CachedExportResponse(max_bytes=32 << 20)
_superpose_cache = _CachedJsonResponse(max_bytes=32 << 20)
_superpose_fixed_cache = _CachedJsonResponse(max_bytes=16 << 20)


def _json_cached_response(request: Request, raw_bytes: bytes, gz_bytes: bytes, *, allow_304: bool = True) -> Response:
    accepts_gzip = "gzip" in parse_accept_encoding(request.headers.get("accept-encoding"))
    etag = hashlib.sha1(raw_bytes).hexdigest()[:16]
    headers = {"Vary": "Accept-Encoding", "ETag": f'W/"{etag}"'}
    if allow_304 and _etag_matches(request, etag):
        return Response(status_code=304, headers=headers)
    headers["Content-Encoding"] = "gzip" if accepts_gzip else "identity"
    return Response(content=gz_bytes if accepts_gzip else raw_bytes, media_type="application/json", headers=headers)


class Blob:
    """Immutable response body + gzip/br variants, cached on disk by raw-bytes hash (restart = file read)."""
    EXT = {"gzip": "gz", "br": "br"}

    def __init__(self, name: str, raw: bytes) -> None:
        self.name = name
        self.raw = raw
        self.hash = hashlib.sha1(raw).hexdigest()[:16]
        self.enc: dict[str, bytes] = {}
        self.lock = threading.Lock()
        self.ms: dict[str, float] = {}

    def path(self, enc: str) -> Path:
        return WIRE / f"{self.name}_{self.hash}.{self.EXT[enc]}"

    def etag(self, enc: str | None) -> str:
        return f'"{self.hash}.{enc or "id"}"'

    def ensure(self, enc: str) -> bytes | None:
        if enc in self.enc:
            return self.enc[enc]
        if enc == "br" and brotli is None:
            return None
        with self.lock:
            if enc in self.enc:
                return self.enc[enc]
            t0 = time.time()
            p = self.path(enc)
            b = None
            if p.exists():
                b = p.read_bytes()
                if len(b) < 4 or (enc == "gzip" and b[:2] != b"\x1f\x8b"):
                    b = None
            src = "disk"
            if b is None:
                src = "computed"
                if enc == "gzip":
                    # Skip dictionary matching on the legacy preview's first request.
                    strategy = zlib.Z_HUFFMAN_ONLY if self.name == "preview" else zlib.Z_DEFAULT_STRATEGY
                    co = zlib.compressobj(GZIP_LEVEL, zlib.DEFLATED, 31, strategy=strategy)
                    b = co.compress(self.raw) + co.flush()
                else:
                    b = brotli.compress(self.raw, quality=BR_QUALITY, lgwin=24)
                tmp = p.with_suffix(p.suffix + f".tmp{os.getpid()}")
                tmp.write_bytes(b)
                os.replace(tmp, p)
                for old in WIRE.glob(f"{self.name}_{'?' * 16}.{self.EXT[enc]}"):   # drop superseded versions
                    if old != p:
                        old.unlink(missing_ok=True)
            self.enc[enc] = b
            self.ms[enc] = round((time.time() - t0) * 1000, 1)
            if src == "computed":
                log(f"wire: {self.name} {enc} {len(self.raw):,} -> {len(b):,} B in {self.ms[enc]:.0f} ms")
            return b

    def sizes(self) -> dict:
        return {"raw": len(self.raw), **{k: len(v) for k, v in self.enc.items()}}


# --------------------------------------------------------------------------------------------
# Binary CA / confidence / sequence store (0PDBv4 .ca planar [3, L] float32)
# --------------------------------------------------------------------------------------------
AA20 = "ARNDCQEGHILKMFPSTWYV"
_AA_LUT = np.frombuffer((AA20 + "X" * (256 - 20)).encode(), dtype=np.uint8)


class CaStore:
    def __init__(self, base: Base, prefix: Path) -> None:
        meta, ca, conf, aa = (Path(str(prefix) + e) for e in (".meta", ".ca", ".conf_u8", ".aa"))
        for p in (meta, ca, conf):
            if not p.exists():
                raise FileNotFoundError(p)
        mm = np.memmap(meta, dtype=np.uint8, mode="r")
        magic, n = struct.unpack_from("<8sI", bytes(mm[:12]), 0)
        total_res = struct.unpack_from("<Q", bytes(mm[:64]), 24)[0]
        if magic[:6] != b"0PDBv4" or n != base.N:
            raise RuntimeError(f"{meta}: magic {magic!r} N={n} != {base.N}")
        dom_dt = np.dtype([("res_off", "<u8"), ("name_off", "<u4"), ("name_len", "<u2"), ("L", "<u2"),
                           ("flags", "<u4"), ("pad0", "<u4"), ("pad1", "<u4"), ("pad2", "<u4")])
        doms = np.frombuffer(mm, dtype=dom_dt, count=n, offset=64)
        L = doms["L"].astype(np.int64)
        if not np.array_equal(L, base.L.astype(np.int64)):
            raise RuntimeError(f"{meta}: per-protein L differs from the atlas meta")
        self.res_off = doms["res_off"].astype(np.int64)
        if int(self.res_off[-1] + L[-1]) != total_res:
            raise RuntimeError("res_off/L do not cover total_res")
        if ca.stat().st_size != total_res * 12 or conf.stat().st_size != total_res:
            raise RuntimeError(f".ca/.conf_u8 sizes do not match total_res={total_res}")
        self.L = L
        # os.pread (not memmap page faults): a cold HDD read takes ~20-50 ms and pread releases the GIL for it,
        # whereas a numpy page fault would stall every other request thread for that long.
        self.fd_ca = os.open(ca, os.O_RDONLY)
        self.fd_conf = os.open(conf, os.O_RDONLY)
        self.fd_aa = os.open(aa, os.O_RDONLY) if aa.exists() and aa.stat().st_size == total_res else None
        self.prefix = str(prefix)
        log(f"ca store: {prefix.name} N={n:,} total_res={total_res:,} (planar [3,L] float32)")

    @staticmethod
    def _pread(fd: int, n: int, off: int) -> bytes:
        b = os.pread(fd, n, off)
        while len(b) < n:              # short reads are legal; loop until complete
            more = os.pread(fd, n - len(b), off + len(b))
            if not more:
                raise OSError(f"short read at {off}")
            b += more
        return b

    def warm(self, ids) -> None:
        """Pull the .ca/.conf_u8/.aa bytes of `ids` into the page cache (cold ~20 ms each -> ~0.05 ms later)."""
        for i in ids:
            o, n = int(self.res_off[i]), int(self.L[i])
            self._pread(self.fd_ca, 12 * n, 12 * o)
            self._pread(self.fd_conf, n, o)
            if self.fd_aa is not None:
                self._pread(self.fd_aa, n, o)

    def chain(self, i: int) -> tuple[np.ndarray, np.ndarray, str | None]:
        o, n = int(self.res_off[i]), int(self.L[i])
        X = np.frombuffer(self._pread(self.fd_ca, 12 * n, 12 * o), dtype="<f4").astype(np.float64).reshape(3, n).T.copy()
        conf = np.frombuffer(self._pread(self.fd_conf, n, o), dtype=np.uint8)
        seq = None if self.fd_aa is None else _AA_LUT[np.frombuffer(self._pread(self.fd_aa, n, o), np.uint8)].tobytes().decode()
        return X, conf, seq


# --------------------------------------------------------------------------------------------
# Dynamic state: rebuilt (and atomically swapped) whenever an optional array lands
# --------------------------------------------------------------------------------------------
class State:
    def __init__(self, base: Base, version: int, meta=None) -> None:
        t0 = time.time()
        self.base = base
        self.meta = meta
        self.version = version
        N = base.N
        self.sources = {}
        self.sigs = {}
        # coords + clusters
        need_fb = not (file_ready(COORDS, N * 24) and file_ready(CLUSTERS, N))
        fb = fallback_clusters_coords(base) if need_fb else None
        if file_ready(COORDS, N * 24):
            self.coords = np.fromfile(COORDS, dtype=np.float32).reshape(N, 6)
            self.sources["coords"] = "exact:coords_6f32.bin"
            self.sigs["coords"] = file_sig(COORDS)
        else:
            self.coords = fb[0]
            self.sources["coords"] = "fallback:recomputed_from_u32 (same recipe as bt export)"
        if file_ready(CLUSTERS, N):
            self.cluster = np.fromfile(CLUSTERS, dtype=np.uint8)
            self.sources["cluster16"] = "exact:spectral_cluster16.u8"
            self.sigs["cluster16"] = file_sig(CLUSTERS)
        else:
            self.cluster = fb[1]
            self.sources["cluster16"] = "fallback:kmeans16_from_u32 (same recipe as bt export)"
        # degree
        if file_ready(DEG, N * 4):
            self.deg = np.fromfile(DEG, dtype=np.uint32)
            self.sources["deg_snorm8"] = "exact:deg_snorm8.u32"
            self.sigs["deg_snorm8"] = file_sig(DEG)
        else:
            self.deg = fallback_degree(base)
            self.sources["deg_snorm8"] = "estimate:quantile_interpolation (Lt~Lq)"
        # top-32
        if file_ready(TOP_TIDS, N * K_TOP * 4) and file_ready(TOP_SCORES, N * K_TOP * 4):
            self.top_t = load_table(TOP_TIDS, np.uint32, (N, K_TOP))
            self.top_s = load_table(TOP_SCORES, np.float32, (N, K_TOP))
            if file_ready(TOP_TM_Q, N * K_TOP * 4) and file_ready(TOP_LRLDDT_Q, N * K_TOP * 4):
                self.top_tm_q = load_table(TOP_TM_Q, np.float32, (N, K_TOP))
                self.top_lr_q = load_table(TOP_LRLDDT_Q, np.float32, (N, K_TOP))
                self.top_k_aln = load_table(TOP_K_ALN, np.uint16, (N, K_TOP)) if file_ready(TOP_K_ALN, N * K_TOP * 2) else None
                self.top_kh_aln = load_table(TOP_KH_ALN, np.uint16, (N, K_TOP)) if file_ready(TOP_KH_ALN, N * K_TOP * 2) else None
                self.sources["top32"] = "exact:top32_3d (Stage-3 0p TM_ms Horn0 x lrLDDT)"
                self.sigs["top32"] = file_sig(TOP_TIDS) + "/" + file_sig(TOP_SCORES) + "/" + file_sig(TOP_TM_Q)
            else:
                self.top_tm_q = self.top_lr_q = self.top_k_aln = self.top_kh_aln = None
                self.sources["top32"] = "exact:top32_tids.u32+top32_scores.f32 (Stage-2 0p SW)"
                self.sigs["top32"] = file_sig(TOP_TIDS) + "/" + file_sig(TOP_SCORES)
            self.knn = None
        else:
            self.top_t = self.top_s = self.top_tm_q = self.top_lr_q = self.top_k_aln = self.top_kh_aln = None
            self.sources["top32"] = "proxy:spectral_cosine_knn (exact SW top-32 not yet on disk)"
            self.knn = None  # built lazily on first protein query
        # pLDDT
        if file_ready(PLDDT, N * 16):
            self.plddt_stats = np.fromfile(PLDDT, dtype=np.float32).reshape(N, 4)
            self.plddt = self.plddt_stats[:, 0]
            self.sources["plddt"] = "exact:plddt_stats.f32"
            self.sigs["plddt"] = file_sig(PLDDT)
        else:
            self.plddt_stats = None
            self.plddt = None
            self.sources["plddt"] = "building"
        self.plddt_u8 = (np.full(N, 255, np.uint8) if self.plddt is None
                         else np.clip(np.rint(np.nan_to_num(self.plddt, nan=255)), 0, 255).astype(np.uint8))
        # spatial grid index per view (uint16 cell id -> radix argsort, O(N))
        self.grid = []
        for v in VIEWS:
            cx, cy = v["cols"]
            x = np.ascontiguousarray(self.coords[:, cx])
            y = np.ascontiguousarray(self.coords[:, cy])
            gx = np.clip(((x + COORD_LIM) / (2 * COORD_LIM) * GRID).astype(np.int32), 0, GRID - 1)
            gy = np.clip(((y + COORD_LIM) / (2 * COORD_LIM) * GRID).astype(np.int32), 0, GRID - 1)
            cell = (gy * GRID + gx).astype(np.uint16)
            order = np.argsort(cell, kind="stable").astype(np.int32)
            start = np.zeros(GRID * GRID + 1, dtype=np.int64)
            np.cumsum(np.bincount(cell, minlength=GRID * GRID), out=start[1:])
            self.grid.append({"x": x, "y": y, "order": order, "start": start,
                              "xs": x[order], "ys": y[order]})
        self.deg_u16 = np.minimum(self.deg, 65535).astype(np.uint16)
        # hubs ordered by degree (desc) for O(limit) wide-viewport label queries
        self.hub_order = np.argsort(-self.deg.astype(np.int64), kind="stable").astype(np.int32)
        self.summary = {
            "length": {"min": int(base.L.min()), "median": float(np.median(base.L)), "max": int(base.L.max())},
            "deg": {"max": int(self.deg.max()), "median": float(np.median(self.deg)),
                    "p99": float(np.quantile(self.deg, 0.99))},
            "plddt_mean": None if self.plddt is None else float(np.nanmean(self.plddt)),
        }
        self.clusters = self._cluster_summary()
        self._full_buf = None
        self._prev_buf = None
        self._bookmarks = None
        self.q16 = quantize(self.coords)               # [N, 6] int16, shared by v1 + v2 buffers
        self.content_sig = hashlib.sha1(json.dumps(
            {"fmt": WIRE_FORMAT, "sources": self.sources, "sigs": self.sigs, "meta": file_sig(META),
             "preview_n": PREVIEW_V2_N, "hubs": PREVIEW_V2_HUBS, "shift": PREVIEW_V2_SHIFT}, sort_keys=True).encode()).hexdigest()[:12]
        self.kingdom_sig = self.taxonomy_signature()
        self.load_continents(continent_sig())
        self.morton = self._morton_order()
        self.roles_p = None
        self.roles_sig = None
        self.continent_net = None
        self._roles_grid = None
        self._roles_lock = threading.Lock()
        if graph_metrics is not None:
            try:
                roles = graph_metrics.load_network_roles(ATLAS, N)
                if roles is not None:
                    st = NETWORK_ROLES.stat()
                    # The published bytes depend on both the source file and the point order.
                    key = f"{st.st_ino}:{st.st_size}:{st.st_mtime_ns}:{self.content_sig}"
                    self.roles_sig = hashlib.sha1(key.encode()).hexdigest()[:16]
                    self.roles_p = roles
            except (OSError, ValueError) as e:
                log(f"network roles unavailable: {e}")
            try:
                self.continent_net = graph_metrics.load_continent_network(ATLAS)
            except (OSError, ValueError) as e:
                log(f"continent network unavailable: {e}")
        self.blobs: dict[str, Blob] = {}
        self._blob_lock = threading.Lock()
        self.preview_v2_idx = None
        self.build_s = time.time() - t0
        log(f"state v{version}: {self.sources} built in {self.build_s:.2f}s")

    def load_continents(self, sig: str | None) -> None:
        self.continent_annotations = None
        self.continents = []
        self._bookmarks = None
        self.sigs = {k: v for k, v in self.sigs.items() if k != "continents"}
        if sig is None:
            return
        self.sigs["continents"] = sig
        try:
            annotations = json.loads(CONTINENTS.read_text(encoding="utf-8"))
            compact = [
                {**{k: c[k] for k in ("id", "short_name", "arch_class", "summary", "top_families")},
                 **({k: c[k] for k in ("top_pfam", "top_ec") if k in c}),
                 "stats": {**{k: c["stats"][k] for k in CONTINENT_STATS},
                           **{k: c["stats"][k] for k in CONTINENT_TAXONOMY if k in c["stats"]}},
                 "landmarks": [{k: landmark[k] for k in ("uniprot", "title", "L", "plddt")}
                               for landmark in c["landmarks"]]}
                for c in annotations["continents"]
            ]
        except (OSError, ValueError, KeyError, TypeError) as e:
            log(f"continent annotations unavailable: {e}")
            return
        self.continent_annotations = annotations
        self.continents = compact

    # ---------------- cluster summary + medoids ----------------
    def _cluster_summary(self) -> list[dict]:
        out = []
        lab = self.cluster
        counts = np.bincount(lab, minlength=16)
        for c in range(16):
            m = lab == c
            n = int(counts[c])
            if n == 0:
                out.append({"id": c, "n": 0})
                continue
            Lc = self.base.L[m]
            d = {"id": c, "n": n, "median_L": float(np.median(Lc)),
                 "median_deg": float(np.median(self.deg[m])),
                 "mean_plddt": None if self.plddt is None else float(np.nanmean(self.plddt[m])),
                 "centroid": []}
            sub = np.flatnonzero(m)
            if len(sub) > 50000:
                sub = sub[:: len(sub) // 50000]
            for v in VIEWS:
                cx, cy = v["cols"]
                d["centroid"].append([float(np.median(self.coords[sub, cx])), float(np.median(self.coords[sub, cy]))])
            out.append(d)
        return out

    def medoids(self) -> list[int]:
        sig = hashlib.sha1((self.sources["cluster16"] + self.sigs.get("cluster16", "fb") + file_sig(U32)).encode()
                           ).hexdigest()[:12]
        path = CACHE / f"medoids_{sig}.json"
        if path.exists():
            return json.loads(path.read_text())
        X = unit16(self.base)
        med = []
        for c in range(16):
            idx = np.flatnonzero(self.cluster == c)
            if len(idx) == 0:
                med.append(-1)
                continue
            cen = X[idx].mean(0)
            cen /= max(np.linalg.norm(cen), 1e-8)
            med.append(int(idx[int(np.argmax(X[idx] @ cen))]))
        path.write_text(json.dumps(med))
        return med

    # ---------------- v2 wire buffers (View-0 Morton order) ----------------
    def _morton_order(self) -> np.ndarray:
        """Permutation sorting all proteins by the View-0 Z-order key (stable on index), cached on disk."""
        path = CACHE / f"morton0_{self.content_sig}.u32"
        N = self.base.N
        if path.exists() and path.stat().st_size == N * 4:
            return np.fromfile(path, dtype=np.uint32).astype(np.int64)
        cx, cy = VIEWS[0]["cols"]
        key = morton_key(self.q16[:, cx], self.q16[:, cy])
        order = np.argsort(key, kind="stable")
        tmp = path.with_suffix(f".tmp{os.getpid()}")
        order.astype(np.uint32).tofile(tmp)
        os.replace(tmp, path)
        for old in CACHE.glob("morton0_*.u32"):
            if old != path:
                old.unlink(missing_ok=True)
        return order

    def _v2_meta(self, kind: str, n: int) -> dict:
        return {"magic": "AFDBPTS2", "format": WIRE_FORMAT, "kind": kind, "n": int(n), "n_total": self.base.N,
                "version": self.version, "content_sig": self.content_sig, "coord_lim": COORD_LIM,
                "order": "view0_morton_z (x even bits, y odd bits, ties by DB index)",
                "views": [{"id": v["id"], "key": v["key"], "name": v["name"]} for v in VIEWS],
                "plddt_available": self.plddt is not None, "sources": self.sources}

    def _pack_v2_points(self, kind: str, idx: np.ndarray, pos_shift: int = 0) -> bytes:
        """View-0 pos + per-point attributes for Morton-ordered `idx`.
        pos0: sorted Morton keys -> uint32 deltas -> 4 byte planes (decodes to int16 [n,2] exactly when
        pos_shift=0; the preview drops `pos_shift` low bits per axis = key >> 2*shift, max error 2^(shift-1));
        len/deg: uint16 byte planes; cat: [cluster16, pLDDT_u8] as 2 planes."""
        cx, cy = VIEWS[0]["cols"]
        key = morton_key(self.q16[idx, cx], self.q16[idx, cy]) >> np.uint32(2 * pos_shift)
        assert np.all(key[1:] >= key[:-1]), "idx is not Morton-sorted"
        d = np.diff(key.astype(np.int64), prepend=0).astype(np.uint32)
        cat = np.stack([self.cluster[idx], self.plddt_u8[idx]], axis=1).astype(np.uint8)
        secs = [
            ("pos0", shuffle_bytes(d), {"enc": "morton_delta_u32_shuffle4", "dtype": "u32", "comps": 1,
                                        "pos_shift": pos_shift,
                                        "decoded": {"dtype": "i16", "comps": 2, "normalized": True}}),
            ("len", shuffle_bytes(self.base.L[idx].astype(np.uint16)), {"enc": "shuffle", "dtype": "u16", "comps": 1}),
            ("deg", shuffle_bytes(self.deg_u16[idx]), {"enc": "shuffle", "dtype": "u16", "comps": 1}),
            ("cat", shuffle_bytes(cat), {"enc": "shuffle", "dtype": "u8", "comps": 2}),
        ]
        return container(b"AFDBPTS2", self._v2_meta(kind, len(idx)), secs)

    def _pack_v2_view(self, view: int) -> bytes:
        cx, cy = VIEWS[view]["cols"]
        pos = np.stack([self.q16[self.morton, cx], self.q16[self.morton, cy]], axis=1)
        meta = self._v2_meta(f"view{view}", self.base.N)
        meta["view"] = view
        return container(b"AFDBPTS2", meta, [("pos", shuffle_bytes(pos), {"enc": "shuffle", "dtype": "i16", "comps": 2,
                                                                          "view": view, "normalized": True})])

    def preview_v2_indices(self) -> np.ndarray:
        """~60k proteins stratified by continent (min 600 each) + the 2,000 strongest hubs, Morton-sorted."""
        if self.preview_v2_idx is None:
            N = self.base.N
            rng = np.random.default_rng(7)
            mask = np.zeros(N, dtype=bool)
            counts = np.bincount(self.cluster, minlength=16)
            for c in range(16):
                idx = np.flatnonzero(self.cluster == c)
                k = int(min(len(idx), max(600, round(PREVIEW_V2_N * counts[c] / N))))
                if k:
                    mask[rng.choice(idx, size=k, replace=False)] = True
            hubs = np.argsort(-self.deg.astype(np.int64), kind="stable")[:PREVIEW_V2_HUBS]
            mask[hubs] = True
            self.preview_v2_idx = self.morton[mask[self.morton]]
        return self.preview_v2_idx

    def build_wire(self) -> None:
        t0 = time.time()
        self.blobs["preview_v2"] = Blob("preview_v2", self._pack_v2_points("preview_v2", self.preview_v2_indices(),
                                                                           PREVIEW_V2_SHIFT))
        self.blobs["full_v2"] = Blob("full_v2", self._pack_v2_points("full_v2", self.morton))
        self.wire_build_s = time.time() - t0

    def taxonomy_signature(self) -> str:
        digest = hashlib.sha256(f"kingdom_v2:{self.content_sig}".encode())
        if self.meta is not None:
            for array in (self.meta.superkingdom, self.meta.is_human):
                digest.update(np.ascontiguousarray(array))
        return digest.hexdigest()[:16]

    def blob(self, name: str) -> Blob:
        """Build legacy buffers, alternate views and optional attributes on first use."""
        b = self.blobs.get(name)
        if b is None:
            with self._blob_lock:
                b = self.blobs.get(name)
                if b is None:
                    if name == "roles_v2":
                        raw = self.roles_p[self.morton].tobytes()
                    elif name in ("view_v2_1", "view_v2_2"):
                        raw = self._pack_v2_view(int(name[-1]))
                    elif name in ("kingdom_v2", "human_v2"):
                        if self.meta is None:
                            raw = bytes(self.base.N)
                        else:
                            values = self.meta.is_human if name == "human_v2" else self.meta.superkingdom
                            raw = values[self.morton].astype(np.uint8, copy=False).tobytes()
                    else:
                        raw = self.preview_buf() if name == "preview" else self.full_buf()
                    b = Blob(name, raw)
                    self.blobs[name] = b
        return b

    # ---------------- packed point buffers ----------------
    def _pack(self, idx: np.ndarray | None) -> bytes:
        sel = slice(None) if idx is None else idx
        n = self.base.N if idx is None else len(idx)
        pos = self.q16[sel]
        L = self.base.L[sel].astype(np.uint16)
        deg = self.deg_u16[sel]
        cat = np.stack([self.cluster[sel], self.plddt_u8[sel]], axis=1).astype(np.uint8)
        sections = [("pos", pos, "i16", 6), ("len", L, "u16", 1), ("deg", deg, "u16", 1), ("cat", cat, "u8", 2)]
        if idx is not None:
            sections.append(("idx", idx.astype(np.uint32), "u32", 1))
        meta = {"magic": "AFDBPTS1", "n": int(n), "n_total": self.base.N, "version": self.version,
                "coord_lim": COORD_LIM, "views": [{"id": v["id"], "key": v["key"], "name": v["name"],
                                                   "pos_comp": list(v["cols"])} for v in VIEWS],
                "plddt_available": self.plddt is not None, "sources": self.sources, "sections": {}}
        # two-pass: compute header size with placeholder offsets, then fix offsets
        for _ in range(2):
            hdr = json.dumps(meta).encode()
            off = 12 + len(hdr)
            off = (off + 7) // 8 * 8
            for name, arr, dt, comps in sections:
                meta["sections"][name] = {"offset": off, "bytes": int(arr.nbytes), "dtype": dt, "comps": comps}
                off += (arr.nbytes + 7) // 8 * 8
        hdr = json.dumps(meta).encode()
        head = b"AFDBPTS1" + struct.pack("<I", len(hdr)) + hdr
        parts = [head, b"\0" * ((8 - len(head) % 8) % 8)]
        for name, arr, dt, comps in sections:
            b = np.ascontiguousarray(arr).tobytes()
            parts.append(b)
            parts.append(b"\0" * ((8 - len(b) % 8) % 8))
        out = b"".join(parts)
        assert meta["sections"]["pos"]["offset"] == len(parts[0]) + len(parts[1])
        return out

    def full_buf(self) -> bytes:
        if self._full_buf is None:
            self._full_buf = self._pack(None)
        return self._full_buf

    def preview_buf(self, n: int = 250000) -> bytes:
        if self._prev_buf is None:
            N = self.base.N
            rng = np.random.default_rng(7)
            # stratified by continent (proportional, min 2000 per continent) + the 2,000 strongest hubs
            parts = []
            counts = np.bincount(self.cluster, minlength=16)
            for c in range(16):
                idx = np.flatnonzero(self.cluster == c)
                k = int(min(len(idx), max(2000, round(n * counts[c] / N))))
                if k:
                    parts.append(rng.choice(idx, size=k, replace=False))
            parts.append(np.argpartition(self.deg, N - 2000)[N - 2000:])
            idx = np.unique(np.concatenate(parts)).astype(np.int64)
            self._prev_buf = self._pack(idx)
        return self._prev_buf

    # ---------------- picking ----------------
    def candidates(self, view: int, x0: float, y0: float, x1: float, y1: float):
        g = self.grid[view]
        to = lambda v: int(np.clip((v + COORD_LIM) / (2 * COORD_LIM) * GRID, 0, GRID - 1))
        gx0, gx1, gy0, gy1 = to(x0), to(x1), to(y0), to(y1)
        st = g["start"]
        sl = [(int(st[gy * GRID + gx0]), int(st[gy * GRID + gx1 + 1])) for gy in range(gy0, gy1 + 1)]
        sl = [s for s in sl if s[1] > s[0]]
        if not sl:
            return np.zeros(0, np.int32), np.zeros(0, np.float32), np.zeros(0, np.float32)
        pos = np.concatenate([np.arange(a, b) for a, b in sl]) if len(sl) > 1 else np.arange(*sl[0])
        return g["order"][pos], g["xs"][pos], g["ys"][pos]

    def count_in_box(self, view: int, x0: float, y0: float, x1: float, y1: float) -> int:
        """Upper bound on #points in the bbox from the grid prefix sums (O(rows))."""
        to = lambda v: int(np.clip((v + COORD_LIM) / (2 * COORD_LIM) * GRID, 0, GRID - 1))
        gx0, gx1, gy0, gy1 = to(x0), to(x1), to(y0), to(y1)
        st = self.grid[view]["start"]
        rows = np.arange(gy0, gy1 + 1) * GRID
        return int((st[rows + gx1 + 1] - st[rows + gx0]).sum())

    def filter_mask(self, ids, min_len, max_len, min_deg, min_plddt, cluster, kingdom=-1):
        m = np.ones(len(ids), dtype=bool)
        if min_len > 0 or max_len < 65535:
            Ls = self.base.L[ids]
            m &= (Ls >= min_len) & (Ls <= max_len)
        if min_deg > 0:
            m &= self.deg[ids] >= min_deg
        if min_plddt > 0 and self.plddt is not None:
            m &= self.plddt[ids] >= min_plddt
        if cluster is not None and cluster >= 0:
            m &= self.cluster[ids] == cluster
        if kingdom >= 0:
            if self.meta is None:
                m &= kingdom == 0
            elif kingdom == 9:
                m &= self.meta.is_human[ids]
            else:
                m &= self.meta.superkingdom[ids] == kingdom
        return m

    def pick(self, view, x, y, r, **flt):
        candidates = self.candidates(view, x - r, y - r, x + r, y + r)
        return self._nearest(candidates, x, y, r, **flt)

    def _nearest(self, candidates, x, y, r, **flt):
        ids, xs, ys = candidates
        n_cand = len(ids)
        if n_cand == 0:
            return None, n_cand
        d2 = (xs - x) ** 2 + (ys - y) ** 2
        m = (d2 <= r * r) & self.filter_mask(ids, **flt)
        if not m.any():
            return None, n_cand
        k = int(np.argmin(np.where(m, d2, np.inf)))
        return (int(ids[k]), float(np.sqrt(d2[k]))), n_cand

    def _build_roles_grid(self):
        x = np.log1p(np.minimum(self.deg, 500).astype(np.float32)) / np.float32(np.log1p(500))
        y = self.roles_p.astype(np.float32) / np.float32(255)
        gx = np.minimum((x * ROLES_GRID).astype(np.int32), ROLES_GRID - 1)
        gy = np.minimum((y * ROLES_GRID).astype(np.int32), ROLES_GRID - 1)
        cell = (gy * ROLES_GRID + gx).astype(np.uint16)
        order = np.argsort(cell, kind="stable").astype(np.int32)
        start = np.zeros(ROLES_GRID ** 2 + 1, dtype=np.int64)
        np.cumsum(np.bincount(cell, minlength=ROLES_GRID ** 2), out=start[1:])
        return order, x[order], y[order], start

    def pick_roles(self, x, y, r, **flt):
        if self._roles_grid is None:
            with self._roles_lock:
                if self._roles_grid is None:
                    self._roles_grid = self._build_roles_grid()
        order, xs, ys, start = self._roles_grid
        to = lambda v: min(ROLES_GRID - 1, max(0, int(v * ROLES_GRID)))
        gx0, gx1, gy0, gy1 = to(x - r), to(x + r), to(y - r), to(y + r)
        slices = []
        for gy in range(gy0, gy1 + 1):
            a, b = start[gy * ROLES_GRID + gx0], start[gy * ROLES_GRID + gx1 + 1]
            if a < b:
                slices.append(slice(a, b))
        if not slices:
            return None, 0
        if len(slices) == 1:
            candidates = tuple(arr[slices[0]] for arr in (order, xs, ys))
        else:
            candidates = tuple(np.concatenate([arr[sl] for sl in slices]) for arr in (order, xs, ys))
        return self._nearest(candidates, x, y, r, **flt)

    def bridge_score(self, i: int) -> float | None:
        return None if self.roles_p is None else round(float(self.roles_p[i]) / 255.0, 3)

    # ---------------- neighbours ----------------
    def neighbours(self, i: int):
        if self.top_t is not None:
            t = np.asarray(self.top_t[i], dtype=np.int64)
            s = np.asarray(self.top_s[i], dtype=np.float32)
            ok = (t < self.base.N) & (t != i) & (s > 0)
            t, s = t[ok], s[ok]
            Lq = float(self.base.L[i])
            sn = s / np.sqrt(Lq * self.base.L[t].astype(np.float32))
            rec = (self.top_t[t] == i).any(axis=1)
            if self.top_tm_q is not None:
                tm = np.asarray(self.top_tm_q[i], dtype=np.float32)[ok]
                lr = np.asarray(self.top_lr_q[i], dtype=np.float32)[ok]
                ka = np.asarray(self.top_k_aln[i], dtype=np.uint16)[ok] if self.top_k_aln is not None else None
                kha = np.asarray(self.top_kh_aln[i], dtype=np.uint16)[ok] if self.top_kh_aln is not None else None
                return [{
                    "rank": r + 1, "dom_id": int(j), "sw_score": float(s[r]), "s_norm": float(sn[r]),
                    "tm_q": round(float(tm[r]), 3), "lrlddt_q": round(float(lr[r]), 3),
                    "k_aln": int(ka[r]) if ka is not None else None,
                    "kh_aln": int(kha[r]) if kha is not None else None,
                    "reciprocal": bool(rec[r]),
                } for r, j in enumerate(t)], "exact_3d"
            return [{"rank": r + 1, "dom_id": int(j), "sw_score": float(s[r]), "s_norm": float(sn[r]),
                     "reciprocal": bool(rec[r])} for r, j in enumerate(t)], "exact"
        # proxy: cosine kNN in sigma-weighted top-32 spectral space
        if self.knn is None:
            with _knn_lock:
                if self.knn is None:
                    sig = np.array(self.base.topo.get("svd_wnorm_top500", {}).get("top256_sv", [1.0] * 32)[:32],
                                   dtype=np.float32)
                    X = np.asarray(self.base.u32, dtype=np.float32) * np.sqrt(sig)[None, :]
                    X /= np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-8)
                    self.knn = X
        X = self.knn
        sims = X @ X[i]
        sims[i] = -np.inf
        top = np.argpartition(-sims, K_TOP)[:K_TOP]
        top = top[np.argsort(-sims[top])]
        return [{"rank": r + 1, "dom_id": int(j), "sw_score": None, "s_norm": None,
                 "spectral_cos": float(sims[j]), "reciprocal": None} for r, j in enumerate(top)], "proxy"

    def view_xy(self, i: int) -> list[list[float]]:
        c = self.coords[i]
        return [[float(c[v["cols"][0]]), float(c[v["cols"][1]])] for v in VIEWS]

    def plddt_of(self, i: int):
        if self.plddt is None:
            return None
        v = float(self.plddt[i])
        return None if not np.isfinite(v) else round(v, 2)

    def cached_meta(self, ids: list[int]) -> dict:
        return {} if self.meta is None or not ids else self.meta.get_cached_meta(ids)

    def brief(self, i: int, cached: dict | None = None) -> dict:
        taxonomy = (self.meta.taxonomy_brief(i) if self.meta is not None else
                    {"organism": None, "superkingdom": 0, "superkingdom_name": SUPERKINGDOM_NAMES[0],
                     "is_human": False, "cluster_size": 0})
        if cached is None:
            cached = self.cached_meta([i]).get(i, {})
        return {"dom_id": int(i), "uniprot": self.base.name(i), "L": int(self.base.L[i]),
                "plddt": self.plddt_of(i), "cluster": int(self.cluster[i]), "deg_snorm8": int(self.deg[i]),
                "coords": self.view_xy(i), **taxonomy,
                "organism": cached.get("organism") or taxonomy.get("organism"), "title": cached.get("title") or None}

    def briefs(self, ids: list[int]) -> list[dict]:
        cached = self.cached_meta(ids)
        return [self.brief(i, cached.get(i, {})) for i in ids]


_knn_lock = threading.Lock()
_zpool = ThreadPoolExecutor(max_workers=4, thread_name_prefix="wirez")   # zlib/brotli release the GIL
_prefetch = ThreadPoolExecutor(max_workers=6, thread_name_prefix="pdbwarm")
_description_pool = ThreadPoolExecutor(max_workers=6, thread_name_prefix="pdbtitle")


def _queue_ca_warm(store: CaStore, ids: list[int]) -> None:
    for k in range(0, len(ids), 6):
        _prefetch.submit(store.warm, ids[k:k + 6])


def _warm_pdb(acc: str) -> None:
    try:
        parse_ca(acc)
    except Exception:  # noqa: BLE001 - best-effort cache warm
        pass


# --------------------------------------------------------------------------------------------
# PDB parsing + superposition
# --------------------------------------------------------------------------------------------
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M"}
_pdb_cache: "OrderedDict[str, dict]" = OrderedDict()
_pdb_lock = threading.Lock()


def safe_acc(acc: str) -> str:
    a = acc.strip().upper()
    if not a or len(a) > 16 or not a.replace("_", "").isalnum():
        raise HTTPException(400, f"invalid accession '{acc}'")
    return a


@lru_cache(maxsize=1)
def has_pdb_files() -> bool:
    return PDB_DIR.is_dir()


def pdb_path(acc: str) -> Path:
    p = PDB_DIR / f"{safe_acc(acc)}.pdb"
    if not p.exists():
        raise HTTPException(404, f"no local PDB for {acc}")
    return p


def clean_pdb_title(lines: list[str], acc: str) -> str | None:
    title = " ".join(lines)
    for prefix in ("ALPHAFOLD MONOMER V2.0 PREDICTION FOR ", "ALPHAFOLD V2.0 PREDICTION FOR "):
        title = title.removeprefix(prefix)
    title = title.replace(f"({acc})", "").strip()
    return (title.title() if title.isupper() else title) or None


def read_pdb_title(acc: str) -> str | None:
    with _pdb_lock:
        cached = _pdb_cache.get(acc)
        if cached is not None:
            return cached["title"]
    title = []
    try:
        with pdb_path(acc).open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("TITLE "):
                    title.append(line[10:80].strip())
                elif line.startswith(("ATOM  ", "HETATM", "END")):
                    break
    except (OSError, HTTPException):
        return None
    return clean_pdb_title(title, acc)


def parse_ca(acc: str) -> dict:
    a = safe_acc(acc)
    with _pdb_lock:
        if a in _pdb_cache:
            _pdb_cache.move_to_end(a)
            return _pdb_cache[a]
    ca, b, seq, title = [], [], [], []
    with open(pdb_path(a), "r") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16] == " CA " and line[16] in (" ", "A"):
                ca.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                b.append(float(line[60:66]))
                seq.append(AA3.get(line[17:20], "X"))
            elif line.startswith("TITLE"):
                title.append(line[10:80].strip())
            elif line.startswith("ENDMDL"):
                break
    d = {"uniprot": a, "ca": np.array(ca, dtype=np.float64).reshape(-1, 3), "plddt": np.array(b, dtype=np.float32),
         "seq": "".join(seq), "title": clean_pdb_title(title, a) or ""}
    with _pdb_lock:
        _pdb_cache[a] = d
        while len(_pdb_cache) > 256:
            _pdb_cache.popitem(last=False)
    return d


def kabsch(P: np.ndarray, Q: np.ndarray):
    """R, t minimising |P R^T + t - Q|."""
    n = len(P)
    pc, qc = P.sum(0) / n, Q.sum(0) / n
    H = P.T @ Q - n * np.outer(pc, qc)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:          # reflection -> flip the weakest axis
        Vt = Vt.copy()
        Vt[2] *= -1
        R = Vt.T @ U.T
    return R, qc - pc @ R.T


def d0_of(L: int) -> float:
    return max(0.5, 1.24 * np.cbrt(max(L, 19) - 15) - 1.8)


def tm_superpose(A: np.ndarray, B: np.ndarray, d0: float, Lnorm: int, n_iter: int = 6, quick: bool = False):
    """TM-score-style search for the rotation maximising sum 1/(1+(d/d0)^2) over aligned pairs.
    quick=True (used for the gapless-threading scan) seeds from the full overlap + 3 half-length fragments."""
    n = len(A)
    best = (-1.0, np.eye(3), np.zeros(3))
    if n < 3:
        return best
    seeds = [np.arange(n)]
    if quick:
        h = max(4, n // 2)
        if h < n:
            seeds.append(np.arange((n - h) // 2, (n - h) // 2 + h))
    for frag in (() if quick else (max(4, n // 2), max(4, n // 4), max(4, min(n, 12)))):
        if frag < n:
            step = max(1, (n - frag) // 4)
            seeds += [np.arange(s, s + frag) for s in range(0, n - frag + 1, step)]
    dcut = max(d0, 1.5)
    for sel in seeds:
        for _ in range(n_iter):
            if len(sel) < 3:
                break
            R, t = kabsch(A[sel], B[sel])
            d = np.linalg.norm(A @ R.T + t - B, axis=1)
            tm = float(np.sum(1.0 / (1.0 + (d / d0) ** 2)) / Lnorm)
            if tm > best[0]:
                best = (tm, R, t)
            cut = dcut
            new = np.flatnonzero(d < cut)
            while len(new) < 3 and cut < 50:
                cut += 0.5
                new = np.flatnonzero(d < cut)
            if np.array_equal(new, sel):
                break
            sel = new
    return best


_FAST_SUPERPOSE_LIB = None
_FAST_SUPERPOSE_TRIED = False


def _get_fast_superpose_lib():
    global _FAST_SUPERPOSE_LIB, _FAST_SUPERPOSE_TRIED
    if not _FAST_SUPERPOSE_TRIED:
        _FAST_SUPERPOSE_TRIED = True
        lib_path = Path(__file__).resolve().parent / "bin" / "libfast_superpose.so"
        if lib_path.is_file():
            try:
                lib = ctypes.CDLL(str(lib_path))
                lib.dp_align_f32.argtypes = [
                    ctypes.POINTER(ctypes.c_float), ctypes.c_int,
                    ctypes.POINTER(ctypes.c_float), ctypes.c_int,
                    ctypes.c_float, ctypes.c_float,
                    ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int32),
                ]
                lib.dp_align_f32.restype = ctypes.c_int
                _FAST_SUPERPOSE_LIB = lib
            except OSError:
                _FAST_SUPERPOSE_LIB = None
    return _FAST_SUPERPOSE_LIB


def _dp_align_numpy(A: np.ndarray, B: np.ndarray, d0: float, gap: float = -0.6) -> np.ndarray:
    """Semi-global (free end gaps) linear-gap DP on S_ij = 1/(1+(d_ij/d0)^2), row-vectorised:
    H[i,j] = max(H[i-1,j-1]+S, H[i-1,j]+g, H[i,j-1]+g); the in-row left term uses a cummax trick."""
    L1, L2 = len(A), len(B)
    D2 = (np.sum(A * A, 1)[:, None] + np.sum(B * B, 1)[None, :] - 2.0 * A @ B.T).astype(np.float32)
    S = 1.0 / (1.0 + np.maximum(D2, 0) / np.float32(d0 * d0))
    ptr = np.zeros((L1 + 1, L2 + 1), dtype=np.int8)  # 0 diag, 1 up (i only), 2 left (j only)
    Hprev = np.zeros(L2 + 1, dtype=np.float32)
    lastcol = np.zeros(L1 + 1, dtype=np.float32)
    gk = (gap * np.arange(L2 + 1)).astype(np.float32)
    g = np.float32(gap)
    for i in range(1, L1 + 1):
        diag = Hprev[:-1] + S[i - 1]
        up = Hprev[1:] + g
        T = np.empty(L2 + 1, dtype=np.float32)
        T[0] = 0.0
        T[1:] = np.maximum(diag, up)
        src = np.zeros(L2 + 1, dtype=np.int8)
        src[1:] = np.where(diag >= up, 0, 1)
        V = T - gk
        C = np.maximum.accumulate(V)
        H = C + gk
        left = C > V + 1e-6
        left[0] = False
        src[left] = 2
        ptr[i] = src
        Hprev = H
        lastcol[i] = H[L2]
    j_best = int(np.argmax(Hprev))
    i_best = int(np.argmax(lastcol))
    i, j = (L1, j_best) if Hprev[j_best] >= lastcol[i_best] else (i_best, L2)
    pairs = []
    while i > 0 and j > 0:
        p = ptr[i, j]
        if p == 0:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif p == 1:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return np.array(pairs, dtype=np.int64).reshape(-1, 2)


def dp_align(A: np.ndarray, B: np.ndarray, d0: float, gap: float = -0.6) -> np.ndarray:
    """Semi-global TM-style DP alignment; uses bin/libfast_superpose.so when available."""
    L1, L2 = len(A), len(B)
    if L1 == 0 or L2 == 0:
        return np.empty((0, 2), dtype=np.int64)
    lib = _get_fast_superpose_lib()
    if lib is not None and A.ndim == 2 and B.ndim == 2 and A.shape[1] == 3 and B.shape[1] == 3:
        Af = np.ascontiguousarray(A, dtype=np.float32)
        Bf = np.ascontiguousarray(B, dtype=np.float32)
        cap = min(L1, L2)
        out_a = np.empty(cap, dtype=np.int32)
        out_b = np.empty(cap, dtype=np.int32)
        n = lib.dp_align_f32(
            Af.ctypes.data_as(ctypes.POINTER(ctypes.c_float)), L1,
            Bf.ctypes.data_as(ctypes.POINTER(ctypes.c_float)), L2,
            ctypes.c_float(d0), ctypes.c_float(gap),
            out_a.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            out_b.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        if n >= 0:
            return np.column_stack((out_a[:n], out_b[:n])).astype(np.int64, copy=False)
    return _dp_align_numpy(A, B, d0, gap)


def load_chain(acc: str, exact: bool = False) -> dict:
    """CA trace for one accession. Coordinates come from the binary .ca mmap (~1 ms, identical to the PDB to
    float32 precision); per-residue pLDDT/title come from the PDB only if it is already parsed in memory (or
    `exact`), otherwise pLDDT is decoded from .conf_u8 (ramp => exact inside 50-80, clipped outside) and the
    PDB is warmed in the background so a follow-up `?exact=1` call is fast."""
    a = safe_acc(acc)
    i = BASE.lookup(a) if (CA is not None and not exact) else None
    if i is None:
        p = parse_ca(a)
        return {**p, "plddt_source": "pdb", "coord_source": "pdb", "title_pending": False}
    X, conf, seq = CA.chain(i)
    with _pdb_lock:
        cached = _pdb_cache.get(a)
    if cached is not None and len(cached["plddt"]) == len(X):
        plddt, title, src, pending = cached["plddt"], cached["title"], "pdb", False
        seq = cached["seq"] if seq is None else seq
    else:
        plddt = (50.0 + 30.0 * conf.astype(np.float32) / 255.0).astype(np.float32)
        src = "conf_u8_ramp (pLDDT exact in 50-80, clipped outside)"
        pending = has_pdb_files()         # one check of the directory: a cold per-file stat costs over 10 ms
        if pending:
            title = ""
            _prefetch.submit(_warm_pdb, a)
        else:
            title = "" if META_IDX is None else META_IDX.get_cached_meta([i]).get(i, {}).get("title") or ""
    return {"uniprot": a, "ca": X, "plddt": plddt, "seq": seq or "X" * len(X), "title": title,
            "plddt_source": src, "coord_source": "binary:" + Path(CA.prefix).name + ".ca", "title_pending": pending}


def _refine_seed(X: np.ndarray, Y: np.ndarray, d0: float, Lmin: int,
                 tm0: float, R: np.ndarray, t: np.ndarray, max_iters: int):
    best = None
    for _ in range(max_iters):
        pairs = dp_align(X @ R.T + t, Y, d0)
        if len(pairs) < 3:
            break
        tm, R2, t2 = tm_superpose(X[pairs[:, 0]], Y[pairs[:, 1]], d0, Lmin)
        if best is None or tm > best[0]:
            best = (tm, R2, t2, pairs)
        if tm <= tm0 + 1e-4:
            break
        tm0, R, t = tm, R2, t2
    return best


def _shard3d_span_seeds(acc1: str, acc2: str, X: np.ndarray, Y: np.ndarray, d0: float, Lmin: int):
    """If Stage-3 Shard3DStore has stored alignment bounds for (acc1, acc2), build fast initial seeds."""
    if SHARD3D is None or BASE is None:
        return []
    i1, i2 = BASE.lookup(acc1), BASE.lookup(acc2)
    if i1 is None or i2 is None:
        return []
    try:
        span = SHARD3D.pair_span(i1, i2)
        if span is None:
            rev = SHARD3D.pair_span(i2, i1)
            if rev is not None:
                span = (rev[2], rev[3], rev[0], rev[1], rev[4])
    except (OSError, IndexError, ValueError):
        return []
    if span is None:
        return []
    q0, q1, t0, t1, stored_tm = span
    L1, L2 = len(X), len(Y)
    # Stored Stage-3 q_end/t_end are inclusive 0-based residue indices.
    q0, q1_ex = max(0, min(q0, L1)), max(0, min(q1 + 1, L1))
    t0, t1_ex = max(0, min(t0, L2)), max(0, min(t1 + 1, L2))
    lq, lt = q1_ex - q0, t1_ex - t0
    if lq < 5 or lt < 5:
        return []
    seeds = []
    # Seed 1: linearly resampled correspondence across the stored Stage-3 span
    m = min(lq, lt)
    ia = np.linspace(q0, q1_ex - 1, m).round().astype(np.int64)
    jb = np.linspace(t0, t1_ex - 1, m).round().astype(np.int64)
    seeds.append((stored_tm, *tm_superpose(X[ia], Y[jb], d0, Lmin, n_iter=3, quick=True)))
    # Seed 2: gapless alignment anchored at span start
    ov = min(L1 - q0, L2 - t0)
    if ov >= 5:
        ia2 = np.arange(q0, q0 + ov)
        jb2 = np.arange(t0, t0 + ov)
        seeds.append((stored_tm, *tm_superpose(X[ia2], Y[jb2], d0, Lmin, n_iter=3, quick=True)))
    return seeds


def superpose(acc1: str, acc2: str, exact: bool = False) -> dict:
    t0 = time.time()
    p1, p2 = load_chain(acc1, exact), load_chain(acc2, exact)
    X, Y = p1["ca"], p2["ca"]
    L1, L2 = len(X), len(Y)
    if L1 < 5 or L2 < 5:
        raise HTTPException(422, "structures too short to superpose")
    Lmin = min(L1, L2)
    d0 = d0_of(Lmin)
    big = L1 * L2 > 2_000_000
    max_iters = 2 if big else 3
    best = None

    # Fast path: seed from stored Stage-3 Shard3D span when present.
    # If DP refinement matches/exceeds the stored Stage-3 TM-score (within 0.03), skip the 96-seed scan.
    span_seeds = _shard3d_span_seeds(p1["uniprot"], p2["uniprot"], X, Y, d0, Lmin)
    stored_tm_target = 0.0
    if span_seeds:
        stored_tm_target = span_seeds[0][0]
        span_seeds.sort(key=lambda s: -s[1])
        for _st, tm0, R, t in span_seeds[:2]:
            cand = _refine_seed(X, Y, d0, Lmin, tm0, R, t, max_iters)
            if cand is not None and (best is None or cand[0] > best[0]):
                best = cand
        if best is not None and stored_tm_target >= 0.35 and best[0] >= max(0.35, stored_tm_target - 0.03):
            tm, R, t, pairs = best
            return _superposition_result(
                p1, p2, pairs, tm, R, t, t0,
                "Stage-3 span-seeded TM-style DP + Kabsch",
            )

    # Full fallback: gapless threading seeds on a coarse shift grid
    stride = max(1, (L1 + L2) // 96)
    min_ov = max(5, Lmin // 3)
    seeds = []
    for sh in range(-(L2 - min_ov), L1 - min_ov + 1, stride):
        i0, j0 = max(0, sh), max(0, -sh)
        n = min(L1 - i0, L2 - j0)
        if n < min_ov:
            continue
        ia, jb = np.arange(i0, i0 + n), np.arange(j0, j0 + n)
        tm, R, t = tm_superpose(X[ia], Y[jb], d0, Lmin, n_iter=2, quick=True)
        seeds.append((tm, R, t))
    seeds.sort(key=lambda s: -s[0])
    for tm0, R, t in seeds[: (2 if big else 3)]:
        cand = _refine_seed(X, Y, d0, Lmin, tm0, R, t, max_iters)
        if cand is not None and (best is None or cand[0] > best[0]):
            best = cand
    if best is None:
        raise HTTPException(500, "superposition failed")
    tm, R, t, pairs = best
    return _superposition_result(p1, p2, pairs, tm, R, t, t0,
                                 "TM-style: gapless threading seeds -> iterative DP(S=1/(1+(d/d0)^2), gap -0.6) + Kabsch")


def _superposition_result(p1, p2, pairs, tm, R, t, t0, method):
    X, Y = p1["ca"], p2["ca"]
    L1, L2 = len(X), len(Y)
    Xs = X @ R.T + t
    d = np.linalg.norm(Xs[pairs[:, 0]] - Y[pairs[:, 1]], axis=1)
    close = d < 5.0
    cen = Y.mean(0)
    ident = sum(1 for a, b in pairs if p1["seq"][a] == p2["seq"][b] and p1["seq"][a] != "X")
    return {
        "a": {"uniprot": p1["uniprot"], "title": p1["title"], "L": L1, "plddt": np.round(p1["plddt"], 1).tolist(),
              "ca": np.round(Xs - cen, 3).ravel().tolist(), "plddt_source": p1["plddt_source"],
              "coord_source": p1["coord_source"], "seq": p1["seq"], "title_pending": p1.get("title_pending", False)},
        "b": {"uniprot": p2["uniprot"], "title": p2["title"], "L": L2, "plddt": np.round(p2["plddt"], 1).tolist(),
              "ca": np.round(Y - cen, 3).ravel().tolist(), "plddt_source": p2["plddt_source"],
              "coord_source": p2["coord_source"], "seq": p2["seq"], "title_pending": p2.get("title_pending", False)},
        "pairs": pairs.tolist(),
        "pair_dist": np.round(d, 2).tolist(),
        # Both traces are in B's centered coordinate system. The inverse rigid
        # transform lets viewers hold A still across hits without a second fit.
        "query_frame": {"rotation": R.tolist(), "origin": (X.mean(0) @ R.T + t - cen).tolist()},
        "n_aligned": int(len(pairs)), "n_close_5A": int(close.sum()),
        "rmsd_close_5A": float(np.sqrt(np.mean(d[close] ** 2))) if close.any() else None,
        "rmsd_aligned": float(np.sqrt(np.mean(d ** 2))),
        "tm_score_norm_a": float(np.sum(1 / (1 + (d / d0_of(L1)) ** 2)) / L1),
        "tm_score_norm_b": float(np.sum(1 / (1 + (d / d0_of(L2)) ** 2)) / L2),
        "tm_score_norm_min": float(tm),
        "seq_identity": float(ident / max(1, len(pairs))),
        "method": method,
        "elapsed_ms": round((time.time() - t0) * 1000, 1),
    }


# --------------------------------------------------------------------------------------------
# App
# --------------------------------------------------------------------------------------------
from contextlib import asynccontextmanager


@asynccontextmanager
async def _lifespan(app):
    app.state.phylo_request_limiter = CapacityLimiter(6)
    app.state.phylo_build_sem = threading.Semaphore(6)
    app.state.superpose_request_limiter = CapacityLimiter(2)
    app.state.superpose_fixed_limiter = CapacityLimiter(4)
    app.state.search_request_limiter = CapacityLimiter(2)
    _startup()
    yield


class AtlasGZipMiddleware(GZipMiddleware):
    async def __call__(self, scope, receive, send):
        is_head = scope.get("type") == "http" and scope.get("method") == "HEAD"

        async def send_response(message):
            if message["type"] == "http.response.start":
                headers = MutableHeaders(scope=message)
                if headers.get("content-encoding") == "identity":
                    # Mark negotiated identity bodies as handled while they pass through gzip middleware.
                    del headers["content-encoding"]
            elif is_head and message["type"] == "http.response.body":
                if message.get("more_body", False):
                    return
                message = {"type": "http.response.body", "body": b"", "more_body": False}
            await send(message)

        await super().__call__(scope, receive, send_response)


class PrivateAtlasAuth:
    def __init__(self, app, password: str, username: str | None):
        self.app = app
        self.password = password.encode()
        self.username = username.encode() if username is not None else None

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        scheme, _, token = Headers(scope=scope).get("authorization", "").partition(" ")
        valid = False
        if scheme.lower() == "basic":
            try:
                username, colon, password = base64.b64decode(token, validate=True).partition(b":")
                password_ok = hmac.compare_digest(password, self.password)
                username_ok = self.username is None or hmac.compare_digest(username, self.username)
                valid = bool(colon) and password_ok and username_ok
            except ValueError:
                pass
        if not valid:
            body = b"Unauthorized"
            path = scope.get("path", "")
            headers = {
                "WWW-Authenticate": 'Basic realm="AFDB-2M Protein Universe Atlas"',
                "Cache-Control": "no-store",
                "X-Robots-Tag": "noindex, nofollow",
                "Content-Length": str(len(body)),
            }
            if path in ("/api/usage", "/api/usage/"):
                headers["Referrer-Policy"] = "no-referrer"
            response = Response(
                b"" if scope.get("method") == "HEAD" else body,
                status_code=401,
                headers=headers,
            )
            await response(scope, receive, send)
            return

        async def private_response(message):
            if message["type"] == "http.response.start":
                headers = MutableHeaders(scope=message)
                cache = headers.get("cache-control")
                cache_tokens = {part.strip().lower() for part in cache.split(",")} if cache else set()
                if "no-store" not in cache_tokens:
                    headers["Cache-Control"] = (
                        cache.replace("public, ", "private, ") if cache and cache.startswith("public, ")
                        else "private, no-store"
                    )
                headers.add_vary_header("Authorization")
                if headers.get("x-robots-tag") is None:
                    headers["X-Robots-Tag"] = "noindex, nofollow"
            await send(message)

        await self.app(scope, receive, private_response)


def configure_private_auth(app: FastAPI) -> None:
    if password := os.environ.get("ATLAS_PASSWORD"):
        app.add_middleware(PrivateAtlasAuth, password=password, username=os.environ.get("ATLAS_USER"))


USAGE_STATS = UsageStats()
app = FastAPI(title="AFDB-2M Protein Universe Atlas", version="1.0", lifespan=_lifespan)
# JSON and static text use middleware compression unless the endpoint has already negotiated encoding.
app.add_middleware(AtlasGZipMiddleware, minimum_size=512, compresslevel=GZIP_LEVEL)
app.add_middleware(EdgeCacheMiddleware)
configure_private_auth(app)
# Outermost layers only observe or annotate ASGI headers; they do not buffer binary streaming bodies.
app.add_middleware(SeoHeadersMiddleware)
app.add_middleware(UsageStatsMiddleware, stats=USAGE_STATS)
BASE: Base | None = None
META_IDX: MetaIndex | None = None
STATE: State | None = None
CA: "CaStore | None" = None
SHARD3D: "Shard3DStore | None" = None
NEIGHBOR_BROWSE: "CompactNeighborBrowseStore | None" = None
INCOMING_DOMAIN: "IncomingDomainStore | None" = None
PHYLO: PhyloStore | None = None
_state_lock = threading.Lock()
_started = time.time()


def state() -> State:
    if STATE is None:
        raise HTTPException(503, "atlas still loading")
    return STATE


def current_sigs() -> dict:
    N = BASE.N
    s = {}
    if file_ready(COORDS, N * 24):
        s["coords"] = file_sig(COORDS)
    if file_ready(CLUSTERS, N):
        s["cluster16"] = file_sig(CLUSTERS)
    if file_ready(DEG, N * 4):
        s["deg_snorm8"] = file_sig(DEG)
    if file_ready(TOP_TIDS, N * K_TOP * 4) and file_ready(TOP_SCORES, N * K_TOP * 4):
        s["top32"] = file_sig(TOP_TIDS) + "/" + file_sig(TOP_SCORES)
        if file_ready(TOP_TM_Q, N * K_TOP * 4) and file_ready(TOP_LRLDDT_Q, N * K_TOP * 4):
            s["top32"] += "/" + file_sig(TOP_TM_Q)
    if file_ready(PLDDT, N * 16):
        s["plddt"] = file_sig(PLDDT)
    if (sig := continent_sig()) is not None:
        s["continents"] = sig
    return s


def maybe_reload(force: bool = False) -> bool:
    global STATE
    with _state_lock:
        if STATE is not None and not force:
            sigs = current_sigs()
            if sigs == STATE.sigs:
                return False
            if {k: v for k, v in sigs.items() if k != "continents"} == {
                k: v for k, v in STATE.sigs.items() if k != "continents"
            }:
                # Keep the point version, buffers and immutable URLs for annotation-only edits.
                new = copy(STATE)
                new.load_continents(sigs.get("continents"))
                STATE = new
                return True
        v = 1 if STATE is None else STATE.version + 1
        new = State(BASE, v, META_IDX)
        new.build_wire()
        t0 = time.time()
        # Have the live v2 gzip buffers ready before the swap; Brotli finishes in the background.
        list(_zpool.map(lambda b: b.ensure("gzip"), new.blobs.values()))
        new.wire_gzip_s = time.time() - t0
        STATE = new

        if brotli is not None:
            for k in ("preview_v2", "full_v2"):
                _zpool.submit(new.blobs[k].ensure, "br")
        log(f"wire v{v}: content_sig {new.content_sig}; raw build {new.wire_build_s:.2f}s, v2 gzip ready in "
            f"{new.wire_gzip_s:.2f}s")
        return True


def watcher() -> None:
    while True:
        time.sleep(POLL_S)
        try:
            if maybe_reload():
                log(f"reloaded -> v{STATE.version}")
        except Exception as e:  # keep serving the previous state
            log(f"watcher error: {e!r}")


def _open_ca_store() -> None:
    global CA
    try:
        CA = CaStore(BASE, CA_DB)
    except Exception as e:  # noqa: BLE001 - fall back to PDB parsing
        CA = None
        log(f"ca store unavailable ({e!r}); /api/ca + /api/superpose read PDB files")


class Shard3DStore:
    """Zero-RAM-bloat random-access reader for all 2.70B conformal Stage-3 3D alignments (32 shards)."""

    def __init__(self, shards_dir: Path, idx_path: Path):
        self.shards_dir = shards_dir
        z = np.load(idx_path)
        self.shard_of = z["shard_of"]
        self.off_of = z["off_of"]
        self.cnt_of = z["cnt_of"]
        self.total_edges = int(z["total_edges"])
        self._fds: dict[tuple[int, str], int] = {}
        self._lock = threading.Lock()

    def _fd(self, sid: int, suffix: str) -> int:
        key = (sid, suffix)
        fd = self._fds.get(key)
        if fd is not None:
            return fd
        with self._lock:
            fd = self._fds.get(key)
            if fd is None:
                fd = os.open(self.shards_dir / f"shard_{sid:02d}.{suffix}", os.O_RDONLY)
                self._fds[key] = fd
        return fd

    def _read_arr(self, sid: int, suffix: str, dtype, off: int, n: int) -> np.ndarray:
        if n <= 0:
            return np.empty(0, dtype=dtype)
        itemsize = np.dtype(dtype).itemsize
        raw = os.pread(self._fd(sid, suffix), n * itemsize, off * itemsize)
        return np.frombuffer(raw, dtype=dtype).copy()

    def count(self, dom_id: int) -> int:
        return int(self.cnt_of[dom_id]) if int(self.shard_of[dom_id]) < 32 else 0

    def pair_span(self, q_id: int, t_id: int) -> tuple[int, int, int, int, float] | None:
        """Return (q_start, q_end, t_start, t_end, tm_max) for edge (q_id -> t_id), or None."""
        if not 0 <= q_id < len(self.shard_of):
            return None
        sid, cnt = int(self.shard_of[q_id]), int(self.cnt_of[q_id])
        if sid >= 32 or cnt == 0:
            return None
        off = int(self.off_of[q_id])
        try:
            tids = self._read_arr(sid, "tids.u32", np.uint32, off, cnt)
            hits = np.flatnonzero(tids == np.uint32(t_id))
            if len(hits) == 0:
                return None
            idx = off + int(hits[0])
            q0 = int(self._read_arr(sid, "q_start.u16", np.uint16, idx, 1)[0])
            q1 = int(self._read_arr(sid, "q_end.u16", np.uint16, idx, 1)[0])
            t0 = int(self._read_arr(sid, "t_start.u16", np.uint16, idx, 1)[0])
            t1 = int(self._read_arr(sid, "t_end.u16", np.uint16, idx, 1)[0])
            tm_q = float(self._read_arr(sid, "tm.f32", np.float32, idx, 1)[0])
            tm_t = float(self._read_arr(sid, "tm_t.f32", np.float32, idx, 1)[0])
            return q0, q1, t0, t1, max(tm_q, tm_t)
        except (OSError, IndexError, ValueError):
            return None

    def domain_edges(self, dom_id: int) -> dict[str, np.ndarray] | None:
        if not 0 <= dom_id < len(self.shard_of):
            return None
        sid, cnt = int(self.shard_of[dom_id]), int(self.cnt_of[dom_id])
        if sid >= 32 or cnt == 0:
            return None
        off = int(self.off_of[dom_id])
        columns = {
            "tids": ("tids.u32", "<u4"), "tm_q": ("tm.f32", "<f4"), "tm_t": ("tm_t.f32", "<f4"),
            "lr_q": ("lddt.f32", "<f4"), "lr_t": ("lrlddt_t.f32", "<f4"),
            "k": ("k.u16", "<u2"), "kh": ("kh.u16", "<u2"),
            "q_start": ("q_start.u16", "<u2"), "q_end": ("q_end.u16", "<u2"),
            "t_start": ("t_start.u16", "<u2"), "t_end": ("t_end.u16", "<u2"),
        }
        return {key: self._read_arr(sid, suffix, dtype, off, cnt)
                for key, (suffix, dtype) in columns.items()}

    def summary(self, dom_id: int) -> tuple[int, int, list[float]]:
        sid = int(self.shard_of[dom_id])
        if sid >= 32:
            return 0, 0, []
        off, cnt = int(self.off_of[dom_id]), int(self.cnt_of[dom_id])
        tm = self._read_arr(sid, "tm.f32", np.float32, off, cnt)
        n_ge05 = int(np.count_nonzero(tm >= 0.5))
        if cnt <= 64:
            prof = [round(float(x), 3) for x in tm]
        else:
            idx = np.linspace(0, cnt - 1, 64, dtype=np.int32)
            prof = [round(float(tm[k]), 3) for k in idx]
        return cnt, n_ge05, prof

    def slice_neighbors(self, dom_id: int, offset: int, limit: int, base: Base, s: "State") -> tuple[list[dict], int]:
        sid = int(self.shard_of[dom_id])
        if sid >= 32:
            return [], 0
        off, cnt = int(self.off_of[dom_id]), int(self.cnt_of[dom_id])
        a = max(0, min(offset, cnt))
        n = max(0, min(limit, cnt - a))
        if n == 0:
            return [], cnt
        base_off = off + a
        tids = self._read_arr(sid, "tids.u32", np.uint32, base_off, n)
        scores = self._read_arr(sid, "scores3d.f32", np.float32, base_off, n)
        tm_q = self._read_arr(sid, "tm.f32", np.float32, base_off, n)
        tm_t = self._read_arr(sid, "tm_t.f32", np.float32, base_off, n)
        ld_q = self._read_arr(sid, "lddt.f32", np.float32, base_off, n)
        k_aln = self._read_arr(sid, "k.u16", np.uint16, base_off, n)
        lq = float(base.L[dom_id])
        out = []
        for idx in range(n):
            tid = int(tids[idx])
            lt = float(base.L[tid])
            sc = float(scores[idx])
            rec = bool(s.top_t is not None and dom_id in s.top_t[tid])
            out.append({
                "rank": a + idx + 1, "dom_id": tid, "score": sc,
                "s_norm": round(sc / (max(lq * lt, 1.0) ** 0.5), 3),
                "tm_q": round(float(tm_q[idx]), 3),
                "tm_t": round(float(tm_t[idx]), 3),
                "lrlddt_q": round(float(ld_q[idx]), 3),
                "k_aln": int(k_aln[idx]),
                "reciprocal": rec,
            })
        return out, cnt


class CompactNeighborBrowseStore:
    """Full per-protein summaries and capped neighbor rows for random-access browsing."""

    _header = struct.Struct("<8sQQQQQQQ")
    _summary_record = struct.Struct("<II64H")
    _edge_record = struct.Struct("<IfHHHH")
    _metric_scale = 10000
    _profile_scale = 1000

    def __init__(self, atlas_dir: Path, expected_n: int | None = None):
        fd = os.open(atlas_dir / "neighbor_browse.bin", os.O_RDONLY)
        self._fd: int | None = fd
        try:
            header = os.pread(fd, self._header.size, 0)
            if len(header) != self._header.size:
                raise ValueError("truncated compact neighbor browse header")
            (magic, self.n_proteins, self.max_k, self.total_edges, self.stored_edges,
             offsets_off, self._summary_off, self._edges_off) = self._header.unpack(header)
            if magic != b"0PNB01\0\0":
                raise ValueError("invalid compact neighbor browse magic")
            if expected_n is not None and self.n_proteins != expected_n:
                raise ValueError("compact neighbor browse protein count does not match atlas")
            if self.stored_edges > self.total_edges:
                raise ValueError("compact neighbor browse stored edge count exceeds total edge count")

            offset_count = self.n_proteins + 1
            offsets_bytes = offset_count * 8
            if (offsets_off != self._header.size or self._summary_off != offsets_off + offsets_bytes
                    or self._edges_off != self._summary_off + self.n_proteins * self._summary_record.size):
                raise ValueError("invalid compact neighbor browse section offsets")
            file_size = self._edges_off + self.stored_edges * self._edge_record.size
            if os.fstat(fd).st_size != file_size:
                raise ValueError("incorrect file size for neighbor_browse.bin")

            offsets = os.pread(fd, offsets_bytes, offsets_off)
            if len(offsets) != offsets_bytes:
                raise ValueError("truncated compact neighbor browse offsets")
            self.offsets = np.frombuffer(offsets, dtype="<u8")
            if (self.offsets[0] != 0 or int(self.offsets[-1]) != self.stored_edges
                    or np.any(self.offsets[1:] < self.offsets[:-1])):
                raise ValueError("invalid compact neighbor browse offsets")
            if self.n_proteins and int(np.diff(self.offsets).max()) > self.max_k:
                raise ValueError("compact neighbor browse query edge count exceeds max_k")
        except BaseException:
            self.close()
            raise

    def close(self) -> None:
        fd, self._fd = self._fd, None
        if fd is not None:
            os.close(fd)

    def _read(self, size: int, offset: int) -> bytes:
        fd = self._fd
        if fd is None:
            raise OSError("compact neighbor browse store is closed")
        raw = os.pread(fd, size, offset)
        if len(raw) != size:
            raise OSError(f"short read of neighbor_browse.bin at byte {offset}")
        return raw

    def _read_summary(self, dom_id: int) -> bytes:
        if not 0 <= dom_id < self.n_proteins:
            raise IndexError(dom_id)
        size = self._summary_record.size
        return self._read(size, self._summary_off + dom_id * size)

    def summary(self, dom_id: int) -> tuple[int, int, list[float]]:
        cnt, n_tm05, *profile = self._summary_record.unpack(self._read_summary(dom_id))
        if cnt == 0:
            return 0, 0, []
        return cnt, n_tm05, [round(value / self._profile_scale, 3) for value in profile[:cnt]]

    def slice_neighbors(self, dom_id: int, offset: int, limit: int, base: Base, s: "State") -> tuple[list[dict], int]:
        cnt, = struct.unpack_from("<I", self._read_summary(dom_id))
        start, end = map(int, self.offsets[dom_id:dom_id + 2])
        stored_count = end - start
        first = max(0, min(offset, stored_count))
        page_count = max(0, min(limit, stored_count - first))
        if page_count == 0:
            return [], cnt
        size = self._edge_record.size
        raw = self._read(page_count * size, self._edges_off + (start + first) * size)
        lq = float(base.L[dom_id])
        out = []
        for idx, (tid, sc, tm_q, tm_t, ld_q, k_aln) in enumerate(self._edge_record.iter_unpack(raw)):
            if not 0 <= tid < len(base.L):
                continue
            if not math.isfinite(sc):
                sc = 0.0
            lt = float(base.L[tid])
            out.append({
                "rank": first + idx + 1, "dom_id": tid, "score": sc,
                "s_norm": round(sc / (max(lq * lt, 1.0) ** 0.5), 3),
                "tm_q": round(tm_q / self._metric_scale, 3),
                "tm_t": round(tm_t / self._metric_scale, 3),
                "lrlddt_q": round(ld_q / self._metric_scale, 3),
                "k_aln": k_aln,
                "reciprocal": bool(s.top_t is not None and dom_id in s.top_t[tid]),
            })
        return out, cnt


def _open_shard3d_store() -> None:
    global SHARD3D
    if SHARD3D_IDX.exists() and (SHARDS_3D / "shard_00.tm.f32").exists():
        try:
            SHARD3D = Shard3DStore(SHARDS_3D, SHARD3D_IDX)
            log(f"shard3d store: {SHARD3D.total_edges:,} exact 3D alignments indexed across 32 shards")
        except Exception as e:
            log(f"shard3d store unavailable: {e!r}")
            SHARD3D = None


def _open_neighbor_browse_store() -> None:
    global NEIGHBOR_BROWSE
    if NEIGHBOR_BROWSE is not None:
        NEIGHBOR_BROWSE.close()
        NEIGHBOR_BROWSE = None
    try:
        if (ATLAS / "neighbor_browse.bin").exists():
            NEIGHBOR_BROWSE = CompactNeighborBrowseStore(ATLAS, BASE.N)
            log(f"compact neighbor browse store: up to {NEIGHBOR_BROWSE.max_k:,} hits per protein, "
                f"{NEIGHBOR_BROWSE.stored_edges:,} stored alignments of {NEIGHBOR_BROWSE.total_edges:,} total")
    except (OSError, ValueError) as e:
        log(f"compact neighbor browse store unavailable: {e!r}")
    if _browse_store() is None:
        log(f"deep neighbor browsing (>{K_TOP} hits) is unavailable; only top-{K_TOP} tables are loaded")


def _browse_store() -> Shard3DStore | CompactNeighborBrowseStore | None:
    return SHARD3D if SHARD3D is not None else NEIGHBOR_BROWSE


def _browse_cap(store: Shard3DStore | CompactNeighborBrowseStore | None) -> int:
    return min(MAX_NEIGHBORS_BROWSE, int(getattr(store, "max_k", MAX_NEIGHBORS_BROWSE)))


def _open_incoming_domain_store() -> None:
    global INCOMING_DOMAIN
    if INCOMING_DOMAIN is not None:
        INCOMING_DOMAIN.close()
    INCOMING_DOMAIN = None
    if IncomingDomainStore is not None:
        try:
            INCOMING_DOMAIN = IncomingDomainStore(ATLAS, BASE.N)
            log(f"incoming domain store: {INCOMING_DOMAIN.n_edges:,} alignments indexed")
        except (OSError, ValueError, KeyError) as e:
            log(f"incoming domain store unavailable: {e!r}")


def _startup() -> None:
    global BASE, META_IDX, PHYLO
    t0 = time.time()
    BASE = Base()
    META_IDX = None
    if MetaIndex is not None:
        try:
            META_IDX = MetaIndex(ATLAS, PDB_DIR, BASE)
        except Exception as e:
            log(f"protein metadata unavailable: {e!r}")
    _open_ca_store()
    _open_shard3d_store()
    _open_neighbor_browse_store()
    _open_incoming_domain_store()
    PHYLO = None
    if PhyloStore is not None:
        try:
            PHYLO = PhyloStore(PHYLO_DIR)
            phylo_counts(PHYLO)
        except Exception as e:
            PHYLO = None
            log(f"phylogeny unavailable: {e!r}")
    maybe_reload(force=True)
    log(f"ready in {time.time() - t0:.2f}s")
    threading.Thread(target=watcher, daemon=True).start()

    def _warm():
        try:
            bookmarks()
        except Exception as e:
            log(f"bookmark warm-up failed: {e!r}")
    threading.Thread(target=_warm, daemon=True).start()


def blob_response(request: Request, blob: Blob, s: State, v: str | None, sig: str | None = None) -> Response:
    """Pre-compressed binary body. `?v=<content_sig>` (current) -> immutable for a year; otherwise no-cache +
    ETag revalidation. br if accepted, else gzip, else identity; 304 on a matching If-None-Match."""
    ae = parse_accept_encoding(request.headers.get("accept-encoding"))
    lazy_points = blob.name in ("preview", "full", "view_v2_1", "view_v2_2")
    if "br" in ae and brotli is not None and (
        "br" in blob.enc or (lazy_points and ("gzip" not in ae or blob.path("br").is_file()))
    ):
        enc = "br"
    else:
        enc = "gzip" if "gzip" in ae else None
    sig = s.content_sig if sig is None else sig
    headers = {"Cache-Control": IMMUTABLE if v == sig else "no-cache",
               "Vary": "Accept-Encoding", "ETag": blob.etag(enc), "X-Atlas-Version": str(s.version),
               "X-Content-Sig": sig, "X-Raw-Bytes": str(len(blob.raw)),
               "Access-Control-Expose-Headers": "X-Raw-Bytes, X-Content-Sig, X-Atlas-Version"}
    inm = request.headers.get("if-none-match")
    if inm:
        tags = {t.strip().removeprefix("W/") for t in inm.split(",")}
        if "*" in tags or any(t.startswith(f'"{blob.hash}.') for t in tags):
            return Response(status_code=304, headers=headers)
    body = blob.raw if enc is None else blob.ensure(enc)
    headers["Content-Encoding"] = enc or "identity"
    return Response(content=body, media_type="application/octet-stream", headers=headers)


@app.get("/api/points/preview")
def points_preview(request: Request, v: str | None = None):
    s = state()
    return blob_response(request, s.blob("preview"), s, v)


@app.get("/api/points/full")
def points_full(request: Request, v: str | None = None):
    s = state()
    return blob_response(request, s.blob("full"), s, v)


@app.get("/api/points/preview_v2")
def points_preview_v2(request: Request, v: str | None = None):
    """View-0 only: ~62k stratified proteins + top-2k hubs, Morton-sorted, delta/byte-shuffled (AFDBPTS2)."""
    s = state()
    return blob_response(request, s.blob("preview_v2"), s, v)


@app.get("/api/points/full_v2")
def points_full_v2(request: Request, v: str | None = None):
    """View-0 only: all 2,026,453 proteins in View-0 Morton order (AFDBPTS2)."""
    s = state()
    return blob_response(request, s.blob("full_v2"), s, v)


@app.get("/api/points/view_v2/{view_id}")
def points_view_v2(view_id: int, request: Request, v: str | None = None):
    """int16 [N, 2] positions of view 1 or 2 in exactly the full_v2 (View-0 Morton) vertex order."""
    if view_id not in (1, 2):
        raise HTTPException(400, "view_id must be 1 or 2 (view 0 is inside full_v2)")
    s = state()
    return blob_response(request, s.blob(f"view_v2_{view_id}"), s, v)


@app.get("/api/points/kingdom_v2")
def points_kingdom_v2(request: Request, v: str | None = None, human: bool = False):
    """One taxonomy byte per full_v2 point. The optional human mask keeps domain codes intact."""
    s = state()
    return blob_response(request, s.blob("human_v2" if human else "kingdom_v2"), s, v, s.kingdom_sig)


@app.get("/api/points/roles_v2")
def points_roles_v2(request: Request, v: str | None = None):
    s = state()
    if s.roles_p is None:
        raise HTTPException(404, "network roles unavailable")
    return blob_response(request, s.blob("roles_v2"), s, v, s.roles_sig)


@app.get("/api/pick_roles")
def pick_roles(x: float = 0.0, y: float = 0.0, r: float = 0.01, min_len: int = 0, max_len: int = 65535,
               min_deg: int = 0, min_plddt: float = 0.0, cluster: int = -1, kingdom: int = -1):
    s = state()
    if s.roles_p is None:
        raise HTTPException(404, "network roles unavailable")
    if not all(math.isfinite(v) for v in (x, y, r)) or not (0 <= x <= 1 and 0 <= y <= 1):
        raise HTTPException(400, "coordinates must be between 0 and 1 and radius must be finite")
    r = min(max(r, 1e-5), 0.25)
    t0 = time.perf_counter()
    hit, n_cand = s.pick_roles(x, y, r, min_len=min_len, max_len=max_len, min_deg=min_deg, min_plddt=min_plddt,
                               cluster=cluster, kingdom=kingdom)
    out = None
    if hit is not None:
        i, dist = hit
        out = {**s.brief(i), "dist": dist, "bridge_p": s.bridge_score(i)}
    return {"hit": out, "n_candidates": n_cand, "ms": round((time.perf_counter() - t0) * 1000, 3),
            "version": s.version}


@app.get("/api/pick")
def pick(view: int = 0, x: float = 0.0, y: float = 0.0, r: float = 0.01, min_len: int = 0, max_len: int = 65535,
         min_deg: int = 0, min_plddt: float = 0.0, cluster: int = -1, kingdom: int = -1):
    s = state()
    if not 0 <= view < len(VIEWS):
        raise HTTPException(400, "view must be 0, 1 or 2")
    r = float(min(max(r, 1e-5), 0.25))
    t0 = time.perf_counter()
    hit, n_cand = s.pick(view, x, y, r, min_len=min_len, max_len=max_len, min_deg=min_deg, min_plddt=min_plddt,
                         cluster=cluster, kingdom=kingdom)
    ms = (time.perf_counter() - t0) * 1000
    if hit is None:
        return {"hit": None, "n_candidates": n_cand, "ms": round(ms, 3), "version": s.version}
    i, dist = hit
    out = s.brief(i)
    out["dist"] = dist
    return {"hit": out, "n_candidates": n_cand, "ms": round(ms, 3), "version": s.version}


@app.get("/api/labels")
def labels(view: int = 0, x0: float = -1.25, y0: float = -1.25, x1: float = 1.25, y1: float = 1.25,
           limit: int = 24, min_len: int = 0, max_len: int = 65535, min_deg: int = 0, min_plddt: float = 0.0,
           cluster: int = -1, kingdom: int = -1):
    """Strongest hubs inside a viewport (semantic-zoom star labels)."""
    s = state()
    if not 0 <= view < len(VIEWS):
        raise HTTPException(400, "view must be 0, 1 or 2")
    limit = int(min(max(limit, 1), 200))
    flt = dict(min_len=min_len, max_len=max_len, min_deg=min_deg, min_plddt=min_plddt, cluster=cluster, kingdom=kingdom)
    g = s.grid[view]
    if s.count_in_box(view, x0, y0, x1, y1) > 60000:
        # wide view: walk hubs in degree order, stop once `limit` pass the bbox + filters
        picked, n_seen, CH = [], 0, 65536
        while n_seen < s.base.N and len(picked) < limit:
            ids = s.hub_order[n_seen:n_seen + CH]
            n_seen += len(ids)
            CH = min(CH * 2, 1 << 20)
            xs, ys = g["x"][ids], g["y"][ids]
            m = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1) & s.filter_mask(ids, **flt)
            picked.extend(ids[m][: limit - len(picked)].tolist())
        return {"labels": s.briefs(picked), "n_in_view": None, "mode": "hub_scan"}
    ids, xs, ys = s.candidates(view, x0, y0, x1, y1)
    if len(ids) == 0:
        return {"labels": []}
    m = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1) & s.filter_mask(ids, **flt)
    ids = ids[m]
    if len(ids) == 0:
        return {"labels": []}
    d = s.deg[ids]
    top = ids[np.argsort(-d, kind="stable")[:limit]] if len(ids) > limit else ids[np.argsort(-d)]
    return {"labels": s.briefs(top.tolist()), "n_in_view": int(len(ids))}


@app.get("/api/protein/{query}")
def protein(query: str, background_tasks: BackgroundTasks):
    s = state()
    i = BASE.resolve(query)
    t0 = time.perf_counter()
    nb, mode = s.neighbours(i)
    ids = [i] + [d["dom_id"] for d in nb]
    cached = s.cached_meta(ids)
    for d in nb:
        d.update(s.brief(d["dom_id"], cached.get(d["dom_id"], {})))
    entry = cached.get(i, {})
    out = s.brief(i, entry)
    acc = out["uniprot"]
    phylo_summary = None
    if PHYLO is not None:
        # Reuse the inspector's metadata batch for family representatives already
        # among its neighbors. Other representatives still use the normal cache.
        inspected = set(ids)
        phylo_state = copy(s)

        def phylo_meta(wanted):
            local = {j: cached[j] for j in wanted if j in cached}
            missing = [j for j in wanted if j not in inspected]
            return local | s.cached_meta(missing)

        phylo_state.cached_meta = phylo_meta
        phylo_summary = PHYLO.protein_phylo_summary(i, phylo_state)
    out.update({
        "gene": entry.get("gene"), "function_note": entry.get("function_note"), "bridge_p": s.bridge_score(i),
        "id": i, "max_s": float(BASE.q["q_max"][i]), "c_row": float(BASE.q["q_min"][i]),
        "sw_quantiles": {k: float(BASE.q[k][i]) for k in ("q_max", "q_r10", "q_r100", "q_r1000", "q_r10k", "q_min")},
        "plddt_stats": None if s.plddt_stats is None else dict(zip(
            ["mean_plddt", "frac_ge70", "frac_lt50", "mean_conf"], [float(v) for v in s.plddt_stats[i]])),
        "neighbors": nb, "neighbor_mode": mode, "neighbor_source": s.sources["top32"],
        "deg_source": s.sources["deg_snorm8"],
        "afdb_url": f"https://alphafold.ebi.ac.uk/entry/{acc}",
        "uniprot_url": f"https://www.uniprot.org/uniprotkb/{acc}",
        "has_pdb": (PDB_DIR / f"{acc}.pdb").exists(),
        "phylo": phylo_summary,
    })
    browse = _browse_store()
    cap = _browse_cap(browse)
    deep_browse_available = browse is not None and cap > 0
    if deep_browse_available:
        tot3d, n_tm05, tm_prof = browse.summary(i)
        out["total_3d_alignments"] = tot3d
        out["n_tm_ge_05"] = n_tm05
        out["tm_profile"] = tm_prof
    else:
        out["total_3d_alignments"] = len(nb)
        out["n_tm_ge_05"] = sum(1 for d in nb if (d.get("tm_q") or 0) >= 0.5)
        out["tm_profile"] = [round(float(d["tm_q"]), 3) for d in nb if d.get("tm_q") is not None]
    out["deep_browse_available"] = deep_browse_available
    out["browse_cap"] = cap
    out["has_more"] = deep_browse_available and len(nb) < min(out["total_3d_alignments"], cap)
    if CA is not None:
        background_tasks.add_task(_queue_ca_warm, CA, ids)
    out["ms"] = round((time.perf_counter() - t0) * 1000, 2)
    return out


DiscoveryKind = Literal["luca", "crispr", "nesting", "invisible_sites", "ultra_stasis", "fusions", "novel", "largest"]


def phylo_store() -> PhyloStore:
    if PHYLO is None:
        raise HTTPException(503, "Phylogeny data is unavailable")
    return PHYLO


async def _cached_phylo_response(request: Request, key: tuple, build, *, align: bool = True) -> Response:
    """Serve a serialized payload. Duplicate cold requests wait without consuming extra build slots."""
    bodies = _json_cache.get(key)
    if bodies is None:
        sem = getattr(request.app.state, "phylo_build_sem", None) if align else None
        try:
            bodies = await to_thread.run_sync(_json_cache.get_or_build, key, build, sem)
        except DeepResiduesUnavailable as e:
            raise HTTPException(503, str(e)) from e
    return _json_cached_response(request, *bodies)


@app.get("/api/phylo/discoveries")
def phylo_discoveries(kind: DiscoveryKind = "luca", limit: int = 40, offset: int = Query(0, ge=0)):
    store = phylo_store()
    try:
        return store.list_discoveries(kind=kind, limit=min(max(limit, 1), 100), offset=offset, s=state())
    except KeyError as e:
        if kind == "crispr" and e.args == (kind,):
            raise HTTPException(503, "CRISPR discovery data is unavailable") from e
        raise


@app.get("/api/phylo/search")
def phylo_search(q: str = Query(..., min_length=1), limit: int = 25):
    store = phylo_store()
    return store.search_families(q.strip(), limit=min(max(limit, 1), 60), s=state()) if q.strip() else []


@app.get("/api/phylo/family/{family_id}")
async def phylo_family(request: Request, family_id: str, highlight: str | None = None, limit: int = 24):
    store = phylo_store()
    s = state()
    dom_id = BASE.resolve(highlight) if highlight is not None else None
    family_key = family_id.strip()
    limit = min(max(limit, 4), 32)
    aligned = family_key.startswith(("deep:", "nb:"))
    build = partial(store.get_family, family_id, s, highlight_dom_id=dom_id)
    if family_key.startswith("deep:"):
        build = partial(build, shards=SHARD3D, incoming=INCOMING_DOMAIN, ca_store=CA, max_hits=limit)
    try:
        return await _cached_phylo_response(request, ("family", s.version, family_key, dom_id, limit), build, align=aligned)
    except KeyError:
        raise HTTPException(404, "Structural family not found") from None


@app.get("/api/phylo/family/{family_id}/export")
async def phylo_family_export(request: Request, family_id: str, limit: int = 24):
    """Download a reproducible ZIP bundle (Newick trees, MSA when available, column tracks, member scores)."""
    store = phylo_store()
    s = state()
    family_key = family_id.strip()
    is_deep = family_key.startswith("deep:")
    is_nb = family_key.startswith("nb:")
    aligned = is_deep or is_nb
    effective_limit = min(max(limit, 4), 32) if is_deep else (min(max(limit, 2), 24) if is_nb else None)
    cache_key = ("export", s.version, family_key, effective_limit)
    entry = _export_cache.get(cache_key)
    if entry is None:
        build = partial(store.build_family_export, family_id, s)
        if is_deep:
            build = partial(build, shards=SHARD3D, incoming=INCOMING_DOMAIN, ca_store=CA, max_hits=effective_limit)
        elif is_nb:
            build = partial(build, max_hits=effective_limit)
        sem = getattr(request.app.state, "phylo_build_sem", None) if aligned else None
        try:
            entry = await to_thread.run_sync(_export_cache.get_or_build, cache_key, build, sem)
        except KeyError:
            raise HTTPException(404, "Structural family not found") from None
        except DeepResiduesUnavailable as e:
            raise HTTPException(503, str(e)) from e

    filename, payload, etag = entry
    headers = {
        "Content-Disposition": f'attachment; filename="{filename}"',
        "ETag": etag,
        "Content-Encoding": "identity",
    }
    inm = request.headers.get("if-none-match")
    if inm:
        tags = {t.strip().removeprefix("W/") for t in inm.split(",")}
        if "*" in tags or etag in tags:
            return Response(status_code=304, headers=headers)
    return Response(content=payload, media_type="application/zip", headers=headers)


@app.get("/api/phylo/protein/{query}")
async def phylo_protein(request: Request, query: str):
    phylo_store()
    s = state()
    dom_id = s.base.resolve(query)
    return await _cached_phylo_response(request, ("protein", s.version, dom_id), partial(_phylo_protein, dom_id, s))


def _phylo_protein(dom_id: int, s: State):
    store = phylo_store()
    summary = store.protein_phylo_summary(dom_id, s)
    target_fid = summary["family_id"]
    has_neighborhoods = hasattr(store, "build_neighborhood_phylo")
    if not has_neighborhoods and target_fid is None:
        target_fid = (summary.get("nearest_family") or {}).get("family_id")
    family = store.get_family(target_fid, s, highlight_dom_id=dom_id) if target_fid is not None else None
    use_neighborhood = has_neighborhoods and (family is None or family["n_members"] < 8)
    return {
        "protein": s.brief(dom_id, s.cached_meta([dom_id]).get(dom_id, {})),
        "phylo": summary,
        "family": family,
        "neighborhood": store.build_neighborhood_phylo(dom_id, s, max_members=24) if use_neighborhood else None,
        "default_mode": "neighborhood" if use_neighborhood else "family",
    }


@app.get("/api/phylo/neighborhood/{query}")
async def phylo_neighborhood(request: Request, query: str, limit: int = 24):
    store = phylo_store()
    if not hasattr(store, "build_neighborhood_phylo"):
        raise HTTPException(503, "3D neighborhood alignments are unavailable")
    s = state()
    dom_id = s.base.resolve(query)
    limit = min(max(limit, 4), 32)
    return await _cached_phylo_response(request, ("neighborhood", s.version, dom_id, limit),
                                        partial(store.build_neighborhood_phylo, dom_id, s, max_members=limit))


@app.get("/api/phylo/deep/{query}")
async def phylo_deep(request: Request, query: str, limit: int = 24):
    store = phylo_store()
    s = state()
    dom_id = s.base.resolve(query)
    limit = min(max(limit, 4), 32)
    incoming = INCOMING_DOMAIN
    incoming_sig = getattr(incoming, "sig", getattr(incoming, "signature", None))
    return await _cached_phylo_response(request, ("deep", s.version, dom_id, limit, incoming_sig),
                                        partial(store.build_deep_phylo, dom_id, s, SHARD3D, incoming, CA, limit))


@app.get("/api/protein/{query}/neighbors")
def protein_neighbors(query: str, offset: int = Query(32, ge=0), limit: int = Query(100, ge=1, le=500)):
    s = state()
    i = BASE.resolve(query)
    browse = _browse_store()
    cap = _browse_cap(browse)
    deep_browse_available = browse is not None and cap > 0
    offset = min(offset, cap)
    limit = min(limit, cap - offset)
    nb, total = browse.slice_neighbors(i, offset, limit, BASE, s) if deep_browse_available else ([], 0)
    cached = s.cached_meta([d["dom_id"] for d in nb])
    for d in nb:
        d.update(s.brief(d["dom_id"], cached.get(d["dom_id"], {})))
    # Invalid targets can be skipped within the requested range of ranks.
    browsable_count = min(total, cap)
    consumed = min(limit, max(0, browsable_count - offset)) if browse is not None else 0
    has_more = browse is not None and offset + consumed < browsable_count
    return {"neighbors": nb, "offset": offset, "limit": limit, "total": total, "browse_cap": cap,
            "has_more": has_more, "deep_browse_available": deep_browse_available}


@app.get("/api/protein/{query}/ego_graph")
def protein_ego_graph(query: str, limit: int = 32):
    s = state()
    i = BASE.resolve(query)
    if graph_metrics is None or s.top_tm_q is None:
        raise HTTPException(404, "neighborhood graph unavailable")
    graph = graph_metrics.build_ego_graph(i, s, max_nodes=min(max(limit, 8), 32))
    if graph is None:
        raise HTTPException(404, "neighborhood graph unavailable")
    return graph


@app.get("/api/continent_network")
def continent_network():
    net = state().continent_net
    if net is None:
        raise HTTPException(404, "continent network unavailable")
    return net


@app.get("/api/descriptions")
def descriptions(ids: str = Query(..., max_length=1024)):
    s = state()
    tokens = [token.strip() for token in ids.split(",") if token.strip()]
    if len(tokens) > 40:
        raise HTTPException(400, "request descriptions for at most 40 proteins")
    resolved = {}
    for token in tokens:
        try:
            i = s.base.resolve(token)
        except HTTPException:  # one missing protein must not discard the other descriptions
            continue
        resolved[i] = s.base.name(i)
    if not resolved:
        return {"items": {}}
    if s.meta is not None:
        entries = s.meta.get_descriptions(list(resolved), max_pdb_reads=36, timeout_s=0.6)
    else:
        jobs = {_description_pool.submit(read_pdb_title, acc): i for i, acc in resolved.items()}
        done, pending = wait(jobs, timeout=0.6)
        for job in pending:
            job.cancel()
        entries = {jobs[job]: {"title": job.result()} for job in done}
    fields = ("title", "gene", "organism", "superkingdom_name", "function_note")
    return {"items": {acc: {field: entry.get(field) for field in fields}
                      for i, acc in resolved.items() if (entry := entries.get(i))}}


@app.get("/api/uniprot/{uniprot}")
def uniprot_entry(uniprot: str):
    s = state()
    acc = safe_acc(uniprot)
    i = s.base.lookup(acc)
    if i is None:
        raise HTTPException(404, "protein not found in the atlas")
    if s.meta is None:
        return JSONResponse(
            {"title": None, "gene": None, "organism": None, "function_note": None, "source": None},
            headers={"Cache-Control": "no-store"},
        )
    data = s.meta.fetch_uniprot_entry(i, acc, timeout_s=2.5)
    src = data.get("source") if isinstance(data, dict) else None
    headers = cache_headers(_CACHE_DATASET) if src not in (None, "unavailable") else {"Cache-Control": "no-store"}
    return JSONResponse(data, headers=headers)


def _run_search(q: str, limit: int) -> dict:
    s = state()
    limit = int(min(max(limit, 1), 200))
    t0 = time.perf_counter()
    term = q.strip()
    if not term:
        results = []
    elif term.isdigit() and len(term) <= 16 and 0 <= int(term) < BASE.N:
        results = s.briefs([int(term)])
    elif s.meta is not None:
        hits = s.meta.search(term, limit=limit, allow_remote=False)
        results = [{**s.brief(int(hit["dom_id"]), hit),
                    **{k: hit[k] for k in ("title", "gene", "organism", "superkingdom",
                                          "superkingdom_name", "match_source") if hit.get(k) is not None}}
                   for hit in hits]
    else:
        results = s.briefs(BASE.prefix(term, limit).tolist())
    return {"q": q, "results": results, "ms": round((time.perf_counter() - t0) * 1000, 3)}


@app.get("/api/search")
async def search(request: Request, q: str = Query(..., min_length=1), limit: int = 20):
    limiter = getattr(request.app.state, "search_request_limiter", None)
    return await to_thread.run_sync(_run_search, q, limit, limiter=limiter)


@app.get("/api/bookmarks")
def bookmarks():
    s = state()
    if s._bookmarks is not None:
        return s._bookmarks
    out = []

    def add(group, i, label, note):
        if i is None or i < 0:
            return
        d = s.brief(int(i))
        d.update({"group": group, "label": label, "note": note})
        out.append(d)

    for acc, label in ICONIC_PROTEINS.items():
        add("Examples", BASE.lookup(acc), label, acc)
    for i in s.hub_order[:6]:
        add("Most common fold hubs", i, BASE.name(i), f"{s.deg[i]:,} structural neighbors · {BASE.L[i]:,} aa")
    if s.plddt is not None:
        good = np.flatnonzero((BASE.L >= 600) & (s.plddt >= 90))
        for i in good[np.argsort(-BASE.L[good].astype(np.int32), kind="stable")[:4]]:
            add("Well-modeled large proteins", i, BASE.name(i),
                f"{BASE.L[i]:,} aa · {s.plddt[i]:.1f} confidence")
    names = {continent["id"]: continent["short_name"] for continent in s.continents}
    for c, i in enumerate(s.medoids()):
        add("Galaxy landmarks", i, names.get(c, f"Galaxy {c + 1}"),
            f"{s.clusters[c]['n']:,} proteins")
    s._bookmarks = {"bookmarks": out, "cas13_checked": list(CAS13_CANDIDATES),
                    "cas13_found": [b["uniprot"] for b in out if b["uniprot"] in CAS13_CANDIDATES
                                    and b["group"] == "Examples"], "version": s.version}
    return s._bookmarks


_AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


def _ca_only_pdb(uniprot: str) -> bytes:
    """Synthesize a valid Cα-only PDB from the local binary store when full-atom PDB files are absent."""
    p = load_chain(uniprot, exact=False)
    ca = p["ca"]
    seq = p["seq"]
    plddt = p["plddt"]
    title = (p.get("title") or "").replace("\n", " ").strip()[:65]
    lines = [
        f"HEADER    PROTEIN STRUCTURE                       00-XXX-00   {uniprot[:4]:<4s}",
        f"TITLE     {uniprot} {title}".rstrip(),
        "REMARK 250 CA-ONLY TRACE EXPORTED FROM 0P-ATLAS (FULL ATOM MODEL ON ALPHAFOLD DB)",
    ]
    for i, ((x, y, z), aa, bf) in enumerate(zip(ca, seq, plddt), 1):
        res3 = _AA1_TO_3.get(aa, "UNK")
        resseq = i % 10000
        lines.append(
            f"ATOM  {i % 100000:5d}  CA  {res3:3s} A{resseq:4d}    "
            f"{float(x):8.3f}{float(y):8.3f}{float(z):8.3f}  1.00{float(bf):6.2f}           C  "
        )
    lines.append("END")
    return ("\n".join(lines) + "\n").encode("ascii", errors="replace")


@app.get("/api/pdb/{uniprot}")
def pdb(uniprot: str):
    acc = safe_acc(uniprot)
    local = PDB_DIR / f"{acc}.pdb"
    if local.exists():
        return FileResponse(local, media_type="chemical/x-pdb", filename=f"{acc}.pdb")
    return Response(
        content=_ca_only_pdb(acc),
        media_type="chemical/x-pdb",
        headers={"Content-Disposition": f'attachment; filename="{acc}_ca.pdb"'},
    )


@app.get("/api/ca/{uniprot}")
def ca_trace(uniprot: str, exact: bool = False):
    """Fast path: binary .ca mmap (no ZFS PDB read). `exact=1` waits for the PDB (exact pLDDT + title)."""
    t0 = time.perf_counter()
    p = load_chain(uniprot, exact)
    cen = p["ca"].mean(0) if len(p["ca"]) else np.zeros(3)
    return {"uniprot": p["uniprot"], "title": p["title"], "L": int(len(p["ca"])),
            "ca": np.round(p["ca"] - cen, 3).ravel().tolist(), "plddt": np.round(p["plddt"], 1).tolist(),
            "seq": p["seq"], "plddt_source": p["plddt_source"], "coord_source": p["coord_source"],
            "title_pending": p["title_pending"], "ms": round((time.perf_counter() - t0) * 1000, 2)}


@app.get("/api/superpose/{u1}/{u2}")
async def superpose_ep(request: Request, u1: str, u2: str, exact: bool = False):
    a1, a2 = safe_acc(u1), safe_acc(u2)
    sig = STATE.content_sig if STATE is not None else None
    if sig is None:
        return await to_thread.run_sync(superpose, a1, a2, exact)
    key = ("superpose", sig, a1, a2, bool(exact))
    bodies = _superpose_cache.get(key)
    if bodies is None:
        limiter = getattr(request.app.state, "superpose_request_limiter", None)
        bodies = await to_thread.run_sync(
            _superpose_cache.get_or_build, key, lambda: superpose(a1, a2, exact), limiter=limiter
        )
    return _json_cached_response(request, *bodies)


_MAX_SUPERPOSE_BODY_BYTES = 256 * 1024


def _is_nondegenerate_3d(pts: np.ndarray) -> bool:
    if len(pts) < 3 or not np.all(np.isfinite(pts)):
        return False
    centered = pts - pts.mean(0)
    s = np.linalg.svd(centered, compute_uv=False)
    return len(s) >= 2 and float(s[1]) > 1e-6


def _compute_superpose_fixed(u1: str, u2: str, target_index: list[int], target_length: int) -> dict:
    t0 = time.time()
    p1, p2 = load_chain(u1), load_chain(u2)
    X, Y = p1["ca"], p2["ca"]
    if len(target_index) != len(X) or target_length != len(Y):
        raise HTTPException(422, "Alignment and structure lengths differ")
    if any(j < -1 or j >= len(Y) for j in target_index):
        raise HTTPException(422, "Invalid target residue")
    pairs = np.array([(i, j) for i, j in enumerate(target_index) if j >= 0], dtype=np.int64)
    if len(pairs) < 3 or np.any(np.diff(pairs[:, 1]) <= 0):
        raise HTTPException(422, "Expected at least three ordered residue pairs")
    A, B = X[pairs[:, 0]], Y[pairs[:, 1]]
    if not (_is_nondegenerate_3d(A) and _is_nondegenerate_3d(B)):
        raise HTTPException(422, "Degenerate coordinates for 3D superposition")
    length = min(len(X), len(Y))
    tm, R, t = tm_superpose(A, B, d0_of(length), length)
    return _superposition_result(p1, p2, pairs, tm, R, t, t0, "TM-style fit on fixed residue pairs")


@app.post("/api/superpose/{u1}/{u2}")
async def superpose_fixed(request: Request, u1: str, u2: str):
    """Fit an existing alignment without running DP again. Only indices cross the wire."""
    cl = request.headers.get("content-length")
    if cl is not None:
        try:
            if int(cl) > _MAX_SUPERPOSE_BODY_BYTES:
                raise HTTPException(413, "Request body too large")
        except ValueError:
            raise HTTPException(400, "Invalid Content-Length")
    chunks: list[bytes] = []
    total = 0
    async for chunk in request.stream():
        total += len(chunk)
        if total > _MAX_SUPERPOSE_BODY_BYTES:
            raise HTTPException(413, "Request body too large")
        chunks.append(chunk)
    try:
        payload = json.loads(b"".join(chunks))
    except (ValueError, UnicodeDecodeError):
        raise HTTPException(422, "Invalid JSON payload")
    if not isinstance(payload, dict):
        raise HTTPException(422, "Expected JSON object")
    target_index = payload.get("target_index")
    target_length = payload.get("target_length")
    if (
        not isinstance(target_index, list)
        or not (3 <= len(target_index) <= 10000)
        or any(type(j) is not int for j in target_index)
        or type(target_length) is not int
    ):
        raise HTTPException(422, "Invalid alignment payload")
    a1, a2 = safe_acc(u1), safe_acc(u2)
    limiter = getattr(request.app.state, "superpose_fixed_limiter", None)
    sig = STATE.content_sig if STATE is not None else None
    if sig is None:
        return await to_thread.run_sync(
            _compute_superpose_fixed, a1, a2, target_index, target_length, limiter=limiter
        )
    digest = hashlib.sha256(
        f"{target_length}:".encode("ascii") + ",".join(map(str, target_index)).encode("ascii")
    ).digest()
    key = ("superpose_fixed", sig, a1, a2, digest)
    bodies = _superpose_fixed_cache.get(key)
    if bodies is None:
        bodies = await to_thread.run_sync(
            _superpose_fixed_cache.get_or_build,
            key,
            lambda: _compute_superpose_fixed(a1, a2, target_index, target_length),
            limiter=limiter,
        )
    return _json_cached_response(request, *bodies, allow_304=False)


def conf_progress() -> str | None:
    try:
        lines = CONF_LOG.read_text(errors="replace").strip().splitlines()
        return lines[-1][:200] if lines else None
    except OSError:
        return None


@lru_cache(maxsize=1)
def phylo_counts(store: PhyloStore) -> dict:
    # The store is an immutable snapshot for this process.
    return store.stats()


@app.get("/api/stats")
def stats(request: Request, compact: bool = False):
    s = state()
    shard_browse = SHARD3D
    browse = shard_browse if shard_browse is not None else NEIGHBOR_BROWSE
    browse_source = "shard3d" if shard_browse is not None else "neighbor_browse" if browse is not None else None
    browse_total = getattr(browse, "total_edges", None)
    stats_data = partial(_stats_data, s, compact=compact, browse_source=browse_source, browse_total=browse_total)
    if not compact:
        return stats_data()
    key = ("stats", s.version, s.sigs.get("continents"), s.plddt is not None,
           PHYLO is not None, browse_source, id(browse), browse_total, INCOMING_DOMAIN is not None)
    headers = {}
    if s.plddt is None:
        headers["Cache-Control"] = "no-cache"
        # The browser polls progress while the pLDDT file is building.
        try:
            progress_version = CONF_LOG.stat().st_mtime_ns
        except OSError:
            progress_version = None
        key += (progress_version,)
    response = _json_cached_response(request, *_json_cache.get_or_build(key, stats_data))
    response.headers.update(headers)
    return response


def _stats_data(s: State, compact: bool, browse_source: str | None, browse_total: int | None) -> dict:
    clusters = s.clusters
    phylo_stats = None if PHYLO is None else phylo_counts(PHYLO)
    if compact:
        # The browser uses [count, fold map x, fold map y], indexed by continent ID.
        clusters = [[c["n"], *(round(v, 6) for v in c["centroid"][0])] if c["n"] else [0] for c in clusters]
        if phylo_stats is not None:
            phylo_stats = {k: phylo_stats[k] for k in ("n_families", "n_placed_total", "discovery_counts")}
    result = {
        "n_proteins": BASE.N, "version": s.version,
        "total_pairs_screened": int(BASE.N) * int(BASE.N),
        "total_local_alignments": int(BASE.N) * 100_000,
        "total_3d_alignments": browse_total,
        "deep_browse_source": browse_source,
        "roles_available": s.roles_p is not None, "roles_sig": s.roles_sig,
        "continent_network_available": s.continent_net is not None,
        "phylo_available": PHYLO is not None, "phylo_stats": phylo_stats,
        "plddt_status": "ready" if s.plddt is not None else "building",
        "plddt_progress": None if s.plddt is not None else conf_progress(),
        "sources": s.sources,
        "clusters": clusters,
        "continents": s.continents,
        "continent_method": (s.continent_annotations or {}).get("method"),
        "continent_sig": s.sigs.get("continents"),
        "length": s.summary["length"],
        "content_sig": s.content_sig,
        "kingdom_sig": s.kingdom_sig,
        "kingdom_available": s.meta is not None,
    }
    if not compact:
        topo = BASE.topo
        rec = topo.get("reciprocity_and_asymmetry", {}).get("reciprocity", {})
        result.update({
            "uptime_s": round(time.time() - _started, 1),
            "base_load_s": round(BASE.load_s, 3), "state_build_s": round(s.build_s, 3),
            "meta_header": BASE.header, "total_residues": BASE.header["total_res"],
            "plddt_mean": s.summary["plddt_mean"], "deg": s.summary["deg"],
            "views": [{k: v for k, v in vv.items() if k != "cols"} for vv in VIEWS],
            "grid": {"cells": GRID * GRID, "coord_lim": COORD_LIM},
            "wire": {"format": WIRE_FORMAT, "n_preview_v2": int(len(s.preview_v2_indices())),
                     "sizes": {k: b.sizes() for k, b in list(s.blobs.items())}},
            "ca_store": None if CA is None else CA.prefix,
            "deep_domain_index_available": INCOMING_DOMAIN is not None,
            "percolation_snorm": [
                {k: p[k] for k in ("threshold_snorm", "giant_frac", "n_components", "n_singletons")}
                for p in topo.get("topology", {}).get("percolation_snorm", [])
            ],
            "reciprocity": {k: v.get("reciprocity_rate") for k, v in rec.items()},
            "global_stats": {k: v for k, v in topo.get("global_stats", {}).items() if not k.startswith("hist")},
        })
    return result


@app.get("/api/continents")
def continents():
    annotations = state().continent_annotations
    if annotations is None:
        raise HTTPException(404, "continent annotations unavailable")
    return JSONResponse(annotations, headers={"Cache-Control": "no-cache"})


@app.post("/api/reload")
@app.get("/api/reload")
def reload_ep(request: Request, force: bool = False):
    # A forced rebuild holds two copies of the state for several seconds, so public clients may not start one.
    if force and not _is_loopback_host(request.client.host if request.client else None):
        raise HTTPException(403, "force is limited to local requests")
    changed = maybe_reload(force=force)
    return {"reloaded": changed, "version": state().version, "sources": state().sources}


def _usage_response_headers() -> dict[str, str]:
    return {
        "Cache-Control": "no-store",
        "X-Robots-Tag": "noindex, nofollow",
        "Referrer-Policy": "no-referrer",
    }


@app.api_route("/api/usage", methods=["GET", "HEAD"])
@app.api_route("/api/usage/", methods=["GET", "HEAD"])
def usage(request: Request):
    """Token-gated aggregate operational counters; intentionally separate from the cached dataset /api/stats."""
    stats_token = valid_stats_token(os.environ.get("ATLAS_STATS_TOKEN"))
    headers = _usage_response_headers()
    if not stats_token:
        raise HTTPException(404, "Not Found", headers=headers)
    auth = request.headers.get("authorization", "")
    header_tok = request.headers.get("x-atlas-stats-token", "").strip()
    if auth.lower().startswith("bearer "):
        candidate = auth[7:].strip()
    elif header_tok:
        candidate = header_tok
    else:
        candidate = ""
    if not candidate or not hmac.compare_digest(candidate.encode("utf-8"), stats_token.encode("utf-8")):
        raise HTTPException(401, "Invalid stats token", headers=headers)
    snap = USAGE_STATS.snapshot()
    snap["cf_analytics_enabled"] = bool(valid_cf_analytics_token(os.environ.get("ATLAS_CF_ANALYTICS_TOKEN")))
    body = json.dumps(snap, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf-8")
    out_headers = {**headers, "Content-Length": str(len(body))}
    return Response(body, media_type="application/json", headers=out_headers)


@app.api_route("/healthz", methods=["GET", "HEAD"])
def healthz(request: Request):
    headers = {"Cache-Control": "no-store", "X-Robots-Tag": "noindex, nofollow"}
    return JSONResponse({"ok": True}, headers=headers)


def _crawler_text_response(request: Request, renderer, media_type: str) -> Response:
    body = renderer(os.environ.get("ATLAS_PUBLIC_URL"))
    return bytes_response(
        request, body, media_type,
        {"Cache-Control": "public, max-age=86400"}, etag=_sha8(body),
    )


@app.api_route("/robots.txt", methods=["GET", "HEAD"])
def robots_txt(request: Request):
    return _crawler_text_response(request, render_robots_txt, "text/plain; charset=utf-8")


@app.api_route("/sitemap.xml", methods=["GET", "HEAD"])
def sitemap_xml(request: Request):
    return _crawler_text_response(request, render_sitemap_xml, "application/xml; charset=utf-8")


@app.api_route("/llms.txt", methods=["GET", "HEAD"])
def llms_txt(request: Request):
    return _crawler_text_response(request, render_llms_txt, "text/plain; charset=utf-8")


for _asset_name in ROOT_ASSETS:
    def _make_root_route(name: str):
        @app.api_route(f"/{name}", methods=["GET", "HEAD"])
        def _serve_root_asset(request: Request):
            asset = ROOT_ASSET_DATA.get(name)
            if asset is None:
                raise HTTPException(404, "Not Found")
            body, media_type, asset_sha8 = asset
            return bytes_response(
                request, body, media_type,
                {"Cache-Control": "public, max-age=86400"}, etag=asset_sha8,
            )
        _serve_root_asset.__name__ = f"root_asset_{name.replace('.', '_').replace('-', '_')}"
    _make_root_route(_asset_name)


_asset_hash: dict[str, tuple[float, str]] = {}


def asset_hash(name: str) -> str:
    p = STATIC / name
    m = p.stat().st_mtime
    hit = _asset_hash.get(name)
    if hit is None or hit[0] != m:
        hit = (m, hashlib.sha1(p.read_bytes()).hexdigest()[:10])
        _asset_hash[name] = hit
    return hit[1]


def optional_asset_hash(name: str) -> str | None:
    try:
        return asset_hash(name)
    except FileNotFoundError:
        _asset_hash.pop(name, None)
        return None


def workbench_url():
    """Deployment opt-in. Never put credentials or query parameters into the page."""
    url = os.environ.get("ATLAS_WORKBENCH_URL", "").strip()
    try:
        parts = urlsplit(url)
        if (not parts.hostname or parts.username is not None or parts.query or parts.fragment
                or any(c.isspace() for c in parts.netloc) or "\\" in parts.netloc or parts.port == 0):
            return None
        if parts.scheme == "https" or (parts.scheme == "http" and parts.hostname in {"localhost", "127.0.0.1", "::1"}):
            return parts.geturl()
    except ValueError:
        pass
    return None


@app.api_route("/", methods=["GET", "HEAD"])
def index(request: Request):
    """index.html with content-hashed asset URLs (immutable) and the point-buffer signature inlined, so the
    browser starts the preview download in parallel with /api/stats and repeat visits are 0-byte cache hits."""
    html = (STATIC / "index.html").read_text(encoding="utf-8")
    html = render_index_html(
        html,
        cf_analytics_token=os.environ.get("ATLAS_CF_ANALYTICS_TOKEN", ""),
        public_url=os.environ.get("ATLAS_PUBLIC_URL", DEFAULT_PUBLIC_URL),
        og_version=optional_asset_hash("og-preview.png"),
    )
    if url := workbench_url():
        html = html.replace("</head>", f'<meta name="atlas-workbench" content="{escape(url)}">\n</head>', 1)
    sig = STATE.content_sig if STATE is not None else ""
    urls = {name: f"/static/{name}?v={asset_hash(name)}" for name in ("style.css", "inspector.css", "ribbon.js", "alignment.js", "inspector.js", "app.js")}
    for name, url in urls.items():
        html = html.replace(f'"/static/{name}"', f'"{url}"')
    pre = f'/api/points/preview_v2?v={sig}' if sig else '/api/points/preview_v2'
    html = html.replace("</head>", f'<meta name="atlas-sig" content="{sig}">\n'
                                   f'<link rel="preload" href="{pre}" as="fetch" crossorigin="anonymous">\n'
                                   f'<link rel="preload" href="/api/stats?compact=1" as="fetch" crossorigin="anonymous">\n</head>', 1)
    body = html.encode("utf-8")
    # Cloudflare turns these links into a 103 Early Hints response.
    headers = {"Cache-Control": "no-cache", "Content-Length": str(len(body)),
               "Link": (f'<{urls["style.css"]}>; rel=preload; as=style, '
                        f'<{urls["inspector.css"]}>; rel=preload; as=style, '
                        f'<{urls["app.js"]}>; rel=preload; as=script')}
    ttl = os.environ.get("ATLAS_HTML_EDGE_TTL", "")
    if ttl.isdecimal() and int(ttl):
        # Opt-in: the origin no longer sees every page view, so /api/usage undercounts them.
        headers["Cloudflare-CDN-Cache-Control"] = f"public, max-age={int(ttl)}, stale-while-revalidate=600"
    return Response(body, media_type="text/html", headers=headers)


class AtlasStatic(StaticFiles):
    """`?v=<hash>` asset URLs are immutable; bare URLs revalidate (ETag / Last-Modified from StaticFiles)."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._encoded: dict[tuple[str, str], tuple[str, bytes]] = {}

    def _encode(self, path: str, etag: str, encoding: str) -> bytes:
        hit = self._encoded.get((path, encoding))
        if hit is None or hit[0] != etag:
            raw = (STATIC / path).read_bytes()
            body = (brotli.compress(raw, quality=BR_QUALITY) if encoding == "br"
                    else gzip.compress(raw, compresslevel=9, mtime=0))
            hit = self._encoded[(path, encoding)] = (etag, body)
        return hit[1]

    async def get_response(self, path, scope):
        resp = await super().get_response(path, scope)
        request_headers = Headers(scope=scope)
        if resp.status_code == 200 and path.endswith((".js", ".css")) and "range" not in request_headers:
            accepted = parse_accept_encoding(request_headers.get("accept-encoding"))
            encoding = "br" if "br" in accepted and brotli is not None else "gzip" if "gzip" in accepted else None
            if encoding:
                etag = resp.headers["etag"]
                body = await to_thread.run_sync(self._encode, path, etag, encoding)
                resp = Response(body, media_type=resp.media_type, headers={
                    "Content-Encoding": encoding, "Vary": "Accept-Encoding", "ETag": f"W/{etag}",
                    "Last-Modified": resp.headers["last-modified"]})
        if resp.status_code in (200, 304):
            resp.headers["Cache-Control"] = IMMUTABLE if b"v=" in scope.get("query_string", b"") else "no-cache"
        return resp


app.mount("/static", AtlasStatic(directory=STATIC), name="static")


if __name__ == "__main__":
    import uvicorn

    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="0.0.0.0")
    ap.add_argument("--port", type=int, default=8095)
    a = ap.parse_args()
    uvicorn.run(app, host=a.host, port=a.port, log_level="warning", access_log=False)
