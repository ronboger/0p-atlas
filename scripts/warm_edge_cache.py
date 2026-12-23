#!/usr/bin/env python3
"""Warm the public site's Cloudflare edge cache after a deployment or cache purge."""

import argparse
import concurrent.futures
from dataclasses import dataclass, field
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

WARM_ACCEPT_ENCODING = "br, gzip"
DISCOVERY_ACCEPT_ENCODING = "identity"
USER_AGENT = "0p-atlas-edge-warmer/1.0"

_STATIC_ASSET_RE = re.compile(
    r"(?:https?://[^\s\"'<>]+?)?(?P<path>/static/[A-Za-z0-9._~/-]+\?v=[A-Za-z0-9._~-]+)"
)
_ACCESSION_RE = re.compile(r"[A-Za-z0-9_]{1,16}")
_SIG_RE = re.compile(r"[A-Za-z0-9._~-]+")


class WarmerError(Exception):
    """A discovery request or response was unusable."""


@dataclass
class FetchResult:
    path: str
    status: int
    size: int
    latency_ms: float
    cf_cache_status: str = "-"
    content_encoding: str = "-"
    error: str = ""
    body: bytes = field(default=b"", repr=False)


def unique(items):
    """Return items in first-seen order, without duplicates."""
    seen = set()
    out = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def extract_static_asset_paths(html: str) -> list[str]:
    """Extract cache-busted `/static/...?v=...` paths from rendered index HTML.

    The Open Graph image is normally an absolute canonical URL. Only its path and query are kept so the
    warmer always fills the deployment named by `--url`, including staging or test deployments.
    """
    return unique(match.group("path") for match in _STATIC_ASSET_RE.finditer(html))


def _signature(stats: dict, key: str, fallback: str | None = None) -> str:
    value = stats.get(key) or fallback
    if not isinstance(value, str) or not _SIG_RE.fullmatch(value):
        raise ValueError(f"/api/stats?compact=1 has no usable {key}")
    return value


def point_cloud_paths(stats: dict) -> list[str]:
    """Build versioned Fold Map blob URLs from compact stats.

    preview/full are keyed by content_sig. kingdom and roles have separate signatures in server.py because
    their bytes can change independently; content_sig is only a compatibility fallback for older servers.
    """
    content_sig = _signature(stats, "content_sig")
    paths = [
        f"/api/points/preview_v2?v={content_sig}",
        f"/api/points/full_v2?v={content_sig}",
        f"/api/points/kingdom_v2?v={_signature(stats, 'kingdom_sig', content_sig)}",
    ]
    paths.append(f"/api/points/roles_v2?v={_signature(stats, 'roles_sig', content_sig)}")
    return paths


def bookmark_accessions(payload: dict) -> list[str]:
    """Extract unique valid UniProt accessions from the top-level `bookmarks` list."""
    rows = payload.get("bookmarks")
    if not isinstance(rows, list):
        raise ValueError("/api/bookmarks has no top-level bookmarks list")
    accessions = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        acc = row.get("uniprot")
        if isinstance(acc, str) and _ACCESSION_RE.fullmatch(acc):
            accessions.append(acc.upper())
    if not accessions:
        raise ValueError("/api/bookmarks has no valid bookmark uniprot accessions")
    return unique(accessions)


def continent_landmark_accessions(stats: dict) -> list[str]:
    """Extract `continents[].landmarks[].uniprot` from compact stats."""
    continents = stats.get("continents") or []
    if not isinstance(continents, list):
        raise ValueError("/api/stats?compact=1 continents is not a list")
    accessions = []
    for continent in continents:
        if not isinstance(continent, dict):
            continue
        landmarks = continent.get("landmarks") or []
        if not isinstance(landmarks, list):
            continue
        for landmark in landmarks:
            if not isinstance(landmark, dict):
                continue
            acc = landmark.get("uniprot")
            if isinstance(acc, str) and _ACCESSION_RE.fullmatch(acc):
                accessions.append(acc.upper())
    return unique(accessions)


def featured_accessions(bookmarks_payload: dict, stats: dict) -> list[str]:
    """Combine bookmarked examples with curated continent landmarks, using stats as a fallback."""
    try:
        primary = bookmark_accessions(bookmarks_payload)
    except ValueError:
        primary = []
    accessions = unique(primary + continent_landmark_accessions(stats))
    if not accessions:
        raise ValueError("no valid featured accessions in bookmarks or compact stats landmarks")
    return accessions


PHYLO_EXAMPLE_ACCESSIONS = ("U2UMQ6", "D3BGR4", "A0A1F7XB69", "A0A3D4F8Q1")
COMMON_SEARCH_PATHS = (
    "/api/search?q=Cas9&limit=12",
    "/api/search?q=Cas12&limit=12",
    "/api/search?q=kinase&limit=12",
    "/api/search?q=fusogen&limit=12",
)


def protein_warm_paths(accessions: list[str]) -> list[str]:
    """Build the per-protein routes exercised by featured examples and landmarks."""
    paths = []
    for acc in accessions:
        quoted = urllib.parse.quote(acc, safe="")
        paths.extend([
            f"/api/protein/{quoted}",
            f"/api/phylo/protein/{quoted}",
            f"/api/phylo/deep/{quoted}",
            f"/api/phylo/neighborhood/{quoted}",
            f"/api/pdb/{quoted}",
        ])
    return paths


def build_warm_paths(html: str, stats: dict, bookmarks_payload: dict) -> list[str]:
    """Combine all cacheable routes discovered from the live deployment."""
    paths = [
        "/",
        "/api/stats?compact=1",
        "/api/bookmarks",
        *extract_static_asset_paths(html),
        *point_cloud_paths(stats),
    ]
    paths.extend([
        "/api/continent_network",
        "/sitemap.xml",
        "/api/phylo/discoveries?kind=largest&offset=0",
        *COMMON_SEARCH_PATHS,
    ])
    all_accs = unique(list(PHYLO_EXAMPLE_ACCESSIONS) + featured_accessions(bookmarks_payload, stats))
    paths.extend(protein_warm_paths(all_accs))
    return unique(paths)


def normalize_base_url(raw: str) -> str:
    value = raw.strip().rstrip("/")
    try:
        parts = urllib.parse.urlsplit(value)
    except ValueError as exc:
        raise WarmerError(f"invalid base URL {raw!r}: {exc}") from exc
    if (parts.scheme not in ("http", "https") or not parts.hostname or parts.username is not None
            or parts.password is not None or parts.path or parts.query or parts.fragment):
        raise WarmerError("base URL must be an http(s) origin without credentials, path, query, or fragment")
    return value


def absolute_url(base_url: str, path: str) -> str:
    if not path.startswith("/"):
        raise ValueError(f"warm path must start with '/': {path!r}")
    return base_url + path


def _header(headers, name: str) -> str:
    if not headers:
        return ""
    return headers.get(name) or headers.get(name.lower()) or headers.get(name.title()) or ""


def fetch_bytes(url: str, timeout: float, accept_encoding: str = WARM_ACCEPT_ENCODING) -> FetchResult:
    """GET a URL without decompressing the body, retaining edge and encoding headers."""
    split = urllib.parse.urlsplit(url)
    display_path = split.path or "/"
    if split.query:
        display_path += "?" + split.query
    request = urllib.request.Request(url, headers={
        "Accept-Encoding": accept_encoding,
        "User-Agent": USER_AGENT,
    })
    started = time.perf_counter()
    status = 0
    headers = None
    body = b""
    error = ""
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read()
            status = response.status
            headers = response.headers
    except urllib.error.HTTPError as exc:
        # HTTPError is still a complete HTTP response, and statuses >= 400 belong in the report.
        status = exc.code
        headers = exc.headers
        body = exc.read() if exc.fp is not None else b""
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        detail = getattr(exc, "reason", exc)
        error = str(detail)
    latency_ms = (time.perf_counter() - started) * 1000
    return FetchResult(
        path=display_path,
        status=status,
        size=len(body),
        latency_ms=latency_ms,
        cf_cache_status=_header(headers, "cf-cache-status") or "-",
        content_encoding=_header(headers, "content-encoding") or "-",
        error=error,
        body=body,
    )


def response_text(result: FetchResult) -> str:
    """Decode a discovery response. Warm-pass responses remain compressed and are never decoded."""
    body = result.body
    encoding = result.content_encoding.lower()
    try:
        if encoding == "gzip":
            body = gzip.decompress(body)
        elif encoding == "br":
            raise WarmerError("discovery unexpectedly negotiated Brotli, which Python's standard library cannot decode")
        return body.decode("utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise WarmerError(f"could not decode {result.path}: {exc}") from exc


def fetch_text(url: str, timeout: float) -> str:
    result = fetch_bytes(url, timeout, DISCOVERY_ACCEPT_ENCODING)
    if result.error:
        raise WarmerError(f"GET {result.path} failed: {result.error}")
    if result.status >= 400:
        raise WarmerError(f"GET {result.path} returned HTTP {result.status}")
    return response_text(result)


def fetch_json(url: str, timeout: float) -> dict:
    text = fetch_text(url, timeout)
    try:
        payload = json.loads(text)
    except json.JSONDecodeError as exc:
        raise WarmerError(f"GET {url} did not return valid JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise WarmerError(f"GET {url} returned JSON, but not an object")
    return payload


def warm_paths(
    base_url: str,
    paths: list[str],
    concurrency: int,
    timeout: float,
    fetch=fetch_bytes,
) -> list[FetchResult]:
    """Fetch paths concurrently in input order. `fetch` is injectable for offline tests."""
    def one(path: str) -> FetchResult:
        result = fetch(absolute_url(base_url, path), timeout=timeout, accept_encoding=WARM_ACCEPT_ENCODING)
        result.path = path
        result.body = b""
        return result

    with concurrent.futures.ThreadPoolExecutor(max_workers=concurrency, thread_name_prefix="edge-warm") as pool:
        return list(pool.map(one, paths))


def result_failed(result: FetchResult) -> bool:
    return result.status == 0 or result.status >= 400 or bool(result.error)


def cache_status_counts(results: list[FetchResult]) -> dict[str, int]:
    counts = {}
    for result in results:
        status = (result.cf_cache_status or "-").upper()
        counts[status] = counts.get(status, 0) + 1
    return counts


def format_cache_counts(results: list[FetchResult]) -> str:
    counts = cache_status_counts(results)
    if not counts:
        return "cf-cache-status: none"
    order = {"HIT": 0, "MISS": 1, "DYNAMIC": 2, "BYPASS": 3, "EXPIRED": 4, "STALE": 5,
             "UPDATING": 6, "REVALIDATED": 7, "-": 8}
    keys = sorted(counts, key=lambda key: (order.get(key, 50), key))
    return "cf-cache-status: " + ", ".join(f"{key}={counts[key]}" for key in keys)


def format_results_table(results: list[FetchResult]) -> list[str]:
    if not results:
        return ["(no requests)"]
    path_width = max(len("path"), *(len(result.path) for result in results))
    lines = [
        f"{'path':<{path_width}}  {'status':>6}  {'size':>10}  {'latency_ms':>10}  "
        f"{'cf-cache-status':<15}  {'content-encoding':<16}"
    ]
    for result in results:
        status = str(result.status)
        lines.append(
            f"{result.path:<{path_width}}  {status:>6}  {result.size:>10}  {result.latency_ms:>10.1f}  "
            f"{result.cf_cache_status:<15}  {result.content_encoding:<16}"
        )
    return lines


def format_pass_report(pass_number: int, passes: int, results: list[FetchResult]) -> str:
    failures = sum(result_failed(result) for result in results)
    lines = [f"pass {pass_number}/{passes}", *format_results_table(results)]
    lines.extend(f"error {result.path}: {result.error}" for result in results if result.error)
    lines.append(
        f"summary: {len(results) - failures}/{len(results)} ok, {failures} failed; "
        f"{format_cache_counts(results)}"
    )
    return "\n".join(lines)


def positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be an integer") from exc
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return value


def positive_float(text: str) -> float:
    try:
        value = float(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be a number") from exc
    if value <= 0:
        raise argparse.ArgumentTypeError("must be greater than zero")
    return value


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Discover and warm Cloudflare-edge-cacheable Atlas routes after a deploy or cache purge."
    )
    parser.add_argument("--url", default="https://atlas.0psearch.com", help="public site origin (default: %(default)s)")
    parser.add_argument("--concurrency", type=positive_int, default=4,
                        help="parallel GETs per pass (default: %(default)s)")
    parser.add_argument("--passes", type=positive_int, default=2, help="warm/verify passes (default: %(default)s)")
    parser.add_argument("--timeout", type=positive_float, default=30,
                        help="per-request timeout in seconds (default: %(default)s)")
    return parser.parse_args(argv)


def run_warmer(base_url: str, concurrency: int, passes: int, timeout: float) -> int:
    print(f"discovering cacheable URLs from {base_url}", flush=True)
    html = fetch_text(absolute_url(base_url, "/"), timeout)
    stats = fetch_json(absolute_url(base_url, "/api/stats?compact=1"), timeout)
    bookmarks_payload = fetch_json(absolute_url(base_url, "/api/bookmarks"), timeout)
    try:
        paths = build_warm_paths(html, stats, bookmarks_payload)
    except ValueError as exc:
        raise WarmerError(str(exc)) from exc

    static_count = len(extract_static_asset_paths(html))
    accession_count = len(featured_accessions(bookmarks_payload, stats))
    print(
        f"discovered {len(paths)} unique URLs: {static_count} static assets, "
        f"{len(point_cloud_paths(stats))} point blobs, {accession_count} featured proteins",
        flush=True,
    )

    all_results = []
    for pass_number in range(1, passes + 1):
        results = warm_paths(base_url, paths, concurrency, timeout)
        all_results.extend(results)
        print(format_pass_report(pass_number, passes, results), flush=True)
        if pass_number < passes:
            print(flush=True)

    failed_paths = sorted({result.path for result in all_results if result_failed(result)})
    if failed_paths:
        print(
            f"error: {len(failed_paths)} required endpoint(s) failed or returned HTTP >= 400: "
            + ", ".join(failed_paths),
            file=sys.stderr,
        )
        return 1
    print("edge warm-up complete: all required endpoints returned HTTP < 400", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        base_url = normalize_base_url(args.url)
        return run_warmer(base_url, args.concurrency, args.passes, args.timeout)
    except WarmerError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
