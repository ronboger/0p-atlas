# Hetzner deployment

Use an x86-64 VPS with at least 4 vCPUs, 8 GB RAM and 80 GB of NVMe, such as `cx33`. The compact bundle is roughly 13 GB and the full bundle is roughly 47 GB. Both serve the same site. The full bundle stores the 55D residue features; with the compact bundle the server computes identical features from the Cα coordinates (`bin/libfast_ca_feat.so`, built into the image). Set `ATLAS_ONTHEFLY_FEAT=1` to compute them even when the files are present.

The image sets `ATLAS_MMAP=1`, which maps the top-32 neighbor tables instead of loading 1.3 GB into RAM.

Point an A record for `atlas.0psearch.com` to the VPS IPv4 address and an AAAA record to its IPv6 address if configured. Allow inbound TCP 80 and 443 and UDP 443. Caddy obtains and renews HTTPS certificates automatically.

From the source machine, inspect the inventory and total bytes (requires rsync and Python 3):

```sh
./scripts/stage_vps_bundle.sh --compact --dry-run /mnt/atlas_data
./scripts/stage_vps_bundle.sh --compact user@your-vps:/mnt/atlas_data
```

Use `--mode full` to include the large feature files. Source locations can be overridden using `AFDB_ROOT`, `AFDB_PHYLO_DIR`, `AFDB_TAXONOMY_NPZ`, and `AFDB_TAXDUMP_DIR`. Ensure the destination is writable by the SSH user and readable by the container. The script makes a consistent SQLite backup, including committed WAL contents; it needs temporary local disk space for that backup. Its dry-run reports the database file size without WAL, so the actual backup size can differ. The script does not delete old destination files: use a fresh directory when switching modes to reclaim space.

On the VPS, install Docker with the Compose plugin, check out this repository, and create `deploy/.env` with restricted permissions:

```sh
cd deploy
umask 077
cat > .env <<'ENV'
DOMAIN=atlas.0psearch.com
ATLAS_DATA_DIR=/mnt/atlas_data
ATLAS_USER=atlas
ATLAS_PASSWORD=replace-with-a-long-random-password
ENV
docker compose up -d --build
docker compose ps
docker compose logs --tail=100 atlas caddy
curl -I https://atlas.0psearch.com/api/stats?compact=1
curl -u "$USER_NAME:$PASSWORD" 'https://atlas.0psearch.com/api/stats?compact=1'
```

Use the configured credentials for the last command. An unauthenticated request should return 401. Compose reads `.env` in the deploy directory; keep it private and never commit it. To make the site public later, remove `ATLAS_PASSWORD` from `.env` and recreate the service with `docker compose up -d`. For optional Caddy-level authentication instead, see the commented Caddyfile example.

## Analytics, usage counters, and indexing

Cloudflare Web Analytics is optional and cookie-free. In the Cloudflare dashboard, add `atlas.0psearch.com` using **Enable with JS Snippet installation** (not automatic injection) so the origin environment variable controls whether the beacon loads, then copy the token into `deploy/.env`. To opt out completely, leave `ATLAS_CF_ANALYTICS_TOKEN` unset **and** disable automatic injection in Cloudflare (**Web Analytics → Manage site → Disable**). Also generate a random token of at least 32 printable ASCII characters (for example, `openssl rand -hex 24`) for the aggregate operations endpoint:

```sh
ATLAS_PUBLIC_URL=https://atlas.0psearch.com
ATLAS_CF_ANALYTICS_TOKEN=0123456789abcdef0123456789abcdef
ATLAS_STATS_TOKEN=replace-with-a-32-plus-char-random-token
```

Recreate the container with `docker compose up -d`. `ATLAS_CF_ANALYTICS_TOKEN` accepts only 16–64 alphanumeric characters; empty or invalid values are never injected into the page, and `cf_analytics_enabled` in `/api/usage` reports whether the origin server is injecting the beacon. `ATLAS_STATS_TOKEN` (minimum 32 printable non-whitespace ASCII characters) enables only `/api/usage`; the dataset metadata route `/api/stats` is unchanged. The usage snapshot contains aggregate counters, route categories, latency percentiles, hourly UTC totals, and sanitized public referrer hostnames (IP literals and private/local hostnames are bucketed into `other`). It does not store IPs, cookies, UniProt IDs, search terms, query strings, or full URLs.

While Basic Auth is enabled, pass the usage token in the `X-Atlas-Stats-Token` header so credentials never appear in URLs or edge logs:

```sh
curl -u "$ATLAS_USER:$ATLAS_PASSWORD" \
  -H "X-Atlas-Stats-Token: $ATLAS_STATS_TOKEN" \
  https://atlas.0psearch.com/api/usage
```

After the site is public, pass either `Authorization: Bearer` or `X-Atlas-Stats-Token` (query `?token=` is rejected on public deployments):

```sh
curl -H "Authorization: Bearer $ATLAS_STATS_TOKEN" https://atlas.0psearch.com/api/usage
```

The server publishes `/robots.txt`, `/sitemap.xml`, and `/llms.txt`. Defer Google Search Console verification and sitemap submission until `ATLAS_PASSWORD` or Caddy Basic Auth is removed and the site is public. `ATLAS_PASSWORD` automatically marks authenticated responses `noindex`; if you use Caddy-only Basic Auth instead, also uncomment `header X-Robots-Tag "noindex, nofollow"` in `deploy/Caddyfile`. After removing authentication, confirm that `https://atlas.0psearch.com/robots.txt`, `/sitemap.xml`, and `/` return 200 without credentials, then submit or refresh the sitemap.

To update, update the checkout and run `docker compose up -d --build`, then check `docker compose ps` and logs. Data is mounted read-only; the separate cache volume persists across container updates.

## Cloudflare Free CDN (Launch-Day Burst Protection & Global Latency)

Once Caddy has a valid certificate for `atlas.0psearch.com`, set the hostname's A and any AAAA records to **Proxied** (orange cloud) in Cloudflare DNS. Set SSL/TLS mode to **Full (strict)** for the hostname. [Cloudflare SSL/TLS modes](https://developers.cloudflare.com/ssl/origin-configuration/ssl-modes/)

**Keep all Atlas Cache Rules disabled while `ATLAS_PASSWORD` is set or Caddy Basic Auth is enabled.** A forced edge TTL can serve cached responses without an origin authentication check. Enable the rules only after an unauthenticated request succeeds against the public origin. When restoring authentication, disable the rules, restore origin auth, then purge the hostname's cached responses and check for a 401 at the edge. [Cloudflare cache-control overrides](https://developers.cloudflare.com/cache/troubleshooting/investigating-uncached-responses/)

Under **Caching → Cache Rules**, create one rule for `(http.host eq "atlas.0psearch.com")` with **Eligible for cache**, **Browser TTL → Respect origin**, and **Edge TTL → Use cache-control header if present, bypass cache if not**. Remove older Atlas rules. Keep the default cache key and the full query string. [Cache Rules settings](https://developers.cloudflare.com/cache/how-to/cache-rules/settings/)

The server decides what is public (`edge_cache_policy` in `server.py`). A successful anonymous GET gets these lifetimes:

| Route | Browser | Edge |
|---|---|---|
| `/static/*?v=`, `/api/points/*?v=<current>` | 1 year, immutable | 1 year |
| `/api/phylo/*`, `/api/protein/*`, `/api/ca/*`, `/api/pdb/*`, `/api/superpose/*` | 5 minutes | 1 day |
| `/api/search`, `/api/phylo/search`, `/api/labels`, `/api/bookmarks`, `/api/continent_network` | 1 minute | 10 minutes |
| `/api/stats?compact=1` | revalidate | 1 minute |
| Other API routes, errors, and any request with `Authorization` | never public | never |

The edge lifetimes are sent as `s-maxage` and as `Cloudflare-CDN-Cache-Control`, which also allows stale content during revalidation. [CDN-specific cache headers](https://developers.cloudflare.com/cache/concepts/cdn-cache-control/)

**After every deployment that changes code or data, purge the hostname** (**Caching → Configuration → Custom Purge → Hostname**). Otherwise protein and phylogeny responses can stay stale for a day or more.

Turn on **Tiered Cache → Smart Tiered Caching** and **Speed → Early Hints**. The page sends the `Link` headers that Early Hints needs.

### Post-deploy cache warm-up

As soon as the public deployment is healthy, and immediately after every Cloudflare hostname purge, run the cache warmer from the repository root:

```sh
./scripts/warm_edge_cache.py --url https://atlas.0psearch.com
```

The Python-standard-library-only script discovers cache-busted static assets, Fold Map blob signatures, compact stats, bookmarks and curated continent landmarks, featured-protein routes, the continent network, and the sitemap from the live deployment. It makes two passes with `Accept-Encoding: br, gzip`: pass 1 populates Smart Tiered Cache and pass 2 verifies the edge. Versioned static assets and point blobs should report `CF-Cache-Status: HIT` on the second pass; `/` may remain `DYNAMIC` unless the HTML edge TTL below is enabled. The script exits non-zero if any required endpoint returns HTTP 400 or higher. Do not run it while Basic Auth is enabled: those responses are private and unauthenticated warm-up requests should fail.

The HTML page itself is not cached by default, so `/api/usage` counts page views correctly. To serve `/` from Cloudflare's edge (recommended once Cloudflare Web Analytics is enabled, since you purge the hostname on every deploy), add this line to `deploy/.env` and recreate the service:

```sh
ATLAS_HTML_EDGE_TTL=86400
```

Run `docker compose up -d` from the `deploy/` directory after editing `.env`. The edge then answers page loads globally in ~50 ms (while `/api/usage` only counts origin hits). Remove the setting if you ever need exact origin-side page-view counts.

With Brotli enabled at Cloudflare, the warmer checks the negotiated compressed variant automatically. To debug one asset manually, set `ASSET_URL` to the full deployed `https://atlas.0psearch.com/static/app.js?v=<hash>` URL from the page source. Run both commands again if the first requests return `MISS`. Expect `CF-Cache-Status: HIT`, `Vary: Accept-Encoding`, and `Content-Encoding: br` or `gzip` for the corresponding client. [Cloudflare compression](https://developers.cloudflare.com/speed/optimization/content/compression/)

```sh
curl -fsS -D - -o /dev/null -H 'Accept-Encoding: br' "$ASSET_URL" | grep -iE '^(cf-cache-status|content-encoding|vary):'
curl -fsS -D - -o /dev/null -H 'Accept-Encoding: gzip' "$ASSET_URL" | grep -iE '^(cf-cache-status|content-encoding|vary):'
```

A `cx33` (8 GB RAM, 80 GB NVMe, €9.99/mo at the time of writing) fits the compact bundle with launch-day headroom. Once the Cloudflare edge hit rate has stabilized and origin CPU, RAM, latency, and bandwidth are consistently low, optional post-launch downsizing to a `cx23` (€6.49/mo at the time of writing) can reduce cost. Treat that move as a measured migration, not a default: the smaller server has less memory, disk, and burst headroom. Check current pricing and availability before resizing. Hetzner cannot shrink a disk, so moving to a smaller plan means staging a new server, checking its memory headroom under the compact bundle, warming its deployment, and then changing DNS. [Hetzner cost-optimized servers](https://www.hetzner.com/cloud/cost-optimized/)
