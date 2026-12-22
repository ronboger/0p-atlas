# Hetzner deployment

Use a VPS with at least 8 GB RAM, such as CPX31 or CX32, and an NVMe volume with room for the bundle and future growth. The minimal bundle is roughly 11 GB; full is roughly 43 GB. Measure your own sources before provisioning. The full bundle adds features for 3D homolog search and deep ancestor MSA; minimal retains the Cα viewer and superposition.

Point an A record for `atlas.0psearch.com` to the VPS IPv4 address and an AAAA record to its IPv6 address if configured. Allow inbound TCP 80 and 443 and UDP 443. Caddy obtains and renews HTTPS certificates automatically.

From the source machine, inspect the inventory and total bytes (requires rsync and Python 3):

```sh
./scripts/stage_vps_bundle.sh --mode full --dry-run /mnt/atlas_data
./scripts/stage_vps_bundle.sh --mode full user@your-vps:/mnt/atlas_data
```

Use `--mode minimal` to omit the large feature files. Source locations can be overridden using `AFDB_ROOT`, `AFDB_PHYLO_DIR`, `AFDB_TAXONOMY_NPZ`, and `AFDB_TAXDUMP_DIR`. Ensure the destination is writable by the SSH user and readable by the container. The script makes a consistent SQLite backup, including committed WAL contents; it needs temporary local disk space for that backup. Its dry-run reports the database file size without WAL, so the actual backup size can differ. The script does not delete old destination files: use a fresh directory when switching modes to reclaim space.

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

Under **Caching → Cache Rules**, create these three rules with **Eligible for cache**, **Browser TTL → Respect origin**, and **Edge TTL → Use cache-control header if present, bypass cache if not**. Keep the default cache key and the full query string, including `human` on `/api/points/kingdom_v2`. [Cache Rules settings](https://developers.cloudflare.com/cache/how-to/cache-rules/settings/), [default cache key](https://developers.cloudflare.com/cache/how-to/cache-keys/)

1. `(http.host eq "atlas.0psearch.com" and starts_with(http.request.uri.path, "/static/") and http.request.uri.query contains "v=")` honors the origin's `Cache-Control: public, max-age=31536000, immutable`.
2. `(http.host eq "atlas.0psearch.com" and starts_with(http.request.uri.path, "/api/points/") and http.request.uri.query contains "v=")` honors origin `Cache-Control` for versioned point buffers. At 9.6 MB, `full_v2` fits under the 512 MB Free-plan per-object limit. Budget for 90–95% less Hetzner point-buffer egress during a burst if the warmed edge serves 90–95% of those bytes. [Cloudflare caching limits](https://developers.cloudflare.com/cache/how-to/configure-cache-status-code/)
3. `(http.host eq "atlas.0psearch.com" and http.request.uri.path eq "/api/stats" and http.request.uri.query in {"compact=true" "compact=1"})` has a **30-second edge TTL**. Caddy supplies `Cloudflare-CDN-Cache-Control: max-age=30` on successful anonymous responses because Free has a two-hour minimum for dashboard Edge TTL overrides. [Edge TTL limits](https://developers.cloudflare.com/cache/how-to/edge-browser-cache-ttl/), [CDN-specific cache headers](https://developers.cloudflare.com/cache/concepts/cdn-cache-control/)

Leave `/`, `/api/pick`, `/api/search`, `/api/protein/*`, and `/api/phylo/*` dynamic so Cloudflare uses its default behavior and respects origin cache headers.

With Brotli enabled at Cloudflare, set `ASSET_URL` to the full deployed `https://atlas.0psearch.com/static/app.js?v=<hash>` URL from the page source. Run both commands again if the first requests return `MISS`. Expect `CF-Cache-Status: HIT`, `Vary: Accept-Encoding`, and `Content-Encoding: br` or `gzip` for the corresponding client. [Cloudflare compression](https://developers.cloudflare.com/speed/optimization/content/compression/)

```sh
curl -fsS -D - -o /dev/null -H 'Accept-Encoding: br' "$ASSET_URL" | grep -iE '^(cf-cache-status|content-encoding|vary):'
curl -fsS -D - -o /dev/null -H 'Accept-Encoding: gzip' "$ASSET_URL" | grep -iE '^(cf-cache-status|content-encoding|vary):'
```

Budget for a `cx43` ($18.49/mo) during launch week. After measuring steady-state peak RSS and traffic, consider a `cx33` ($9.99/mo, 8 GB RAM, 80 GB NVMe) if the workload and disk fit. Check current pricing and availability before resizing. [Hetzner cost-optimized servers](https://www.hetzner.com/cloud/cost-optimized/)
