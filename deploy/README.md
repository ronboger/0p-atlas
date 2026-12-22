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

To update, update the checkout and run `docker compose up -d --build`, then check `docker compose ps` and logs. Data is mounted read-only; the separate cache volume persists across container updates.
