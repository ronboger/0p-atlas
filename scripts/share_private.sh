#!/usr/bin/env bash
# Launch a password-protected private HTTPS link to the 0p Atlas via Cloudflare Quick Tunnel.
# Leaves any local server on port 8095 untouched.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

PY="${PYTHON:-$(command -v python3)}"
CLOUDFLARED="${CLOUDFLARED:-$(command -v cloudflared || echo /usr/local/bin/cloudflared)}"
PORT="${ATLAS_SHARE_PORT:-8096}"
USER_NAME="${ATLAS_USER:-atlas}"
PASSWORD="${ATLAS_PASSWORD:-$("$PY" -c 'import secrets; print(secrets.token_urlsafe(12))')}"

mkdir -p logs
echo "Starting private auth Atlas on 127.0.0.1:${PORT} (user=${USER_NAME})..."
ATLAS_USER="${USER_NAME}" ATLAS_PASSWORD="${PASSWORD}" \
  "$PY" server.py --host 127.0.0.1 --port "${PORT}" >>"logs/atlas_${PORT}.log" 2>&1 &
SRV_PID=$!
trap 'kill "${SRV_PID}" 2>/dev/null || true' EXIT

for _ in $(seq 1 60); do
  code=$(curl -s -o /dev/null -w "%{http_code}" "http://127.0.0.1:${PORT}/api/stats" || true)
  if [[ "$code" == "401" || "$code" == "200" ]]; then
    break
  fi
  sleep 0.5
done

echo "Credentials: username=${USER_NAME}  password=${PASSWORD}"
echo "Starting Cloudflare Quick Tunnel..."
exec "$CLOUDFLARED" tunnel --no-autoupdate --url "http://127.0.0.1:${PORT}"
