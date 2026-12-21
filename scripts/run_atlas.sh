#!/usr/bin/env bash
# Launch the 0p AFDB-2M Protein Universe Atlas on port 8095 (override: PORT=xxxx ./scripts/run_atlas.sh).
#   ./scripts/run_atlas.sh          foreground (Ctrl-C to stop)
#   ./scripts/run_atlas.sh --bg     detached; stdin/stdout/stderr redirected, PID in logs/atlas.pid
#   ./scripts/run_atlas.sh --stop   stop the detached server
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
PORT="${PORT:-8095}"
HOST="${HOST:-0.0.0.0}"
LOG="$REPO_ROOT/logs/atlas_${PORT}.log"
PIDF="$REPO_ROOT/logs/atlas.pid"
mkdir -p "$REPO_ROOT/logs"
cd "$REPO_ROOT"

if [[ "${1:-}" == "--stop" ]]; then
  if [[ -f "$PIDF" ]] && kill -0 "$(cat "$PIDF")" 2>/dev/null; then
    kill "$(cat "$PIDF")"
    echo "stopped $(cat "$PIDF")"
    rm -f "$PIDF"
  else
    echo "no running atlas (pidfile $PIDF)"
  fi
  exit 0
fi

if (exec 3<>"/dev/tcp/127.0.0.1/$PORT") 2>/dev/null; then
  echo "port $PORT is already in use — stop that server first (./scripts/run_atlas.sh --stop, or PORT=... to pick another)" >&2
  exit 1
fi

if [[ "${1:-}" == "--bg" ]]; then
  nohup "$PY" server.py --host "$HOST" --port "$PORT" </dev/null >"$LOG" 2>&1 &
  echo $! >"$PIDF"
  for _ in $(seq 1 120); do
    if curl -fs "http://127.0.0.1:$PORT/api/stats" >/dev/null 2>&1; then
      echo "atlas ready: http://$(hostname -f 2>/dev/null || hostname):$PORT/  (pid $(cat "$PIDF"), log $LOG)"
      exit 0
    fi
    kill -0 "$(cat "$PIDF")" 2>/dev/null || { echo "server exited; see $LOG" >&2; tail -20 "$LOG" >&2; exit 1; }
    sleep 1
  done
  echo "server still starting after 120 s; see $LOG" >&2
  exit 1
fi

echo "0p Atlas → http://$(hostname -f 2>/dev/null || hostname):$PORT/"
exec "$PY" server.py --host "$HOST" --port "$PORT"
