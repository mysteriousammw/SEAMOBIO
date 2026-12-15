#!/usr/bin/env bash
# Start SEAMOBIO WITHOUT Docker (Linux, macOS, WSL 2). Run it from this folder:   ./start.sh
# Settings come from a file named .env in this folder (copy docker/env.example to .env and edit it).
# Keep values in .env simple: no spaces, no quotes needed. The program stops when you press Ctrl+C.
# For a server that should keep running after you log out, see "Keeping it running" in the README.
set -euo pipefail
cd "$(dirname "$0")"
if [ -f .env ]; then set -a; . ./.env; set +a; fi
: "${SEAMOBIO_PASSWORD:?No lab password set. Copy docker/env.example to .env, set SEAMOBIO_PASSWORD in it, and run again.}"
if [ "$SEAMOBIO_PASSWORD" = "choose-a-lab-password" ]; then echo "Change SEAMOBIO_PASSWORD in .env first (it still has the example value)." >&2; exit 1; fi
export SEAMOBIO_DATA="${SEAMOBIO_DATA:-$PWD/seamobio-data}"   # uploads and results; copy this folder to back up
export SEAMOBIO_HOST="${SEAMOBIO_HOST:-0.0.0.0}"                # 0.0.0.0 = reachable from other computers
export SEAMOBIO_PORT="${SEAMOBIO_PORT:-8000}"
ENVNAME="${SEAMOBIO_ENV:-seamobio}"
# When started at boot (cron) the shell has not read ~/.bashrc, so look in the usual places.
if ! command -v micromamba >/dev/null 2>&1; then export PATH="$HOME/.local/bin:$HOME/bin:$HOME/micromamba/bin:$PATH"; fi
if [ -z "${MAMBA_ROOT_PREFIX:-}" ] && [ -d "$HOME/micromamba" ]; then export MAMBA_ROOT_PREFIX="$HOME/micromamba"; fi
if ! command -v micromamba >/dev/null 2>&1; then
  echo "micromamba is not installed or not on PATH. See README, step 'Install the tools'." >&2; exit 1
fi
if ! micromamba env list | grep -q -E "(^|[[:space:]/])${ENVNAME}([[:space:]]|$)"; then
  echo "The tool environment '${ENVNAME}' does not exist yet. Run:  micromamba create -y -f docker/seamobio-environment.yml" >&2; exit 1
fi
echo "SEAMOBIO starting on port ${SEAMOBIO_PORT}; data folder: ${SEAMOBIO_DATA}"
exec micromamba run -n "$ENVNAME" python "$PWD/app/seamobio_web.py"
