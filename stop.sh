#!/usr/bin/env bash
# Stop SEAMOBIO that was started with ./start.sh from this folder. A running job is stopped too
# and will start again from the beginning the next time SEAMOBIO starts; waiting jobs are kept.
cd "$(dirname "$0")"
if pgrep -f "$PWD/app/seamobio_web.py" >/dev/null; then
  pkill -f "$PWD/app/seamobio_web.py" && echo "SEAMOBIO stopped."
else
  echo "SEAMOBIO is not running."
fi
