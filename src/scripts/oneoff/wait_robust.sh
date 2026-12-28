#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
# --- end portable project root ---

set -u
PID=79308
for i in $(seq 1 90); do
  if ! kill -0 "$PID" 2>/dev/null; then
    echo "进程已结束"
    break
  fi
  sleep 5
done
echo "=== runs.csv ==="
cat $ROOT/data/05_results/wp2_308/ablation_runs.csv
