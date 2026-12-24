#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable project root ---

set -euo pipefail
PY=/root/miniforge3/envs/panpath-ml/bin/python
SCRIPT=$ROOT/src/scripts/train_full_mutation.py
LOG=$WORK/train_wp5_full.log
setsid nohup "$PY" -u "$SCRIPT" > "$LOG" 2>&1 < /dev/null &
echo "launched pid=$!"
