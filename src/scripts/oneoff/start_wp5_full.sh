#!/usr/bin/env bash
set -euo pipefail
PY=/root/miniforge3/envs/panpath-ml/bin/python
SCRIPT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/src/scripts/train_full_mutation.py
LOG=/root/train_wp5_full.log
setsid nohup "$PY" -u "$SCRIPT" > "$LOG" 2>&1 < /dev/null &
echo "launched pid=$!"
