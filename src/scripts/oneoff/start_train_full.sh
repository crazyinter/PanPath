#!/usr/bin/env bash
set -euo pipefail
PY=/root/miniforge3/envs/panpath-ml/bin/python
SCRIPT=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/src/scripts/train_full.py
LOG=/root/train_full.log
setsid nohup "$PY" -u "$SCRIPT" > "$LOG" 2>&1 < /dev/null &
echo "launched pid=$!"
sleep 5
echo "--- first log lines ---"
head -5 "$LOG" || true
