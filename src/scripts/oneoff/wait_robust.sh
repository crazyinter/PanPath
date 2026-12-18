#!/usr/bin/env bash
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
cat /mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/05_results/wp2_308/ablation_runs.csv
