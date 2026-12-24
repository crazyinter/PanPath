#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
# --- end portable project root ---

# 等待大图消融进程结束，然后输出完整结果。
set -u
PID=59201
for i in $(seq 1 70); do
  if ! kill -0 "$PID" 2>/dev/null; then
    echo "进程已结束"
    break
  fi
  sleep 5
done
echo "=== 进程状态 ==="
ps -o pid,etime,stat,comm -p "$PID" 2>/dev/null || echo "进程不存在"
echo "=== runs.csv ==="
cat $ROOT/data/05_results/wp2_308/ablation_runs.csv
echo "=== summary.json ==="
cat $ROOT/data/05_results/wp2_308/ablation_summary.json
