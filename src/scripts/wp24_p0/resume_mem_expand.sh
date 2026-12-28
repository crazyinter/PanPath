#!/usr/bin/env bash
# Resumable MEM R/S download and 300k-read mapping watcher.
# Existing validated files and generated NPZ files are skipped by the Python jobs.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${PANPATH_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
PY="${PANPATH_GRAPH_PYTHON:-/root/miniforge3/envs/panpath-graph/bin/python}"
P04="$ROOT/data/05_results/wp24_p0_controls/p0_4_real_depth"
G_FASTQ="$ROOT/data/06_external/liverpool/real_reads/fastq"
E_ROOT="${PANPATH_E_ROOT:-/mnt/e/DoubaoData/chats/2026-12-17/PanPath}"
E_FASTQ="$E_ROOT/data/06_external/liverpool/real_reads/fastq"
LOG_DIR="$P04/logs"

mkdir -p "$LOG_DIR"
export PANPATH_ROOT="$ROOT"

start_job() {
  local name="$1"
  local pattern="$2"
  shift 2

  if pgrep -f "$pattern" >/dev/null 2>&1; then
    echo "[$(date '+%F %T')] $name already running: $(pgrep -f "$pattern" | tr '\n' ' ')"
    return 0
  fi

  echo "[$(date '+%F %T')] starting $name"
  nohup "$@" >> "$LOG_DIR/${name}.log" 2>&1 &
  local pid=$!
  echo "$pid" > "$LOG_DIR/${name}.pid"
  echo "[$(date '+%F %T')] $name pid=$pid"
}

start_job \
  "mem_download_R" \
  "p0_4_download_liverpool.py .*--labels R" \
  "$PY" "$SCRIPT_DIR/p0_4_download_liverpool.py" \
  --labels R --workers 2 --downloader aria2

start_job \
  "mem_download_S" \
  "p0_4_download_liverpool.py .*--labels S" \
  "$PY" "$SCRIPT_DIR/p0_4_download_liverpool.py" \
  --labels S --workers 2 --downloader aria2 \
  --fastq-root "$E_FASTQ"

export P0_4_FASTQ_ROOTS="$E_FASTQ:$G_FASTQ"
start_job \
  "mem_map_watch" \
  "p0_4_mem_map_watch.py" \
  "$PY" "$SCRIPT_DIR/p0_4_mem_map_watch.py" \
  --workers 2 --threads 2 --poll-seconds 120

echo "[$(date '+%F %T')] status files:"
echo "  $P04/downloads/download_meropenem_R.json"
echo "  $P04/downloads/download_meropenem_S.json"
echo "  $P04/mem_expand_mapping_progress.json"

# Keep the WSL session alive when launched by a background task or terminal.
# Without a long-lived WSL process, WSL may reap nohup children after the
# one-shot launcher exits.
if [[ "${MEM_SUPERVISE:-0}" == "1" ]]; then
  echo "[$(date '+%F %T')] supervising background jobs; press Ctrl-C to stop"
  wait
fi
