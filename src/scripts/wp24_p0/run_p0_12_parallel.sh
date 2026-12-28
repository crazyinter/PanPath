#!/usr/bin/env bash
# Parallel, checkpointed runner for P0-12 fold-specific KP rebuilds.
# Each worker owns one fold directory and evidence/foldK cache. Rerunning this
# script reuses completed PPanGGOLiN tables, minimap2 indexes and isolate NPZs.
set -euo pipefail

ROOT="${PANPATH_ROOT:-/mnt/g/DoubaoData/chats/2026-12-17/PanPath}"
PYTHON_BIN="${PANPATH_PYTHON:-/root/miniforge3/envs/panpath-ml/bin/python}"
SCRIPT="$ROOT/src/scripts/wp24_p0/p0_12_kp_strict_folds.py"
LOGDIR="$ROOT/data/05_results/wp24_p0_controls/p0_12_kp_strict/logs"
N_FOLDS="${P0_12_FOLDS:-5}"
PPAN_THREADS="${P0_12_PPAN_THREADS:-6}"
MAP_THREADS="${P0_12_MAP_THREADS:-3}"
N_BOOT="${P0_12_N_BOOT:-2000}"

mkdir -p "$LOGDIR"
cd "$ROOT"

pids=()
for ((k=0; k<N_FOLDS; k++)); do
  echo "[p0_12] starting fold $k at $(date -Is)"
  PANPATH_ROOT="$ROOT" "$PYTHON_BIN" "$SCRIPT" \
    --folds "$N_FOLDS" \
    --fold-indices "$k" \
    --no-aggregate \
    --ppan-threads "$PPAN_THREADS" \
    --map-threads "$MAP_THREADS" \
    --n-boot "$N_BOOT" \
    > "$LOGDIR/worker_${k}.log" 2>&1 &
  pids+=("$!")
done

failed=0
for pid in "${pids[@]}"; do
  if ! wait "$pid"; then
    failed=1
  fi
done

if [[ "$failed" -ne 0 ]]; then
  echo "[p0_12] one or more fold workers failed; inspect $LOGDIR/worker_*.log" >&2
  exit 1
fi

echo "[p0_12] all fold workers complete; aggregating pooled OOF metrics at $(date -Is)"
PANPATH_ROOT="$ROOT" "$PYTHON_BIN" "$SCRIPT" \
  --folds "$N_FOLDS" \
  --aggregate-only \
  --n-boot "$N_BOOT"
