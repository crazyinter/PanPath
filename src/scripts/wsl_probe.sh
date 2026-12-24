#!/usr/bin/env bash
set -e
echo "=== conda envs ==="
ls /root/miniforge3/envs/ 2>/dev/null || true
echo "=== ppanggolin binaries ==="
ls /root/miniforge3/envs/*/bin/ppanggolin 2>/dev/null || true
echo "=== panpath-graph tools ==="
ls /root/miniforge3/envs/panpath-graph/bin/ 2>/dev/null | grep -iE 'ppang|minimap|wgsim' || true
echo "=== wgsim ==="
ls -l /usr/bin/wgsim 2>/dev/null || true
echo "=== mlst ==="
ls /root/miniforge3/envs/mlst/bin/mlst 2>/dev/null || true
