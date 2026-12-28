#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
# --- end portable project root ---

DIR=$ROOT/data/04_external/full_evidence
a=$(ls "$DIR"/*.npz | wc -l)
sleep 45
b=$(ls "$DIR"/*.npz | wc -l)
echo "rate=$((b-a)) per 45s => $(( (b-a)*4/3 )) per min; a=$a b=$b"
uptime
echo "minimap procs: $(pgrep -c minimap2)  wgsim: $(pgrep -c wgsim)"
