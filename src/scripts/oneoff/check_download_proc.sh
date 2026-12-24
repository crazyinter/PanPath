#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
# --- end portable project root ---

ps aux | grep -E "download_full" | grep -v grep
echo "--- count ---"
ls $ROOT/data/04_external/full_fasta/*.fasta 2>/dev/null | wc -l
