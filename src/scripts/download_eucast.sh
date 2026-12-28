#!/bin/bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
# --- end portable project root ---

UA='Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/120.0 Safari/537.36'
OUT="$ROOT/data/06_external/liverpool/EUCAST_v15.0_Breakpoint_Tables.pdf"
curl -sL -A "$UA" -o "$OUT" 'https://www.eucast.org/fileadmin/src/media/PDFs/EUCAST_files/Breakpoint_tables/v_15.0_Breakpoint_Tables.pdf'
ls -la "$OUT"
file "$OUT"
