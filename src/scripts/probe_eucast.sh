#!/bin/bash
UA='Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/120.0 Safari/537.36'
BASE='https://www.eucast.org/fileadmin/src/media/PDFs/EUCAST_files/Breakpoint_tables'
for f in 'v_16.0_Breakpoint_Tables.pdf' 'v_16.0_Breakpoint_Tables.xlsx' 'v_15.0_Breakpoint_Tables.pdf' 'v_15.0_Breakpoint_Tables.xlsx'; do
  code=$(curl -s -o /dev/null -w '%{http_code}' -A "$UA" "$BASE/$f")
  echo "$f -> $code"
done
