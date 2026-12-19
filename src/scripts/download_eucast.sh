#!/bin/bash
UA='Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/120.0 Safari/537.36'
OUT='/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/06_external/liverpool/EUCAST_v15.0_Breakpoint_Tables.pdf'
curl -sL -A "$UA" -o "$OUT" 'https://www.eucast.org/fileadmin/src/media/PDFs/EUCAST_files/Breakpoint_tables/v_15.0_Breakpoint_Tables.pdf'
ls -la "$OUT"
file "$OUT"
