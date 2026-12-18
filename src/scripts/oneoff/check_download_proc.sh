#!/usr/bin/env bash
ps aux | grep -E "download_full" | grep -v grep
echo "--- count ---"
ls /mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/full_fasta/*.fasta 2>/dev/null | wc -l
