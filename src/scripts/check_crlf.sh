#!/bin/bash
f=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/08_saureus/sa_cohort.csv
file "$f"
echo "--- first line bytes ---"
head -1 "$f" | od -c
echo "--- count CR ---"
grep -c $'\r' "$f" || echo 0
