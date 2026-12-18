#!/usr/bin/env bash
DIR=/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/full_evidence
a=$(ls "$DIR"/*.npz | wc -l)
sleep 60
b=$(ls "$DIR"/*.npz | wc -l)
echo "rate=$((b-a)) per 60s; a=$a b=$b"
