#!/usr/bin/env python3
"""把 BV-BRC genome_sequence 返回的 JSON 数组转成标准 FASTA。"""
import json
from pathlib import Path

MS = Path("/mnt/g/DoubaoData/chats/2026-12-17/PanPath/data/04_external/mock_species")
WIDTH = 70

for jf in MS.glob("*.fasta"):
    raw = jf.read_text()
    if not raw.lstrip().startswith("["):
        continue
    records = json.loads(raw)
    lines = []
    for rec in records:
        seq = rec["sequence"].strip()
        lines.append(f">{rec['accession']}")
        lines.extend(seq[i:i + WIDTH] for i in range(0, len(seq), WIDTH))
    jf.write_text("\n".join(lines) + "\n")
    print(f"{jf.name}: {len(records)} contigs, {sum(len(r['sequence']) for r in records)} bp")
