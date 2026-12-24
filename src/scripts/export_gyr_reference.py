#!/usr/bin/env python3
"""导出 E. coli gyrA/parC/parE 的 CARD 参考蛋白与核酸序列。"""
# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
_WORK = _Path(_os.environ.get("PANPATH_WORK") or (_ROOT / ".work"))
# --- end portable project root ---

import json
from pathlib import Path

G = _ROOT
card = json.load(open(G / "data/04_external/card/card.json"))
targets = {"3003294": "gyrA", "3003308": "parC", "3003316": "parE"}
outdir = (_WORK / "panpath_anchor/mutation")
outdir.mkdir(parents=True, exist_ok=True)

for acc, label in targets.items():
    entry = next(e for e in card.values() if isinstance(e, dict)
                 and e.get("ARO_accession") == acc)
    blocks = entry.get("model_sequences", {}).get("sequence", {})
    for block_id, block in blocks.items():
        for seq_kind, payload in block.items():
            s = payload.get("sequence", "")
            ac = payload.get("accession", "")
            print(f"{label} {seq_kind}: accession={ac} len={len(s)}")
            fn = outdir / f"{label}_{seq_kind}.fasta"
            with open(fn, "w") as fh:
                fh.write(f">{label}_{seq_kind}\n{s}\n")
    print()
