#!/usr/bin/env python3
"""Prepare R9 main text: concise abstract, added verified reviews, citation renumbering."""
from __future__ import annotations

import json
import re
from pathlib import Path

PAPER = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath\paper")
MAIN = PAPER / "PanPath_正文_EN_R9.md"
SI = PAPER / "PanPath_Supplementary_EN_R9.md"
MAP_OUT = PAPER / "R9_citation_map.json"

NEW_REFS = {
    "MCINERNEY2017": "McInerney J. O., McNally A. & O'Connell M. J. Why prokaryotes have pangenomes. *Nat. Microbiol.* 2, 17040 (2017). DOI:10.1038/nmicrobiol.2017.40.",
    "SU2019": "Su M., Satola S. W. & Read T. D. Genome-based prediction of bacterial antibiotic resistance. *J. Clin. Microbiol.* 57, e01405-18 (2019). DOI:10.1128/JCM.01405-18.",
    "HENDRIKSEN2019": "Hendriksen R. S. et al. Global monitoring of antimicrobial resistance based on metagenomics analyses of urban sewage. *Nat. Commun.* 10, 1124 (2019). DOI:10.1038/s41467-019-08853-3.",
}

NEW_ABSTRACT = """Clinical sequencing performance remains an important validation question. Under fixed presence-based models, a species-wide pangenome workflow raised mean AP from 0.577 to 0.799 across 9,412 *Escherichia coli* isolates and 33 rigorously resolved phenotypes (paired difference +0.222; endpoint-bootstrap interval [+0.183, +0.264]). Shell coordinates provided the dominant fixed-order incremental signal, and 40 genomes selected by coverage retained near-full rebuilt-reference performance. Fold-specific reference rebuilding reproduced positive persistent-plus-shell gains in both *Staphylococcus aureus* and *Klebsiella pneumoniae*. Exact-depth real-read mapping, count encodings, depth perturbations, lineage resampling and a same-fold boosted-tree model supported the robustness of the ranking signal. Detailed matched-dimensional, reference-resampling, threshold, topology, metadata and external-baseline diagnostics are consolidated in the Supplementary Notes. The results establish a reproducible coordinate-design and benchmarking framework for enriched genomic cohorts; prospective clinical calibration and harmonised external-method validation remain separate objectives."""


def parse_old_refs(ref_text: str):
    refs = {}
    for line in ref_text.splitlines():
        m = re.match(r"^\[(\d+)\]\s+(.*)$", line.strip())
        if m:
            refs[int(m.group(1))] = m.group(2).strip()
    return refs


def collapse(nums):
    nums = sorted(set(nums))
    parts = []
    i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j - i >= 2:
            parts.append(f"{nums[i]}–{nums[j]}")
        elif j > i:
            parts.extend([str(nums[i]), str(nums[j])])
        else:
            parts.append(str(nums[i]))
        i = j + 1
    return "[" + ", ".join(parts) + "]"


def transform_main():
    text = MAIN.read_text(encoding="utf-8")

    # Replace abstract body.
    text = re.sub(r"(## Abstract\s*\n)(.*?)(\n---)", lambda m: m.group(1) + NEW_ABSTRACT + m.group(3), text, flags=re.S)

    # Add verified high-level references at natural first-use points.
    text = text.replace(
        "genomic islands, prophages and plasmids [1];",
        "genomic islands, prophages and plasmids [1,MCINERNEY2017];",
    )
    text = text.replace(
        "the error propagates from an incomplete gene profile to an incorrect phenotype.",
        "the error propagates from an incomplete gene profile to an incorrect phenotype. Metagenomic sequencing also provides a population-surveillance layer for resistance genes in wastewater and other complex microbial communities [HENDRIKSEN2019].",
    )
    text = text.replace(
        "Rapid genome-based resistance prediction is established for species with well-curated determinant and variant catalogues [13].",
        "Rapid genome-based resistance prediction is established for species with well-curated determinant and variant catalogues [13,SU2019].",
    )

    body, ref_section = text.split("## References", 1)
    old_refs = parse_old_refs(ref_section)
    mapping: dict[str, int] = {}
    next_n = 1

    def get_id(key):
        nonlocal next_n
        if key not in mapping:
            mapping[key] = next_n
            next_n += 1
        return mapping[key]

    cite_re = re.compile(r"\[([0-9A-Z_,\s–—-]+)\]")

    def repl(m):
        raw = m.group(1)
        ids = []
        for item in re.split(r"[,，]", raw):
            item = item.strip()
            rng = re.split(r"[–—-]", item)
            if len(rng) == 2 and rng[0].strip().isdigit() and rng[1].strip().isdigit():
                for old in range(int(rng[0]), int(rng[1]) + 1):
                    ids.append(get_id(f"OLD:{old}"))
            elif item.isdigit():
                ids.append(get_id(f"OLD:{int(item)}"))
            elif item in NEW_REFS:
                ids.append(get_id(item))
        return collapse(ids) if ids else m.group(0)

    new_body = cite_re.sub(repl, body)

    # Every defined old reference should have been encountered; assign any stragglers.
    for old in sorted(old_refs):
        get_id(f"OLD:{old}")
    for key in NEW_REFS:
        get_id(key)

    inv = {v: k for k, v in mapping.items()}
    out_refs = ["## References", ""]
    for n in range(1, next_n):
        key = inv[n]
        if key.startswith("OLD:"):
            old = int(key.split(":", 1)[1])
            content = old_refs[old]
        else:
            content = NEW_REFS[key]
        out_refs.append(f"[{n}] {content}")
        out_refs.append("")

    MAIN.write_text(new_body.rstrip() + "\n\n---\n\n" + "\n".join(out_refs).rstrip() + "\n", encoding="utf-8")

    simple_map = {int(k.split(":", 1)[1]): v for k, v in mapping.items() if k.startswith("OLD:")}
    MAP_OUT.write_text(json.dumps({"old_to_new": simple_map, "new_refs": NEW_REFS}, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"main refs={next_n-1}; mapping saved")
    return simple_map


SI_OBSOLETE_TO_OLD_MAIN = {
    24: 35, 25: 34, 26: 36, 29: 21, 30: 22, 31: 23, 32: 24, 33: 25,
    34: 27, 35: 28, 36: 29, 37: 30, 38: 31, 39: 18, 40: 33, 43: 14, 44: 15,
}


def transform_si(old_to_new):
    if not SI.exists():
        return
    text = SI.read_text(encoding="utf-8")

    def repl(m):
        token = m.group(1)
        # The SI historically had its own local numbering in comparison tables.
        # These observed single citations are first canonicalized to R8 main IDs.
        if token.isdigit() and int(token) in SI_OBSOLETE_TO_OLD_MAIN:
            old = SI_OBSOLETE_TO_OLD_MAIN[int(token)]
            return f"[{old_to_new.get(old, old)}]"
        parts = []
        for item in re.split(r"[,，]", token):
            item = item.strip()
            rng = re.split(r"[–—-]", item)
            if len(rng) == 2 and rng[0].isdigit() and rng[1].isdigit():
                nums = [old_to_new.get(i, i) for i in range(int(rng[0]), int(rng[1]) + 1)]
            elif item.isdigit():
                old = int(item)
                if old in SI_OBSOLETE_TO_OLD_MAIN:
                    old = SI_OBSOLETE_TO_OLD_MAIN[old]
                nums = [old_to_new.get(old, old)]
            else:
                return m.group(0)
            parts.extend(nums)
        return collapse(parts)

    new_text = re.sub(r"\[(\d+(?:\s*[,，–—-]\s*\d+)*)\]", repl, text)
    SI.write_text(new_text, encoding="utf-8")
    print("SI numeric citations canonicalized and remapped")


if __name__ == "__main__":
    mp = transform_main()
    transform_si(mp)
