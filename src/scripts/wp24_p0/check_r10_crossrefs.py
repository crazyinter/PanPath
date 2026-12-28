#!/usr/bin/env python3
"""Check R10 citation order, abstract length and figure/table coverage."""
from __future__ import annotations

import json
import re
from pathlib import Path

PAPER = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath\paper")
MAIN = PAPER / "PanPath_正文_EN_R10_canonical.md"
SI = PAPER / "PanPath_Supplementary_EN_R10_canonical.md"
OUT = PAPER / "R10_crossref_check.json"
CITE = re.compile(r"\[(\d+(?:\s*[,，–—-]\s*\d+)*)\]")


def expand_nums(token: str):
    out = []
    for part in re.split(r"[,，]", token):
        part = part.strip()
        rng = re.split(r"[–—-]", part)
        if len(rng) == 2 and all(x.strip().isdigit() for x in rng):
            out.extend(range(int(rng[0]), int(rng[1]) + 1))
        elif part.isdigit():
            out.append(int(part))
    return out


def first_order(text: str):
    body = text.split("## References", 1)[0]
    seen, order = set(), []
    for m in CITE.finditer(body):
        for n in expand_nums(m.group(1)):
            if n not in seen:
                seen.add(n)
                order.append(n)
    return order


def main():
    main_text = MAIN.read_text(encoding="utf-8")
    si_text = SI.read_text(encoding="utf-8")
    body, refs = main_text.split("## References", 1)
    n_refs = len(re.findall(r"^\[\d+\]", refs, re.M))
    order = first_order(main_text)
    abstract = main_text.split("## Abstract", 1)[1].split("---", 1)[0]
    abstract_words = len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'./-]*", abstract))

    main_fig_defs = sorted(set(map(int, re.findall(r"\*\*Fig\.\s*(\d+)\s*\|", main_text))))
    main_fig_cites = sorted(set(int(x) for x in re.findall(r"Fig\.\s*(\d+)(?![S\d])", body)))
    main_tab_defs = sorted(set(map(int, re.findall(r"\*\*Table\s*(\d+)\.", main_text))))
    main_tab_cites = sorted(set(int(x) for x in re.findall(r"Table\s*(\d+)(?![S\d])", body)))

    si_table_defs = re.findall(r"^### Table (S\d+[a-z]?)\b", si_text, re.M)
    si_fig_defs = re.findall(r"^### Figure (S\d+)\b", si_text, re.M)
    combined = body + "\n" + si_text
    mentioned_ids = set()
    for grp in re.findall(r"Table(?:s)?\s+((?:S\d+[a-z]?)(?:\s*(?:,|and|–|-)\s*S?\d+[a-z]?)*)", combined):
        mentioned_ids.update(re.findall(r"S\d+[a-z]?", grp))
    for a, suffix_a, b, suffix_b in re.findall(r"S(\d+)([a-z]?)\s*[–-]\s*S?(\d+)([a-z]?)", combined):
        if not suffix_a and not suffix_b:
            mentioned_ids.update(f"S{i}" for i in range(int(a), int(b) + 1))
    fig_mentions = " ".join(re.findall(r"(?:Fig(?:ure|\.)?\s*S\d+(?:\s*(?:,|and|–|-)\s*S?\d+)*)", combined))
    mentioned_s_fig_ids = set(re.findall(r"S\d+", fig_mentions))

    result = {
        "abstract_words": abstract_words,
        "reference_count": n_refs,
        "first_citation_order_ok": order == list(range(1, n_refs + 1)),
        "first_order": order,
        "main_figures": {"defined": main_fig_defs, "cited": main_fig_cites,
                         "uncited_defs": sorted(set(main_fig_defs) - set(main_fig_cites)),
                         "undefined_citations": sorted(set(main_fig_cites) - set(main_fig_defs))},
        "main_tables": {"defined": main_tab_defs, "cited": main_tab_cites,
                        "uncited_defs": sorted(set(main_tab_defs) - set(main_tab_cites)),
                        "undefined_citations": sorted(set(main_tab_cites) - set(main_tab_defs))},
        "si_tables": {"defined_count": len(si_table_defs), "defined": si_table_defs,
                      "uncited": [x for x in si_table_defs if x not in mentioned_ids]},
        "si_figures": {"defined_count": len(si_fig_defs), "defined": si_fig_defs,
                       "uncited": [x for x in si_fig_defs if x not in mentioned_s_fig_ids]},
    }
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
