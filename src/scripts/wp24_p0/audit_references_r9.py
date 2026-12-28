#!/usr/bin/env python3
"""Audit numbered Markdown references against Crossref metadata and citation order."""
from __future__ import annotations

import csv
import difflib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(r"G:\DoubaoData\chats\2026-12-17\PanPath")
PAPER = ROOT / "paper"
MAIN = PAPER / "PanPath_正文_EN_R9.md"
SI = PAPER / "PanPath_Supplementary_EN_R9.md"
OUT_JSON = PAPER / "R9_reference_audit.json"
OUT_CSV = PAPER / "R9_reference_audit.csv"

REF_RE = re.compile(r"^\[(\d+)\]\s+(.*)$")
CITE_RE = re.compile(r"\[(\d+(?:\s*[,，–—-]\s*\d+)*)\]")


def parse_refs(text: str):
    in_ref = False
    refs = {}
    for line in text.splitlines():
        if line.strip() == "## References":
            in_ref = True
            continue
        if in_ref:
            m = REF_RE.match(line.strip())
            if m:
                refs[int(m.group(1))] = m.group(2).strip()
    return refs


def title_from_ref(ref: str) -> str:
    """Select the longest title-like sentence before journal metadata."""
    clean = re.sub(r"\*([^*]+)\*", r"\1", ref)
    clean = re.sub(r"https?://\S+", "", clean)
    parts = [p.strip() for p in clean.split(". ") if p.strip()]
    candidates = []
    for p in parts[:5]:
        words = re.findall(r"[A-Za-z][A-Za-z0-9’'-]+", p)
        # Author blocks are dominated by initials/family names and usually short.
        if len(words) >= 4 and not re.search(r"\b(19|20)\d{2}\b", p):
            candidates.append((len(words), p))
    if candidates:
        title = max(candidates, key=lambda x: x[0])[1]
    else:
        title = parts[1] if len(parts) > 1 else clean
    return re.sub(r"\s+", " ", title).strip().rstrip(".")


def crossref(title: str):
    q = urllib.parse.quote(title)
    url = f"https://api.crossref.org/works?query.title={q}&rows=3&mailto=panpath@example.org"
    req = urllib.request.Request(url, headers={"User-Agent": "PanPathReferenceAudit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            data = json.load(resp)
        items = data.get("message", {}).get("items", [])
        if not items:
            return None
        it = items[0]
        cand_title = (it.get("title") or [""])[0]
        ratio = difflib.SequenceMatcher(None, title.lower(), cand_title.lower()).ratio()
        return {
            "match_ratio": round(ratio, 3),
            "query": title,
            "crossref_title": cand_title,
            "doi": it.get("DOI", ""),
            "journal": (it.get("container-title") or [""])[0],
            "year": (it.get("published-print") or it.get("published-online") or it.get("issued") or {}).get("date-parts", [[None]])[0][0],
            "authors": ", ".join(
                f"{a.get('family','')}" for a in it.get("author", [])[:4]
            ),
        }
    except Exception as e:  # network/API errors are audit warnings, not fatal
        return {"error": str(e)}


def cited_numbers(text: str):
    nums = []
    for m in CITE_RE.finditer(text):
        token = m.group(1)
        # skip table-like [1]? Citation regex only bracket digits; references section excluded by caller.
        for part in re.split(r"[,，]", token):
            part = part.strip()
            rng = re.split(r"[–—-]", part)
            if len(rng) == 2 and rng[0].isdigit() and rng[1].isdigit():
                nums.extend(range(int(rng[0]), int(rng[1]) + 1))
            elif part.isdigit():
                nums.append(int(part))
    return nums


def main():
    text = MAIN.read_text(encoding="utf-8")
    body, ref_section = text.split("## References", 1)
    refs = parse_refs("## References\n" + ref_section)
    rows = []
    for n, ref in sorted(refs.items()):
        title = title_from_ref(ref)
        meta = crossref(title)
        time.sleep(0.15)
        row = {"number": n, "reference": ref, "parsed_title": title}
        if meta:
            row.update(meta)
        rows.append(row)
        print(n, row.get("match_ratio"), title[:80])

    order = []
    seen = set()
    for n in cited_numbers(body):
        if n not in seen:
            seen.add(n)
            order.append(n)
    expected = list(range(1, len(refs) + 1))
    missing_def = sorted(set(cited_numbers(body)) - set(refs))
    uncited = sorted(set(refs) - seen)
    order_issue = None if order == expected else {
        "first_order": order[:80],
        "first_violation": next(((i, a, b) for i, (a, b) in enumerate(zip(order, expected), 1) if a != b), None),
    }

    si_text = SI.read_text(encoding="utf-8") if SI.exists() else ""
    si_refs = parse_refs(si_text) if "## References" in si_text else {}
    result = {
        "main_reference_count": len(refs),
        "main_first_citation_order_ok": order == expected,
        "first_citation_order": order,
        "order_issue": order_issue,
        "cited_but_undefined": missing_def,
        "defined_but_uncited": uncited,
        "si_has_reference_section": bool(si_refs),
        "si_reference_count": len(si_refs),
        "crossref": rows,
    }
    OUT_JSON.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    with OUT_CSV.open("w", encoding="utf-8-sig", newline="") as fh:
        fields = ["number", "match_ratio", "year", "journal", "doi", "crossref_title", "parsed_title", "authors", "error", "reference"]
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(json.dumps({k: v for k, v in result.items() if k != "crossref"}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
