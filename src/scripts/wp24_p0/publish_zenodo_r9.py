#!/usr/bin/env python3
"""Publish PanPath R9 archives as a new Zenodo version.

The access token is read only from ZENODO_TOKEN. The script never prints it.
Example (PowerShell):
  $env:ZENODO_TOKEN = "..."
  python publish_zenodo_r9.py --deposition-id 25590180 --publish

Without --publish it creates/updates the draft and uploads files, then prints
the draft URL for manual review.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://zenodo.org/api"
FILES = [
    Path(r"G:\DoubaoData\chats\2026-12-17\PanPath_R9_code.zip"),
    Path(r"G:\DoubaoData\chats\2026-12-17\PanPath\data\05_results\wp24_p0_controls\PanPath_SourceData_R9.zip"),
]


def request(method: str, url: str, token: str, body=None, raw: bytes | None = None,
            content_type: str = "application/json"):
    headers = {"Authorization": f"Bearer {token}"}
    data = None
    if raw is not None:
        data = raw
        headers["Content-Type"] = content_type
    elif body is not None:
        data = json.dumps(body).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            payload = resp.read()
            return json.loads(payload.decode("utf-8")) if payload else {}
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"{method} {url} -> HTTP {exc.code}: {detail[:2000]}") from exc


def find_latest_draft(token: str, deposition_id: str) -> dict:
    """Create a new version if needed and return the editable deposition."""
    dep = request("GET", f"{API}/deposit/depositions/{deposition_id}", token)
    if dep.get("submitted") is False:
        return dep

    action = request(
        "POST",
        f"{API}/deposit/depositions/{deposition_id}/actions/newversion",
        token,
        body={},
    )
    latest = action.get("links", {}).get("latest_draft")
    if not latest:
        raise RuntimeError(f"Zenodo did not return latest_draft: {action}")
    return request("GET", latest, token)


def update_metadata(draft: dict, token: str) -> dict:
    metadata = dict(draft.get("metadata", {}))
    metadata.update({
        "title": "PanPath: R9 reproducibility code and source data",
        "version": "v0.5.0-r9",
        "upload_type": "software",
        "description": (
            "<p>R9 reproducibility archive for the PanPath pangenome-coordinate "
            "antimicrobial-resistance study. Includes P0-1 through P0-13 control "
            "scripts, audit tables, the R9 code snapshot and combined Source Data. "
            "Author and affiliation metadata are inherited from the prior Zenodo "
            "record and should be verified before publication.</p>"
        ),
    })
    # Preserve creators, license, keywords and related identifiers copied from
    # the previous version. Zenodo requires the metadata wrapper on update.
    return request("PUT", draft["links"]["self"], token, body={"metadata": metadata})


def upload_files(draft: dict, token: str) -> None:
    bucket = draft.get("links", {}).get("bucket")
    if not bucket:
        raise RuntimeError("Draft has no bucket upload link")
    existing = {f.get("filename") for f in draft.get("files", [])}
    for path in FILES:
        if not path.exists():
            raise FileNotFoundError(path)
        if path.name in existing:
            print(f"SKIP existing file: {path.name}")
            continue
        print(f"UPLOAD {path} ({path.stat().st_size} bytes)")
        request(
            "PUT",
            f"{bucket}/{urllib.parse.quote(path.name)}",
            token,
            raw=path.read_bytes(),
            content_type="application/octet-stream",
        )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--deposition-id", default="25590180",
                        help="Zenodo deposition/record ID to version; default is prior DOI suffix.")
    parser.add_argument("--publish", action="store_true",
                        help="Publish immediately. Without this flag, leave the draft for review.")
    args = parser.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        print("ERROR: set ZENODO_TOKEN first.", file=sys.stderr)
        return 2

    draft = find_latest_draft(token, args.deposition_id)
    draft = update_metadata(draft, token)
    upload_files(draft, token)

    if args.publish:
        published = request(
            "POST",
            f"{draft['links']['self']}/actions/publish",
            token,
            body={},
        )
        print("PUBLISHED", published.get("doi"), published.get("links", {}).get("record_html"))
    else:
        print("DRAFT_READY", draft.get("links", {}).get("html") or draft.get("links", {}).get("self"))
        print("Re-run with --publish after verifying authors, files and metadata.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
