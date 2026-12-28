#!/usr/bin/env python3
"""Shared resumable I/O, logging and data-loading helpers for WP24 P0 controls.

The P0 analyses deliberately write outside the historical result directories:
``data/05_results/wp24_p0_controls``.  Long-running units are checkpointed as
individual JSON/NPZ files so an interrupted run can skip completed units.
"""
from __future__ import annotations

import csv
import json
import logging
import os
import sys
import time
from pathlib import Path
from typing import Any, Iterable

import numpy as np

_HERE = Path(__file__).resolve().parent
_SCRIPTS = _HERE.parent
sys.path.insert(0, str(_SCRIPTS))
from _paths import ROOT  # noqa: E402

P0_ROOT = ROOT / "data" / "05_results" / "wp24_p0_controls"
CACHE_DIR = P0_ROOT / "cache"
CKPT_DIR = P0_ROOT / "checkpoints"
LOG_DIR = P0_ROOT / "logs"
OOF_DIR = ROOT / "data" / "05_results" / "wp16_stats" / "frozen_oof"
EVID_DIR = ROOT / "data" / "04_external"

for d in (P0_ROOT, CACHE_DIR, CKPT_DIR, LOG_DIR):
    d.mkdir(parents=True, exist_ok=True)

_START_TIME = time.time()


def elapsed() -> str:
    sec = int(time.time() - _START_TIME)
    h, rem = divmod(sec, 3600)
    m, s = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def get_logger(name: str = "p0") -> logging.Logger:
    logger = logging.getLogger(f"wp24.{name}")
    if logger.handlers:
        return logger
    logger.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(LOG_DIR / f"{name}.log", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def log(msg: str, name: str = "p0") -> None:
    get_logger(name).info(msg)


def atomic_json(path: Path, obj: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=2, sort_keys=False)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def read_json(path: Path, default: Any = None) -> Any:
    path = Path(path)
    if not path.exists():
        return default
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def checkpoint_path(experiment: str, unit: str, suffix: str = "json") -> Path:
    safe = "".join(ch if ch.isalnum() or ch in "._-=" else "_" for ch in str(unit))
    d = CKPT_DIR / experiment
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{safe}.{suffix}"


def is_done(experiment: str, unit: str) -> bool:
    p = checkpoint_path(experiment, unit)
    if not p.exists():
        return False
    try:
        return read_json(p).get("status") == "done"
    except Exception:
        return False


def mark_done(experiment: str, unit: str, payload: dict | None = None) -> Path:
    out = {
        "status": "done",
        "unit": unit,
        "elapsed": elapsed(),
        "payload": payload or {},
    }
    p = checkpoint_path(experiment, unit)
    atomic_json(p, out)
    return p


def save_csv(path: Path, fieldnames: Iterable[str], rows: Iterable[dict]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fieldnames))
        w.writeheader()
        for row in rows:
            w.writerow(row)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def load_cohort_gids() -> list[str]:
    with (EVID_DIR / "bvbrc" / "full_cohort.csv").open(encoding="utf-8") as fh:
        return [r["genome_id"] for r in csv.DictReader(fh)]


def load_st_map() -> dict[str, str]:
    out: dict[str, str] = {}
    p = EVID_DIR / "bvbrc" / "full_mlst.csv"
    with p.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            st = (r.get("st") or "").strip()
            out[r["genome_id"]] = st if st and st.lower() not in {"na", "nan", "none"} else ""
    return out


def groups_for(gids: list[str], st_map: dict[str, str]) -> np.ndarray:
    return np.array(
        [st_map.get(g, "") or f"__missing_st__::{g}" for g in gids],
        dtype=object,
    )


def load_phenotype_matrix() -> tuple[list[str], list[str], dict[str, dict[str, str]]]:
    p = EVID_DIR / "bvbrc" / "phenotype_matrix.csv"
    with p.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        antibiotics = [c for c in reader.fieldnames if c != "genome_id"]
        rows = {r["genome_id"]: r for r in reader}
    return antibiotics, list(rows.keys()), rows


def list_oof_tasks() -> list[Path]:
    return sorted(OOF_DIR.glob("*.npz"))


def gpu_info() -> dict:
    """Return optional torch/CUDA information without making torch mandatory."""
    info = {"cuda_available": False}
    try:
        import torch  # type: ignore

        info["torch_version"] = torch.__version__
        info["cuda_available"] = bool(torch.cuda.is_available())
        if info["cuda_available"]:
            info["device"] = torch.cuda.get_device_name(0)
            props = torch.cuda.get_device_properties(0)
            info["memory_gb"] = round(props.total_memory / 1024**3, 2)
    except Exception as exc:  # pragma: no cover - optional environment probe
        info["error"] = repr(exc)
    return info
