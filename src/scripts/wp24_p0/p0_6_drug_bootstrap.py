#!/usr/bin/env python3
"""Drug-level paired bootstrap for P0-6 reference resampling.

The five random k=40 references are construction replicates.  For each drug
and feature set, their mean AP is compared with a deterministic greedy
reference.  Bootstrap resampling is over the 33 paired drug endpoints; it is
not a strain/ST cluster bootstrap and does not turn the five construction
replicates into biological samples.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
P06 = ROOT / "data/05_results/wp24_p0_controls/p0_6_reference_resampling"
SEED = 20261227
N_BOOT = 10000

FEATURE_COLUMNS = {
    "P": "ap_P",
    "PS": "ap_PS",
    "all": "ap_all",
}


def percentile_ci(samples: np.ndarray) -> list[float]:
    return [float(np.quantile(samples, 0.025)), float(np.quantile(samples, 0.975))]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wide-csv", type=Path, default=P06 / "p0_6_drug_cumulative_wide.csv")
    ap.add_argument("--out-dir", type=Path, default=P06)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    args = ap.parse_args()

    df = pd.read_csv(args.wide_csv)
    design_path = P06 / "p0_6_design.json"
    if design_path.exists():
        design = json.loads(design_path.read_text(encoding="utf-8"))
        random_ids = sorted(design.get("replicates", {}).keys() if isinstance(design.get("replicates"), dict)
                            else design.get("replicates", []))
    else:
        random_ids = sorted(x for x in df.reference_id.unique() if not str(x).startswith("greedy_"))
    random_ids = [x for x in random_ids if x in set(df.reference_id)]
    baseline_ids = [x for x in ("greedy_k40", "greedy_k308") if x in set(df.reference_id)]

    rng = np.random.default_rng(SEED)
    rows = []
    details = {
        "seed": SEED,
        "n_boot": args.n_boot,
        "bootstrap_unit": "paired drug endpoint",
        "random_reference_ids": random_ids,
        "note": (
            "Random-reference SD/range quantifies construction variability; "
            "the percentile CI below resamples drug endpoints after averaging "
            "the five random references within each drug. It is not an ST "
            "cluster or patient-level CI."
        ),
        "baselines": {},
    }

    random_df = (
        df[df.reference_id.isin(random_ids)]
        .groupby("drug", as_index=False)[list(FEATURE_COLUMNS.values())]
        .mean()
    )

    drug_order = random_df["drug"].tolist()
    boot_idx = rng.integers(0, len(drug_order), size=(args.n_boot, len(drug_order)))

    for baseline_id in baseline_ids:
        base_df = df[df.reference_id == baseline_id].set_index("drug").loc[drug_order].reset_index()
        details["baselines"][baseline_id] = {"feature_sets": {}}
        for fs, col in FEATURE_COLUMNS.items():
            rv = random_df[col].to_numpy(float)
            bv = base_df[col].to_numpy(float)
            delta = rv - bv
            boot_delta = delta[boot_idx].mean(axis=1)
            row = {
                "baseline_id": baseline_id,
                "feature_set": fs,
                "n_drugs": len(drug_order),
                "random_macro_ap": float(rv.mean()),
                "baseline_macro_ap": float(bv.mean()),
                "mean_paired_delta": float(delta.mean()),
                "median_paired_delta": float(np.median(delta)),
                "ci95_low": percentile_ci(boot_delta)[0],
                "ci95_high": percentile_ci(boot_delta)[1],
                "n_random_higher": int((delta > 0).sum()),
                "n_baseline_higher": int((delta < 0).sum()),
                "n_ties": int((delta == 0).sum()),
            }
            rows.append(row)
            details["baselines"][baseline_id]["feature_sets"][fs] = row

        # Macro-ordered attribution: resample drugs, average component APs,
        # then form gains and the shell share as a ratio of macro gains.
        attr = {}
        for label, frame in [("random_mean", random_df), (baseline_id, base_df)]:
            p = frame["ap_P"].to_numpy(float)
            ps = frame["ap_PS"].to_numpy(float)
            al = frame["ap_all"].to_numpy(float)
            bp, bps, bal = p[boot_idx].mean(1), ps[boot_idx].mean(1), al[boot_idx].mean(1)
            shell_gain = bps - bp
            cloud_gain = bal - bps
            total_gain = bal - bp
            shell_share = shell_gain / total_gain
            attr[label] = {
                "macro_P": float(p.mean()),
                "macro_PS": float(ps.mean()),
                "macro_all": float(al.mean()),
                "shell_gain": float((ps - p).mean()),
                "cloud_gain": float((al - ps).mean()),
                "total_gain": float((al - p).mean()),
                "shell_share_of_total": float((ps.mean() - p.mean()) / (al.mean() - p.mean())),
                "shell_gain_ci95": percentile_ci(shell_gain),
                "cloud_gain_ci95": percentile_ci(cloud_gain),
                "total_gain_ci95": percentile_ci(total_gain),
                "shell_share_ci95": percentile_ci(shell_share),
            }
        details["baselines"][baseline_id]["macro_attribution"] = attr

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "p0_6_paired_drug_bootstrap.csv"
    out_json = out_dir / "p0_6_paired_drug_bootstrap.json"
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(details, ensure_ascii=False, indent=2), encoding="utf-8")
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nwrote {out_csv}")
    print(f"wrote {out_json}")


if __name__ == "__main__":
    main()
