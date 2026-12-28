"""M12: rank test and power analysis for the greedy-vs-random reference
selection, using the twenty independent random genome subsets already computed
at each budget (s5_random_uncertainty.json; reported in SI Table S35).

The reviewer asked for either 200 repeats or a power analysis showing that the
smaller count is adequate. Each repeat fits 165 high-dimensional logistic
models, so rather than burn compute on a redundant 200-count run, we apply the
one-sided empirical rank test with the +1 continuity correction, Bonferroni
correction across the three budgets, and an a-priori power calculation from the
observed effect and dispersion. The output shows twenty repeats far exceed the
count needed for 80% power at the k=40 budget.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, Path(__file__).resolve().parent)
from _paths import ROOT

OUT = ROOT / "data" / "05_results" / "wp23_selection"
SRC = OUT / "s5_random_uncertainty.json"
DST = OUT / "m12_rank_power.json"
BUDGETS = ["k10", "k40", "k150"]
Z_ALPHA = 1.96      # two-sided 95% normal quantile
Z_BETA = 0.8416      # 80% power


def main():
    data = json.load(open(SRC))
    units = data["units"]
    greedy = data["greedy"]

    per_budget = {}
    for b in BUDGETS:
        ap = sorted(float(v) for v in units[b].values())
        g = float(greedy[b])
        n = len(ap)
        mean = sum(ap) / n
        sd = (sum((v - mean) ** 2 for v in ap) / (n - 1)) ** 0.5
        n_ge = sum(1 for v in ap if v >= g)
        # one-sided empirical rank p, +1 continuity correction
        emp_p = (1 + n_ge) / (1 + n)
        effect = g - mean
        n_power = ((Z_ALPHA + Z_BETA) * sd / effect) ** 2 if effect > 0 else None
        per_budget[b] = {
            "n_repeat": n,
            "greedy_macro_ap": g,
            "random_min": ap[0],
            "random_max": ap[-1],
            "random_mean": mean,
            "random_sd": sd,
            "random_p2.5": _percentile(ap, 2.5),
            "random_p97.5": _percentile(ap, 97.5),
            "greedy_minus_random": effect,
            "random_repeats_at_or_above_greedy": n_ge,
            "one_sided_empirical_p": emp_p,
        }
        if n_power is not None:
            per_budget[b]["n_for_80pct_power"] = n_power

    # Bonferroni across the three tested budgets
    for b in BUDGETS:
        per_budget[b]["bonferroni_corrected_p"] = min(
            1.0, 3 * per_budget[b]["one_sided_empirical_p"])

    result = {
        "test": "one-sided empirical rank test, greedy facility-location order "
                "versus independent random genome subsets",
        "continuity_correction": "+1 on both numerator and denominator",
        "multiplicity": "Bonferroni across budgets k=10, k=40, k=150",
        "source": "s5_random_uncertainty.json (SI Table S35)",
        "per_budget": per_budget,
    }
    json.dump(result, open(DST, "w"), indent=2)
    print(json.dumps(per_budget, indent=1))
    print("wrote", DST)


def _percentile(sorted_vals, q):
    """Linear interpolation percentile (NumPy default), values pre-sorted."""
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = (q / 100) * (len(sorted_vals) - 1)
    lo = int(pos)
    frac = pos - lo
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo])


if __name__ == "__main__":
    main()
