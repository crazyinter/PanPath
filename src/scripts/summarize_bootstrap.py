# --- portable project root (auto-inserted) ---
import os as _os
from pathlib import Path as _Path
_ROOT = _Path(_os.environ.get('PANPATH_ROOT') or _Path(__file__).resolve().parents[2])
# --- end portable project root ---

import json
import numpy as np
BASE = str(_ROOT)
d = json.load(open(BASE + "/data/05_results/wp16_stats/per_antibiotic_stats.json"))
print(f"抗生素数 {len(d)}")
# CI 覆盖情况
ci_lo = np.array([v["boot_d_auprc_ci"][0] for v in d.values()])
ci_au = np.array([v["boot_d_auprc_ci"][0] for v in d.values()])
n_pos = sum(1 for v in d.values() if v["boot_d_auprc_ci"][0] > 0)
print(f"AUPRC 差值 bootstrap 95%CI 下界 > 0 的抗生素: {n_pos}/{len(d)}")
bh = np.array([v["wilcoxon_p_bh"] for v in d.values()])
print(f"BH 校正后 q<0.05: {(bh < 0.05).sum()}/{len(d)}；最大 q={bh.max():.2e}")
raw = np.array([v["wilcoxon_p"] for v in d.values()])
print(f"原始 Wilcoxon p 范围: {raw.min():.2e} ~ {raw.max():.2e}")
# 示例 3 个
for k in list(d)[:3]:
    v = d[k]
    print(f"{k[:20]:20} G={v['graph_auprc']:.3f} L={v['linear_auprc']:.3f} "
          f"dCI=[{v['boot_d_auprc_ci'][0]:.3f},{v['boot_d_auprc_ci'][1]:.3f}] q={v['wilcoxon_p_bh']:.1e}")
