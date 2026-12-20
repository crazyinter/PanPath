import json
BASE = "/mnt/g/DoubaoData/chats/2026-12-17/PanPath"
d = json.load(open(BASE + "/data/05_results/wp16_stats/per_antibiotic_stats.json"))
for ab, v in d.items():
    ci = v["boot_d_auprc_ci"]
    print(f"| {ab} | {v['n']} | {v['graph_auprc']:.3f} | {v['linear_auprc']:.3f} | "
          f"[{ci[0]:.3f}, {ci[1]:.3f}] | {v['wilcoxon_p_bh']:.2e} |")
