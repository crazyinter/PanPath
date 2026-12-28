"""检查 pangenome_pyg_308.pt 的结构与节点 genomes 实例格式。"""
from pathlib import Path
import torch

PROC = Path(__file__).resolve().parents[3] / "data/03_processed"
data = torch.load(PROC / "pangenome_pyg_308.pt", weights_only=False)

print("keys:", list(data.keys()) if hasattr(data, "keys") else type(data))
print("num nodes:", data.num_nodes, "num edges:", data.num_edges)
for attr in ["node_id", "node_name"]:
    if attr in data:
        v = data[attr]
        print(attr, "len", len(v), "example:", v[:2])

# 定位 genomes 字段
for k in data.keys():
    if "genome" in k.lower():
        v = data[k]
        print(f"\n[{k}] type {type(v)} len {len(v)}")
        print("first item:", v[0])
        break
