#!/usr/bin/env python3
"""探测 BV-BRC genome 表按物种查询（原始RQL，不编码）。"""
import subprocess

url = "https://www.bv-brc.org/api/genome/?eq(taxon_id,573)&limit(1)"
out = subprocess.run(["curl", "-sS", "--max-time", "60", url],
                     capture_output=True, text=True)
print("Klebsiella (taxon 573) sample:")
print(out.stdout[:1800])
