#!/usr/bin/env python3
"""搜索 ENA 真实人类粪便宏基因组 run，筛选可下载的成对样本。"""
import json
from urllib.parse import urlencode
from urllib.request import urlopen

BASE = "https://www.ebi.ac.uk/ena/portal/api/search"
query = 'library_strategy="METAGENOMIC"'
params = {
    "result": "read_run",
    "query": query,
    "fields": "run_accession,study_accession,sample_title,fastq_ftp,fastq_bytes,"
              "read_count,base_count,library_strategy",
    "format": "json",
    "limit": "40",
}
url = BASE + "?" + urlencode(params)
data = json.loads(urlopen(url, timeout=60).read())
print(f"returned {len(data)} runs")
for r in data:
    bc = int(r.get("base_count") or 0)
    print(f"{r['run_accession']} study={r['study_accession']} "
          f"bases={bc/1e9:.1f}G title={r.get('sample_title','')[:45]}")
