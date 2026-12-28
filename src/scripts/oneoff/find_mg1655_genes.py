#!/usr/bin/env python3
"""在 BV-BRC 定位 MG1655，并查找 gyrA/parC 等核心耐药突变基因。"""
import json
import subprocess


def get(url):
    out = subprocess.run(["curl", "-sS", "--max-time", "60", url],
                         capture_output=True, text=True).stdout
    return json.loads(out)


# 找 MG1655 genome
rql = 'eq(genome_name,"Escherichia coli str. K-12 substr. MG1655")&select(genome_id,genome_name)'
url = "https://www.bv-brc.org/api/genome/?" + rql.replace('"', "%22")
res = get(url)
print("MG1655 genome candidates:", res[:3])
mg_gid = res[0]["genome_id"]
print("using genome_id:", mg_gid)

# 查 feature 表中的 gyrA/parC
for gene in ["gyrA", "parC", "gyrB", "parE"]:
    f_rql = (f'eq(genome_id,{mg_gid})&eq(feature_type,CDS)&eq(gene,"{gene}")'
             '&select(patric_id,gene,product,start,end,strand)')
    f_url = "https://www.bv-brc.org/api/feature/?" + f_rql.replace('"', "%22")
    fres = get(f_url)
    print(f"\n{gene}:", fres[:2])
