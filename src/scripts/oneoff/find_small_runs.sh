#!/bin/bash
# 搜样本标题含 stool/metagenome 的 run，取较多后本地按 base_count 挑小的
curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=sample_title%3D%22*stool*metagenome*%22&fields=run_accession,sample_title,fastq_ftp,fastq_bytes,base_count&format=tsv&limit=200" > /tmp/small_runs.tsv
wc -l /tmp/small_runs.tsv
# 按第一个fastq字节数排序，取最小12
awk -F'\t' 'NR>1 {n=$4; split(n,a,";"); print a[1]"\t"$1"\t"$2}' /tmp/small_runs.tsv | sort -n | head -12
