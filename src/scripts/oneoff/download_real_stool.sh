#!/bin/bash
set -e
mkdir -p /root/real_stool
cd /root/real_stool
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR658/DRR658798/DRR658798_1.fastq.gz"
curl -L --retry 5 --retry-all-errors -C - -o DRR658798_1.fastq.gz "$URL"
ls -la DRR658798_1.fastq.gz
# 随机抽500万reads，固定种子
/root/miniforge3/envs/panpath-graph/bin/seqkit sample -s 20261218 -n 5000000 \
  DRR658798_1.fastq.gz -o real_stool_5m.fastq
/root/miniforge3/envs/panpath-graph/bin/seqkit stats real_stool_5m.fastq
