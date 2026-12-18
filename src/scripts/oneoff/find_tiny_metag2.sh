#!/bin/bash
# 正确处理多文件：取主测序文件（优先 _1，否则单文件），筛 1-60MB 真实群落
awk -F'\t' 'NR>1 && $5!="" {
  n=split($5,f,";"); split($6,b,";");
  idx=1;
  for(i=1;i<=n;i++){ if(f[i] ~ /_1\.fastq\.gz$/){ idx=i; break } }
  sz=b[idx];
  if(sz>=1000000 && sz<=60000000) print sz"\t"$1"\t"$4"\t"f[idx]"\t"$2
}' /tmp/tiny_metag.tsv | sort -n | head -25
