#!/bin/bash
# 找最小的真实 Illumina shotgun 宏基因组（library_source=METAGENOMIC, WGS）
Q='library_strategy=%22WGS%22+AND+library_source=%22METAGENOMIC%22+AND+instrument_platform=%22ILLUMINA%22'
curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=${Q}&fields=run_accession,sample_title,library_source,read_count,fastq_ftp,fastq_bytes,base_count&format=tsv&limit=1000" > /tmp/tiny_metag.tsv
wc -l /tmp/tiny_metag.tsv
# R1 字节数、run、reads、标题
awk -F'\t' 'NR>1 && $5!="" {split($6,b,";"); split($5,f,";"); print b[1]"\t"$1"\t"$4"\t"f[1]"\t"$2}' /tmp/tiny_metag.tsv | sort -n | head -20
