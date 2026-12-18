#!/bin/bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=library_strategy%3D%22WGS%22%20AND%20sample_title%3D%22*stool*%22&fields=run_accession,sample_title,library_strategy,read_count,fastq_ftp,fastq_bytes,base_count&format=tsv&limit=300" > /tmp/wgs_small.tsv
wc -l /tmp/wgs_small.tsv
awk -F'\t' 'NR>1 {split($6,a,";"); print a[1]"\t"$1"\t"$4"\t"$2}' /tmp/wgs_small.tsv | sort -n | head -14
