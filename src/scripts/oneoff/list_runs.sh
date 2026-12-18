#!/bin/bash
for st in PRJDB20343 PRJDB43083; do
  echo "=== $st ==="
  curl -s "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=study_accession%3D%22${st}%22&fields=run_accession,sample_title,fastq_ftp,fastq_bytes,read_count,base_count&format=tsv&limit=20"
done
