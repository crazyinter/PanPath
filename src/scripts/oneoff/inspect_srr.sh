#!/bin/bash
for r in SRR6495193 SRR6495123 SRR6495158; do
  echo "=== $r ==="
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=run_accession,library_strategy,library_selection,read_count,base_count,fastq_ftp,fastq_bytes&format=tsv"
done
