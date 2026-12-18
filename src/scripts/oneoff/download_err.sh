#!/bin/bash
set -e
mkdir -p /root/real_stool; cd /root/real_stool
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR102/089/ERR10298189/ERR10298189_1.fastq.gz"
curl -L --retry 8 --retry-all-errors -C - -o ERR10298189_1.fastq.gz "$URL"
ls -la ERR10298189_1.fastq.gz
/root/miniforge3/envs/panpath-graph/bin/seqkit stats ERR10298189_1.fastq.gz
