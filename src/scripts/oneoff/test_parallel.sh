#!/bin/bash
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR658/DRR658798/DRR658798_1.fastq.gz"
cd /tmp; rm -f blk_*
t0=$(date +%s)
for i in 0 1 2 3; do
  start=$((i*3000000)); end=$((start+2999999))
  curl -s -r ${start}-${end} -o blk_$i "$URL" &
done
wait
t1=$(date +%s)
total=$(cat blk_* | wc -c)
echo "downloaded $total bytes in $((t1-t0))s => $((total/(t1-t0+1))) bytes/s"
ls -la blk_*
