#!/bin/bash
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR102/089/ERR10298189/ERR10298189_1.fastq.gz"
for i in 1 2 3; do
  timeout 25 curl -s -o /dev/null -r 0-5000000 \
    -w "try${i}: %{size_download} B, %{speed_download} B/s, http=%{http_code}\n" "$URL"
  sleep 2
done
