#!/usr/bin/env bash
URL_PATH="vol1/fastq/ERR127/089/ERR12778389/ERR12778389.fastq.gz"

echo "=== 1. https with verbose connect (small range) ==="
curl -sS --range 0-1000 -o /dev/null -w "code=%{http_code} size=%{size_download}\n" \
  "https://ftp.sra.ebi.ac.uk/$URL_PATH" 2>&1 | tail -5

echo "=== 2. ftp protocol ==="
curl -sS --range 0-1000 -o /dev/null -w "code=%{http_code} size=%{size_download}\n" \
  "ftp://ftp.sra.ebi.ac.uk/$URL_PATH" 2>&1 | tail -5

echo "=== 3. alternate host fasp/era (s3-like) ==="
curl -sS --range 0-1000 -o /dev/null -w "code=%{http_code} size=%{size_download}\n" \
  "https://era-fasp.sra.ebi.ac.uk/$URL_PATH" 2>&1 | tail -5
