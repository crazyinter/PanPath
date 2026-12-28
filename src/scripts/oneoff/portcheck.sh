#!/bin/bash
H=193.62.193.165
for P in 80 21 443; do
  timeout 10 bash -c "cat < /dev/null > /dev/tcp/${H}/${P}" && echo "port ${P} OPEN" || echo "port ${P} FAIL"
done
echo "== http over 80 =="
timeout 25 curl -s -o /dev/null -r 0-2000000 -w "http80: %{size_download} B, %{speed_download} B/s, http=%{http_code}\n" "http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR102/089/ERR10298189/ERR10298189_1.fastq.gz"
