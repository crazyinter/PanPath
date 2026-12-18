#!/bin/bash
echo "== DNS =="
getent hosts ftp.sra.ebi.ac.uk
echo "== TCP 443 to ftp host =="
timeout 15 bash -c 'cat < /dev/null > /dev/tcp/ftp.sra.ebi.ac.uk/443' && echo "ftp 443 OPEN" || echo "ftp 443 FAIL"
echo "== TCP 443 to www host =="
timeout 15 bash -c 'cat < /dev/null > /dev/tcp/www.ebi.ac.uk/443' && echo "www 443 OPEN" || echo "www 443 FAIL"
echo "== API check =="
timeout 20 curl -s -o /dev/null -w "api http=%{http_code} time=%{time_total}\n" "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR10298189&result=read_run&fields=run_accession&format=tsv"
