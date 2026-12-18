#!/usr/bin/env bash
set -u
ls -la /root/panpath_anchor/real_reads/
echo "--- gzip integrity ---"
for f in /root/panpath_anchor/real_reads/*.fastq.gz; do
  [ -e "$f" ] || continue
  if gzip -t "$f" 2>/dev/null; then
    echo "$f OK"
  else
    echo "$f CORRUPT -> removing"
    rm -f "$f"
  fi
done
echo "--- after ---"
ls -la /root/panpath_anchor/real_reads/
