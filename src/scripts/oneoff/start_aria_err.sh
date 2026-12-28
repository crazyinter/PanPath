#!/bin/bash
# --- portable work root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
WORK="${PANPATH_WORK:-$ROOT/.work}"
# --- end portable work root ---

# 用 aria2c 单连接稳健下载 ERR10298189 R1，自动续传与无限重试
mkdir -p $WORK/real_stool
cd $WORK/real_stool
rm -f ERR10298189_1.fastq.gz.aria2
setsid nohup aria2c \
  -x1 -s1 -k1M \
  --max-tries=0 --retry-wait=5 \
  --connect-timeout=20 --timeout=60 \
  --auto-file-renaming=false --allow-overwrite=true \
  -o ERR10298189_1.fastq.gz \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR102/089/ERR10298189/ERR10298189_1.fastq.gz" \
  > $WORK/real_stool/aria_err.log 2>&1 &
echo "aria2 started pid $!"
sleep 8
cat $WORK/real_stool/aria_err.log
