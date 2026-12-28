#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
echo "=== search panaroo (dry, tests channel reachability) ==="
timeout 60 conda search -c bioconda panaroo 2>&1 | tail -5
echo "=== search roary ==="
timeout 60 conda search -c bioconda roary 2>&1 | tail -5
echo "=== search pggb ==="
timeout 60 conda search -c bioconda pggb 2>&1 | tail -5
