#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
set -e
echo "=== create panaroo env and install ==="
conda create -y -n panaroo -c bioconda -c conda-forge python=3.10 panaroo 2>&1 | tail -15
echo "=== verify ==="
conda activate panaroo
panaroo --version 2>&1 | head -3
which panaroo
