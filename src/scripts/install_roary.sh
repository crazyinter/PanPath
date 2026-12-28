#!/bin/bash
source /root/miniforge3/etc/profile.d/conda.sh
conda create -y -n roary -c bioconda -c conda-forge python=3.10 roary
echo "=== verify ==="
conda activate roary
roary --version 2>&1 | head -3
which roary
