#!/bin/bash
# Job 1 (generic image): the data.
set -e
V=$VOLDIR
bash scripts/getmm.sh; MAMBA_ROOT_PREFIX=/tmp/mmroot /tmp/mm/bin/micromamba create -y -q -p /tmp/t -c conda-forge -c bioconda bgenix=1.1.7 bcftools=1.21 htslib=1.21 python=3.12 numpy plink2 >/dev/null
export PATH=/tmp/t/bin:/opt/tools/bin:$PATH
plink2 --version | head -1
mkdir -p /tmp/data
python3 scripts/make_data.py /tmp/data 2>&1 | tail -40
du -sh /tmp/data
mkdir -p $V
[ -d $V/data ] && mv $V/data $V/data_prev_$(date +%s) || true
rm -f /tmp/data/raw_*
cp -r /tmp/data $V/data
head -3 /tmp/data/data.sha256
