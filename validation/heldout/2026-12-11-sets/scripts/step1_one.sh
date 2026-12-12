#!/bin/bash
# one step 1 fit: step1_one.sh "name|column|traitType|extra options"
source /work/scripts/env.sh
IFS='|' read -r name col tt extra <<< "$1"
mkdir -p /tmp/models/$name
cd /app
s=$(date +%s)
pixi run step1_fitNULLGLMM.R --plinkFile=$D/s1 --phenoFile=$D/pheno.txt --phenoCol=$col --covarColList=age,sex,pc1,pc2 --qCovarColList=sex \
  --sampleIDColinphenoFile=IID --traitType=$tt --nThreads=1 --outputPrefix=/tmp/models/$name/$name --IsOverwriteVarianceRatioFile=TRUE $extra > /tmp/models/$name/log.txt 2>&1
echo "$name exit $? $(( $(date +%s) - s )) s"
