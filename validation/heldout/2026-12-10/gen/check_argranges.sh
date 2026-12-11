#!/bin/bash
# Follow-up check (not part of the held-out set): option values outside the ranges SAIGE's
# checkArgsListNumeric() accepts. Prints both exit statuses per option value.
set -u
V=${SET_DIR:?set SET_DIR to the directory of the set (an absolute path)}
SET=/tmp/set; mkdir -p $SET/o; cp -r $V/in $V/model $SET/
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
B=$(command -v "${SAIGE_FAST_BIN:-saige_fast}")   # the binary under review
G="--bgenFile=$SET/in/b1.bgen --bgenFileIndex=$SET/in/b1.bgen.bgi --AlleleOrder=ref-first --chrom=1 --GMMATmodelFile=$SET/model/q.rda --varianceRatioFile=$SET/model/q.varianceRatio.txt --nThreads=1"
for opt in --maxMissing=2 --minMAF=0.6 --minInfo=1.5 --SPAcutoff=0.1 --dosage_zerod_cutoff=0.6 --max_MAC_for_ER=-1 --minMAC=0.2; do
  n=$(echo $opt | tr -dc 'A-Za-z0-9')
  (cd /app && pixi run step2_SPAtests.R $G $opt --SAIGEOutputFile=$SET/o/s_$n.txt) > $SET/o/s_$n.log 2>&1; es=$?
  $B SPAtests $G $opt --SAIGEOutputFile=$SET/o/f_$n.txt > $SET/o/f_$n.log 2>&1; ef=$?
  echo "$opt SAIGE exit $es ($(grep -m1 -o 'should be[^\n]*' $SET/o/s_$n.log | head -1)) ; saige_fast exit $ef, lines $(cat $SET/o/f_$n.txt 2>/dev/null | wc -l)"
done
