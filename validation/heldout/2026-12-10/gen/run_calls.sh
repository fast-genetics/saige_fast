#!/bin/bash
# Run every call of calls.tsv with SAIGE (step2_SPAtests.R in its pinned image) or with saige_fast.
#   run_calls.sh saige <set dir> <out subdir> [id regex]
#   run_calls.sh port  <set dir> <out subdir> <threads> [id regex]
# In <set dir>: in/ model/ calls.tsv. Writes <out subdir>/<id>.txt, <out subdir>/<id>.log and
# <out subdir>/results.tsv (id, exit status, sha256 of the result file or ABSENT, its lines).
set -u
MODE=$1; SET=$2; OD=$3
if [ "$MODE" = port ]; then THREADS=$4; RE=${5:-.}; else THREADS=1; RE=${4:-.}; fi
BIN=${SAIGE_FAST_BIN:-saige_fast}
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $SET/$OD
: > $SET/$OD/results.tsv
while IFS=$'\t' read -r id m args; do
  [[ "$id" =~ $RE ]] || continue
  a=$(echo " $args" | sed -e "s#=in/#=$SET/in/#g")
  common="--GMMATmodelFile=$SET/model/$m.rda --varianceRatioFile=$SET/model/$m.varianceRatio.txt --SAIGEOutputFile=$SET/$OD/$id.txt --nThreads=$THREADS"
  t0=$(date +%s.%N)
  if [ "$MODE" = saige ]; then
    (cd $SET && timeout 900 pixi run --manifest-path /app/pixi.toml Rscript /usr/local/bin/step2_SPAtests.R $a $common) > $SET/$OD/$id.log 2>&1
  else
    (cd $SET && timeout 900 $BIN SPAtests $a $common) > $SET/$OD/$id.log 2>&1
  fi
  ec=$?
  t1=$(date +%s.%N)
  if [ -f $SET/$OD/$id.txt ]; then h=$(sha256sum < $SET/$OD/$id.txt | cut -c1-64); nl=$(wc -l < $SET/$OD/$id.txt); else h=ABSENT; nl=0; fi
  printf '%s\t%s\t%s\t%s\t%.1f\n' "$id" "$ec" "$h" "$nl" "$(awk "BEGIN{print $t1 - $t0}")" | tee -a $SET/$OD/results.tsv
done < $SET/calls.tsv
