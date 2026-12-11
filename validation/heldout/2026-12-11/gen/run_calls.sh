#!/bin/bash
# Run every call of calls.tsv with SAIGE (step2_SPAtests.R in its pinned image) or with saige_fast.
#   run_calls.sh saige <set dir> <out subdir> [id regex]
#   run_calls.sh port  <set dir> <out subdir> <threads> [id regex]
# <set dir> holds in/ model/ calls.tsv (model/ = SAIGE's step 1 files and the derived ratio files). In port mode the calls
# with src=chain use $CHAINDIR/model/<model>.rda and .varianceRatio.txt (default <set dir>/port1/model: what saige_fast's step 1 wrote).
# Writes <out subdir>/<id>.txt, <id>.log and <out subdir>/results.tsv (id, exit status, sha256 of the result file or
# ABSENT, its number of lines, seconds). JOBS calls run at the same time (each one thread).
set -u
MODE=$1; SET=$2; OD=$3
if [ "$MODE" = port ]; then THREADS=$4; RE=${5:-.}; else THREADS=1; RE=${4:-.}; fi
BIN=${SAIGE_FAST_BIN:-$REVIEW_ROOT/saige_fast}
CHAINDIR=${CHAINDIR:-$SET/port1}
JOBS=${JOBS:-7}
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $SET/$OD/res
one() {
  id=$1; m=$2; vr=$3; args=$4; src=$5
  cd $SET
  md=model; [ "$MODE" = port ] && [ "$src" = chain ] && md=$CHAINDIR/model
  common="--GMMATmodelFile=$md/$m.rda --SAIGEOutputFile=$OD/$id.txt --nThreads=$THREADS"
  if [ "$vr" = default ]; then common="$common --varianceRatioFile=$md/$m.varianceRatio.txt"
  elif [ "$vr" != none ]; then common="$common --varianceRatioFile=model/$vr"; fi
  t0=$(date +%s.%N)
  if [ "$MODE" = saige ]; then
    timeout 900 pixi run --manifest-path /app/pixi.toml Rscript /usr/local/bin/step2_SPAtests.R $args $common > $OD/$id.log 2>&1
  else
    timeout 900 $BIN SPAtests $args $common > $OD/$id.log 2>&1
  fi
  ec=$?
  t1=$(date +%s.%N)
  if [ -f $OD/$id.txt ]; then h=$(sha256sum < $OD/$id.txt | cut -c1-64); nl=$(wc -l < $OD/$id.txt); else h=ABSENT; nl=0; fi
  printf '%s\t%s\t%s\t%s\t%.1f\n' "$id" "$ec" "$h" "$nl" "$(awk "BEGIN{print $t1 - $t0}")" > $OD/res/$id.tsv
}
export -f one; export SET OD MODE BIN THREADS CHAINDIR
while IFS=$'\t' read -r id m vr args src; do
  [[ "$id" =~ $RE ]] || continue
  while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n; done
  one "$id" "$m" "$vr" "$args" "$src" &
done < $SET/calls.tsv
wait
: > $SET/$OD/results.tsv
while IFS=$'\t' read -r id m vr args src; do
  [[ "$id" =~ $RE ]] || continue
  cat $SET/$OD/res/$id.tsv >> $SET/$OD/results.tsv
done < $SET/calls.tsv
echo "$(wc -l < $SET/$OD/results.tsv) calls run"
