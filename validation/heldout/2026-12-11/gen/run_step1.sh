#!/bin/bash
# Run every call of calls1.tsv with SAIGE (step1_fitNULLGLMM.R in its pinned image) or with saige_fast.
#   run_step1.sh saige <set dir> <out subdir> [id regex]
#   run_step1.sh port  <set dir> <out subdir> <threads> [id regex]
# <set dir> holds in/ and calls1.tsv. Works in <set dir>/<out subdir>, where `in` is a link to <set dir>/in and the
# model files are written to model/<id>.rda, model/<id>.varianceRatio.txt (same relative paths for both programs).
# Writes <out subdir>/results1.tsv: id, exit status, sha256 of the ratio file or ABSENT, sha256 of the model file
# (as written) or ABSENT, sha256 of the model file gunzipped or ABSENT, the other files written.
set -u
MODE=$1; SET=$2; OD=$3
if [ "$MODE" = port ]; then THREADS=$4; RE=${5:-.}; else THREADS=1; RE=${4:-.}; fi
BIN=${SAIGE_FAST_BIN:-$REVIEW_ROOT/saige_fast}
JOBS=${JOBS:-6}
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
W=$SET/$OD; mkdir -p $W/model $W/res; ln -sfn $SET/in $W/in
one() {
  id=$1; args=$2
  cd $W
  common="--outputPrefix=model/$id --nThreads=$THREADS"
  if [ "$MODE" = saige ]; then
    timeout 1800 pixi run --manifest-path /app/pixi.toml Rscript /usr/local/bin/step1_fitNULLGLMM.R $args $common > model/$id.log 2>&1
  else
    timeout 1800 $BIN fitNULLGLMM $args $common > model/$id.log 2>&1
  fi
  ec=$?
  h=ABSENT; r=ABSENT; g=ABSENT
  [ -f model/$id.varianceRatio.txt ] && h=$(sha256sum < model/$id.varianceRatio.txt | cut -c1-64)
  if [ -f model/$id.rda ]; then r=$(sha256sum < model/$id.rda | cut -c1-64); g=$(gzip -dc model/$id.rda 2>/dev/null | sha256sum | cut -c1-64); fi
  others=$(cd model && ls | grep -E "^$id[._]" | grep -v -E "^$id\.(rda|varianceRatio\.txt|log)$" | tr '\n' ',' )
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$ec" "$h" "$r" "$g" "$others" > res/$id.tsv
}
export -f one; export W MODE BIN THREADS
while IFS=$'\t' read -r id args; do
  [[ "$id" =~ $RE ]] || continue
  while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n; done
  one "$id" "$args" &
done < $SET/calls1.tsv
wait
: > $W/results1.tsv
while IFS=$'\t' read -r id args; do
  [[ "$id" =~ $RE ]] || continue
  cat $W/res/$id.tsv >> $W/results1.tsv
done < $SET/calls1.tsv
cut -c1-220 $W/results1.tsv
