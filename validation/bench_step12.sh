#!/bin/bash
# The benchmark of steps 1 and 2: one tool on one cohort, every run timed alone.
#   bench_step12.sh original|fast <fileset prefix> <phenotype table> <output directory> <threads> [traits]
# original: inside the image of container/original/saige_1.5.3.def. fast: saige_fast on the PATH.
# Step 1 for each trait (binary, quantitative with the inverse normal transform), then step 2
# on every marker of the fileset with the model just fitted (without leaving chromosomes out).
# Prints CPU seconds (user + system), wall seconds and peak memory of each run.
set -u
MODE=$1; G=$2; P=$3; OUT=$4; T=${5:-1}; TRAITS=${6:-"quantitative binary"}
mkdir -p "$OUT"
export RCPP_PARALLEL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
tm() { label=$1; shift; /usr/bin/time -f "$label: cpu_user %U cpu_sys %S wall %e peak_kb %M" "$@" > "$OUT/$label.log" 2> "$OUT/$label.err"; echo "exit $?: $(tail -1 "$OUT/$label.err")"; }
for tr in $TRAITS; do
  x=""; [ $tr = quantitative ] && x="--invNormalize=TRUE"
  s1="--plinkFile=$G --phenoFile=$P --phenoCol=y_$tr --covarColList=x1,x2 --sampleIDColinphenoFile=IID --traitType=$tr $x --outputPrefix=$OUT/$tr --nThreads=$T --IsOverwriteVarianceRatioFile=TRUE"
  s2="--bedFile=$G.bed --bimFile=$G.bim --famFile=$G.fam --AlleleOrder=alt-first --LOCO=FALSE --minMAF=0 --minMAC=0.5 --GMMATmodelFile=$OUT/$tr.rda --varianceRatioFile=$OUT/$tr.varianceRatio.txt --SAIGEOutputFile=$OUT/$tr.step2.txt"
  if [ "$MODE" = original ]; then
    cd /app
    tm ${tr}_step1_t$T pixi run step1_fitNULLGLMM.R $s1
    # step 2 of SAIGE on one thread: with --nThreads above 1 it ended without a result file in our runs
    tm ${tr}_step2_t1 pixi run step2_SPAtests.R $s2 --nThreads=1
  else
    tm ${tr}_step1_t$T saige_fast fitNULLGLMM $s1
    tm ${tr}_step2_t$T saige_fast SPAtests $s2 --nThreads=$T
  fi
  cat "$OUT/$tr.varianceRatio.txt"; wc -l < "$OUT/$tr.step2.txt"
done
