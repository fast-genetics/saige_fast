#!/bin/bash
# The benchmark of step 2 on the genotype formats: one tool, one format, one model, timed alone.
#   bench_formats.sh original|fast <format> <prefix of the files> <model prefix> <output prefix> <threads>
# format: plink, pgen, bgen, vcf or sav (the files of validation/synthetic/make_formats.sh).
# model prefix: <prefix>.rda and <prefix>.varianceRatio.txt of step 1.
# original: inside the image of container/original/saige_1.5.3.def (always one thread: with more
# SAIGE's step 2 ended without a result file in our runs). fast: saige_fast on the PATH.
# Every marker is tested, without leaving chromosomes out. Prints CPU seconds, wall seconds, peak memory.
set -u
MODE=$1; F=$2; P=$3; M=$4; O=$5; T=${6:-1}
mkdir -p "$(dirname "$O")"
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
case $F in
  plink) g="--bedFile=$P.bed --bimFile=$P.bim --famFile=$P.fam --AlleleOrder=alt-first" ;;
  pgen)  g="--pgenPrefix=$P --AlleleOrder=ref-first" ;;
  bgen)  g="--bgenFile=$P.bgen --bgenFileIndex=$P.bgen.bgi --sampleFile=$P.ids --AlleleOrder=ref-first" ;;
  vcf)   g="--vcfFile=$P.vcf.gz --vcfFileIndex=$P.vcf.gz.csi --vcfField=GT --chrom=1" ;;
  sav)   g="--savFile=$P.sav --savFileIndex=$P.sav.s1r --vcfField=GT --chrom=1" ;;
  *) echo "unknown format $F"; exit 2 ;;
esac
s2="$g --LOCO=FALSE --minMAF=0 --minMAC=0.5 --GMMATmodelFile=$M.rda --varianceRatioFile=$M.varianceRatio.txt --SAIGEOutputFile=$O.txt"
label="$MODE $F t$T"
if [ "$MODE" = original ]; then
  cd /app
  /usr/bin/time -f "$label: cpu_user %U cpu_sys %S wall %e peak_kb %M" pixi run step2_SPAtests.R $s2 --nThreads=1 > "$O.log" 2> "$O.err"
else
  /usr/bin/time -f "$label: cpu_user %U cpu_sys %S wall %e peak_kb %M" saige_fast SPAtests $s2 --nThreads=$T > "$O.log" 2> "$O.err"
fi
echo "exit $?: $(tail -1 "$O.err"); lines $(wc -l < "$O.txt" 2>/dev/null)"
