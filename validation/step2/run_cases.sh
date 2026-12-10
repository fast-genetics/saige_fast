#!/bin/bash
# The step 2 cases (cases.txt) through SAIGE 1.5.3 or through saige_fast:
#   run_cases.sh original <SAIGE extdata/input> <step 1 results of SAIGE> <output directory> [jobs] [only]
#       inside the image of container/original/saige_1.5.3.def; writes <name>.txt (the results),
#       <name>.log and <name>.exit for every case
#   run_cases.sh fast <SAIGE extdata/input> <step 1 results of SAIGE> <directory of the original's results> [jobs] [only]
#       needs saige_fast on the PATH; compares its result file with SAIGE's for every case
set -u
FILESET=${FILESET:-}
# PG: the directory of the PGEN filesets (validation/step2/make_pgen_inputs.sh), for the cases with $PG
PG=${PG:-}
# PM: the directory of the further PGEN filesets of that script, for the cases with $PM
PM=${PM:-$PG/more}
MODE=$1; IN=$2; S1=$3; OUT=$4; JOBS=${5:-1}; ONLY=${6:-}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
W=${TMPDIR:-/tmp}/step2_$MODE; mkdir -p "$W"
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
one() {
  name=$1; model=$2; shift 2; opts="$*"
  big=$FILESET; [ -z "$big" ] && big=$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr
  small=$IN/genotype_100markers
  opts=${opts//@BIG/--bedFile=$big.bed --bimFile=$big.bim --famFile=$big.fam}
  opts=${opts//@SMALL/--bedFile=$small.bed --bimFile=$small.bim --famFile=$small.fam}
  opts=${opts//\$IN/$IN}
  opts=${opts//\$PG/$PG}
  opts=${opts//\$PM/$PM}
  case "$opts" in *--AlleleOrder=*) ;; *) opts="$opts --AlleleOrder=alt-first" ;; esac
  case "$opts" in *--LOCO=*) ;; *) opts="$opts --LOCO=TRUE" ;; esac
  opts="$opts --GMMATmodelFile=$S1/$model.rda --varianceRatioFile=$S1/$model.varianceRatio.txt"
  t0=$(date +%s)
  if [ "$MODE" = original ]; then
    ( cd /app && pixi run step2_SPAtests.R $opts --nThreads=1 --SAIGEOutputFile=$W/$name.txt ) > $W/$name.log 2>&1
    e=$?
    echo $e > $OUT/$name.exit
    cp $W/$name.log $OUT/
    [ -s $W/$name.txt ] && cp $W/$name.txt $OUT/
    echo "$name: exit $e, $(( $(date +%s) - t0 )) s, $(wc -l < $W/$name.txt 2>/dev/null) lines; $(grep -i "^Error" $W/$name.log | head -1 | cut -c1-150)"
  else
    saige_fast SPAtests $opts --nThreads=1 --SAIGEOutputFile=$W/$name.txt > $W/$name.log 2>&1
    e=$?
    want=$(cat $OUT/$name.exit 2>/dev/null || echo "?")
    r="exit $e (SAIGE $want)"
    if [ -s $OUT/$name.txt ]; then
      if cmp -s $W/$name.txt $OUT/$name.txt; then r="$r; results the same bytes"
      else r="$r; results DIFFERENT ($(cmp $W/$name.txt $OUT/$name.txt 2>&1 | head -1 | sed 's/.*differ: //'); lines $(wc -l < $W/$name.txt 2>/dev/null) and $(wc -l < $OUT/$name.txt))"; fi
    else [ -s $W/$name.txt ] && r="$r; results written, SAIGE wrote none: DIFFERENT"; fi
    [ $e -ne 0 ] && r="$r; $(tail -1 $W/$name.log | cut -c1-160)"
    echo "$name: $r, $(( $(date +%s) - t0 )) s"
  fi
}
export -f one; export MODE IN S1 OUT W FILESET PG PM
grep -v "^#" "${CASES:-$HERE/cases.txt}" | grep -v "^$" | { [ -n "$ONLY" ] && grep -E "$ONLY" || cat; } | tr '\t' ' ' | xargs -P "$JOBS" -I{} bash -c 'one {}'
