#!/bin/bash
# The step 2 cases (cases.txt) through SAIGE 1.5.3 or through saige_fast:
#   run_cases.sh original <SAIGE extdata/input> <step 1 results of SAIGE> <output directory> [jobs] [only]
#       inside the image of container/original/saige_1.5.3.def; writes <name>.txt (the results),
#       <name>.log and <name>.exit for every case
#   run_cases.sh fast <SAIGE extdata/input> <step 1 results of SAIGE> <directory of the original's results> [jobs] [only]
#       needs saige_fast on the PATH; compares its result file with SAIGE's for every case
#       (THREADS: the threads of saige_fast, 1 unless set)
set -u
FILESET=${FILESET:-}
# PG: the directory of the PGEN filesets (validation/step2/make_pgen_inputs.sh), for the cases with $PG
PG=${PG:-}
# PM: the directory of the further PGEN filesets of that script, for the cases with $PM
PM=${PM:-$PG/more}
MODE=$1; IN=$2; S1=$3; OUT=$4; JOBS=${5:-1}; ONLY=${6:-}
# G: the sparse relationship matrix of the cases with @SPGRM (the one validation/step1/run_cases.sh makes beside its models)
G=${G:-$S1/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx}
# SP: the directory of make_sparse_inputs.sh, for the cases with $SP
SP=${SP:-}
THREADS=${THREADS:-1}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
W=${TMPDIR:-/tmp}/step2_$MODE; mkdir -p "$W"
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
# --pval_cutoff_for_fastTest is an argument of SAIGE's function SPAGMMATtest() that its script does not
# hand on: the cases that name it run a copy of the script with the option added, nothing else changed
if [ "$MODE" = original ]; then
  sed -e 's/^  make_option("--is_fastTest"/  make_option("--pval_cutoff_for_fastTest", type="numeric", default=0.05),\n&/' \
      -e 's/is_fastTest = opt\$is_fastTest,/is_fastTest = opt$is_fastTest, pval_cutoff_for_fastTest = opt$pval_cutoff_for_fastTest,/' \
      "$(cd /app && pixi run which step2_SPAtests.R)" > $W/step2_SPAtests_cutoff.R
fi
one() {
  name=$1; model=$2; shift 2; opts="$*"
  big=$FILESET; [ -z "$big" ] && big=$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr
  small=$IN/genotype_100markers
  opts=${opts//@BIG/--bedFile=$big.bed --bimFile=$big.bim --famFile=$big.fam}
  opts=${opts//@SMALL/--bedFile=$small.bed --bimFile=$small.bim --famFile=$small.fam}
  opts=${opts//\$IN/$IN}
  opts=${opts//\$PG/$PG}
  opts=${opts//\$PM/$PM}
  opts=${opts//@SPGRM/--sparseGRMFile=$G --sparseGRMSampleIDFile=$G.sampleIDs.txt}
  opts=${opts//\$SP/$SP}
  opts=${opts//\$G/$G}
  case "$opts" in *--AlleleOrder=*) ;; *) opts="$opts --AlleleOrder=alt-first" ;; esac
  case "$opts" in *--LOCO=*) ;; *) opts="$opts --LOCO=TRUE" ;; esac
  # the variance ratios of the model, unless the case names a file of its own or none (@NOVR)
  vr="--varianceRatioFile=$S1/$model.varianceRatio.txt"
  case "$opts" in *@NOVR*) vr=""; opts=${opts//@NOVR/} ;; *--varianceRatioFile=*) vr="" ;; esac
  opts="$opts --GMMATmodelFile=$S1/$model.rda $vr"
  t0=$(date +%s)
  if [ "$MODE" = original ]; then
    prog=step2_SPAtests.R
    case "$opts" in *--pval_cutoff_for_fastTest=*) prog="Rscript $W/step2_SPAtests_cutoff.R" ;; esac
    ( cd /app && pixi run $prog $opts --nThreads=1 --SAIGEOutputFile=$W/$name.txt ) > $W/$name.log 2>&1
    e=$?
    echo $e > $OUT/$name.exit
    cp $W/$name.log $OUT/
    [ -e $W/$name.txt ] && cp $W/$name.txt $OUT/
    echo "$name: exit $e, $(( $(date +%s) - t0 )) s, $(wc -l < $W/$name.txt 2>/dev/null) lines; $(grep -i "^Error" $W/$name.log | head -1 | cut -c1-150)"
  else
    saige_fast SPAtests $opts --nThreads=${THREADS:-1} --SAIGEOutputFile=$W/$name.txt > $W/$name.log 2>&1
    e=$?
    want=$(cat $OUT/$name.exit 2>/dev/null || echo "?")
    r="exit $e (SAIGE $want)"
    if [ -e $OUT/$name.txt ]; then
      if cmp -s $W/$name.txt $OUT/$name.txt; then r="$r; results the same bytes"
      else r="$r; results DIFFERENT ($(cmp $W/$name.txt $OUT/$name.txt 2>&1 | head -1 | sed 's/.*differ: //'); lines $(wc -l < $W/$name.txt 2>/dev/null) and $(wc -l < $OUT/$name.txt))"; fi
    else [ -s $W/$name.txt ] && r="$r; results written, SAIGE wrote none: DIFFERENT"; fi
    [ $e -ne 0 ] && r="$r; $(tail -1 $W/$name.log | cut -c1-160)"
    echo "$name: $r, $(( $(date +%s) - t0 )) s"
  fi
}
export -f one; export MODE IN S1 OUT W FILESET PG PM G SP THREADS
grep -v "^#" "${CASES:-$HERE/cases.txt}" | grep -v "^$" | { [ -n "$ONLY" ] && grep -E "$ONLY" || cat; } | tr '\t' ' ' | xargs -P "$JOBS" -I{} bash -c 'one {}'
