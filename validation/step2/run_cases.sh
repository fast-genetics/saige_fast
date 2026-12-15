#!/bin/bash
# The step 2 cases (cases.txt) through SAIGE 1.5.3 or through saige_fast:
#   run_cases.sh original <SAIGE extdata/input> <step 1 results of SAIGE> <output directory> [jobs] [only]
#       inside the image of container/original/saige_1.5.3.def; writes <name>.txt (the results),
#       <name>.log and <name>.exit for every case
#   run_cases.sh fast <SAIGE extdata/input> <step 1 results of SAIGE> <directory of the original's results> [jobs] [only]
#       needs saige_fast and python3 on the PATH; fails if any comparison fails or no cases match
#       (THREADS: the threads of saige_fast, 1 unless set)
# The set tests (cases_sets.txt) write more than one file: every file <name>.txt<suffix> a case
# leaves (.singleAssoc.txt, .markerList.txt, .index) is kept beside the result file and compared.
# S1B: a second directory of step 1 results, for the models that are not in the first.
# SETS: the directory of make_set_inputs.sh, for the cases with $SETS.
# FI: the directory of make_small_firth.py, for the cases with @FIRTH (its fileset) and $FI.
# CI: the directory of make_cond_inputs.sh, for the conditioning cases with $CI.
# CORR: the rows saige_fast corrects (corrected_rows.py: case, line, MarkerID; for the set tests
#   corrected_rows_sets.py adds the file, txt or singleAssoc, and names BURDEN and SKAT-O tests
#   "burden <region> <group> <cut-off>", "skato ...", "skatobeta ...", "skatophi ...", and "burdencauchy <region>" and
#   "skatocauchy <region>" for a Cauchy line that combines them), for the fast mode: a case listed there is compared with SAIGE's files in
#   every other line, and its lines Note: must name exactly those tests, in that order; with
#   --exact it reproduces SKAT-O and stops at the first corrected marker or BURDEN test.
#   SAIGE runs every case without --exact.
set -uo pipefail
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
S1B=${S1B:-}
SETS=${SETS:-}
FI=${FI:-}
CI=${CI:-}
CORR=${CORR:-}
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
  opts=${opts//@B100/--bgenFile=$IN/genotype_100markers.bgen --bgenFileIndex=$IN/genotype_100markers.bgen.bgi --sampleFile=$IN/samplelist.txt --AlleleOrder=ref-first}
  opts=${opts//@V100/--vcfFile=$IN/genotype_100markers.vcf.gz --vcfFileIndex=$IN/genotype_100markers.vcf.gz.csi --vcfField=GT}
  opts=${opts//@FIRTH/--bedFile=$FI/firth.bed --bimFile=$FI/firth.bim --famFile=$FI/firth.fam}
  opts=${opts//\$FI/$FI}
  opts=${opts//\$CI/$CI}
  opts=${opts//\$IN/$IN}
  opts=${opts//\$SETS/$SETS}
  opts=${opts//\$PG/$PG}
  opts=${opts//\$PM/$PM}
  opts=${opts//@SPGRM/--sparseGRMFile=$G --sparseGRMSampleIDFile=$G.sampleIDs.txt}
  opts=${opts//\$SP/$SP}
  opts=${opts//\$G/$G}
  case "$opts" in *--AlleleOrder=*) ;; *) opts="$opts --AlleleOrder=alt-first" ;; esac
  case "$opts" in *--LOCO=*) ;; *) opts="$opts --LOCO=TRUE" ;; esac
  # the variance ratios of the model, unless the case names a file of its own or none (@NOVR)
  m1=$S1; [ ! -e "$S1/$model.rda" ] && [ -n "$S1B" ] && m1=$S1B
  vr="--varianceRatioFile=$m1/$model.varianceRatio.txt"
  case "$opts" in *@NOVR*) vr=""; opts=${opts//@NOVR/} ;; *--varianceRatioFile=*) vr="" ;; esac
  opts="$opts --GMMATmodelFile=$m1/$model.rda $vr"
  t0=$(date +%s)
  mkdir -p $W/old.$name; mv $W/$name.txt* $W/old.$name/ 2>/dev/null
  if [ "$MODE" = original ]; then
    prog=step2_SPAtests.R
    case "$opts" in *--pval_cutoff_for_fastTest=*) prog="Rscript $W/step2_SPAtests_cutoff.R" ;; esac
    sopts=$(echo "$opts" | sed -e 's/--exact=[A-Za-z]*//g' -e 's/--exact\b//g')
    ( cd /app && pixi run $prog $sopts --nThreads=1 --SAIGEOutputFile=$W/$name.txt ) > $W/$name.log 2>&1
    e=$?
    echo $e > $OUT/$name.exit
    cp $W/$name.log $OUT/
    [ -e $W/$name.txt ] && cp $W/$name.txt $OUT/
    # not kept: what SAIGE forgets to remove (the matrices of its last chunk of markers, the single-variant lines of a fast test)
    ( cd $W && ls $name.txt?* 2>/dev/null | grep -v "_P[12]Mat_Chunk_\|_temp$" ) > $OUT/$name.files
    ( cd $W && ls $name.txt?* 2>/dev/null | grep "_P[12]Mat_Chunk_\|_temp$" ) > $OUT/$name.leftover
    for f in $(cat $OUT/$name.files); do cp $W/$f $OUT/; done
    echo "$name: exit $e, $(( $(date +%s) - t0 )) s, $(wc -l < $W/$name.txt 2>/dev/null) lines; $(grep -i "^Error" $W/$name.log | head -1 | cut -c1-150)"
  else
    saige_fast SPAtests $opts --nThreads=${THREADS:-1} --SAIGEOutputFile=$W/$name.txt > $W/$name.log 2>&1
    e=$?
    exact=0; case " $opts " in *" --exact=TRUE "*|*" --exact "*) exact=1 ;; esac
    python3 -B "$HERE/compare_case.py" "$name" "$OUT" "$W" "$e" "$CORR" "$exact"
  fi
}
export -f one; export MODE IN S1 OUT W FILESET PG PM G SP THREADS S1B SETS FI CI CORR HERE
# A failed comparison must fail the batch, even if a later case succeeds. Do not
# fall back to the whole list (or a successful empty xargs) when ONLY matches none.
selected=$(grep -vE '^(#|[[:space:]]*$)' "${CASES:-$HERE/cases.txt}" | grep -E -- "$ONLY") || {
  echo "No cases selected or unable to read the case list" >&2
  exit 1
}
xargs -d '\n' -P "$JOBS" -n 1 bash -c 'read -r name model opts <<< "$1"; one "$name" "$model" "$opts"' _ <<< "$selected"
