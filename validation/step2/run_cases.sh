#!/bin/bash
# The step 2 cases (cases.txt) through SAIGE 1.5.3 or through saige_fast:
#   run_cases.sh original <SAIGE extdata/input> <step 1 results of SAIGE> <output directory> [jobs] [only]
#       inside the image of container/original/saige_1.5.3.def; writes <name>.txt (the results),
#       <name>.log and <name>.exit for every case
#   run_cases.sh fast <SAIGE extdata/input> <step 1 results of SAIGE> <directory of the original's results> [jobs] [only]
#       needs saige_fast on the PATH; compares its result file with SAIGE's for every case
#       (THREADS: the threads of saige_fast, 1 unless set)
# The set tests (cases_sets.txt) write more than one file: every file <name>.txt<suffix> a case
# leaves (.singleAssoc.txt, .markerList.txt, .index) is kept beside the result file and compared.
# S1B: a second directory of step 1 results, for the models that are not in the first.
# SETS: the directory of make_set_inputs.sh, for the cases with $SETS.
# FI: the directory of make_small_firth.py, for the cases with @FIRTH (its fileset) and $FI.
# CI: the directory of make_cond_inputs.sh, for the conditioning cases with $CI.
# CORR: the rows saige_fast corrects (corrected_rows.py: case, line, MarkerID; for the set tests
#   corrected_rows_sets.py adds the file, txt or singleAssoc, and names BURDEN and SKAT-O tests
#   "burden <region> <group> <cut-off>", "skato ...", "skatobeta ...", and "burdencauchy <region>" and
#   "skatocauchy <region>" for a Cauchy line that combines them), for the fast mode: a case listed there is compared with SAIGE's files in
#   every other line, and its lines Note: must name exactly those tests, in that order; with
#   --exact it must stop at the first of them, and leave files that are SAIGE's up to there.
#   SAIGE runs every case without --exact.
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
    want=$(cat $OUT/$name.exit 2>/dev/null || echo "?")
    r="exit $e (SAIGE $want)"
    # the corrected tests of the case: the lines of the result file (column 4 empty or txt) and of .singleAssoc.txt
    rows=""; srows=""; ids=""
    if [ -n "$CORR" ]; then
      rows=$(awk -F'\t' -v c="$name" '$1 == c && ($4 == "" || $4 == "txt") {print $2}' "$CORR")
      srows=$(awk -F'\t' -v c="$name" '$1 == c && $4 == "singleAssoc" {print $2}' "$CORR")
      ids=$(awk -F'\t' -v c="$name" '$1 == c && $3 != "-" {print $3}' "$CORR" | paste -sd'|')
    fi
    notes=$(sed -n -e 's/^Note: marker \(.*\): the conditional saddlepoint approximation is made.*/\1/p' \
      -e 's/^Note: the BURDEN test of \(.*\): the conditional saddlepoint approximation is made.*/burden \1/p' \
      -e 's/^Note: the BURDEN test of \([^ ]*\) Cauchy NA: the Cauchy combination.*/burdencauchy \1/p' \
      -e 's/^Note: the SKAT-O test of \([^ ]*\) Cauchy NA: the Cauchy combination.*/skatocauchy \1/p' \
      -e 's/^Note: the SKAT-O test of \(.*\): the pseudo-marker of the ultra-rare markers.*/skato \1/p' \
      -e 's/^Note: the SKAT-O test of \(.*\): BETA_Burden_cond and SE_Burden_cond are Score\/Phi.*/skatobeta \1/p' $W/$name.log | paste -sd'|')
    # every line of SAIGE's file $1 except the lines $2 (awk prints: lines that differ elsewhere, listed lines that differ)
    except() { awk -v rows="$2" 'BEGIN { n = split(rows, a, " "); for (i = 1; i <= n; i++) ok[a[i]] = 1 }
        FNR == NR { x[FNR] = $0; nx = FNR; next } { ny = FNR; if (x[FNR] != $0) { if (FNR in ok) d++; else bad++ } }
        END { if (nx != ny) bad++; print bad + 0, d + 0 }' $OUT/$1 $W/$1; }
    exact=0; case "$opts" in *--exact=TRUE*|*--exact\ *|*--exact) exact=1 ;; esac
    if [ -n "$ids" ] && [ $exact = 1 ]; then
      # the exact mode: a stop at the first corrected test, SAIGE's lines before it in every file written
      fid=${ids%%|*}
      case "$fid" in "burden "*) what="the BURDEN test of ${fid#burden }" ;; "skato "*) what="the SKAT-O test of ${fid#skato }" ;; *) what="marker $fid" ;; esac
      ok=1; [ $e = 1 ] && grep -qF "$what: the condition" $W/$name.log || ok=0
      for f in $(cd $W && ls $name.txt $name.txt.singleAssoc.txt 2>/dev/null); do
        got=$(wc -c < $W/$f)
        cmp -s $W/$f <(head -c $got $OUT/$f 2>/dev/null) || ok=0
      done
      if [ -z "$srows" ]; then
        # one result file: some lines of it, those before the first corrected row (none at all
        # when that row is the first: the stop is then in the first chunk)
        first=${rows%%$'\n'*}
        { [ ${first:-0} -le 2 ] || [ -s $W/$name.txt ]; } && [ $(cat $W/$name.txt 2>/dev/null | wc -l) -lt ${first:-0} ] || ok=0
      fi
      if [ $ok = 1 ]; then echo "$name: $r; exact mode: stopped at $fid, the first corrected test, with SAIGE's first $(cat $W/$name.txt $W/$name.txt.singleAssoc.txt 2>/dev/null | wc -l) lines of its files, $(( $(date +%s) - t0 )) s"
      else echo "$name: $r; exact mode DIFFERENT (stop at $fid expected): $(tail -1 $W/$name.log | cut -c1-160)"; fi
      return
    fi
    if [ -n "$ids" ] && [ -e $OUT/$name.txt ] && [ -e $W/$name.txt ]; then
      # every line SAIGE's except the corrected rows, and a line Note: for each corrected test
      read bad dif < <(except $name.txt "$(echo $rows)")
      nrow=$(echo "$rows" | grep -c .)
      if [ -n "$srows" ]; then
        read sbad sdif < <(except $name.txt.singleAssoc.txt "$(echo $srows)")
        bad=$((bad + sbad)); dif=$((dif + sdif)); nrow=$((nrow + $(echo "$srows" | grep -c .)))
      fi
      if [ "$bad" = 0 ] && [ "$notes" = "$ids" ]; then r="$r; results the same bytes except $nrow corrected rows ($dif of them differ)"
      else r="$r; results DIFFERENT outside the corrected rows ($bad lines; notes: $notes; listed: $ids)"; fi
    elif [ -n "$notes" ]; then
      r="$r; corrected tests not listed DIFFERENT ($notes)"
    elif [ -e $OUT/$name.txt ]; then
      if cmp -s $W/$name.txt $OUT/$name.txt; then r="$r; results the same bytes"
      else r="$r; results DIFFERENT ($(cmp $W/$name.txt $OUT/$name.txt 2>&1 | head -1 | sed 's/.*differ: //'); lines $(wc -l < $W/$name.txt 2>/dev/null) and $(wc -l < $OUT/$name.txt))"; fi
    else [ -s $W/$name.txt ] && r="$r; results written, SAIGE wrote none: DIFFERENT"; fi
    # the further files of a set test: the same names, the same bytes
    if [ -e $OUT/$name.files ]; then
      extra=$( ( cat $OUT/$name.files; cd $W && ls $name.txt?* 2>/dev/null ) | sort -u )
      same=0; bad=""
      for f in $extra; do
        if [ -n "$srows" ] && [ "$f" = "$name.txt.singleAssoc.txt" ] && [ -e $OUT/$f ] && [ -e $W/$f ]; then same=$((same+1))  # compared above
        elif [ -e $OUT/$f ] && [ -e $W/$f ] && cmp -s $W/$f $OUT/$f; then same=$((same+1))
        elif [ ! -e $W/$f ]; then bad="$bad ${f#$name.txt} missing"
        elif [ ! -e $OUT/$f ]; then bad="$bad ${f#$name.txt} not written by SAIGE"
        else bad="$bad ${f#$name.txt} ($(cmp $W/$f $OUT/$f 2>&1 | head -1 | sed 's/.*differ: //'))"; fi
      done
      [ -n "$extra" ] && r="$r; further files: $same the same"
      [ -n "$bad" ] && r="$r, further files DIFFERENT:$bad"
    fi
    # --is_Firth_beta=TRUE: the counts SAIGE prints per chunk of markers, the same lines
    fs=$(grep -ao "Firth approx was applied.*" $OUT/$name.log 2>/dev/null); ff=$(grep -ao "Firth approx was applied.*" $W/$name.log)
    if [ -n "$fs$ff" ]; then
      if [ "$fs" = "$ff" ]; then r="$r; Firth counts the same ($(echo "$fs" | wc -l) lines)"; else r="$r; Firth counts DIFFERENT"; fi
    fi
    [ $e -ne 0 ] && r="$r; $(tail -1 $W/$name.log | cut -c1-160)"
    echo "$name: $r, $(( $(date +%s) - t0 )) s"
  fi
}
export -f one; export MODE IN S1 OUT W FILESET PG PM G SP THREADS S1B SETS FI CI
grep -v "^#" "${CASES:-$HERE/cases.txt}" | grep -v "^$" | { [ -n "$ONLY" ] && grep -E "$ONLY" || cat; } | tr '\t' ' ' | xargs -P "$JOBS" -I{} bash -c 'one {}'
