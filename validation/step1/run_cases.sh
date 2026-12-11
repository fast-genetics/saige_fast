#!/bin/bash
# The step 1 cases (cases.txt) through SAIGE 1.5.3 or through saige_fast:
#   run_cases.sh original <SAIGE extdata/input> <output directory> [jobs] [only]
#       inside the image of container/original/saige_1.5.3.def; writes <name>.rda,
#       <name>.varianceRatio.txt, <name>.log and <name>.exit for every case
#   run_cases.sh fast <SAIGE extdata/input> <directory of the original's results> [jobs] [only]
#       needs saige_fast on the PATH; compares its two files with SAIGE's for every case
#       (the model by the stream inside the compressed file)
set -u
MODE=$1; IN=$2; OUT=$3; JOBS=${4:-1}; ONLY=${5:-}
HERE=$(cd "$(dirname "$0")" && pwd)
# another data set: FILESET (prefix), PHENO (table) and CASES (file of cases) in the environment
FILESET=${FILESET:-$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr}
PHENO=${PHENO:-$IN/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt}
CASES=${CASES:-$HERE/cases.txt}
D=${TMPDIR:-/tmp}/step1_inputs; [ -d "$D" ] || { [ -f "$IN/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt" ] && bash "$HERE/make_inputs.sh" "$IN" "$D" > /dev/null; }
mkdir -p "$OUT"
W=${TMPDIR:-/tmp}/step1_$MODE; mkdir -p "$W"
# the sparse matrix of the cases with @SPARSE: made by SAIGE from GRMSET when it is not there
G=${G:-$OUT/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx}
# SP: the directory of validation/step2/make_sparse_inputs.sh, for the cases with $SP
SP=${SP:-}
if [ "$MODE" = original ] && [ ! -s "$G" ]; then
  ( cd /app && RCPP_PARALLEL_NUM_THREADS=1 pixi run createSparseGRM.R --plinkFile=${GRMSET:-$IN/plinkforGRM_1000samples_10kMarkers} --outputPrefix=$OUT/sparse --nThreads=1 --numRandomMarkerforSparseKin=1000 --relatednessCutoff=0.125 ) > $OUT/sparse.log 2>&1
fi
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell
COMMON="--plinkFile=$FILESET --sampleIDColinphenoFile=IID"
one() {
  name=$1; shift; opts="$*"
  opts=${opts//@B/--phenoCol=y_binary --traitType=binary}
  opts=${opts//@Q/--phenoCol=y_quantitative --traitType=quantitative}
  opts=${opts//@COV/--covarColList=x1,x2,a9,a10 --qCovarColList=a9,a10}
  opts=${opts//\$D/$D}
  # $SP: the files of validation/step2/make_sparse_inputs.sh; $G: the sparse matrix
  opts=${opts//\$SP/$SP}
  opts=${opts//\$G/$G}
  opts=${opts//@SPARSE/--useSparseGRMtoFitNULL=TRUE --sparseGRMFile=$G --sparseGRMSampleIDFile=$G.sampleIDs.txt}
  # @SPVR: the full matrix for the fit, the sparse one for a second set of variance ratios (the models of validation/step2/models_sparse.txt)
  opts=${opts//@SPVR/--useSparseGRMforVarRatio=TRUE --sparseGRMFile=$G --sparseGRMSampleIDFile=$G.sampleIDs.txt}
  case "$opts" in *--phenoFile=*) ;; *) opts="$opts --phenoFile=$PHENO" ;; esac
  t0=$(date +%s)
  if [ "$MODE" = original ]; then
    ( cd /app && pixi run step1_fitNULLGLMM.R $COMMON $opts --nThreads=1 --outputPrefix=$W/$name ) > $W/$name.log 2>&1
    e=$?
    echo $e > $OUT/$name.exit
    cp $W/$name.log $OUT/
    for f in rda varianceRatio.txt; do [ -e $W/$name.$f ] && cp $W/$name.$f $OUT/; done
    # what the run leaves: each file absent, empty or written
    files $W/$name > $OUT/$name.files
    echo "$name: exit $e, $(( $(date +%s) - t0 )) s; $(grep -i "^Error\|ERROR" $W/$name.log | head -1 | cut -c1-150)"
  else
    saige_fast fitNULLGLMM $COMMON $opts --nThreads=1 --outputPrefix=$W/$name > $W/$name.log 2>&1
    e=$?
    want=$(cat $OUT/$name.exit 2>/dev/null || echo "?")
    r="exit $e (SAIGE $want)"
    if [ -s $OUT/$name.rda ]; then
      if [ -s $W/$name.rda ] && cmp -s <(gzip -dc $W/$name.rda) <(gzip -dc $OUT/$name.rda); then r="$r; model the same bytes"; else r="$r; model DIFFERENT"; fi
    else [ -s $W/$name.rda ] && r="$r; model written, SAIGE wrote none: DIFFERENT"; fi
    if [ -s $OUT/$name.varianceRatio.txt ]; then
      if cmp -s $W/$name.varianceRatio.txt $OUT/$name.varianceRatio.txt; then r="$r; variance ratios the same bytes"; else r="$r; variance ratios DIFFERENT"; fi
    else [ -s $W/$name.varianceRatio.txt ] && r="$r; variance ratios written, SAIGE wrote none: DIFFERENT"; fi
    if [ -f $OUT/$name.files ]; then
      f=$(files $W/$name); [ "$f" = "$(cat $OUT/$name.files)" ] && r="$r; files left as SAIGE leaves them ($f)" || r="$r; files DIFFERENT (SAIGE: $(cat $OUT/$name.files); here: $f)"
    fi
    [ $e -ne 0 ] && r="$r; $(tail -1 $W/$name.log | cut -c1-160)"
    echo "$name: $r, $(( $(date +%s) - t0 )) s"
  fi
}
files() { for f in rda varianceRatio.txt; do if [ -s $1.$f ]; then echo -n "$f=written "; elif [ -e $1.$f ]; then echo -n "$f=empty "; else echo -n "$f=absent "; fi; done; echo; }
export -f one files; export MODE IN OUT D W COMMON PHENO G SP
grep -v "^#" "$CASES" | grep -v "^$" | { [ -n "$ONLY" ] && grep -E "$ONLY" || cat; } | tr '\t' ' ' | xargs -P "$JOBS" -I{} bash -c 'one {}'
