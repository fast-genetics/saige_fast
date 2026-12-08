#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# SAIGE's own next step on the matrix of saige_fast: the null model of SAIGE's documentation
# example, fitted with the sparse matrix SAIGE made and with the one saige_fast made (default
# mode), and the variance ratios and null models compared. Run inside the image of
# container/original/saige_original.def.
#
#   bash validation/consumers/saige_step1.sh <saige_fast> <work directory>
set -uo pipefail
BIN=$1; W=$2
mkdir -p "$W"
IN=/app/extdata/input
G=$IN/plinkforGRM_1000samples_10kMarkers
export RCPP_PARALLEL_NUM_THREADS=1
cd /app
pixi run createSparseGRM.R --plinkFile=$G --outputPrefix="$W/saige" --nThreads=1 > "$W/grm_saige.log" 2>&1
"$BIN" createSparseGRM --plinkFile=$G --outputPrefix="$W/fast" --nThreads=1 2> "$W/grm_fast.log"
T=_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx
cmp "$W/saige$T" "$W/fast$T" && echo "the two matrices are the same bytes" || { echo "the matrices differ (the default mode adds the pair SAIGE does not compare):"; grep "^Note" "$W/grm_fast.log"; }
for trait in binary quantitative; do
  col=y_binary; extra=""; [ $trait = quantitative ] && { col=y_quantitative; extra="--invNormalize=TRUE"; }
  for m in saige fast; do
    pixi run step1_fitNULLGLMM.R --sparseGRMFile="$W/$m$T" --sparseGRMSampleIDFile="$W/$m$T.sampleIDs.txt" \
      --plinkFile=$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr --useSparseGRMtoFitNULL=TRUE \
      --phenoFile=$IN/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt --phenoCol=$col --covarColList=x1,x2,a9,a10 --qCovarColList=a9,a10 \
      --sampleIDColinphenoFile=IID --traitType=$trait $extra --outputPrefix="$W/null_${trait}_$m" --nThreads=1 --IsOverwriteVarianceRatioFile=TRUE > "$W/step1_${trait}_$m.log" 2>&1
    echo "$trait, matrix of $m: step 1 exit $?, variance ratio: $(tr '\n' ' ' < "$W/null_${trait}_$m.varianceRatio.txt" 2>/dev/null)"
  done
  cmp -s "$W/null_${trait}_saige.varianceRatio.txt" "$W/null_${trait}_fast.varianceRatio.txt" && echo "$trait: the variance ratio files are the same bytes"
  pixi run Rscript -e "a <- get(load('$W/null_${trait}_saige.rda')); b <- get(load('$W/null_${trait}_fast.rda')); cat('$trait: null models identical:', identical(a[setdiff(names(a), c('sampleID'))], b[setdiff(names(b), c('sampleID'))]) , '; variance components', a\$theta, '|', b\$theta, '\n')" 2>&1 | tail -1
done
