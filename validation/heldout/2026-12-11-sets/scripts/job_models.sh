#!/bin/bash
# Job 2 (SAIGE image): SAV files, the sparse relationship matrix, the null models (step 1, one thread)
set -u
source scripts/env.sh
M=/tmp/models; mkdir -p $M $D/models
bash scripts/cpuinfo.sh | tee $M/cpu.txt
SAV=/app/.pixi/envs/default/bin/sav
# --- SAV files from the VCF files
for f in ex_c1 ex_c2 ex_c3 exP_c1 exD_c1; do
  $SAV import --phasing none $D/$f.vcf.gz -o /tmp/$f.sav -X /tmp/$f.sav.s1r > /tmp/sav_$f.log 2>&1; echo "sav import $f exit $?"
  cp /tmp/$f.sav /tmp/$f.sav.s1r $D/
done
# --- sparse GRM (twice: reproducible?)
cd /app
for r in 1 2; do
  mkdir -p /tmp/sp$r
  pixi run createSparseGRM.R --plinkFile=$D/cm --nThreads=1 --outputPrefix=/tmp/sp$r/sp --numRandomMarkerforSparseKin=2000 --relatednessCutoff=0.05 > /tmp/sp$r/log.txt 2>&1; echo "createSparseGRM run $r exit $?"
  ls /tmp/sp$r
done
(cd /tmp/sp1 && sha256sum sp_* > /tmp/sp1.sha); (cd /tmp/sp2 && sha256sum sp_* > /tmp/sp2.sha)
diff /tmp/sp1.sha /tmp/sp2.sha && echo "sparse GRM reproducible"
cp /tmp/sp1/sp_* $D/models/
SPG=$(ls $D/models/*.sparseGRM.mtx); SPI=$SPG.sampleIDs.txt
echo "sparse: $SPG"; wc -l $SPG
cd /app
# --- step 1 runs: name|trait column|trait type|extra options
{
echo "q_cat|y_q|quantitative|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "q_cat_sp|y_q|quantitative|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMforVarRatio=TRUE --sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
echo "q_sptfit|y_q|quantitative|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMtoFitNULL=TRUE --sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
echo "q_loco|y_q|quantitative|--LOCO=TRUE"
echo "q_cat8|y_q|quantitative|--LOCO=FALSE --isCateVarianceRatio=TRUE --cateVarRatioMinMACVecExclude=0.5,3.5,10.5,20.5 --cateVarRatioMaxMACVecInclude=3.5,10.5,20.5 --numRandomMarkerforVarianceRatio=20"
echo "b_cat|y_b|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "b_cat_sp|y_b|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMforVarRatio=TRUE --sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
echo "b_sptfit|y_b|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMtoFitNULL=TRUE --sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
echo "b_loco|y_b|binary|--LOCO=TRUE"
echo "b_cat8|y_b|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE --cateVarRatioMinMACVecExclude=0.5,3.5,10.5,20.5 --cateVarRatioMaxMACVecInclude=3.5,10.5,20.5 --numRandomMarkerforVarianceRatio=20"
echo "b2_cat|y_b2|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "b2_cat_sp|y_b2|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMforVarRatio=TRUE --sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
echo "b2_loco|y_b2|binary|--LOCO=TRUE"
echo "q_cat_r2|y_q|quantitative|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "b_cat_r2|y_b|binary|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "b_loco_r2|y_b|binary|--LOCO=TRUE"
} > /tmp/jobs.txt
cat /tmp/jobs.txt | xargs -P 6 -d '\n' -I{} bash /work/scripts/step1_one.sh "{}"
cd /tmp/models
for d in */; do d=${d%/}; echo "$d: $(ls $d | tr '\n' ' ')"; done
for d in */; do d=${d%/}; mkdir -p $D/models/$d; cp $d/$d.rda $d/$d.varianceRatio.txt $D/models/$d/ 2>/dev/null; cp $d/log.txt $D/models/$d/step1.log; echo "== $d"; tail -3 $d/log.txt; done
for n in q_cat b_cat b_loco; do for f in rda varianceRatio.txt; do a=$(sha256sum $n/$n.$f 2>/dev/null| cut -c1-16); b=$(sha256sum ${n}_r2/${n}_r2.$f 2>/dev/null | cut -c1-16); echo "repeat $n $f $a $b"; done; done
cp /tmp/models/cpu.txt $D/models/cpu_models.txt
