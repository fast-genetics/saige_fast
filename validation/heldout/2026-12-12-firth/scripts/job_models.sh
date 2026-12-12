#!/bin/bash
# Job 2 (SAIGE image): the sparse relationship matrix and the null models (step 1, one thread)
bash scripts/gate.sh || exit 99
set -u
source scripts/env.sh
M=/tmp/models; mkdir -p $M $D/models
bash scripts/cpuinfo.sh | tee $M/cpu.txt
cd /app
for r in 1 2; do
  mkdir -p /tmp/sp$r
  pixi run createSparseGRM.R --plinkFile=$D/cm --nThreads=1 --outputPrefix=/tmp/sp$r/sp --numRandomMarkerforSparseKin=2000 --relatednessCutoff=0.05 > /tmp/sp$r/log.txt 2>&1; echo "createSparseGRM run $r exit $?"
done
(cd /tmp/sp1 && sha256sum sp_* > /tmp/sp1.sha); (cd /tmp/sp2 && sha256sum sp_* > /tmp/sp2.sha)
diff /tmp/sp1.sha /tmp/sp2.sha && echo "sparse GRM reproducible"
cp /tmp/sp1/sp_* $D/models/
SPG=$(ls $D/models/*.sparseGRM.mtx); SPI=$SPG.sampleIDs.txt
SP="--sparseGRMFile=$SPG --sparseGRMSampleIDFile=$SPI"
{
echo "b3_off0|y_b3|cov|--LOCO=FALSE --isCovariateOffset=TRUE"
echo "b3_fit0|y_b3|cov|--LOCO=FALSE --isCovariateOffset=FALSE"
echo "b3_off1|y_b3|cov|--LOCO=TRUE --isCovariateOffset=TRUE"
echo "b3_fit1|y_b3|cov|--LOCO=TRUE --isCovariateOffset=FALSE"
echo "b10_off0|y_b10|cov|--LOCO=FALSE --isCovariateOffset=TRUE"
echo "b10_fit1|y_b10|cov|--LOCO=TRUE --isCovariateOffset=FALSE"
echo "b15_off0|y_b15|cov|--LOCO=FALSE --isCovariateOffset=TRUE"
echo "b15_fit1|y_b15|cov|--LOCO=TRUE --isCovariateOffset=FALSE"
echo "b3_cat|y_b3|cov|--LOCO=FALSE --isCateVarianceRatio=TRUE"
echo "b3_catsp|y_b3|cov|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMforVarRatio=TRUE $SP"
echo "b3_sp|y_b3|cov|--LOCO=FALSE --isCateVarianceRatio=TRUE --useSparseGRMtoFitNULL=TRUE $SP"
echo "b3_nocov0|y_b3|nocov|--LOCO=FALSE --isCovariateOffset=FALSE"
echo "b3_nocov1|y_b3|nocov|--LOCO=TRUE --isCovariateOffset=FALSE"
echo "q_fit0|y_q|cov|--LOCO=FALSE"
echo "q_fit1|y_q|cov|--LOCO=TRUE"
echo "b3_off0_r2|y_b3|cov|--LOCO=FALSE --isCovariateOffset=TRUE"
echo "b3_fit1_r2|y_b3|cov|--LOCO=TRUE --isCovariateOffset=FALSE"
} > /tmp/jobs.txt
cat /tmp/jobs.txt | xargs -P 4 -d '\n' -I{} bash /work/scripts/step1_one.sh "{}"
cd /tmp/models
for d in */; do d=${d%/}; mkdir -p $D/models/$d; cp $d/$d.rda $d/$d.varianceRatio.txt $D/models/$d/ 2>/dev/null; cp $d/log.txt $D/models/$d/step1.log; echo "== $d: $(ls $d | tr '\n' ' ')"; tail -2 $d/log.txt; done
for n in b3_off0 b3_fit1; do for f in rda varianceRatio.txt; do a=$(sha256sum $n/$n.$f 2>/dev/null| cut -c1-16); b=$(sha256sum ${n}_r2/${n}_r2.$f 2>/dev/null | cut -c1-16); echo "repeat $n $f $a $b"; done; done
cd /app && pixi run Rscript /work/scripts/edit_models.R 2>&1 | tail -20
