#!/bin/bash
# Job B1 (SAIGE 1.5.3's pinned image): SAV file, the sparse relationship matrices (createSparseGRM.R), the null models
# (step 1, all calls of calls1.tsv, one thread; a few twice). Reads $REVIEW_ROOT/set/in.
set -u
W=/work
V=$REVIEW_ROOT/set
SET=/tmp/set; mkdir -p $SET; cp -r $V/in $SET/in; cd $SET
cp $W/gen/calls1.py $SET/; python3 calls1.py
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SAV=/app/.pixi/envs/default/bin/sav
$SAV import --phasing none -X in/s1.sav.s1r -o in/s1.sav in/v1.vcf.gz || echo "sav s1 FAILED"
ls -la in/ | grep sav
G="pixi run --manifest-path /app/pixi.toml Rscript /usr/local/bin/createSparseGRM.R"
mkdir -p sp
mk() { # name plinkprefix cutoff nmarkers [extra]
  $G --plinkFile=$SET/in/$2 --outputPrefix=$SET/sp/$1 --nThreads=1 --relatednessCutoff=$3 --numRandomMarkerforSparseKin=$4 ${5:-} > sp/$1.log 2>&1; echo "createSparseGRM $1 exit $?"
  cp sp/$1_relatednessCutoff_$3_$4_randomMarkersUsed.sparseGRM.mtx in/sp_$1.mtx
  cp sp/$1_relatednessCutoff_$3_$4_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt in/sp_$1.ids.txt
}
mk a grm 0.125 2000
mk b grm 0.05 1500
mk c grm_perm 0.05 2000
mk sub grm_sub 0.05 2000
mk d grm 0.05 1000 --isDiagofKinSetAsOne=TRUE
# a second run of one matrix: does createSparseGRM reproduce itself?
mkdir -p sp2; $G --plinkFile=$SET/in/grm --outputPrefix=$SET/sp2/a --nThreads=1 --relatednessCutoff=0.125 --numRandomMarkerforSparseKin=2000 > sp2/a.log 2>&1
cmp sp2/a_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx in/sp_a.mtx && echo "sparse matrix a reproduced" || echo "sparse matrix a NOT reproduced"
for x in a b c sub d; do echo "sp_$x: $(wc -l < in/sp_$x.ids.txt) ids, $(grep -vc '^%' in/sp_$x.mtx) entries"; done
JOBS=7 bash $W/gen/run_step1.sh saige $SET exp1
JOBS=7 bash $W/gen/run_step1.sh saige $SET exp1_repeat '^(qF|bF|qS|bS|qFc|qFn|qSc|bFc|qFS|qP|qFq|bSc|qFcn|qFx|bSx)$'
# does the model file reproduce itself, byte for byte and as R objects?
for id in qF bF qS bS qFc qFn qSc bFc qFS qP qFq bSc qFcn qFx bSx; do
  a=exp1/model/$id.rda; b=exp1_repeat/model/$id.rda
  if [ -f $a ] && [ -f $b ]; then
    cmp -s $a $b && echo "$id.rda bytes identical" || echo "$id.rda bytes DIFFER"
    cmp -s exp1/model/$id.varianceRatio.txt exp1_repeat/model/$id.varianceRatio.txt && echo "$id ratio identical" || echo "$id ratio DIFFER"
    pixi run --manifest-path /app/pixi.toml Rscript $W/gen/compare_rda.R $a $b
  else echo "$id: a model file is missing"; fi
done
mkdir -p $V
for d in exp1 exp1_repeat exp2 exp2_repeat model; do [ -e $V/$d ] && mv $V/$d $V/old_${d}_$(date +%s); done
cp -r in/. $V/in/
mkdir -p $V/exp1 $V/exp1_repeat
cp -r exp1/model exp1/results1.tsv $V/exp1/; cp -r exp1_repeat/model exp1_repeat/results1.tsv $V/exp1_repeat/
cp calls1.tsv $OUT/; cp exp1/results1.tsv $OUT/results1_saige.tsv; cp exp1_repeat/results1.tsv $OUT/results1_saige_repeat.tsv
cp exp1/model/*.varianceRatio.txt $OUT/ 2>/dev/null
echo DONE
