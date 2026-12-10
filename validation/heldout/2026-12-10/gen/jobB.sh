#!/bin/bash
# Job B (SAIGE 1.5.3's pinned image): SAV files, the null models (step 1), and the expected output of
# every call (step 2), all on one thread. Reads $SET_DIR/in, writes
# $SET_DIR/{in,model,expected,expected_repeat}.
set -u
W=${W:-$(cd "$(dirname "$0")/.." && pwd)}   # the directory with calls.tsv and gen/
OUT=${OUT:-$PWD}                              # where the job leaves its small results
V=${SET_DIR:?set SET_DIR to the directory of the set (an absolute path)}
SET=/tmp/set; mkdir -p $SET; cp -r $V/in $SET/in; cd $SET
python3 --version 2>/dev/null; cp $W/calls.tsv $SET/calls.tsv
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SAV=/app/.pixi/envs/default/bin/sav
$SAV import --phasing none -X in/s1.sav.s1r -o in/s1.sav in/v1.vcf.gz || echo "sav s1 FAILED"
$SAV import --phasing none -X in/s_odd.sav.s1r -o in/s_odd.sav in/v_odd.vcf.gz || echo "sav s_odd FAILED"
$SAV import --phasing none -X in/s_big.sav.s1r -o in/s_big.sav in/v_big.vcf.gz || echo "sav s_big FAILED"
head -c $(( $(stat -c %s in/s1.sav) * 6 / 10 )) in/s1.sav > in/s_trunc.sav; cp in/s1.sav.s1r in/s_trunc.sav.s1r
head -c $(( $(stat -c %s in/s1.sav) * 3 / 10 )) in/s1.sav > in/s_trunc30.sav; cp in/s1.sav.s1r in/s_trunc30.sav.s1r
ls -la in/*.sav*

mkdir -p model
S1="pixi run --manifest-path /app/pixi.toml Rscript /usr/local/bin/step1_fitNULLGLMM.R"
COMMON="--plinkFile=$SET/in/grm --phenoFile=$SET/in/pheno.txt --sampleIDColinphenoFile=IID --nThreads=1 --LOCO=TRUE --IsOverwriteVarianceRatioFile=TRUE"
( time $S1 $COMMON --phenoCol=yq --covarColList=x1,x2 --traitType=quantitative --outputPrefix=$SET/model/q ) > model/q.log 2>&1; echo "step1 q exit $?"; tail -3 model/q.log
( time $S1 $COMMON --phenoCol=yb --covarColList=x1,x2 --qCovarColList=x2 --traitType=binary --outputPrefix=$SET/model/b ) > model/b.log 2>&1; echo "step1 b exit $?"; tail -3 model/b.log
cat model/q.varianceRatio.txt model/b.varianceRatio.txt

bash $W/gen/run_calls.sh saige $SET expected
# the original twice on a few calls
bash $W/gen/run_calls.sh saige $SET expected_repeat '^(vcf_q_ds_c1|vcf_b_gt_c3_more|sav_q_ds_c1|pgen_b_ds_c2_more|bgen_q_c1|bgen_b_chunk9|rnd03_vcf_b)$'
sha256sum model/q.rda model/b.rda model/*.varianceRatio.txt
mkdir -p $V; for d in in model expected expected_repeat; do [ -e $V/$d ] && [ $d != in ] && mv $V/$d $V/old_${d}_$(date +%s); done
cp -r in/. $V/in/; cp -r model expected expected_repeat $V/
cp expected/results.tsv $OUT/results_saige.tsv; cp expected_repeat/results.tsv $OUT/results_saige_repeat.tsv
echo DONE
