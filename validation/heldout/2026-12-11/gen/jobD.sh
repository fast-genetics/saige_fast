#!/bin/bash
# Job D: keep the port's files and logs of the calls that differed in the verdict (job C), for the report.
set -u
W=/work
V=$REVIEW_ROOT/set
export SAIGE_FAST_BIN=$REVIEW_ROOT/saige_fast
SET=/tmp/set; mkdir -p $SET; cd $SET
cp -r $V/in $V/model $V/exp1 $V/exp2 . ; cp $W/calls.tsv $W/calls1.tsv .
JOBS=4 bash $W/gen/run_step1.sh port $SET d1 1 '^(qSs|qFS|qFsk|qNoOpt|e_nomtx|e_noids|e_noidsarg|e_pcg)$' > /dev/null
RE='^(bed_qF_vr_sparseonly|bed_bF_vr_sparseonly|opt_er20_bF|mat_ids_duplicated|mat_ids_short_lines|mat_mtx_truncated)$'
bash $W/gen/run_calls.sh port $SET d2 1 "$RE"
mkdir -p $OUT/d1 $OUT/d2
cp d1/model/*.log $OUT/d1/; ls -la d1/model | cut -c1-120 > $OUT/d1/ls.txt
cp d2/*.log d2/*.txt d2/results.tsv $OUT/d2/ 2>/dev/null
cd $SET; for f in bed_qF_vr_sparseonly bed_bF_vr_sparseonly opt_er20_bF mat_ids_duplicated mat_ids_short_lines mat_mtx_truncated; do echo "== $f"; tail -4 d2/$f.log | cut -c1-300; done
