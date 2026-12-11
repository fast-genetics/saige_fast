#!/bin/bash
# Job C (SAIGE's image, which has R for the model comparison; the port is a static binary): the verdict.
# saige_fast with 1 and with 8 threads on every step 1 call and every step 2 call, step 2 chained calls reading
# saige_fast's own step 1 files; compare.py / compare1.py against SAIGE's expected output; a negative control.
# Reads the set from $REVIEW_ROOT/set (or from set_small.tgz), the binary from $SAIGE_FAST_BIN.
set -u
W=/work
V=${SET_DIR:-$REVIEW_ROOT/set}
export SAIGE_FAST_BIN=${SAIGE_FAST_BIN:-$REVIEW_ROOT/saige_fast}
sha256sum $SAIGE_FAST_BIN
SET=/tmp/set; mkdir -p $SET; cd $SET
cp -r $V/in $V/model $V/exp1 $V/exp2 . ; cp $W/calls.tsv $W/calls1.tsv .
# the data files are the ones of the manifest
(cd $SET && sha256sum -c $W/manifest_files.sha256 --quiet) && echo "inputs, models and expected outputs match manifest_files.sha256" || echo "INPUT FILES DIFFER FROM THE MANIFEST"
for T in 1 8; do
  echo "=== step 1, $T thread(s)"
  JOBS=4 bash $W/gen/run_step1.sh port $SET port$T $T > /dev/null
  bash $W/gen/rda_report.sh exp1 port$T > port$T/rda_report.tsv
  python3 $W/gen/compare1.py exp1 port$T $W/calls1.tsv --rda-report port$T/rda_report.tsv
  echo "=== step 2, $T thread(s) (chained calls read port$T/model)"
  CHAINDIR=$SET/port$T JOBS=$((8 / T > 4 ? 4 : 8 / T)) bash $W/gen/run_calls.sh port $SET out$T $T
  python3 $W/gen/compare.py exp2 out$T $W/calls.tsv
done
echo "=== negative control: one byte of one expected output changed"
mkdir -p neg; cp -r exp2/. neg/
python3 - <<'EOF'
b = bytearray(open("neg/bed_qF.txt", "rb").read()); b[len(b) // 2] ^= 1; open("neg/bed_qF.txt", "wb").write(b)
EOF
python3 $W/gen/compare.py neg exp2 $W/calls.tsv | head -5
python3 - <<'EOF'
import shutil, hashlib
shutil.copytree("exp1", "neg1")
p = "neg1/model/qF.varianceRatio.txt"; b = bytearray(open(p, "rb").read()); b[5] ^= 1; open(p, "wb").write(b)
old = hashlib.sha256(open("exp1/model/qF.varianceRatio.txt", "rb").read()).hexdigest()
open("neg1/results1.tsv", "w").write(open("exp1/results1.tsv").read().replace(old, hashlib.sha256(bytes(b)).hexdigest()))
EOF
python3 $W/gen/compare1.py exp1 neg1 $W/calls1.tsv | head -6
mkdir -p $OUT; cp -r port1/results1.tsv $OUT/port1_results1.tsv; cp port8/results1.tsv $OUT/port8_results1.tsv
cp out1/results.tsv $OUT/out1_results.tsv; cp out8/results.tsv $OUT/out8_results.tsv
echo DONE
