#!/bin/bash
# Job H: SHA-256 of every input, model and expected output of the set (for the manifest).
set -eu
OUT=${OUT:-$PWD}
V=${SET_DIR:?set SET_DIR to the directory of the set (an absolute path)}
cd $V
find in model expected expected_repeat -type f | LC_ALL=C sort | xargs sha256sum > $OUT/set.sha256
cp expected/results.tsv $OUT/results_saige.tsv; cp expected_repeat/results.tsv $OUT/results_saige_repeat.tsv
tar czf $OUT/set_small.tgz in model expected
ls -la $OUT
