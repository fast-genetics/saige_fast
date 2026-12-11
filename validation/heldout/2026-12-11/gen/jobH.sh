#!/bin/bash
# Job H: SHA-256 of every input, model and expected output of the set (for the manifest), and the small archive of the set.
set -eu
V=$REVIEW_ROOT/set
cd $V
find in model exp1/model exp1_repeat/model exp2 exp2_repeat -type f ! -name '*.log' ! -path '*/res/*' | LC_ALL=C sort | xargs sha256sum > $OUT/set.sha256
cp exp1/results1.tsv $OUT/results1_saige.tsv; cp exp1_repeat/results1.tsv $OUT/results1_saige_repeat.tsv
cp exp2/results.tsv $OUT/results_saige.tsv; cp exp2_repeat/results.tsv $OUT/results_saige_repeat.tsv
tar czf $OUT/set_small.tgz --exclude='*.log' --exclude='res' in model exp2 exp1/model exp1/results1.tsv
ls -la $OUT
