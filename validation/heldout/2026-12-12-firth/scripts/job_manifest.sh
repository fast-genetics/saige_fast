#!/bin/bash
# Job (any image with python3): merge the corrected calls, then the manifest from calls.tsv, the data and two runs of SAIGE
V=$VOLDIR
python3 scripts/merge_patch.py $V
python3 scripts/build_manifest.py $V/data $V/expected $OUT/manifest.tsv
sha256sum $OUT/manifest.tsv
for r in run1 run2 p1 p2; do cat $V/expected/$r/cpu.txt; done
