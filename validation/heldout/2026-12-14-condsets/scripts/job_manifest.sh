#!/bin/bash
# Job (any image with python3): the manifest from calls.tsv, the data and two runs of SAIGE
V=$VOLDIR
python3 scripts/build_manifest.py $V/data $V/expected $OUT/manifest.tsv
sha256sum $OUT/manifest.tsv
