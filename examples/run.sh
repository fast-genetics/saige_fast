#!/bin/bash
# The example of SAIGE's own documentation: the sparse relationship matrix of the 1,000
# people and 10,000 markers that come with SAIGE, compared with the file SAIGE 1.5.1 wrote.
#   examples/run.sh [path of saige_fast]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=${1:-$HERE/../bin/saige_fast}
D=$HERE/../tests/key/saige_example
OUT=$(mktemp -d)
"$BIN" createSparseGRM --plinkFile="$D/example" --outputPrefix="$OUT/sparseGRM" --exact
cmp "$OUT/sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx" "$D/expected.mtx" && echo "the same bytes as SAIGE 1.5.1"
# the same matrix for GCTA fastGWA and for GRAB
"$BIN" exportSparseGRM --sparseGRMFile="$OUT/sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx" --format=gcta
"$BIN" exportSparseGRM --sparseGRMFile="$OUT/sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx" --format=grab
ls "$OUT"
