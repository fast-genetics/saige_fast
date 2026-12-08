#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Does SAIGE write the same file every time? createSparseGRM.R held to one thread, <times>
# times on the same fileset, next to the file of saige_fast. Run inside the image of
# container/original/saige_original.def.
#
#   bash validation/repeat_saige.sh <saige_fast> <PLINK prefix> <times> <output directory>
#
# Prints one line per run: the checksum of the file and, when it is not the file of
# saige_fast, the lines that differ. The files that differ are kept.
set -u
BIN=$1; P=$2; K=$3; OUT=$4
mkdir -p "$OUT"; W=$(mktemp -d)
T=_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx
"$BIN" createSparseGRM --plinkFile="$P" --outputPrefix="$W/fast" --nThreads=1 --exact 2> /dev/null
ref=$(md5sum < "$W/fast$T" | cut -c1-12)
echo "saige_fast: $ref"
same=0; other=0
for k in $(seq 1 "$K"); do
  (cd /app && RCPP_PARALLEL_NUM_THREADS=1 pixi run createSparseGRM.R --plinkFile="$P" --outputPrefix="$W/s$k" --nThreads=1 > /dev/null 2>&1)
  m=$(md5sum < "$W/s$k$T" | cut -c1-12)
  if [ "$m" = "$ref" ]; then same=$((same + 1)); echo "run $k: $m"; else
    other=$((other + 1)); cp "$W/s$k$T" "$OUT/$(basename "$P")_run$k.mtx"
    echo "run $k: $m DIFFERENT: $(diff "$W/s$k$T" "$W/fast$T" | grep -c '^<') lines; $(diff "$W/s$k$T" "$W/fast$T" | grep '^[<>]' | head -6 | tr '\n' ' ')"
  fi
  rm -f "$W/s$k$T"
done
echo "$(basename "$P"): $same of $K runs of SAIGE gave the file of saige_fast, $other another one"
