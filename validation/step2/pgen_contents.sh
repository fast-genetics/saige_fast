#!/bin/bash
# Which record types and tracks the PGEN filesets of the step 2 cases hold, by the counts of
# saige_fast's own reader over every variant (SAIGE_FAST_PGEN_STATS=1); no genotype is printed.
#   pgen_contents.sh <step 1 results of SAIGE> <prefix of a fileset> [more prefixes]
# Needs saige_fast on the PATH.
set -u
S1=$1; shift
W=${TMPDIR:-/tmp}/pgen_contents; mkdir -p "$W"
for p in "$@"; do
  echo "== $p"
  SAIGE_FAST_PGEN_STATS=1 saige_fast SPAtests --pgenPrefix=$p --AlleleOrder=ref-first --LOCO=FALSE --minMAF=0 --minMAC=0.5 \
    --GMMATmodelFile=$S1/q_noloco.rda --varianceRatioFile=$S1/q_noloco.varianceRatio.txt --nThreads=1 \
    --SAIGEOutputFile=$W/out.txt 2>&1 | grep -E "^(PGEN|Error|saige_fast)"
done
