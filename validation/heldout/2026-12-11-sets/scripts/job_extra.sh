#!/bin/bash
# extra probe (many carriers, binary SKAT-O): SAIGE and the port on the same calls in one job, compared with cmp
source scripts/env.sh
export CALLS=calls_extra.tsv
V=$VOLDIR
bash scripts/cpuinfo.sh
python3 scripts/run_expected.py extra "." 4 > /tmp/extra_saige.log 2>&1
cp $V/saige_fast /tmp/saige_fast; chmod +x /tmp/saige_fast
python3 scripts/run_port.py /tmp/saige_fast /tmp/extra_t1 1 $V/data "." 4 > /tmp/extra_t1.log 2>&1
python3 scripts/run_port.py /tmp/saige_fast /tmp/extra_t8 8 $V/data "." 2 > /tmp/extra_t8.log 2>&1
for id in $(awk -F'\t' '{print $1}' calls_extra.tsv); do
  for T in 1 8; do
    for f in $V/expected/extra/$id/*; do
      b=$(basename $f)
      if cmp -s $f /tmp/extra_t$T/$id/$b; then :; else echo "DIFF $id t$T $b: $(cmp $f /tmp/extra_t$T/$id/$b 2>&1)"; fi
    done
  done
done
echo "saige exits: $(awk -F'\t' '{print $1":"$2}' $V/expected/extra/results.tsv | tr '\n' ' ')"
echo checked
