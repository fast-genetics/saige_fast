#!/bin/bash
# rda_report.sh <expected dir> <run dir>  (in SAIGE's image, where R is)
# For every step 1 call whose model file exists in both runs and whose gunzipped serialization differs, run
# compare_rda.R and print "id<TAB>SAME" or "id<TAB>DIFF <path of the first difference>". Input of compare1.py --rda-report.
E=$1; R=$2
W=$(dirname "$0")
while IFS=$'\t' read -r id ec ratio rda stream others; do
  r=$(awk -F'\t' -v i=$id '$1==i{print $5}' $R/results1.tsv)
  [ "$rda" != ABSENT ] && [ -n "$r" ] && [ "$r" != ABSENT ] && [ "$stream" != "$r" ] || continue
  printf '%s\t%s\n' "$id" "$(pixi run --manifest-path /app/pixi.toml Rscript $W/compare_rda.R $E/model/$id.rda $R/model/$id.rda 2>&1 | tail -1)"
done < $E/results1.tsv
