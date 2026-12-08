#!/bin/bash
# Phenotype tables derived from SAIGE's example table for the step 1 cases (cases.txt):
#   make_inputs.sh <SAIGE extdata/input> <output directory>
set -eu
IN=$1; D=$2; mkdir -p "$D"
P=$IN/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt
# missing values in the two traits and in two covariates, on different rows
awk 'NR == 1 { print; next } { if (NR % 37 == 0) { $1 = "NA"; $2 = "NA" } if (NR % 41 == 0) $3 = "NA"; if (NR % 53 == 0) $14 = "NA"; print }' "$P" > "$D/pheno_missing.txt"
# a covariate with three levels given as text
awk 'NR == 1 { print $0, "grp"; next } { g = (NR % 3 == 0) ? "low" : ((NR % 3 == 1) ? "mid" : "high"); print $0, g }' "$P" > "$D/pheno_factor.txt"
# the rows in another order
( head -1 "$P"; tail -n +2 "$P" | awk '{ print (NR * 7919) % 1009, $0 }' | sort -k1,1n -s | cut -d" " -f2- ) > "$D/pheno_shuffled.txt"
# 700 of the samples
tail -n +2 "$P" | awk 'NR % 10 < 7 { print $5 }' > "$D/include.txt"
wc -l "$D"/*
