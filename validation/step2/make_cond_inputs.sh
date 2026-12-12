#!/bin/bash
# Inputs of the conditioning cases (cases_cond.txt, $CI) from SAIGE's example data:
#   make_cond_inputs.sh <SAIGE extdata/input> <output directory>
# dupid.*: the fileset of 100 markers with the ID of its 14th marker changed to rs13 (an ID twice);
# ids_small.txt: the markers rs1 ... rs50; no_c17.txt: rs1 ... rs100 without the 15 markers of
# c17_cut05_rs38 whose conditional saddlepoint approximation SAIGE computes from values never set
# (docs/SAIGE_NOTES.md, section 14); big_no_109_641.txt: the markers of the fileset of 5,858
# markers on chromosome 1 without rs109 and rs641, so that the first such marker of
# c17_chunks_exact lies in its second chunk.
set -u
IN=$1; D=$2; mkdir -p "$D"
cp "$IN/genotype_100markers.bed" "$D/dupid.bed"
cp "$IN/genotype_100markers.fam" "$D/dupid.fam"
awk 'BEGIN { FS = OFS = "\t" } NR == 14 { $2 = "rs13" } { print }' "$IN/genotype_100markers.bim" > "$D/dupid.bim"
seq 1 50 | sed 's/^/rs/' > "$D/ids_small.txt"
seq 1 100 | grep -vx -e 8 -e 9 -e 10 -e 13 -e 16 -e 18 -e 32 -e 34 -e 44 -e 56 -e 61 -e 76 -e 78 -e 84 -e 85 | sed 's/^/rs/' > "$D/no_c17.txt"
awk '$1 == 1 {print $2}' "$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.bim" | grep -vx -e rs109 -e rs641 > "$D/big_no_109_641.txt"
