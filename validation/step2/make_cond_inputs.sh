#!/bin/bash
# Inputs of the conditioning cases (cases_cond.txt, $CI) from SAIGE's example data:
#   make_cond_inputs.sh <SAIGE extdata/input> <output directory>
# dupid.*: the fileset of 100 markers with the ID of its 14th marker changed to rs13 (an ID twice);
# ids_small.txt: the markers rs1 ... rs50; no_c17.txt: rs1 ... rs100 without rs10 and rs85, the two
# markers of c17_cut05_rs38 whose conditional saddlepoint approximation SAIGE computes from values
# never set (docs/SAIGE_NOTES.md, section 14).
set -u
IN=$1; D=$2; mkdir -p "$D"
cp "$IN/genotype_100markers.bed" "$D/dupid.bed"
cp "$IN/genotype_100markers.fam" "$D/dupid.fam"
awk 'BEGIN { FS = OFS = "\t" } NR == 14 { $2 = "rs13" } { print }' "$IN/genotype_100markers.bim" > "$D/dupid.bim"
seq 1 50 | sed 's/^/rs/' > "$D/ids_small.txt"
seq 1 100 | grep -vx -e 10 -e 85 | sed 's/^/rs/' > "$D/no_c17.txt"
