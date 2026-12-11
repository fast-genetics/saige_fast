#!/bin/bash
# Group files for the set-test cases (cases_sets.txt, the cases with $SETS), from the marker
# tables of SAIGE's example data and of the bundled key; no genotypes are read.
#   make_set_inputs.sh <SAIGE extdata/input> <output directory> [<directory of the PGEN filesets> [<tests/key/step12>]]
# Needs python3. The same call gives the same files.
set -u
IN=$1; D=$2; PG=${3:-}; KEY=${4:-}; mkdir -p "$D"
HERE=$(cd "$(dirname "$0")" && pwd)
MK="python3 $HERE/../synthetic/make_groups.py"
BIG=$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr
# the fileset step 1 was fitted on (many rare markers): genes of 5 to 200 markers by marker ID
$MK --markers $BIG.bim --chrom 1 --genes 40 --seed 1 --out $D/big1.txt
$MK --markers $BIG.bim --chrom 2 --genes 30 --seed 2 --weights --out $D/big2w.txt
$MK --markers $BIG.bim --chrom 3 --genes 60 --min-size 1 --max-size 12 --seed 3 --out $D/big3small.txt
$MK --markers $BIG.bim --chrom 4 --genes 8 --min-size 300 --max-size 700 --seed 4 --out $D/big4large.txt
$MK --markers $BIG.bim --chrom 5 --genes 25 --seed 5 --annotations lof,missense,synonymous,intron --probabilities 0.05,0.15,0.3,0.5 --out $D/big5anno.txt
# two chromosomes in one file
$MK --markers $BIG.bim --chrom 21 --genes 6 --seed 6 --prefix A --out $D/t21.txt
$MK --markers $BIG.bim --chrom 22 --genes 6 --seed 7 --prefix B --out $D/t22.txt
cat $D/t21.txt $D/t22.txt > $D/big_2chr.txt
# the same markers by CHROM:POS:REF:ALT, for the PLINK 2 fileset of them
if [ -n "$PG" ]; then
  $MK --markers $PG/big.pvar --chrom 1 --genes 40 --seed 1 --id-style cpra --out $D/pgbig1.txt
  $MK --markers $PG/big.pvar --chrom 2 --genes 30 --seed 2 --weights --id-style cpra --out $D/pgbig2w.txt
  $MK --markers $PG/ds10.pvar --genes 2 --min-size 3 --max-size 5 --seed 11 --id-style cpra --out $D/ds10.txt
  $MK --markers $PG/g100.pvar --genes 3 --min-size 20 --max-size 40 --seed 8 --id-style cpra --out $D/pg100.txt
fi
# the fileset of 100 markers, by hand: its markers are rs1 to rs100 at positions 1 to 100 of chromosome 1
v() { for i in $(seq $1 $2); do printf " $3"; done; }
ids() { for i in $(seq $1 $2); do printf " rs$i"; done; }
{ echo "ONE var rs7"; echo "ONE anno lof"
  echo "TWO var rs30 rs31"; echo "TWO anno missense synonymous"
  echo "NONE var rs200 rs201"; echo "NONE anno lof lof"
  echo "MIX var rs90 rs3 rs300 rs41"; echo "MIX anno lof missense lof other"
  echo "REST var$(ids 50 99)"; echo "REST anno$(v 50 59 lof)$(v 60 79 missense)$(v 80 99 synonymous)"
  echo "OTHER var rs10 rs11 rs12"; echo "OTHER anno other other other"
} > $D/hand.txt
# all 100 markers in one gene; with weights; the last chunk of groups empty
{ echo "ALL var$(ids 1 100)"; echo "ALL anno$(v 1 20 lof)$(v 21 60 missense)$(v 61 100 synonymous)"; } > $D/all100.txt
{ echo "ALL var$(ids 1 100)"; echo "ALL anno$(v 1 20 lof)$(v 21 60 missense)$(v 61 100 synonymous)"
  echo "ALL weight$(for i in $(seq 1 100); do printf " %s" $(( (i * 7) % 13 + 1 )); done)"
  echo "W2 var$(ids 1 30)"; echo "W2 anno$(v 1 30 lof)"; echo "W2 weight$(v 1 30 1)"
  echo "W3 var$(ids 40 60)"; echo "W3 anno$(v 40 60 missense)"; echo "W3 weight$(v 40 60 0)"; } > $D/weights100.txt
{ echo "G1 var$(ids 1 10)"; echo "G1 anno$(v 1 10 lof)"; echo "N1 var rs500"; echo "N1 anno lof"; echo "N2 var rs501"; echo "N2 anno lof"
  echo "G2 var$(ids 20 30)"; echo "G2 anno$(v 20 30 missense)"; echo "N3 var rs502"; echo "N3 anno lof"; } > $D/empty_chunks.txt
# files SAIGE stops on
{ echo "G1 var rs1 rs2"; echo "G1 anno lof"; } > $D/bad_count.txt
{ echo "G1 var rs1 rs2"; echo "G1 anno lof lof"; echo "G2 var rs3 rs4"; } > $D/bad_incomplete.txt
{ echo "G1 var rs1 rs2"; echo "G1 anno lof lof"; echo "G1 var rs3 rs4"; echo "G1 anno lof lof"; } > $D/bad_duplicate.txt
{ echo "G1 var rs1 rs2"; echo "G2 anno lof lof"; } > $D/bad_names.txt
{ echo "G1 anno lof lof"; echo "G1 var rs1 rs2"; } > $D/bad_order.txt
{ echo "G1 var rs1 rs2 rs1"; echo "G1 anno lof lof lof"; } > $D/bad_twice.txt
{ echo "G1 var rs1 rs2"; echo "G1 anno lof lof"; echo "G1 weight 1 2"; echo "G2 var rs3 rs4"; echo "G2 anno lof lof"; echo "G2 weight 1"; } > $D/bad_weights.txt
{ echo "G1 var rs1 rs2"; echo "G1 anno lof lof"; echo "G1 weight 1 x"; } > $D/bad_weight_text.txt
: > $D/bad_empty.txt
# the small fileset of the bundled key (240 people): by marker ID, and by CHROM:POS:REF:ALT for its other formats
if [ -n "$KEY" ]; then
  $MK --markers $KEY/small.bim --genes 12 --min-size 3 --max-size 40 --seed 9 --out $D/small.txt
  $MK --markers $KEY/small.bim --genes 8 --min-size 3 --max-size 30 --seed 10 --weights --out $D/small_w.txt
  $MK --markers $KEY/fmt/g.pvar --genes 12 --min-size 3 --max-size 40 --seed 9 --id-style cpra --out $D/small_cpra.txt
fi
ls -l $D | awk '{print $5, $9}'
