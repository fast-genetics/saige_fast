#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The matrix of saige_fast in the hands of the programs that read one: GCTA fastGWA, GRAB,
# GMMAT and STAAR, each run for real on the same people, next to the matrix the program's own
# documented route gives. Run inside the image of container/original/grm_tools.def.
#
#   bash validation/consumers/run.sh <saige_fast> <PLINK prefix> <work directory> [threads]
#
# Writes <work directory>/consumers.tsv: one line per program and check.
set -euo pipefail
BIN=$1; P=$2; W=$3; T=${4:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"; cd "$W"
RES=$W/consumers.tsv
printf 'program\tcheck\tvalue\n' > "$RES"
say() { printf '%s\t%s\t%s\n' "$1" "$2" "$3" | tee -a "$RES"; }
tm() { /usr/bin/time -f "%e %U %S %M" -o "$W/time.txt" "$@"; }
cpu() { awk '{ printf "%.1f s CPU, %.1f s wall, %d MB", $2 + $3, $1, $4 / 1024 }' "$W/time.txt"; }

# 1. a phenotype with a polygenic part: 2,000 markers picked by PLINK, weights from R
plink2 --bfile "$P" --thin-count 2000 --seed 1 --write-snplist --out causal --threads "$T" > /dev/null
Rscript "$HERE/phenotype.R" weights causal.snplist weights.txt
plink2 --bfile "$P" --score weights.txt 1 2 3 cols=+scoresums --out score --threads "$T" > /dev/null
Rscript "$HERE/phenotype.R" phenotype score.sscore pheno
# markers to test: 20,000 picked by PLINK
plink2 --bfile "$P" --thin-count 20000 --seed 2 --make-bed --out test --threads "$T" > /dev/null

# 2. the matrix of saige_fast, with the cut-off GCTA and GRAB use for a sparse matrix (0.05)
tm "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix="$W/sf" --nThreads="$T" --relatednessCutoff=0.05 --export=gcta,grab 2> sf.log
say saige_fast "sparse matrix, cut-off 0.05" "$(cpu)"
M=$W/sf_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM
say saige_fast "entries of the matrix" "$(sed -n 2p "$M.mtx" | cut -d' ' -f3)"

# 3. GCTA's own route: the full matrix, then its sparse form
tm gcta64 --bfile "$P" --make-grm --thread-num "$T" --out gcta_full > gcta_full.log
say GCTA "its full matrix (--make-grm)" "$(cpu)"
tm gcta64 --grm gcta_full --make-bK-sparse 0.05 --out gcta_sp > gcta_sp.log
say GCTA "its sparse matrix (--make-bK-sparse 0.05)" "$(cpu)"
say GCTA "entries of its sparse matrix" "$(wc -l < gcta_sp.grm.sp)"

# 4. fastGWA with both matrices
for y in quant; do
  tm gcta64 --bfile test --grm-sparse "$M" --fastGWA-mlm --pheno pheno.gcta_$y.txt --qcovar pheno.gcta_qcovar.txt --thread-num "$T" --out fg_sf_$y > fg_sf_$y.log
  say "GCTA fastGWA" "runs with the matrix of saige_fast ($y)" "$(cpu)"
  tm gcta64 --bfile test --grm-sparse gcta_sp --fastGWA-mlm --pheno pheno.gcta_$y.txt --qcovar pheno.gcta_qcovar.txt --thread-num "$T" --out fg_gc_$y > fg_gc_$y.log
  say "GCTA fastGWA" "runs with GCTA's own matrix ($y)" "$(cpu)"
  grep -E "pairs|Vg|Ve|Heritability|non-zero|elements" fg_sf_$y.log | sed 's/^/   saige_fast matrix: /' || true
  grep -E "pairs|Vg|Ve|Heritability|non-zero|elements" fg_gc_$y.log | sed 's/^/   GCTA matrix:       /' || true
done

# 5. the matrices side by side, and the programs in R
Rscript "$HERE/consumers.R" "$HERE/../../r/saige_fast.R" "$BIN" "$M" "$W" "$T" 2>&1 | tee consumers_R.log | grep -E "^RESULT" | sed 's/^RESULT\t//' | tee -a "$RES"
echo; cat "$RES"
