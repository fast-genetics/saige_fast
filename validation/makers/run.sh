#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The programs that find the related pairs of a cohort, on the same simulated people: what
# each costs and which of the pairs of the pedigree it finds. Run inside the image of
# container/original/grm_tools.def.
#
#   bash validation/makers/run.sh <saige_fast> <PLINK prefix> <pedigree file> <samples> <work directory> [threads]
#
# saige_fast (SAIGE's matrix, cut-off 0.125 and 0.05), GCTA (--make-grm, then
# --make-bK-sparse 0.05), KING (--kinship --degree 3) and PLINK 2 (--make-king-table with
# --king-table-filter 0.0442, the bound of the third degree). SAIGE itself is measured by
# validation/campaign.sh in its own image. KING's IBD segments and FastSparseGRM, which rests
# on them, need markers with positions along real chromosomes: see validation/public.
# Writes <work directory>/makers.tsv (cost) and makers_pairs.tsv (the pairs found).
# $SKIP: programs to leave out, for example "gcta" for cohorts whose full matrix is too large.
set -euo pipefail
BIN=$1; P=$2; PED=$3; N=$4; W=$5; T=${6:-16}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"; cd "$W"
name=$(basename "$P")
RES=$W/makers.tsv
[ -s "$RES" ] || printf 'data\tprogram\twhat\twall_s\tcpu_s\tpeak_rss_mb\n' > "$RES"
run() { # label, what, command...
  local label=$1 what=$2; shift 2
  if grep -q "^$name	$label	$what	" "$RES"; then return 0; fi
  /usr/bin/time -f "%e %U %S %M" -o time.txt "$@" > "log_${label// /_}.txt" 2>&1 || { echo "$label failed: $what" >&2; tail -5 "log_${label// /_}.txt" >&2; return 0; }
  awk -v d="$name" -v l="$label" -v w="$what" '{ printf "%s\t%s\t%s\t%.1f\t%.1f\t%d\n", d, l, w, $1, $2 + $3, $4 / 1024 }' time.txt | tee -a "$RES"
}
skip() { case " ${SKIP:-} " in *" $1 "*) return 0;; *) return 1;; esac; }
python3 "$HERE/truth.py" "$PED" truth.tsv
# KING groups people by family ID: a sample file with every person as their own family
python3 -c "
import sys
n = int(sys.argv[1])
open('own.fam', 'w').write(''.join(f'id{i}\tid{i}\t0\t0\t0\t-9\n' for i in range(1, n + 1)))" "$N"
ln -sf "$P.bed" own.bed; ln -sf "$P.bim" own.bim

run saige_fast "cut-off 0.125" "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix=sf --nThreads="$T" --export=grab
run saige_fast "cut-off 0.05" "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix=sf --nThreads="$T" --relatednessCutoff=0.05 --export=grab
if ! skip gcta; then
  run GCTA "full matrix (--make-grm)" gcta64 --bfile "$P" --make-grm --thread-num "$T" --out gcta_full
  run GCTA "sparse from full (--make-bK-sparse 0.05)" gcta64 --grm gcta_full --make-bK-sparse 0.05 --out gcta_sp
  rm -f gcta_full.grm.bin gcta_full.grm.N.bin
fi
if ! skip king; then run KING "--kinship --degree 3" king -b own.bed --kinship --degree 3 --cpus "$T" --prefix king; fi
if ! skip plink2; then run "PLINK 2" "--make-king-table, filter 0.0442" plink2 --bfile own --make-king-table --king-table-filter 0.0442 --threads "$T" --out plink; fi
Rscript "$HERE/pairs.R" "$W" "$name" | tee makers_pairs.tsv
