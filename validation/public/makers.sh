#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The programs that find the related pairs, on real people: a fileset of the 1000 Genomes
# panel (validation/public/prepare.sh), whose sample table names the parents of 602 children.
# Here KING's IBD segments and FastSparseGRM, which rests on them, can run too (they need
# markers along real chromosomes). Run inside the image of container/original/grm_tools.def.
#
#   bash validation/public/makers.sh <saige_fast> <PLINK prefix> <dense PLINK prefix> <sample table> <work directory> [threads]
#
# <PLINK prefix>: the pruned markers a relationship matrix is made from (kg_all, kg_EUR);
# <dense PLINK prefix>: the same people with markers as dense as an array's (kg_dense,
# kg_dense_EUR), which KING's IBD segments need and FastSparseGRM takes for that step.
#
# Writes <work directory>/makers.tsv (cost) and makers_pairs.tsv (pairs reported, and how
# many of the parent and child pairs of the table are among them).
set -euo pipefail
BIN=$1; P=$2; DENSE=$3; TABLE=$4; W=$5; T=${6:-16}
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
run saige_fast "cut-off 0.125" "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix=sf --nThreads="$T" --export=grab
run saige_fast "cut-off 0.05" "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix=sf --nThreads="$T" --relatednessCutoff=0.05 --export=grab
run GCTA "full matrix (--make-grm)" gcta64 --bfile "$P" --make-grm --thread-num "$T" --out gcta_full
run GCTA "sparse from full (--make-bK-sparse 0.05)" gcta64 --grm gcta_full --make-bK-sparse 0.05 --out gcta_sp
run KING "--kinship --degree 3" king -b "$P.bed" --kinship --degree 3 --cpus "$T" --prefix king
run KING "--ibdseg --degree 4, dense markers" king -b "$DENSE.bed" --ibdseg --degree 4 --cpus "$T" --prefix kingseg
run "PLINK 2" "--make-king-table, filter 0.0442" plink2 --bfile "$P" --make-king-table --king-table-filter 0.0442 --threads "$T" --out plink
# FastSparseGRM: its whole pipeline (KING's segments, ancestry divergence, unrelated set,
# principal components, the sparse matrix), with its wrapper, as its README runs it
mkdir -p fsg && cp /opt/FastSparseGRM/extdata/*.R fsg/
(cd fsg && run FastSparseGRM "whole pipeline (runPipeline_wrapper.R)" R CMD BATCH --vanilla "--args --prefix.in $P --prefix.in.unfiltered $DENSE --prefix.out $W/fsg/out --KING.executable king --degree 4 --num_threads $T --tempDir $W/fsg --KINGformat.out TRUE" runPipeline_wrapper.R runPipeline.Rout) || true
[ -s fsg/makers.tsv ] && tail -n +2 fsg/makers.tsv >> "$RES" && rm fsg/makers.tsv
tail -3 fsg/runPipeline.Rout 2>/dev/null || true
Rscript "$HERE/pairs.R" "$W" "$name" "$TABLE" | tee makers_pairs.tsv
