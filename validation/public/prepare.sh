#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The filesets of the public campaign, from the 1000 Genomes 30x panel (3,202 people, 602
# trios among them): the markers a relationship matrix is made from in practice.
#
#   bash validation/public/prepare.sh <prefix of the per-chromosome filesets> <sample table> <work directory> [threads]
#
# <prefix><chr>.bed/.bim/.fam for chromosomes 1 to 22: the biallelic variants of the panel
# with frequency 0.5% or more (made by validation/public/01c_build_1000g_panel.sh of
# https://github.com/fast-genetics/cojo_fast). <sample table>:
# 20130606_g1k_3202_samples_ped_population.txt of the 1000 Genomes high-coverage collection.
# Needs PLINK 2 (the image of container/original/grm_tools.def has it).
#
# Makes in the work directory:
#   kg_all      every person; single-nucleotide variants with frequency 1% or more, pruned
#               (--indep-pairwise 500 50 0.2, as SAIGE's documentation prunes), then 200,000
#               of them drawn by PLINK with a fixed seed
#   kg_<S>      the same markers for the people of each of the five superpopulations
#   kg_chr22    chromosome 22 unpruned (frequency 1% or more): markers in strong linkage
#   kg_dense, kg_dense_<S>   markers as a genotyping array has them (frequency 5% or more,
#               not pruned, a tenth of each chromosome drawn by PLINK): what KING needs to
#               find IBD segments, for validation/public/makers.sh
set -euo pipefail
PRE=$1; TABLE=$2; W=$3; T=${4:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"; cd "$W"
for c in $(seq 1 22); do
  [ -s "pr$c.bed" ] && continue
  plink2 --bfile "$PRE$c" --maf 0.01 --snps-only just-acgt --max-alleles 2 --rm-dup exclude-all --indep-pairwise 500 50 0.2 --threads "$T" --out "prune$c" > /dev/null
  plink2 --bfile "$PRE$c" --extract "prune$c.prune.in" --make-bed --threads "$T" --out "pr$c" > /dev/null
done
python3 "$HERE/merge_chr.py" pr pruned
plink2 --bfile pruned --thin-count 200000 --seed 1 --make-bed --threads "$T" --out kg_all > /dev/null
for s in AFR AMR EAS EUR SAS; do
  awk -v s=$s 'NR > 1 && $7 == s { print $2 }' "$TABLE" > "keep_$s.txt"
  plink2 --bfile kg_all --keep "keep_$s.txt" --make-bed --threads "$T" --out "kg_$s" > /dev/null
done
plink2 --bfile "${PRE}22" --maf 0.01 --snps-only just-acgt --max-alleles 2 --make-bed --threads "$T" --out kg_chr22 > /dev/null
# markers as dense as a genotyping array's, not pruned: what KING needs for IBD segments
# (KING wants the first allele of a marker to be the minor one, as PLINK 1.9 writes it)
for c in $(seq 1 22); do
  plink2 --bfile "$PRE$c" --maf 0.05 --snps-only just-acgt --max-alleles 2 --rm-dup exclude-all --thin 0.1 --seed "$c" --maj-ref force --make-bed --threads "$T" --out "dn$c" > /dev/null
done
python3 "$HERE/merge_chr.py" dn kg_dense
for s in AFR AMR EAS EUR SAS; do
  plink2 --bfile kg_dense --keep "keep_$s.txt" --make-bed --threads "$T" --out "kg_dense_$s" > /dev/null
done
rm -f dn[0-9]*
rm -f pr[0-9]*.bed pr[0-9]*.bim pr[0-9]*.fam prune*.prune.* pruned.bed pruned.bim pruned.fam
for f in kg_*.bed; do p=${f%.bed}; echo "$p: $(wc -l < "$p.fam") people, $(wc -l < "$p.bim") markers"; done
