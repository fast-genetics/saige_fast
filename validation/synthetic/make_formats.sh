#!/bin/bash
# A simulated cohort (validation/synthetic/cohorts.tsv) in the other genotype formats of step 2,
# for the benchmarks of docs/BENCHMARKS.md. Simulated data: time and memory only.
#   make_formats.sh <fileset prefix of the cohort> <output prefix> <threads> [markers for VCF and SAV]
# Needs plink2, bgenix and bcftools on the PATH (versions are printed). The fileset has the
# counted allele first, so the reference allele of every format is the second allele of the
# fileset and --AlleleOrder=ref-first counts the same allele as alt-first does for the fileset.
#   <out>.pgen/.pvar/.psam        PLINK 2
#   <out>.bgen, .bgen.bgi, .ids   BGEN 1.2, 8 bits, zlib, with a bgenix index; the sample list, one per line
#   <out>.vcf.gz, .vcf.gz.csi     VCF with GT, bgzip, CSI index; all markers, or a random [markers] of them
# The SAV file is made from the VCF file inside SAIGE's image, with its sav program (savvy 2.2.0):
#   sav import --phasing none -X <out>.sav.s1r -o <out>.sav <out>.vcf.gz
# The hashes of the files of every cohort: cohorts_formats.tsv.
set -eu
G=$1; O=$2; T=${3:-4}; THIN=${4:-}
mkdir -p "$(dirname "$O")"
plink2 --version; bgenix -help 2>&1 | grep -m1 version; bcftools --version | sed -n 1,2p
P="plink2 --threads $T --memory 24000"
t() { s=$(date +%s); "$@" > "$O.make.log" 2>&1 || { tail -5 "$O.make.log"; exit 1; }; echo "$(( $(date +%s) - s )) s: $(echo "$*" | sed 's/--threads [0-9]* --memory [0-9]* //')"; }
# SAIGE takes the first column of the sample table as the ID: no family column
t $P --bfile $G --make-pgen psam-cols=sex --out $O
t $P --bfile $G --export bgen-1.2 bits=8 ref-first id-paste=iid --out $O
t bgenix -g $O.bgen -index
t $P --bfile $G --write-samples --no-id-header --out $O
cut -f2 $O.id > $O.ids
thin=""; [ -n "$THIN" ] && thin="--thin-count $THIN --seed 1"
t $P --bfile $G $thin --export vcf bgz id-paste=iid --out $O
t bcftools index -c --threads $T $O.vcf.gz
t $P --bfile $G --freq --out $O
echo "markers on each chromosome:"; cut -f1 $O.afreq | sort | uniq -c | sort -k2,2V | grep -v CHROM | tr '\n' ';'; echo
ls -la $(dirname $O) | awk '{print $5, $9}' | grep "$(basename $O)\."
