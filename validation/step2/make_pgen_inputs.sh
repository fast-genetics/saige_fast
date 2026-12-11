#!/bin/bash
# PGEN filesets for the step 2 cases with --pgenPrefix, made with PLINK 2 from SAIGE's example data
# (SAIGE ships none):  make_pgen_inputs.sh <SAIGE extdata/input> <output directory> [<directory of the further filesets>]
# The further filesets (the cases name them with $PM; default <output directory>/more) are
# simulated by make_pgen_more.R for what the example data does not reach; MORE_ONLY=1 makes only them.
# Needs plink2 on the PATH (the image of container/original/grm_tools.def has it, and R).
set -u
IN=$1; D=$2; M=${3:-$D/more}; mkdir -p "$D" "$M"
HERE=$(cd "$(dirname "$0")" && pwd)
P="plink2 --threads 2 --memory 4000"
BIG=$IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr
if [ -z "${MORE_ONLY:-}" ]; then
# hard calls: the fileset of 100 markers, and the fileset step 1 was fitted on (128,868 markers, many rare)
$P --bfile $IN/genotype_100markers --make-pgen --out $D/g100 > $D/g100.make.log 2>&1
$P --bfile $BIG --make-pgen --out $D/big > $D/big.make.log 2>&1
# the same with the compressed variant file, and without the genotype compression of PLINK 2
$P --bfile $IN/genotype_100markers --make-pgen vzs --out $D/g100_vzs > $D/g100_vzs.make.log 2>&1
$P --bfile $BIG --chr 1-2 --make-pgen fill-missing-from-dosage --out $D/big12 > $D/big12.make.log 2>&1
# dosages: from the DS field of the dosage VCF; hard calls with missing genotypes; several alternative alleles
$P --vcf $IN/dosage_10markers.vcf.gz dosage=DS --make-pgen --out $D/ds10 > $D/ds10.make.log 2>&1
$P --vcf $IN/genotype_10markers.missingness.vcf.gz --make-pgen --out $D/miss10 > $D/miss10.make.log 2>&1
$P --vcf $IN/genotype_10markers_triallelic.vcf.gz --make-pgen --out $D/tri10 > $D/tri10.make.log 2>&1
$P --vcf $IN/genotype_100markers.vcf.gz --make-pgen --out $D/vcf100 > $D/vcf100.make.log 2>&1
# an include list for the big fileset in SAIGE's form of the ID (chromosome:position:REF:ALT): 800 variants of chromosome 1
$P --pfile $D/big --chr 1 --thin-count 800 --seed 1 --set-all-var-ids '@:#:$r:$a' --write-snplist --out $D/ids_big > $D/ids_big.make.log 2>&1
mv $D/ids_big.snplist $D/ids_big.txt
fi

# ---- the further filesets ($PM): simulated genotypes of the 1,000 samples of the models ----
V=$M/vcf; mkdir -p $V
Rscript $HERE/make_pgen_more.R $BIG.fam $V > $M/simulate.log 2>&1
tail -1 $M/simulate.log
# hard calls with records that refer to an earlier variant; the same with positions out of the order of the file
$P --vcf $V/ld.vcf --make-pgen --out $M/ld > $M/ld.make.log 2>&1
$P --vcf $V/ldshuf.vcf --make-pgen --out $M/ldshuf > $M/ldshuf.make.log 2>&1
# dosages with and without phase; three to 25 alleles; both in one fileset (PLINK 2 does not
# import dosages from a file that has variants of several alleles, and joins filesets only end
# to end: the dosages on chromosome 1, then the variants of several alleles on chromosome 2)
$P --vcf $V/ds.vcf dosage=DS --make-pgen --out $M/ds > $M/ds.make.log 2>&1
$P --vcf $V/multi.vcf --make-pgen --out $M/multi > $M/multi.make.log 2>&1
$P --vcf $V/multi_chr2.vcf --make-pgen --out $M/multi_chr2 > $M/multi_chr2.make.log 2>&1
$P --pfile $M/ds --chr 1 --make-pgen --out $M/ds_chr1 > $M/ds_chr1.make.log 2>&1
$P --pfile $M/ds_chr1 --pmerge $M/multi_chr2 --out $M/mix > $M/mix.make.log 2>&1
# several alleles without phase: SAIGE reads such a file (as if every variant had two alleles)
$P --pfile $M/multi --make-pgen erase-phase --out $M/multi_nophase > $M/multi_nophase.make.log 2>&1
# the same two filesets with the allele counts in the header of the genotype file (not a file of
# PLINK 2: see pgen_add_allele_counts.R), on which SAIGE reads the tracks of the further alleles
Rscript $HERE/pgen_add_allele_counts.R $M/multi $M/multi_ac > $M/allele_counts.log 2>&1
Rscript $HERE/pgen_add_allele_counts.R $M/mix $M/mix_ac >> $M/allele_counts.log 2>&1
cat $M/allele_counts.log
# the storage mode of one fixed width (PLINK 2.0.0a.7.8 writes it for genotypes only: "formats 3
# and 4 (unphased/phased dosage) are not implemented"; nor does it write the index as a file of its own)
$P --pfile $M/ld --make-pgen format=2 --out $M/ld_f2 > $M/ld_f2.make.log 2>&1
# a PLINK 1 .bed under the name of a .pgen (pgenlib reads it), with a variant and a sample file of PLINK 2
$P --pfile $M/ld --make-bed --out $M/ld_p1 > $M/ld_p1.make.log 2>&1
cp $M/ld_p1.bed $M/ld_bed.pgen
$P --pfile $M/ld --make-just-pvar --out $M/ld_bed > $M/ld_bed.make.log 2>&1
$P --pfile $M/ld --make-just-psam --out $M/ld_bed >> $M/ld_bed.make.log 2>&1
# a sample file whose first column is the family: SAIGE takes the first column as the sample
$P --pfile $M/ld --make-pgen psam-cols=fid,sex --out $M/ld_fid > $M/ld_fid.make.log 2>&1

for f in $D/*.make.log $M/*.make.log; do [ -e "$f" ] || continue; echo "$(basename $f): $(grep -c "^Error" $f) errors; $(grep -i "^Error\|^Warning" $f | head -2 | cut -c1-200 | tr '\n' ' ') $(grep -i "variants\? \(loaded\|remaining\|scanned\)\|samples" $f | tail -2 | tr '\n' ' ')"; done
ls -la $D $M | awk '{print $5, $9}' | grep -v "make.log"
