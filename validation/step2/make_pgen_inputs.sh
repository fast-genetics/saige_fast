#!/bin/bash
# PGEN filesets for the step 2 cases with --pgenPrefix, made with PLINK 2 from SAIGE's example data
# (SAIGE ships none):  make_pgen_inputs.sh <SAIGE extdata/input> <output directory>
# Needs plink2 on the PATH (the image of container/original/grm_tools.def has it).
set -u
IN=$1; D=$2; mkdir -p "$D"
P="plink2 --threads 2 --memory 4000"
# hard calls: the fileset of 100 markers, and the fileset step 1 was fitted on (128,868 markers, many rare)
$P --bfile $IN/genotype_100markers --make-pgen --out $D/g100 > $D/g100.make.log 2>&1
$P --bfile $IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr --make-pgen --out $D/big > $D/big.make.log 2>&1
# the same with the compressed variant file, and without the genotype compression of PLINK 2
$P --bfile $IN/genotype_100markers --make-pgen vzs --out $D/g100_vzs > $D/g100_vzs.make.log 2>&1
$P --bfile $IN/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr --chr 1-2 --make-pgen fill-missing-from-dosage --out $D/big12 > $D/big12.make.log 2>&1
# dosages: from the DS field of the dosage VCF; hard calls with missing genotypes; several alternative alleles
$P --vcf $IN/dosage_10markers.vcf.gz dosage=DS --make-pgen --out $D/ds10 > $D/ds10.make.log 2>&1
$P --vcf $IN/genotype_10markers.missingness.vcf.gz --make-pgen --out $D/miss10 > $D/miss10.make.log 2>&1
$P --vcf $IN/genotype_10markers_triallelic.vcf.gz --make-pgen --out $D/tri10 > $D/tri10.make.log 2>&1
$P --vcf $IN/genotype_100markers.vcf.gz --make-pgen --out $D/vcf100 > $D/vcf100.make.log 2>&1
# an include list for the big fileset in SAIGE's form of the ID (chromosome:position:REF:ALT): 800 variants of chromosome 1
$P --pfile $D/big --chr 1 --thin-count 800 --seed 1 --set-all-var-ids '@:#:$r:$a' --write-snplist --out $D/ids_big > $D/ids_big.make.log 2>&1
mv $D/ids_big.snplist $D/ids_big.txt
for f in $D/*.make.log; do echo "$(basename $f): $(grep -c "^Error" $f) errors; $(grep -i "variants\? \(loaded\|remaining\|scanned\)\|samples" $f | tail -2 | tr '\n' ' ')"; done
ls -la $D | awk '{print $5, $9}' | grep -v "make.log"
