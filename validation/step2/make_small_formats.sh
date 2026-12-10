#!/bin/bash
# The small fileset of the bundled answer key (tests/key/step12/small) in the other genotype
# formats of step 2, hard calls and made-up dosages:
#   make_small_formats.sh <prefix of the small fileset> <output directory>
# Needs plink2, bgenix, bcftools, bgzip and python3 on the PATH. The SAV files are made from
# the VCF files with the sav program of SAIGE's image (make_small_sav.sh).
#   g.pgen/.pvar/.psam, g.bgen(.bgi), g.ids, g.vcf.gz(.csi)       the hard calls of chromosomes 1 and 2
#   d.vcf.gz(.csi) with GT and DS, d.pgen/..., d.bgen(.bgi)        dosages (validation/step2/add_dosage.py)
set -eu
G=$1; D=$2; mkdir -p "$D"
HERE=$(cd "$(dirname "$0")" && pwd)
P="plink2 --threads 2 --memory 2000"
q() { "$@" > "$D/make.log" 2>&1 || { tail -5 "$D/make.log"; exit 1; }; }
# SAIGE takes the first column of the sample table as the ID: no family column
q $P --bfile $G --chr 1,2 --make-pgen psam-cols=sex --out $D/g
q $P --bfile $G --chr 1,2 --export bgen-1.2 bits=8 ref-first id-paste=iid --out $D/g
q bgenix -g $D/g.bgen -index
q $P --bfile $G --write-samples --no-id-header --out $D/g
cut -f2 $D/g.id > $D/g.ids
q $P --bfile $G --chr 1,2 --export vcf bgz id-paste=iid --out $D/g
q bcftools index -c $D/g.vcf.gz
# dosages
q $P --bfile $G --chr 1,2 --export vcf id-paste=iid --out $D/plain
python3 $HERE/add_dosage.py < $D/plain.vcf | bgzip > $D/d.vcf.gz
q bcftools index -c $D/d.vcf.gz
q $P --vcf $D/d.vcf.gz dosage=DS --make-pgen psam-cols=sex --out $D/d
q $P --pfile $D/d --export bgen-1.2 bits=8 ref-first id-paste=iid --out $D/d
q bgenix -g $D/d.bgen -index
mkdir -p $D/unused; mv $D/plain.* $D/g.id $D/g.sample $D/d.sample $D/*.log $D/unused/ 2>/dev/null || true
ls -la $D | awk '{print $5, $9}'
