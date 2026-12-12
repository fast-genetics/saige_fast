#!/bin/bash
# Job (generic image): redo the PLINK 2 and BGEN files of ex and exP with the family ID 0, so that the
# first column of the .psam and the sample IDs of the BGEN are the individual IDs (as the PLINK 1 .fam second column,
# the VCF and the phenotype file have them).  make_data.py does the same in convert_all (FID=0 source).
set -e
bash scripts/getmm.sh
MAMBA_ROOT_PREFIX=/tmp/mmroot /tmp/mm/bin/micromamba create -y -q -p /tmp/t -c conda-forge -c bioconda bgenix=1.1.7 python=3.12 plink2 >/dev/null
export PATH=/tmp/t/bin:$PATH
D=$VOLDIR/data
cd /tmp
for tag in ex exP; do
  cp $D/$tag.bed $D/$tag.bim /tmp/
  awk '{ $1="0"; print }' OFS='\t' $D/$tag.fam > /tmp/$tag.fam
  plink2 --bfile /tmp/$tag --make-pgen --out /tmp/$tag > /dev/null
  plink2 --pfile /tmp/$tag --export bgen-1.2 bits=8 --out /tmp/$tag > /dev/null
  bgenix -g /tmp/$tag.bgen -index -clobber > /dev/null 2>&1
  # the variants must be the same as before
  cmp <(cut -f1-5 $D/$tag.pvar) <(cut -f1-5 /tmp/$tag.pvar) && echo "$tag pvar unchanged"
  python3 - <<PYEOF
import sqlite3
a = sqlite3.connect("$D/$tag.bgen.bgi").execute("select chromosome,position,allele1,allele2,file_start_position from Variant order by file_start_position").fetchall()
b = sqlite3.connect("/tmp/$tag.bgen.bgi").execute("select chromosome,position,allele1,allele2,file_start_position from Variant order by file_start_position").fetchall()
print("$tag bgi same variants:", [x[:4] for x in a] == [x[:4] for x in b], len(a))
PYEOF
  cp /tmp/$tag.pgen /tmp/$tag.pvar /tmp/$tag.psam /tmp/$tag.bgen /tmp/$tag.bgen.bgi /tmp/$tag.sample $D/
  cut -f1 /tmp/$tag.psam | head -3
done
