#!/bin/bash
# Job A (generic image): simulate, write the inputs of the held-out set, convert with plink2/bgenix/bcftools.
# Result: $REVIEW_ROOT/set/in  (REVIEW_ROOT: a directory that holds set/ and the binary under review)
set -euo pipefail
W=/work
DEST=$REVIEW_ROOT/set
T=/tmp/set; mkdir -p $T/in $T/sim
cd /tmp
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
/tmp/bin/micromamba create -y -q -p /tmp/env -c conda-forge -c bioconda \
    plink2 bgenix=1.1.7 bcftools htslib python=3.12 numpy >/dev/null
export PATH=/tmp/env/bin:$PATH
/tmp/bin/micromamba list -p /tmp/env | grep -E 'plink2|bgenix|bcftools|htslib|numpy|sqlite' || true
plink2 --version; bcftools --version | head -1
cd $T
# relatives: --related 0.4 gives 50 families of eight (parent-child, siblings, grandparent, uncle, cousins)
python $W/gen/simulate.py --n 1000 --m 4000 --k 3 --fst 0.05 --related 0.4 --duplicates 0 --traits 1 --causal 200 --h2 0.4 --seed 20261211 --out sim/base
python $W/gen/simulate.py --n 1000 --m 800 --k 3 --fst 0.05 --related 0.4 --duplicates 0 --spectrum sequencing --missing 0.01 --seed 20261212 --out sim/testg
python $W/gen/simulate.py --n 1000 --m 6000 --k 3 --fst 0.05 --related 0.4 --duplicates 0 --spectrum sequencing --seed 20261213 --out sim/seq
python $W/gen/make_inputs.py in sim
cd in
for v in v1 v_drop; do bgzip -c $v.vcf > $v.vcf.gz; bcftools index -c $v.vcf.gz; done
rm v_drop.vcf v1.vcf
P2="plink2 --threads 1 --silent"
$P2 --vcf v1.vcf.gz dosage=DS --make-pgen --out p1
$P2 --bfile hard --make-pgen --out p_hard
$P2 --bfile hard_perm --make-pgen --out p_perm
for b in b1 b_noids; do bgenix -g $b.bgen -index -clobber >/dev/null 2>&1 || echo "bgenix $b FAILED"; done
mkdir -p /tmp/logs; mv *.log /tmp/logs/ 2>/dev/null || true
ls -la
cd $T
mkdir -p $DEST
[ -e $DEST/in ] && mv $DEST/in $DEST/old_in_$(date +%s)
cp -r $T/in $DEST/in
cp sim/*.sim.txt $OUT/
sha256sum in/* > $OUT/inputs.sha256
echo DONE
