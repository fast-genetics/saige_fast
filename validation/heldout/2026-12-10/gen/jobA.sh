#!/bin/bash
# Job A (generic image): simulate, write the inputs of the held-out set, convert with plink2/bgenix/bcftools.
# Result: $SET_DIR/in (copied there at the end).
set -euo pipefail
W=${W:-$(cd "$(dirname "$0")/.." && pwd)}   # the directory with calls.tsv and gen/
OUT=${OUT:-$PWD}                              # where the job leaves its small results
DEST=${SET_DIR:?set SET_DIR to the directory of the set (an absolute path)}
T=/tmp/set; mkdir -p $T/in $T/sim
cd /tmp
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
/tmp/bin/micromamba create -y -q -p /tmp/env -c conda-forge -c bioconda \
    plink2 bgenix=1.1.7 bcftools htslib python=3.12 numpy zstandard zstd >/dev/null
export PATH=/tmp/env/bin:$PATH
/tmp/bin/micromamba list -p /tmp/env | grep -E 'plink2|bgenix|bcftools|htslib|numpy|zstandard|sqlite'; plink2 --version; bcftools --version | head -1

cd $T
python $W/gen/simulate.py --n 800 --m 4000 --k 3 --fst 0.05 --related 0.15 --duplicates 0 --traits 1 --seed 20261210 --out sim/base
python $W/gen/simulate.py --n 800 --m 500 --k 3 --fst 0.05 --related 0.15 --duplicates 0 --spectrum sequencing --missing 0.01 --seed 99 --out sim/testg
python $W/gen/make_inputs.py in sim
cd in

# VCF: bgzip + CSI index
VS="v_gtonly v_hds v_chr v_drop v_altdot v_odd v_multi v_multids v_multiph v_big"
for v in v1 $VS; do
  bgzip -c $v.vcf > $v.vcf.gz; bcftools index -c $v.vcf.gz
done
cp v1.vcf.gz v_tbi.vcf.gz; tabix -p vcf v_tbi.vcf.gz          # v_tbi.vcf.gz.tbi only
python - <<'EOF'
import shutil
b = open("v1.vcf.gz", "rb").read(); open("v_trunc.vcf.gz", "wb").write(b[: int(len(b) * 0.6)])
shutil.copy("v1.vcf.gz.csi", "v_trunc.vcf.gz.csi")
open("v_trunc30.vcf.gz", "wb").write(b[: int(len(b) * 0.3)])          # cut inside chromosome 1
shutil.copy("v1.vcf.gz.csi", "v_trunc30.vcf.gz.csi")
EOF
mkdir -p /tmp/plain; for v in $VS; do mv $v.vcf /tmp/plain/; done   # only the compressed files stay (v1.vcf and v_uns.vcf stay plain)

# PLINK 2
P2="plink2 --threads 1 --silent"
$P2 --vcf v1.vcf.gz dosage=DS --make-pgen --out p1
$P2 --bfile hard --make-pgen --out p_hard
$P2 --bed hard.bed --bim hard.bim --fam fid.fam --make-pgen --out p_fid
$P2 --vcf v_big.vcf.gz dosage=DS --make-pgen --out p_big
$P2 --vcf v_uns.vcf dosage=DS --make-pgen --out p_uns || echo "p_uns FAILED"
$P2 --vcf v_multi.vcf.gz --make-pgen --out p_multi || echo "p_multi FAILED"
$P2 --vcf v_multiph.vcf.gz --make-pgen --out p_multiph || echo "p_multiph FAILED"
$P2 --pfile p1 --chr 2 --make-pgen --out /tmp/p1chr2
$P2 --pfile p_multi --pmerge /tmp/p1chr2 --make-pgen --out p_mixdos || echo "p_mixdos FAILED"
printf '#IID\n%s\n' "$(sed -n 2p s1col.txt)" > drop_id.txt
$P2 --pfile p1 --remove drop_id.txt --make-pgen --out p_drop
cp p1.pgen p_lower.pgen; cp p1.psam p_lower.psam
python - <<'EOF'
out = open("p_lower.pvar", "w"); h = None
for l in open("p1.pvar"):
    if l.startswith("#"): out.write(l); h = l.rstrip("\n").split("\t") if l.startswith("#CHROM") else h; continue
    t = l.rstrip("\n").split("\t"); t[h.index("REF")] = t[h.index("REF")].lower(); t[h.index("ALT")] = t[h.index("ALT")].lower()
    out.write("\t".join(t) + "\n")
out.close()
b = open("p1.pgen", "rb").read(); open("p_trunc.pgen", "wb").write(b[: len(b) // 2])
EOF
cp p1.pvar p_trunc.pvar; cp p1.psam p_trunc.psam
cp p1.pgen p_zst.pgen; cp p1.psam p_zst.psam; zstd -q -c p1.pvar > p_zst.pvar.zst
$P2 --pfile p1 --export bgen-1.1 --out b_layout1
mkdir -p /tmp/logs; mv *.log /tmp/logs/ 2>/dev/null || true; mv p_*-temporary* /tmp/logs/ 2>/dev/null || true

# BGEN indexes
for b in b1 b_zstd b_noids b_chr01 b_drop b_phased b_bits16 b_nocomp_twin b_ploidy b_multi b_uns b_layout1 b_big b_multibig; do
  bgenix -g $b.bgen -index -clobber >/tmp/logs/bgenix_$b.txt 2>&1 || { echo "bgenix $b FAILED"; tail -5 /tmp/logs/bgenix_$b.txt; }
done
python - <<'EOF'
import shutil
b = open("b1.bgen", "rb").read(); open("b_trunc.bgen", "wb").write(b[: int(len(b) * 0.55) + 7])
shutil.copy("b1.bgen.bgi", "b_trunc.bgen.bgi")
open("b_trunc30.bgen", "wb").write(b[: int(len(b) * 0.3) + 7])           # cut inside chromosome 1
shutil.copy("b1.bgen.bgi", "b_trunc30.bgen.bgi")
shutil.copy("b_nocomp_twin.bgen.bgi", "b_nocomp.bgen.bgi")
EOF

set +e +o pipefail
echo "== diagnostics"
for p in p1 p_hard p_fid p_uns p_multi p_multiph p_mixdos p_drop; do echo "-- $p.psam"; head -2 $p.psam 2>/dev/null; echo "-- $p.pvar"; grep -v '^##' $p.pvar 2>/dev/null | head -3; done
grep -v '^##' p_uns.pvar | head -50
python - <<'EOF'
import sqlite3
for b in ("b_uns", "b_layout1"):
    try:
        c = sqlite3.connect(f"{b}.bgen.bgi")
        print(b, c.execute("select chromosome, position, rsid, allele1, allele2 from Variant limit 50").fetchall()[:50])
    except Exception as e: print(b, "ERR", e)
print(sqlite3.sqlite_version)
EOF
ls -la
cd $T
sha256sum in/* > $OUT/inputs.sha256
mkdir -p $DEST
[ -e $DEST/in ] && mv $DEST/in $DEST/old_in_$(date +%s); cp -r $T/in $DEST/in
cp sim/*.sim.txt $OUT/
echo DONE
