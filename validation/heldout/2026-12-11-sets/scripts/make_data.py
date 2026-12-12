#!/usr/bin/env python3
"""Held-out set for the set tests of saige_fast: the data.  Run in a container job (numpy, plink2,
bcftools, bgenix on the PATH):   make_data.py OUTDIR
Writes into OUTDIR: PLINK 1 / PLINK 2 / BGEN / VCF / (SAV later, in the SAIGE image) filesets of a
rare-variant cohort ('ex'), the step 1 fileset ('s1'), the phenotype file, the marker table and
the group files.  Everything is a function of the seeds below."""
import os, sys, subprocess, random, hashlib, json
import numpy as np

OUT = os.path.abspath(sys.argv[1])
SIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "simulate.py")
N = 1003                      # not a multiple of 4: the last byte of every genotype row is padded
SEED = 4711
MC, ME = 2500, 1500           # common markers (step 1) and rare markers (step 2)
NCHR = 3
os.makedirs(OUT, exist_ok=True)
os.makedirs(f"{OUT}/groups", exist_ok=True)

def run(cmd, **kw):
    print("+", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True, **kw)

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()

# ---------------------------------------------------------------- simulate
common = f"{OUT}/raw_common"; exome = f"{OUT}/raw_ex"
simflags = f"--n {N} --k 4 --fst 0.05 --admixed 0.2 --related 0.3 --duplicates 0.002 --seed {SEED}"
run(f"python3 {SIM} {simflags} --m {MC} --spectrum common --missing 0.01 --traits 1 --causal 20 --h2 0.2 --out {common} > /dev/null")
run(f"python3 {SIM} {simflags} --m {ME} --spectrum sequencing --missing 0.004 --out {exome} > /dev/null")

W = (N + 3) // 4
def read_bed(prefix, m):
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8, offset=3).reshape(m, W)
    code = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(m, 4 * W)[:, :N]
    g = np.array([2, 255, 1, 0], dtype=np.uint8)[code]      # dosage of the first allele, 255 = missing
    return g
def write_bed(prefix, g):
    code = np.array([3, 2, 0], dtype=np.uint8)[np.where(g == 255, 0, g)]
    code[g == 255] = 1
    pad = (-N) % 4
    if pad: code = np.concatenate([code, np.zeros((code.shape[0], pad), dtype=np.uint8)], axis=1)
    packed = (code[:, 0::4] | (code[:, 1::4] << 2) | (code[:, 2::4] << 4) | (code[:, 3::4] << 6))
    with open(prefix + ".bed", "wb") as f:
        f.write(bytes([0x6c, 0x1b, 0x01])); f.write(packed.tobytes())

rng = np.random.default_rng(SEED + 1)
ge = read_bed(exome, ME)
gc = read_bed(common, MC)

# ---------------------------------------------------------------- edits of the rare file
per = ME // NCHR                       # 500 per chromosome
chr_of = np.minimum(np.arange(ME) // per, NCHR - 1) + 1
loc_of = np.arange(ME) - (chr_of - 1) * per
def edit(c, loc, how):
    i = (c - 1) * per + loc
    row = ge[i].copy()
    if how == "miss20":   row[rng.random(N) < 0.20] = 255
    if how == "miss60":   row[rng.random(N) < 0.60] = 255
    if how == "mono0":    row[:] = 0
    if how == "mono2":    row[:] = 2
    if how == "flip":     row = np.where(row == 255, 255, 2 - row)       # the first allele is the major one
    if how == "single":                                                   # exactly one carrier, no missing
        row[:] = 0; row[int(rng.integers(0, N))] = 1
    if how == "double":                                                   # one homozygote
        row[:] = 0; row[int(rng.integers(0, N))] = 2
    ge[i] = row
for c in range(1, NCHR + 1):
    for loc, how in ((3, "miss20"), (4, "miss60"), (5, "mono0"), (6, "mono2"), (8, "flip"), (9, "flip"), (11, "single"), (12, "double")):
        edit(c, loc, how)

# marker table of the rare file
nobs = (ge != 255).sum(axis=1)
ac = np.where(ge == 255, 0, ge).sum(axis=1)
mac = np.minimum(ac, 2 * nobs - ac)
STEP = 37
pos_of = 1000 + STEP * loc_of
ids = [f"{chr_of[i]}:{pos_of[i]}:A:C" for i in range(ME)]
with open(f"{OUT}/ex.bim", "w") as f:
    for i in range(ME): f.write(f"{chr_of[i]}\t{ids[i]}\t0\t{pos_of[i]}\tA\tC\n")
fam = open(exome + ".fam").read()
open(f"{OUT}/ex.fam", "w").write(fam)
write_bed(f"{OUT}/ex", ge)

# step 1 fileset: common markers (3 chromosomes) followed by the rare ones, same people
cchr = np.minimum(np.arange(MC) // (MC // NCHR + 1), NCHR - 1) + 1
cloc = np.arange(MC) - np.array([np.flatnonzero(cchr == c)[0] for c in cchr])
cpos = 5_000_000 + 1013 * cloc
with open(f"{OUT}/s1.bim", "w") as f:
    for i in range(MC): f.write(f"{cchr[i]}\tc{cchr[i]}:{cpos[i]}:A:C\t0\t{cpos[i]}\tA\tC\n")
    for i in range(ME): f.write(f"{chr_of[i]}\t{ids[i]}\t0\t{pos_of[i]}\tA\tC\n")
open(f"{OUT}/s1.fam", "w").write(fam)
write_bed(f"{OUT}/s1", np.concatenate([gc, ge], axis=0))
# the common markers alone, for createSparseGRM
with open(f"{OUT}/cm.bim", "w") as f:
    for i in range(MC): f.write(f"{cchr[i]}\tc{cchr[i]}:{cpos[i]}:A:C\t0\t{cpos[i]}\tA\tC\n")
open(f"{OUT}/cm.fam", "w").write(fam)
write_bed(f"{OUT}/cm", gc)

# ---------------------------------------------------------------- phenotypes
samples = [l.split()[1] for l in fam.splitlines()]
pop = np.array([int(l.split()[0][3:]) for l in fam.splitlines()])
t1 = np.array([float(l.split("\t")[2]) for l in open(common + ".pheno.tsv").read().splitlines()[1:]])
rare = (mac > 0) & (mac <= 0.01 * 2 * N)
def burden(c, a, b):
    sel = np.flatnonzero((chr_of == c) & (loc_of >= a) & (loc_of < b) & rare)
    return np.where(ge[sel] == 255, 0, ge[sel]).sum(axis=0).astype(float)
bu = burden(1, 20, 60) + burden(2, 100, 140)
z = (t1 - t1.mean()) / t1.std()
age = np.round(rng.normal(50, 10, N), 1)
sex = (rng.random(N) < 0.5).astype(int)
pc1 = rng.normal(0, 1, N) + 0.8 * (pop - pop.mean()); pc2 = rng.normal(0, 1, N) - 0.4 * (pop - pop.mean())
yq = 0.8 * z + 0.6 * bu + 0.01 * (age - 50) + 0.1 * sex + rng.normal(0, 1, N)
def binary(prev, w):
    liab = 0.7 * z + w * bu + 0.01 * (age - 50) + rng.normal(0, 1, N)
    return (liab > np.quantile(liab, 1 - prev)).astype(int)
yb = binary(0.10, 0.8)
yb2 = binary(0.03, 1.0)
nanq = set(rng.choice(N, 25, replace=False)); nanb = set(rng.choice(N, 25, replace=False))
with open(f"{OUT}/pheno.txt", "w") as f:
    f.write("FID\tIID\tage\tsex\tpc1\tpc2\ty_q\ty_b\ty_b2\n")
    for i in range(N):
        f.write(f"{samples and fam.splitlines()[i].split()[0]}\t{samples[i]}\t{age[i]}\t{sex[i]}\t{pc1[i]:.5f}\t{pc2[i]:.5f}\t"
                f"{'NA' if i in nanq else f'{yq[i]:.6f}'}\t{'NA' if i in nanb else yb[i]}\t{'NA' if i in nanb else yb2[i]}\n")

# ---------------------------------------------------------------- converted formats
def convert_all(src, tag, chrs=(1, 2, 3)):
    """PLINK 2, BGEN (+ bgenix index, + .sample), and bgzip VCF with a CSI index per chromosome (chr1 is
    named chr1, the others by number), from the PLINK 1 fileset src."""
    # NOTE (found when the first expected run failed): SAIGE takes the FIRST column of the .psam and the sample IDs of
    # the BGEN as they are, so the family ID must be 0 for them to be the individual IDs. (The first data job used the
    # real FID; scripts/job_fix_pgen_bgen.sh redid the PLINK 2 and BGEN files of ex and exP; same result as this code.)
    run(f"cp {src}.bed {OUT}/{tag}_f0.bed; cp {src}.bim {OUT}/{tag}_f0.bim; awk -v OFS='\\t' '{{$1=\"0\"; print}}' {src}.fam > {OUT}/{tag}_f0.fam")
    run(f"plink2 --bfile {OUT}/{tag}_f0 --make-pgen --out {OUT}/{tag} > /dev/null")
    run(f"plink2 --pfile {OUT}/{tag} --export bgen-1.2 bits=8 --out {OUT}/{tag} > /dev/null")
    run(f"bgenix -g {OUT}/{tag}.bgen -index -clobber > /dev/null")
    for c in chrs:
        nm = f"chr{c}" if c == 1 else f"{c}"
        run(f"plink2 --pfile {OUT}/{tag} --chr {c} --export vcf bgz vcf-dosage=DS-force id-paste=iid --output-chr chrM --out {OUT}/{tag}_c{c}_tmp > /dev/null")
        # chrM style gives chr1; rename for chromosomes 2 and 3 to plain numbers
        if c != 1:
            run(f"bcftools annotate --rename-chrs <(printf 'chr{c}\\t{c}\\n') -Oz -o {OUT}/{tag}_c{c}.vcf.gz {OUT}/{tag}_c{c}_tmp.vcf.gz", executable="/bin/bash")
        else:
            run(f"mv {OUT}/{tag}_c{c}_tmp.vcf.gz {OUT}/{tag}_c{c}.vcf.gz")
        run(f"bcftools index -c -f {OUT}/{tag}_c{c}.vcf.gz")
        run(f"rm -f {OUT}/{tag}_c{c}_tmp.vcf.gz*")
    # a one-column sample file for the BGEN
    with open(f"{OUT}/{tag}.samples.txt", "w") as f:
        for l in open(src + ".fam"): f.write(l.split()[1] + "\n")

convert_all(f"{OUT}/ex", "ex")

# the alleles as plink2 wrote them (REF, ALT)
pv = [l.rstrip("\n").split("\t") for l in open(f"{OUT}/ex.pvar") if not l.startswith("##")]
hdr = pv[0]; pv = pv[1:]
ri, ai = hdr.index("REF"), hdr.index("ALT")
assert len(pv) == ME
alleles = [(r_[ri], r_[ai]) for r_ in pv]
print("alleles seen:", sorted(set(alleles)))
assert all(a in (("A", "C"), ("C", "A")) for a in alleles)

# the same people in another order (a fixed permutation), and without five of them
perm = list(range(N)); random.Random(SEED).shuffle(perm)
with open(f"{OUT}/perm_order.txt", "w") as f:
    for i in perm: f.write(f"{fam.splitlines()[i].split()[0]}\t{samples[i]}\n")
run(f"plink2 --bfile {OUT}/ex --indiv-sort file {OUT}/perm_order.txt --make-bed --out {OUT}/exP > /dev/null")
convert_all(f"{OUT}/exP", "exP", chrs=(1,))
keep = [i for i in range(N) if i % 200 != 7]
with open(f"{OUT}/keep_sub.txt", "w") as f:
    for i in keep: f.write(f"{fam.splitlines()[i].split()[0]}\t{samples[i]}\n")
run(f"plink2 --bfile {OUT}/ex --keep {OUT}/keep_sub.txt --make-bed --out {OUT}/exS > /dev/null")

# imputed-like dosages: the first 500 rare markers (chromosome 1) with noise around 0 and 1 and 2
nd = per
gd = ge[:nd].astype(float)
noise = np.abs(rng.normal(0, 0.12, gd.shape))
dos = np.where(gd == 255, np.nan, np.clip(np.where(gd == 0, noise * (rng.random(gd.shape) < 0.5), gd + np.where(gd == 2, -noise, noise * np.where(rng.random(gd.shape) < 0.5, 1, -1))), 0, 2))
with open(f"{OUT}/exD_c1.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dosage\">\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    for i in range(nd):
        d = dos[i] if alleles[i][1] == "A" else 2 - dos[i]       # DS is the dosage of ALT
        f.write(f"chr1\t{pos_of[i]}\t{ids[i]}\t{alleles[i][0]}\t{alleles[i][1]}\t.\tPASS\t.\tDS\t" + "\t".join("." if np.isnan(v) else f"{v:.3f}" for v in d) + "\n")
run(f"bgzip -f {OUT}/exD_c1.vcf && bcftools index -c -f {OUT}/exD_c1.vcf.gz")
run(f"plink2 --vcf {OUT}/exD_c1.vcf.gz dosage=DS --export bgen-1.2 bits=8 --out {OUT}/exD > /dev/null")
run(f"bgenix -g {OUT}/exD.bgen -index -clobber > /dev/null")

# ---------------------------------------------------------------- marker tables of every format
# (CHROM POS REF ALT as the PLINK 2 / BGEN / VCF files hold them, and the PLINK 1 ID)
import sqlite3
def bgen_table(tag):
    con = sqlite3.connect(f"{OUT}/{tag}.bgen.bgi")
    rows = con.execute("select chromosome, position, allele1, allele2 from Variant order by file_start_position").fetchall()
    con.close()
    return rows
BG = {}
for (chrs_, p_, a1_, a2_) in bgen_table("ex"):
    BG[(int(chrs_), int(p_))] = (chrs_, a1_, a2_)
assert len(BG) == ME
print("bgen chromosome strings:", sorted(set(v[0] for v in BG.values())), " first alleles:", list(BG.values())[:2])
# sanity of the VCF files: the same markers in the same order
for c in (1, 2, 3):
    nm = f"chr{c}" if c == 1 else f"{c}"
    out = subprocess.run(f"bcftools query -f '%CHROM:%POS:%REF:%ALT\\n' {OUT}/ex_c{c}.vcf.gz", shell=True, check=True, capture_output=True, text=True).stdout.split()
    want = [f"{nm}:{pos_of[i]}:{alleles[i][0]}:{alleles[i][1]}" for i in range((c - 1) * per, c * per)]
    assert out == want, (c, out[:2], want[:2])
with open(f"{OUT}/ex.markers.tsv", "w") as f:
    f.write("idx\tchr\tpos\tbim_id\tref\talt\tac_A1\tnobs\tmac\n")
    for i in range(ME):
        f.write(f"{i}\t{chr_of[i]}\t{pos_of[i]}\t{ids[i]}\t{alleles[i][0]}\t{alleles[i][1]}\t{ac[i]}\t{nobs[i]}\t{mac[i]}\n")
json.dump({"per": per, "N": N, "ME": ME}, open(f"{OUT}/dims.json", "w"))

# ---------------------------------------------------------------- group files
r = random.Random(SEED + 2)
def mid(i, style):
    if style == "bim": return ids[i]
    if style == "bgen":
        cs, a1, a2 = BG[(int(chr_of[i]), int(pos_of[i]))]
        return f"{cs}:{pos_of[i]}:{a1}:{a2}"
    if style == "bgenrev":
        cs, a1, a2 = BG[(int(chr_of[i]), int(pos_of[i]))]
        return f"{cs}:{pos_of[i]}:{a2}:{a1}"
    ref, alt = alleles[i]
    return f"{'chr' if style == 'chr' else ''}{chr_of[i]}:{pos_of[i]}:{ref}:{alt}"
def far(c, k, style):      # an ID that is in no file
    ref, alt = "A", "C"
    return mid_fake(c, 900000 + k * 11, ref, alt, style)
def mid_fake(c, p, ref, alt, style):
    if style == "bim": return f"{c}:{p}:A:C"
    return f"{'chr' if style == 'chr' else ''}{c}:{p}:{ref}:{alt}"

ANNO = ["lof", "missense", "synonymous"]
def anno_draw():
    x = r.random()
    return "lof" if x < 0.22 else "missense" if x < 0.65 else "synonymous" if x < 0.9 else "other"

def local(c, a, b):
    return [(c - 1) * per + k for k in range(a, b)]

def genes_for_chr(c):
    """list of (name, [(marker index or fake, annotation, weight)]) for chromosome c"""
    G = []
    base = (c - 1) * per
    pool = [i for i in local(c, 13, per)]
    # special genes
    ultra = [i for i in pool if 1 <= mac[i] <= 3]
    one = [i for i in pool if mac[i] == 1]
    com = [i for i in pool if mac[i] >= 0.02 * 2 * N]
    used = set()
    def take(lst, k):
        out = [i for i in lst if i not in used][:k]
        return out
    def add(name, items): G.append((name, items))
    add(f"C{c}_single", [(local(c, 10, 11)[0], "lof", 1.0)])
    u = take(ultra, 6); used |= set(u)
    add(f"C{c}_ultra", [(i, r.choice(["lof", "missense"]), 1.0) for i in u])
    o = take(one, 1); used |= set(o)
    add(f"C{c}_ultra1", [(i, "missense", 1.0) for i in o])
    add(f"C{c}_none", [(("fake", c, 900000 + 11 * k), "lof", 1.0) for k in range(4)])
    pa = take([i for i in pool if mac[i] >= 3], 3); used |= set(pa)
    add(f"C{c}_part", [(i, "lof", 1.0) for i in pa] + [(("fake", c, 910000 + 7 * k), "missense", 1.0) for k in range(3)])
    nn = take([i for i in pool if mac[i] >= 2], 4); used |= set(nn)
    add(f"C{c}_noanno", [(i, "UTR", 1.0) for i in nn])
    mx = take([i for i in pool if mac[i] >= 2], 8); used |= set(mx)
    add(f"C{c}_mixanno", [(i, ["lof", "other", "missense", "UTR"][k % 4], 1.0) for k, i in enumerate(mx)])
    add(f"C{c}_edge", [(base + loc, ["lof", "missense"][loc % 2], 1.0) for loc in (3, 4, 5, 6, 8, 9, 11, 12)])
    cm = take(com, 15); used |= set(cm)
    add(f"C{c}_common", [(i, r.choice(["lof", "missense"]), 1.0) for i in cm])
    cu = take([i for i in pool if mac[i] >= 2], 10); used |= set(cu)
    add(f"C{c}_custom", [(i, ["damaging", "benign"][k % 2], 1.0) for k, i in enumerate(cu)])
    ds = take([i for i in pool if mac[i] >= 2], 6); used |= set(ds)
    add(f"C{c}_desc", [(i, "lof" if k % 2 else "missense", 1.0) for k, i in enumerate(sorted(ds, reverse=True))])
    add(f"C{c}_share", [(i, "lof", 1.0) for i in u[:3]] + [(i, "missense", 1.0) for i in ds[:2]])
    # regular genes from the rest
    rest = [i for i in pool if i not in used and mac[i] >= 0]
    k = 0; p = 0
    while p < len(rest) and k < 14:
        sz = r.choice([2, 3, 5, 8, 13, 21, 30, 40]); sel = rest[p:p + sz]; p += sz + r.choice([0, 0, 2, 5])
        if sel: add(f"C{c}_g{k}", [(i, anno_draw(), 1.0) for i in sel]); k += 1
    return G

ALLG = {c: genes_for_chr(c) for c in range(1, NCHR + 1)}
def line_of(item, style):
    return (mid(item[0], style) if isinstance(item[0], (int, np.integer)) else mid_fake(item[0][1], item[0][2], "C", "A", style) if style != "bim" else f"{item[0][1]}:{item[0][2]}:A:C")

def write_group(path, genes, style, weights=False, sep="\t", crlf=False, wfn=None):
    nl = "\r\n" if crlf else "\n"
    with open(path, "w", newline="") as f:
        for name, items in genes:
            f.write(name + sep + "var" + sep + sep.join(line_of(it, style) for it in items) + nl)
            f.write(name + sep + "anno" + sep + sep.join(it[1] for it in items) + nl)
            if weights:
                ws = [f"{(wfn(it) if wfn else r.uniform(0.2, 3.0)):.3f}" for it in items]
                f.write(name + sep + "weight" + sep + sep.join(ws) + nl)

G1, G2, G3 = ALLG[1], ALLG[2], ALLG[3]
write_group(f"{OUT}/groups/bgenrev.c1.small.txt", G1[:6] + G1[12:16], "bgenrev")
for style in ("bim", "plain", "chr", "bgen"):
    S = f"{OUT}/groups/{style}"
    write_group(f"{S}.c1.txt", G1, style)
    if style != "chr":
        write_group(f"{S}.c2.txt", G2, style)
        write_group(f"{S}.c3.txt", G3, style)
    write_group(f"{S}.c1.small.txt", G1[:6] + G1[12:16], style)
    write_group(f"{S}.c1.w.txt", G1[:6] + G1[12:18], style, weights=True)
    write_group(f"{S}.c1.space.txt", G1[:8], style, sep=" ")
    if style != "chr":
        # all three chromosomes in one file, one gene across chromosomes, genes of the chromosomes interleaved
        mc = ("X_multichr", [(local(1, 20, 24)[k], "lof", 1.0) for k in range(3)] + [(local(2, 20, 24)[k], "missense", 1.0) for k in range(3)])
        write_group(f"{S}.all.txt", G1[:5] + G1[12:16] + G2[:5] + G2[12:16] + G3[:5] + [mc], style)
        write_group(f"{S}.all.w.txt", G1[:5] + G2[12:16] + G3[:5], style, weights=True)
        write_group(f"{S}.c2.small.txt", G2[:6] + G2[12:16], style)
        write_group(f"{S}.c3.small.txt", G3[:6] + G3[12:16], style)

# hard group files (style "plain" and "bim" both)
for style in ("bim", "plain"):
    S = f"{OUT}/groups/{style}"
    base = G1[:4] + G1[12:14]
    name0, it0 = base[0]
    # a marker listed twice in a gene
    dup = [(name0, it0 + [it0[0]])] + base[1:]
    write_group(f"{S}.err_dupmarker.txt", dup, style)
    # a gene listed twice
    write_group(f"{S}.err_dupgene.txt", base + [base[0]], style)
    # CRLF line ends
    write_group(f"{S}.crlf.txt", base, style, crlf=True)
    # trailing blanks on every line / no final newline / an empty line at the end
    with open(f"{S}.c1.small.txt") as f: txt = f.read()
    open(f"{S}.trailsp.txt", "w").write("".join(l.rstrip("\n") + " \n" for l in txt.splitlines(True)))
    open(f"{S}.nofinalnl.txt", "w").write(txt.rstrip("\n"))
    open(f"{S}.blankend.txt", "w").write(txt + "\n")
    # one gene
    write_group(f"{S}.one.txt", base[:1], style)
    # annotation line shorter than the variant line
    lines = open(f"{S}.c1.small.txt").read().splitlines()
    a = lines[1].split("\t"); lines[1] = "\t".join(a[:-1])
    open(f"{S}.err_annoshort.txt", "w").write("\n".join(lines) + "\n")
    # weights for some genes only (3-line gene next to 2-line gene)
    wl = open(f"{S}.c1.w.txt").read().splitlines()
    open(f"{S}.err_weightpartial.txt", "w").write("\n".join(wl[:3] + wl[3:5]) + "\n")
    # gene without an anno line
    open(f"{S}.err_noanno.txt", "w").write("\n".join(lines[:1] + lines[2:]) + "\n")
    # an empty file
    open(f"{S}.empty.txt", "w").write("")
    # weights with zero and a very large value
    write_group(f"{S}.c1.wzero.txt", G1[:5], style, weights=True, wfn=lambda it: r.choice([0.0, 0.5, 1.0, 100.0]))
    # IDs with the alleles reversed (match no format but BGEN)
    rev = []
    for name, items in G1[:5]:
        rev.append((name, [((i, a_, w) if not isinstance(i, (int, np.integer)) else (i, a_, w)) for i, a_, w in items]))
    with open(f"{S}.rev.txt", "w") as f:
        for name, items in rev:
            ids_ = [ (":".join(mid(i, style).split(":")[:2] + list(reversed(mid(i, style).split(":")[2:]))) if isinstance(i, (int, np.integer)) else line_of((i, 0), style)) for i, a_, w in items]
            f.write(name + "\tvar\t" + "\t".join(ids_) + "\n" + name + "\tanno\t" + "\t".join(a_ for i, a_, w in items) + "\n")
# the dosage file holds markers of chromosome 1 only, ids as in ex
write_group(f"{OUT}/groups/chr.d.txt", [(n, [it for it in items if isinstance(it[0], (int, np.integer)) and it[0] < nd]) for n, items in G1 if n.startswith("C1_g") or n in ("C1_ultra", "C1_common", "C1_edge")][:8], "chr")
write_group(f"{OUT}/groups/bgen.d.txt", [(n, [it for it in items if isinstance(it[0], (int, np.integer)) and it[0] < nd]) for n, items in G1 if n.startswith("C1_g") or n in ("C1_ultra", "C1_common", "C1_edge")][:8], "bgen")
write_group(f"{OUT}/groups/plain.d.txt", [(n, [it for it in items if isinstance(it[0], (int, np.integer)) and it[0] < nd]) for n, items in G1 if n.startswith("C1_g") or n in ("C1_ultra", "C1_common", "C1_edge")][:8], "plain")

# hashes of everything
with open(f"{OUT}/data.sha256", "w") as f:
    for root, _, files in sorted(os.walk(OUT)):
        for name in sorted(files):
            p = os.path.join(root, name)
            if name == "data.sha256" or name.startswith("raw_"): continue
            f.write(f"{sha(p)}  {os.path.relpath(p, OUT)}\n")
print("done")
