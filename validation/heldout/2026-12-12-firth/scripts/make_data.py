#!/usr/bin/env python3
"""Held-out set for the Firth estimate of saige_fast (step 2): the data.  Run in a container job
(numpy, plink2, bcftools, bgenix on the PATH):   make_data.py OUTDIR
Writes into OUTDIR: PLINK 1 (all chromosomes: ex; one per chromosome: ex1 ex2 ex3), PLINK 2, BGEN (+ bgenix index),
bgzip VCF (CSI index) filesets of a rare-variant cohort, the step 1 fileset (s1: common markers and the unedited rare
ones), the phenotype file, the marker table and the group files.  Everything is a function of the seeds below."""
import os, sys, subprocess, random, hashlib, json
import numpy as np

OUT = os.path.abspath(sys.argv[1])
SIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "simulate.py")
N = 1503                      # not a multiple of 4: the last byte of every genotype row is padded
SEED = 90210
MC, ME = 2000, 1800           # common markers (step 1) and rare markers (step 2)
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

common = f"{OUT}/raw_common"; exome = f"{OUT}/raw_ex"
simflags = f"--n {N} --k 4 --fst 0.05 --admixed 0.2 --related 0.3 --duplicates 0.002 --seed {SEED}"
run(f"python3 {SIM} {simflags} --m {MC} --spectrum common --missing 0.01 --traits 1 --causal 20 --h2 0.2 --out {common} > /dev/null")
run(f"python3 {SIM} {simflags} --m {ME} --spectrum sequencing --missing 0.004 --out {exome} > /dev/null")

W = (N + 3) // 4
def read_bed(prefix, m):
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8, offset=3).reshape(m, W)
    code = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(m, 4 * W)[:, :N]
    return np.array([2, 255, 1, 0], dtype=np.uint8)[code]      # dosage of the first allele, 255 = missing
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
ge0 = ge.copy()                          # before the edits (for step 1)
per = ME // NCHR                         # 600 per chromosome
chr_of = np.arange(ME) // per + 1
loc_of = np.arange(ME) - (chr_of - 1) * per
pos_of = 1000 + 37 * loc_of
ids = [f"{chr_of[i]}:{pos_of[i]}:A:C" for i in range(ME)]
fam = open(exome + ".fam").read()
samples = [l.split()[1] for l in fam.splitlines()]
pop = np.array([int(l.split()[0][3:]) for l in fam.splitlines()])
t1 = np.array([float(l.split("\t")[2]) for l in open(common + ".pheno.tsv").read().splitlines()[1:]])
z = (t1 - t1.mean()) / t1.std()

# ---------------------------------------------------------------- causal rare markers and the phenotypes
nobs0 = (ge0 != 255).sum(axis=1); ac0 = np.where(ge0 == 255, 0, ge0).sum(axis=1)
mac0 = np.minimum(ac0, 2 * nobs0 - ac0)
causal = {}
for c in range(1, NCHR + 1):
    cand = [i for i in range((c - 1) * per + 30, c * per) if 3 <= mac0[i] <= 40]
    causal[c] = sorted(rng.choice(cand, 45, replace=False).tolist())
allc = [i for c in causal for i in causal[c]]
beta = rng.normal(1.4, 0.5, len(allc)) * np.where(rng.random(len(allc)) < 0.8, 1, -1)
bu = np.zeros(N)
for i, b in zip(allc, beta):
    bu += b * np.where(ge0[i] == 255, 0, ge0[i])
age = np.round(rng.normal(50, 10, N), 1)
sex = (rng.random(N) < 0.5).astype(int)
pc1 = rng.normal(0, 1, N) + 0.8 * (pop - pop.mean()); pc2 = rng.normal(0, 1, N) - 0.4 * (pop - pop.mean())
cov = 0.02 * (age - 50) + 0.3 * sex + 0.3 * pc1
def binary(prev, w):
    liab = 0.7 * z + w * bu + cov + rng.normal(0, 1, N)
    return (liab > np.quantile(liab, 1 - prev)).astype(int)
yq = 0.8 * z + 0.25 * bu + cov + rng.normal(0, 1, N)
yb10 = binary(0.10, 0.5); yb3 = binary(0.03, 0.5); yb15 = binary(0.015, 0.5)
nanb = np.zeros(N, bool); nanb[rng.choice(N, 25, replace=False)] = True
nanq = np.zeros(N, bool); nanq[rng.choice(N, 25, replace=False)] = True
with open(f"{OUT}/pheno.txt", "w") as f:
    f.write("FID\tIID\tage\tsex\tpc1\tpc2\ty_q\ty_b10\ty_b3\ty_b15\n")
    for i in range(N):
        fid = fam.splitlines()[i].split()[0]
        nb = lambda v: "NA" if nanb[i] else str(v)
        f.write(f"{fid}\t{samples[i]}\t{age[i]}\t{sex[i]}\t{pc1[i]:.5f}\t{pc2[i]:.5f}\t"
                f"{'NA' if nanq[i] else f'{yq[i]:.6f}'}\t{nb(yb10[i])}\t{nb(yb3[i])}\t{nb(yb15[i])}\n")
cases = {k: np.flatnonzero((y == 1) & ~nanb) for k, y in (("b10", yb10), ("b3", yb3), ("b15", yb15))}
ctrls = {k: np.flatnonzero((y == 0) & ~nanb) for k, y in (("b10", yb10), ("b3", yb3), ("b15", yb15))}
print("cases:", {k: len(v) for k, v in cases.items()})

# ---------------------------------------------------------------- edited markers (same recipe on each chromosome)
EDITS = {}                              # loc -> description
def setrow(c, loc, how, **kw):
    i = (c - 1) * per + loc
    row = np.zeros(N, dtype=np.uint8)
    pick = lambda arr, k: rng.choice(arr, k, replace=False)
    if how == "sep":        row[pick(cases[kw["t"]], kw["k"])] = 1
    elif how == "quasi":    row[pick(cases[kw["t"]], kw["k"])] = 1; row[pick(ctrls[kw["t"]], kw["m"])] = 1
    elif how == "ctrlonly": row[pick(ctrls[kw["t"]], kw["k"])] = 1
    elif how == "copy":
        row = ge0[kw["src"]].copy(); row[rng.random(N) < kw["miss"]] = 255
    elif how == "mono0":    row[:] = 0
    elif how == "mono2":    row[:] = 2
    elif how == "hom":
        p = pick(cases[kw["t"]], 3); row[p] = 1; row[p[0]] = 2
    elif how == "single":   row[pick(cases[kw["t"]], 1)] = 1
    elif how == "all":      row[cases[kw["t"]]] = 1; row[pick(ctrls[kw["t"]], kw.get("m", 0))] = 1 if kw.get("m", 0) else 0
    elif how == "frac":
        row[pick(cases[kw["t"]], kw["k"])] = 1; row[pick(ctrls[kw["t"]], kw["m"])] = 1
    elif how == "sepmiss":
        s = pick(cases[kw["t"]], kw["k"]); row[s] = 1; row[rng.random(N) < kw["miss"]] = 255
    elif how == "casemiss":
        s = pick(cases[kw["t"]], kw["k"]); row[s] = 1; row[s[:kw["nm"]]] = 255
    ge[i] = row
for c in range(1, NCHR + 1):
    cz = causal[c]
    spec = [(3, "sep", dict(t="b3", k=4)), (4, "sep", dict(t="b3", k=9)), (5, "quasi", dict(t="b3", k=7, m=1)),
            (6, "ctrlonly", dict(t="b3", k=6)), (7, "copy", dict(src=cz[0], miss=0.15)), (8, "copy", dict(src=cz[1], miss=0.03)),
            (9, "mono0", {}), (10, "mono2", {}), (11, "single", dict(t="b3")), (12, "hom", dict(t="b3")),
            (13, "sep", dict(t="b15", k=3)), (14, "quasi", dict(t="b15", k=4, m=1)), (15, "sep", dict(t="b10", k=12)),
            (16, "sep", dict(t="b3", k=20)), (17, "quasi", dict(t="b10", k=15, m=2)),
            (18, "all", dict(t="b3")), (19, "all", dict(t="b10")), (20, "all", dict(t="b15")), (21, "all", dict(t="b10", m=5)),
            (22, "frac", dict(t="b3", k=14, m=30)), (23, "casemiss", dict(t="b3", k=10, nm=3)), (24, "sepmiss", dict(t="b3", k=6, miss=0.25)),
            (25, "copy", dict(src=cz[2], miss=0.0)), (26, "ctrlonly", dict(t="b10", k=9)), (27, "frac", dict(t="b15", k=6, m=20))]
    for loc, how, kw in spec:
        setrow(c, loc, how, **kw); EDITS[loc] = how
nobs = (ge != 255).sum(axis=1)
ac = np.where(ge == 255, 0, ge).sum(axis=1)
mac = np.minimum(ac, 2 * nobs - ac)
with open(f"{OUT}/ex.bim", "w") as f:
    for i in range(ME): f.write(f"{chr_of[i]}\t{ids[i]}\t0\t{pos_of[i]}\tA\tC\n")
open(f"{OUT}/ex.fam", "w").write(fam)
write_bed(f"{OUT}/ex", ge)

# step 1 fileset: common markers followed by the UNEDITED rare ones (so that no edited marker enters the null model)
cchr = np.minimum(np.arange(MC) // (MC // NCHR + 1), NCHR - 1) + 1
cloc = np.arange(MC) - np.array([np.flatnonzero(cchr == c)[0] for c in cchr])
cpos = 5_000_000 + 1013 * cloc
with open(f"{OUT}/s1.bim", "w") as f:
    for i in range(MC): f.write(f"{cchr[i]}\tc{cchr[i]}:{cpos[i]}:A:C\t0\t{cpos[i]}\tA\tC\n")
    for i in range(ME): f.write(f"{chr_of[i]}\t{ids[i]}\t0\t{pos_of[i]}\tA\tC\n")
open(f"{OUT}/s1.fam", "w").write(fam)
write_bed(f"{OUT}/s1", np.concatenate([gc, ge0], axis=0))
with open(f"{OUT}/cm.bim", "w") as f:
    for i in range(MC): f.write(f"{cchr[i]}\tc{cchr[i]}:{cpos[i]}:A:C\t0\t{cpos[i]}\tA\tC\n")
open(f"{OUT}/cm.fam", "w").write(fam)
write_bed(f"{OUT}/cm", gc)

# ---------------------------------------------------------------- converted formats
def convert_all(src, tag, chrs=(1, 2, 3)):
    # SAIGE takes the first column of the .psam and the BGEN sample IDs as they are: family ID 0
    run(f"cp {src}.bed {OUT}/{tag}_f0.bed; cp {src}.bim {OUT}/{tag}_f0.bim; awk -v OFS='\\t' '{{$1=\"0\"; print}}' {src}.fam > {OUT}/{tag}_f0.fam")
    run(f"plink2 --bfile {OUT}/{tag}_f0 --make-pgen --out {OUT}/{tag} > /dev/null")
    run(f"plink2 --pfile {OUT}/{tag} --export bgen-1.2 bits=8 --out {OUT}/{tag} > /dev/null")
    run(f"bgenix -g {OUT}/{tag}.bgen -index -clobber > /dev/null")
    for c in chrs:
        run(f"plink2 --pfile {OUT}/{tag} --chr {c} --export vcf bgz vcf-dosage=DS-force id-paste=iid --output-chr chrM --out {OUT}/{tag}_c{c}_tmp > /dev/null")
        if c != 1:
            run(f"bcftools annotate --rename-chrs <(printf 'chr{c}\\t{c}\\n') -Oz -o {OUT}/{tag}_c{c}.vcf.gz {OUT}/{tag}_c{c}_tmp.vcf.gz", executable="/bin/bash")
        else:
            run(f"mv {OUT}/{tag}_c{c}_tmp.vcf.gz {OUT}/{tag}_c{c}.vcf.gz")
        run(f"bcftools index -c -f {OUT}/{tag}_c{c}.vcf.gz")
        run(f"rm -f {OUT}/{tag}_c{c}_tmp.vcf.gz*")
convert_all(f"{OUT}/ex", "ex")
for c in (1, 2, 3):
    run(f"plink2 --bfile {OUT}/ex --chr {c} --make-bed --out {OUT}/ex{c} > /dev/null")

pv = [l.rstrip("\n").split("\t") for l in open(f"{OUT}/ex.pvar") if not l.startswith("##")]
hdr = pv[0]; pv = pv[1:]
ri, ai = hdr.index("REF"), hdr.index("ALT")
assert len(pv) == ME
alleles = [(r_[ri], r_[ai]) for r_ in pv]
import sqlite3
con = sqlite3.connect(f"{OUT}/ex.bgen.bgi")
BG = {(int(a), int(b)): (a, c_, d) for a, b, c_, d in con.execute("select chromosome, position, allele1, allele2 from Variant").fetchall()}
con.close()
assert len(BG) == ME
with open(f"{OUT}/ex.markers.tsv", "w") as f:
    f.write("idx\tchr\tpos\tbim_id\tref\talt\tac_A1\tnobs\tmac\tedit\tcausal\n")
    cs = set(allc)
    for i in range(ME):
        e = EDITS.get(int(loc_of[i]), "") if loc_of[i] <= 27 else ""
        f.write(f"{i}\t{chr_of[i]}\t{pos_of[i]}\t{ids[i]}\t{alleles[i][0]}\t{alleles[i][1]}\t{ac[i]}\t{nobs[i]}\t{mac[i]}\t{e}\t{int(i in cs)}\n")

# ---------------------------------------------------------------- group files
r = random.Random(SEED + 2)
def mid(i, style):
    if style == "bim": return ids[i]
    if style == "bgen":
        cs_, a1, a2 = BG[(int(chr_of[i]), int(pos_of[i]))]
        return f"{cs_}:{pos_of[i]}:{a1}:{a2}"
    ref, alt = alleles[i]
    return f"{'chr' if style == 'chr' else ''}{chr_of[i]}:{pos_of[i]}:{ref}:{alt}"
def fake(c, p, style):
    return f"{c}:{p}:A:C" if style == "bim" else f"{'chr' if style == 'chr' else ''}{c}:{p}:A:C"
def anno_draw():
    x = r.random()
    return "lof" if x < 0.25 else "missense" if x < 0.7 else "synonymous"
def genes_for_chr(c):
    base = (c - 1) * per
    L = lambda a, b: [base + k for k in range(a, b)]
    G = []
    cz = causal[c]
    for k in range(3):
        G.append((f"C{c}_causal{k}", [(i, anno_draw()) for i in cz[k * 12:(k + 1) * 12]]))
    G.append((f"C{c}_sep", [(i, "lof") for i in L(3, 7)]))
    G.append((f"C{c}_sep2", [(i, "lof") for i in L(13, 18)]))
    G.append((f"C{c}_edge", [(i, ["lof", "missense"][k % 2]) for k, i in enumerate(L(3, 28))]))
    G.append((f"C{c}_mega", [(i, "lof") for i in L(18, 22)]))
    G.append((f"C{c}_miss", [(i, "lof") for i in L(7, 9)] + [(i, "missense") for i in L(23, 25)]))
    G.append((f"C{c}_single", [(L(11, 12)[0], "lof")]))
    G.append((f"C{c}_mono", [(i, "lof") for i in L(9, 11)] + [(L(3, 4)[0], "lof")]))
    ultra = [i for i in L(40, per) if 1 <= mac[i] <= 3 and i not in cz][:8]
    G.append((f"C{c}_ultra", [(i, "missense") for i in ultra]))
    rest = [i for i in L(40, per) if mac[i] >= 2 and i not in cz and i not in ultra]
    G.append((f"C{c}_mixed", [(i, anno_draw()) for i in r.sample(rest, 25)]))
    G.append((f"C{c}_causalmix", [(i, "lof") for i in cz[36:42]] + [(i, "missense") for i in r.sample(rest, 6)] + [(L(3, 4)[0], "lof")]))
    G.append((f"C{c}_none", [(("fake", c, 900000 + 11 * k), "lof") for k in range(3)]))
    return G
def line_of(item, style):
    return mid(item[0], style) if isinstance(item[0], (int, np.integer)) else fake(item[0][1], item[0][2], style)
def write_group(path, genes, style):
    with open(path, "w") as f:
        for name, items in genes:
            f.write(name + "\tvar\t" + "\t".join(line_of(it, style) for it in items) + "\n")
            f.write(name + "\tanno\t" + "\t".join(it[1] for it in items) + "\n")
ALLG = {c: genes_for_chr(c) for c in range(1, NCHR + 1)}
for style in ("bim", "plain", "bgen", "chr"):
    S = f"{OUT}/groups/{style}"
    for c in (1, 2, 3):
        if style == "chr" and c != 1: continue
        write_group(f"{S}.c{c}.txt", ALLG[c], style)
        write_group(f"{S}.c{c}.small.txt", ALLG[c][:2] + ALLG[c][3:5] + ALLG[c][6:8], style)
    if style != "chr":
        write_group(f"{S}.all.txt", ALLG[1][:3] + ALLG[2][3:6] + ALLG[3][6:9], style)

with open(f"{OUT}/data.sha256", "w") as f:
    for root, _, files in sorted(os.walk(OUT)):
        for name in sorted(files):
            p = os.path.join(root, name)
            if name == "data.sha256" or name.startswith("raw_"): continue
            f.write(f"{sha(p)}  {os.path.relpath(p, OUT)}\n")
print("done")
