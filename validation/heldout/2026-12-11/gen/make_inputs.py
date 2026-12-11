#!/usr/bin/env python3
"""Held-out set for saige_fast step 2 / step 1 with a sparse relationship matrix: the reviewer's own inputs.

Run by gen/jobA.sh after simulate.py has written
  sim/base.{bed,bim,fam,pheno.tsv}   cohort for the null models: 1000 people (families of eight on 40 % of them), 4000 common markers
  sim/testg.{bed,bim,fam}            the same 1000 IDs, 800 markers of a sequencing spectrum, 1 % missing genotypes
Writes into argv[1] (in/):
  grm.{bed,bim,fam}                  4000 markers on chromosomes 1-4 (step 1, createSparseGRM)
  grm_seq.*                          6000 markers of a sequencing spectrum on chromosomes 1-4 (step 1 with categorical variance ratios)
  grm_perm.*                         the same people in another order (a matrix whose ID file has another order)
  grm_sub.*                          60 people left out (a matrix that lacks people of the model)
  pheno.txt                          IID yq yb x1 x2 x3 yx ybx (yx: a trait one common variant of chromosome 1 explains; ybx its top 12 %)
  v1.vcf, b1.bgen, hard.{bed,bim,fam}, v_drop.vcf, id/range lists, sample files   (step 2 inputs; the files hold
                                     the 1000 people plus 3 extra ones, in a permuted order, except hard.*)
Everything is drawn from numpy's PCG64 with fixed seeds. Synthetic data only."""
import os, sys, struct, zlib
import numpy as np

OUT = sys.argv[1]
SIM = sys.argv[2] if len(sys.argv) > 2 else "sim"
os.makedirs(OUT, exist_ok=True)
rng = np.random.Generator(np.random.PCG64(20261211))
P = lambda name: os.path.join(OUT, name)

def read_bed(prefix):
    fam = [l.split() for l in open(prefix + ".fam")]
    bim = [l.split() for l in open(prefix + ".bim")]
    n, m = len(fam), len(bim)
    w = (n + 3) // 4
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8, offset=3).reshape(m, w)
    code = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(m, 4 * w)[:, :n]
    g = np.array([2, -1, 1, 0], dtype=np.int8)[code]      # count of the first allele of the .bim; -1 missing
    return fam, bim, g

def write_bed(prefix, fam_rows, bim_rows, g):
    """g: m x n counts of the first allele, -1 missing"""
    m, n = g.shape
    c = np.where(g == 2, 0, np.where(g == 1, 2, np.where(g == 0, 3, 1))).astype(np.uint8)
    w = (n + 3) // 4
    pad = np.ones((m, 4 * w), dtype=np.uint8)
    pad[:, :n] = c
    packed = pad[:, 0::4] | (pad[:, 1::4] << 2) | (pad[:, 2::4] << 4) | (pad[:, 3::4] << 6)
    with open(prefix + ".bed", "wb") as f:
        f.write(bytes([0x6c, 0x1b, 0x01])); f.write(packed.astype(np.uint8).tobytes())
    with open(prefix + ".bim", "w") as f:
        for b in bim_rows: f.write("\t".join(b) + "\n")
    with open(prefix + ".fam", "w") as f:
        for r in fam_rows: f.write("\t".join(r) + "\n")

# ---------------------------------------------------------------- step 1 inputs ----------
fam0, bim0, g0 = read_bed(os.path.join(SIM, "base"))
m0 = len(bim0)
bim_grm = []
for i, b in enumerate(bim0):
    bim_grm.append([str(1 + i * 4 // m0), f"g{i + 1}", "0", str((i % (m0 // 4)) * 1000 + 1), b[4], b[5]])
ids = [r[1] for r in fam0]
n = len(ids)
fam_grm = [[r, r, "0", "0", "0", "-9"] for r in ids]
write_bed(P("grm"), fam_grm, bim_grm, g0)
perm = rng.permutation(n)
write_bed(P("grm_perm"), [fam_grm[i] for i in perm], bim_grm, g0[:, perm])
drop = set(rng.choice(n, 60, replace=False).tolist())
keepi = [i for i in range(n) if i not in drop]
write_bed(P("grm_sub"), [fam_grm[i] for i in keepi], bim_grm, g0[:, keepi])
with open(P("grm_sub_dropped.txt"), "w") as f:
    f.write("\n".join(ids[i] for i in sorted(drop)) + "\n")

# a second GRM fileset with a sequencing spectrum (rare markers): the categorical variance ratios need 30 markers per MAC category
famq, bimq, gq = read_bed(os.path.join(SIM, "seq"))
assert [r[1] for r in famq] == ids
mq = len(bimq)
bim_seq = [[str(1 + i * 4 // mq), f"q{i + 1}", "0", str((i % (mq // 4)) * 1000 + 1), b[4], b[5]] for i, b in enumerate(bimq)]
write_bed(P("grm_seq"), fam_grm, bim_seq, gq)

# test genotypes: the same IDs, hard calls
famt, bimt, G = read_bed(os.path.join(SIM, "testg"))      # G: m x n
assert [r[1] for r in famt] == ids
m = G.shape[0]

# phenotypes: the simulated polygenic trait (200 causal markers of the GRM set, h2 0.4), effects of test variants, covariates
pheno = {}
for l in open(os.path.join(SIM, "base.pheno.tsv")).read().splitlines()[1:]:
    t = l.split("\t"); pheno[t[1]] = float(t[2])
y = np.array([pheno[i] for i in ids])
y = (y - y.mean()) / y.std()
x1 = rng.standard_normal(n); x2 = (rng.random(n) < 0.5).astype(int); x3 = rng.integers(20, 80, n).astype(float)
freq = np.array([(g[g >= 0].mean() / 2) if (g >= 0).any() else 0 for g in G])
mac = np.array([min(g[g >= 0].sum(), 2 * (g >= 0).sum() - g[g >= 0].sum()) for g in G])
common = np.flatnonzero((freq > 0.05) & (freq < 0.95))
for j, b in zip(rng.choice(common, 10, replace=False), (0.35, 0.25, -0.3, 0.4, -0.2, 0.3, 0.22, -0.35, 0.28, -0.25)):
    gj = np.where(G[j] >= 0, G[j], 0).astype(float)
    y = y + b * (gj - gj.mean()) / (gj.std() + 1e-12)
rare = np.flatnonzero((mac >= 4) & (mac <= 20))
for j, b in zip(rng.choice(rare, 4, replace=False), (1.2, -1.0, 1.5, 0.9)):
    gj = np.where(G[j] >= 0, G[j], 0).astype(float)
    y = y + b * (gj - gj.mean()) / (gj.std() + 1e-12)
yq = y + 0.5 * x1 + 0.3 * x2 + 0.01 * (x3 - 50)
yb = (yq > np.quantile(yq, 0.88)).astype(int)
# an extreme effect: a common variant of chromosome 1 that explains most of the trait (p-values below the smallest double)
CHROM_PRE = np.array(["1"] * 400 + ["2"] * 250 + ["3"] * 150)
jx = [j for j in common if CHROM_PRE[j] == "1" and freq[j] > 0.25][0]
gx = np.where(G[jx] >= 0, G[jx], 0).astype(float)
yx = yq + 6.0 * (gx - gx.mean()) / gx.std()
ybx = (yx > np.quantile(yx, 0.88)).astype(int)
na = set(rng.choice(n, 40, replace=False).tolist())
with open(P("pheno.txt"), "w") as f:
    f.write("IID\tyq\tyb\tx1\tx2\tx3\tyx\tybx\n")
    for i in range(n):
        if i in na: f.write(f"{ids[i]}\tNA\tNA\t{x1[i]:.6f}\t{x2[i]}\t{x3[i]:.0f}\tNA\tNA\n")
        else: f.write(f"{ids[i]}\t{yq[i]:.8f}\t{yb[i]}\t{x1[i]:.6f}\t{x2[i]}\t{x3[i]:.0f}\t{yx[i]:.8f}\t{ybx[i]}\n")
model_ids = [ids[i] for i in range(n) if i not in na]

# ---------------------------------------------------------------- the variant table ------
# 800 variants: chr1 0-399, chr2 400-649, chr3 650-799
chrom = np.array(["1"] * 400 + ["2"] * 250 + ["3"] * 150)
pos = np.zeros(m, dtype=np.int64)
for c in ("1", "2", "3"):
    k = np.flatnonzero(chrom == c)
    pos[k] = 10000 + np.cumsum(rng.integers(1, 5000, len(k)))
BASES = ["A", "C", "G", "T"]
ref, alt, vid = [], [], []
for j in range(m):
    a, b = rng.choice(4, 2, replace=False)
    r, s = BASES[a], BASES[b]
    u = rng.random()
    if u < 0.04: r = r + "".join(rng.choice(BASES, rng.integers(1, 6)))
    elif u < 0.08: s = s + "".join(rng.choice(BASES, rng.integers(1, 6)))
    ref.append(r); alt.append(s)
    vid.append("." if rng.random() < 0.1 else f"rs{100000 + 7 * j}")
r2 = np.round(rng.uniform(0.3, 1.0, m), 3)
extra = ["extra1", "extra2", "extra3"]
Gx = np.stack([rng.binomial(2, max(min(freq[j], 1), 0), 3) for j in range(m)])
Gall = np.concatenate([G, Gx.astype(np.int8)], axis=1)
all_ids = ids + extra
order = rng.permutation(len(all_ids))
file_ids = [all_ids[i] for i in order]
Gf = Gall[:, order]
N = len(file_ids)

def perturb(g):
    d = g.astype(float)
    u = rng.random(g.shape); e = rng.random(g.shape)
    d = np.where((g == 0) & (u < 0.12), e * 0.4, d)
    d = np.where((g == 1) & (u < 0.35), 1 + (e - 0.5) * 0.6, d)
    d = np.where((g == 2) & (u < 0.12), 2 - e * 0.35, d)
    d = np.round(d, 3)
    return np.where(g < 0, np.nan, d)

DS = np.stack([perturb(Gf[j]) for j in range(m)])
gt_txt = lambda g: {0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}[int(g)]
def ds_txt(d):
    return "." if np.isnan(d) else f"{d:.3f}".rstrip("0").rstrip(".") if d != 0 else "0"
CONTIG = {"1": 260000000, "2": 245000000, "3": 200000000}

def vcf_header(samples, contigs):
    h = ["##fileformat=VCFv4.2"]
    h += [f"##contig=<ID={c},length={CONTIG[c]}>" for c in contigs]
    h.append('##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation r2">')
    h.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.append('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Alternate allele dosage">')
    h.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))
    return "\n".join(h) + "\n"

def write_vcf(path, js, samples, contigs, sidx=None):
    sidx = range(N) if sidx is None else sidx
    with open(path, "w") as f:
        f.write(vcf_header(samples, contigs))
        for j in js:
            f.write("\t".join([chrom[j], str(int(pos[j])), vid[j], ref[j], alt[j], ".", "PASS", f"R2={r2[j]}", "GT:DS"] +
                              [f"{gt_txt(Gf[j, i])}:{ds_txt(DS[j, i])}" for i in sidx]) + "\n")

allj = list(range(m))
c1 = [j for j in allj if chrom[j] == "1"]
write_vcf(P("v1.vcf"), allj, file_ids, ["1", "2", "3"])
drop_one = file_ids.index(model_ids[17])
keep = [i for i in range(N) if i != drop_one]
write_vcf(P("v_drop.vcf"), c1, [file_ids[i] for i in keep], ["1"], sidx=keep)

# PLINK 1 hard calls in the cohort's own order (no extra people), the table above
write_bed(P("hard"), [[r, r, "0", "0", "0", "-9"] for r in ids],
          [[chrom[j], vid[j], "0", str(int(pos[j])), alt[j], ref[j]] for j in allj], G)
# the same, in the permuted order with the three extra people
write_bed(P("hard_perm"), [[s, s, "0", "0", "0", "-9"] for s in file_ids],
          [[chrom[j], vid[j], "0", str(int(pos[j])), alt[j], ref[j]] for j in allj], Gf)

# ---------------------------------------------------------------- BGEN writer -------------
def q(p, B): return int(round(p * ((1 << B) - 1)))

def probdata(ds_row, B=8):
    Nn = len(ds_row)
    pl = [2 | (0x80 if np.isnan(ds_row[i]) else 0) for i in range(Nn)]
    out = struct.pack("<IHBB", Nn, 2, 2, 2) + bytes(pl)
    out += struct.pack("<BB", 0, B)
    bits = []
    for i in range(Nn):
        d = ds_row[i]
        if np.isnan(d): bits += [0, 0]; continue
        if d <= 1: p0, p1 = 1 - d, d
        else: p0, p1 = 0.0, 2 - d
        mx = (1 << B) - 1
        v0 = q(p0, B); v1 = min(q(p1, B), mx - v0)
        bits += [v0, v1]
    return out + bytes(bits)

def write_bgen(path, samples, variants, with_ids=True):
    f = open(path, "wb")
    Nn = len(samples)
    sblock = b""
    if with_ids:
        body = b"".join(struct.pack("<H", len(s)) + s.encode() for s in samples)
        sblock = struct.pack("<II", 8 + len(body), Nn) + body
    LH = 20
    flags = 1 | (2 << 2) | ((1 << 31) if with_ids else 0)
    f.write(struct.pack("<I", LH + len(sblock)))
    f.write(struct.pack("<III", LH, len(variants), Nn) + b"bgen" + struct.pack("<I", flags))
    f.write(sblock)
    for v in variants:
        h = b""
        for s in (v["varid"], v["rsid"], v["chrom"]):
            h += struct.pack("<H", len(s)) + s.encode()
        h += struct.pack("<IH", v["pos"], len(v["alleles"]))
        for a in v["alleles"]: h += struct.pack("<I", len(a)) + a.encode()
        d = v["data"]; c = zlib.compress(d)
        h += struct.pack("<II", len(c) + 4, len(d)) + c
        f.write(h)
    f.close()

b1 = [{"varid": f"{chrom[j]}_{pos[j]}", "rsid": vid[j], "chrom": chrom[j], "pos": int(pos[j]),
       "alleles": [ref[j], alt[j]], "data": probdata(DS[j])} for j in allj]
write_bgen(P("b1.bgen"), file_ids, b1)
write_bgen(P("b_noids.bgen"), file_ids, b1, with_ids=False)
with open(P("s1col.txt"), "w") as f: f.write("\n".join(file_ids) + "\n")

# ---------------------------------------------------------------- id and range lists ------
idx1 = sorted(rng.choice(c1, 40, replace=False).tolist(), key=lambda j: pos[j])
with open(P("ids_vcf.txt"), "w") as f:
    f.write("\n".join(f"1:{pos[j]}:{ref[j]}:{alt[j]}" for j in idx1) + "\n")
lo, hi = int(pos[c1[100]]), int(pos[c1[250]])
with open(P("r_c1.txt"), "w") as f: f.write(f"1\t{lo}\t{hi}\n")
with open(P("README_inputs.txt"), "w") as f:
    f.write(f"samples in files: {N} (cohort {n}, model {len(model_ids)}); variants: {m}\n")
print("make_inputs done", N, len(model_ids), m)
