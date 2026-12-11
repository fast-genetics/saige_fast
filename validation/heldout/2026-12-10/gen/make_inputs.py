#!/usr/bin/env python3
"""Held-out set for saige_fast step 2 on BGEN, PGEN, VCF and SAV: the reviewer's own inputs.

Run by gen/jobA.sh after simulate.py has written
  sim/base.{bed,bim,fam,pheno.tsv}   (the cohort for the null model: 800 people, 4000 common markers)
  sim/testg.{bed,bim,fam}            (the same 800 IDs, 500 markers of a sequencing spectrum, 1 % missing)
Writes into the directory given as argv[1] (in/):
  grm.{bed,bim,fam}  pheno.txt                    for step 1 (chromosomes 1-4)
  *.vcf (plain text, bgzip'd and indexed by jobA.sh), *.bgen (own writer, indexed by bgenix in jobA.sh)
  hard.{bed,bim,fam} fid.fam                      for the PGEN made by plink2 in jobA.sh
  id lists, range lists, sample files
Everything is drawn from numpy's PCG64 with fixed seeds. Synthetic data only."""
import os, sys, struct, zlib
import numpy as np

OUT = sys.argv[1]
SIM = sys.argv[2] if len(sys.argv) > 2 else "sim"
os.makedirs(OUT, exist_ok=True)
rng = np.random.Generator(np.random.PCG64(5150))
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

# ---------------------------------------------------------------- step 1 inputs ----------
fam0, bim0, _ = read_bed(os.path.join(SIM, "base"))
m0 = len(bim0)
with open(P("grm.bim"), "w") as f:
    for i, b in enumerate(bim0):
        f.write(f"{1 + i * 4 // m0}\tg{i + 1}\t0\t{(i % (m0 // 4)) * 1000 + 1}\t{b[4]}\t{b[5]}\n")
os.system(f"cp {SIM}/base.bed {P('grm.bed')}")
with open(P("grm.fam"), "w") as f:
    for r in fam0:
        f.write(f"{r[1]}\t{r[1]}\t0\t0\t0\t-9\n")
ids = [r[1] for r in fam0]
n = len(ids)

# test genotypes: the same 800 IDs, hard calls
famt, bimt, G = read_bed(os.path.join(SIM, "testg"))      # G: m x n
assert [r[1] for r in famt] == ids
m = G.shape[0]

# phenotypes: the simulated trait, plus effects of three test variants and a covariate
pheno = {}
for l in open(os.path.join(SIM, "base.pheno.tsv")).read().splitlines()[1:]:
    t = l.split("\t"); pheno[t[1]] = float(t[2])
y = np.array([pheno[i] for i in ids])
x1 = rng.standard_normal(n); x2 = (rng.random(n) < 0.5).astype(int)
freq = np.array([(g[g >= 0].mean() / 2) if (g >= 0).any() else 0 for g in G])
common = np.flatnonzero((freq > 0.05) & (freq < 0.95))
for j, b in zip(rng.choice(common, 3, replace=False), (0.35, 0.25, -0.3)):
    gj = np.where(G[j] >= 0, G[j], 0).astype(float)
    y = y + b * (gj - gj.mean()) / (gj.std() + 1e-12)
yq = y + 0.5 * x1
yb = (yq > np.quantile(yq, 0.75)).astype(int)
na = set(rng.choice(n, 40, replace=False).tolist())
with open(P("pheno.txt"), "w") as f:
    f.write("IID\tyq\tyb\tx1\tx2\n")
    for i in range(n):
        if i in na: f.write(f"{ids[i]}\tNA\tNA\t{x1[i]:.6f}\t{x2[i]}\n")
        else: f.write(f"{ids[i]}\t{yq[i]:.8f}\t{yb[i]}\t{x1[i]:.6f}\t{x2[i]}\n")
model_ids = [ids[i] for i in range(n) if i not in na]

# ---------------------------------------------------------------- the variant table ------
# 500 variants: chr1 0-249, chr2 250-399, chr3 400-499; alleles, IDs, positions of our own
chrom = np.array(["1"] * 250 + ["2"] * 150 + ["3"] * 100)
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
    if u < 0.04: r = r + "".join(rng.choice(BASES, rng.integers(1, 6)))           # deletion
    elif u < 0.08: s = s + "".join(rng.choice(BASES, rng.integers(1, 6)))         # insertion
    ref.append(r); alt.append(s)
    vid.append("." if rng.random() < 0.1 else f"rs{100000 + 7 * j}")
r2 = np.round(rng.uniform(0.3, 1.0, m), 3)
# the extra samples (in the files, not in the null model) and the order of samples in the files
extra = ["extra1", "extra2", "extra3"]
Gx = np.stack([rng.binomial(2, max(min(freq[j], 1), 0), 3) for j in range(m)])
Gall = np.concatenate([G, Gx.astype(np.int8)], axis=1)
all_ids = ids + extra
order = rng.permutation(len(all_ids))
file_ids = [all_ids[i] for i in order]
Gf = Gall[:, order]                                       # m x N, alt count = count of .bim allele 1, -1 missing
N = len(file_ids)

def perturb(g):
    """Dosage of the ALT allele from a hard call, 3 decimals; NaN where missing."""
    d = g.astype(float)
    u = rng.random(g.shape)
    e = rng.random(g.shape)
    d = np.where((g == 0) & (u < 0.12), e * 0.4, d)
    d = np.where((g == 1) & (u < 0.35), 1 + (e - 0.5) * 0.6, d)
    d = np.where((g == 2) & (u < 0.12), 2 - e * 0.35, d)
    d = np.round(d, 3)
    return np.where(g < 0, np.nan, d)

DS = np.stack([perturb(Gf[j]) for j in range(m)])

def gt_txt(g):
    return {0: "0/0", 1: "0/1", 2: "1/1", -1: "./."}[int(g)]

def ds_txt(d):
    return "." if np.isnan(d) else f"{d:.3f}".rstrip("0").rstrip(".") if d != 0 else "0"

CONTIG = {"1": 260000000, "2": 245000000, "3": 200000000, "10": 135000000, "chr1": 260000000, "01": 260000000}

def vcf_header(samples, contigs, fmt=("GT", "DS", "HDS"), info=True):
    h = ["##fileformat=VCFv4.2"]
    h += [f"##contig=<ID={c},length={CONTIG[c]}>" for c in contigs]
    if info: h.append('##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation r2">')
    if "GT" in fmt: h.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    if "DS" in fmt: h.append('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Alternate allele dosage">')
    if "HDS" in fmt: h.append('##FORMAT=<ID=HDS,Number=2,Type=Float,Description="Haplotype alternate allele dosage">')
    h.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))
    return "\n".join(h) + "\n"

def write_vcf(path, rows, samples, contigs, fmt=("GT", "DS")):
    """rows: (chrom, pos, id, ref, alt, info, format, [sample strings])"""
    with open(path, "w") as f:
        f.write(vcf_header(samples, contigs, fmt))
        for r in rows:
            f.write("\t".join([r[0], str(r[1]), r[2], r[3], r[4], ".", "PASS", r[5], r[6]] + r[7]) + "\n")

def main_rows(js, chrname=None, fields="GT:DS", samples_idx=None):
    rows = []
    sidx = range(N) if samples_idx is None else samples_idx
    for j in js:
        c = chrom[j] if chrname is None else chrname
        if fields == "GT:DS": s = [f"{gt_txt(Gf[j, i])}:{ds_txt(DS[j, i])}" for i in sidx]
        elif fields == "GT": s = [gt_txt(Gf[j, i]) for i in sidx]
        elif fields == "GT:HDS":
            s = []
            for i in sidx:
                d = DS[j, i]
                if np.isnan(d): s.append("./.:.,.")
                else:
                    a1 = min(d, 1.0); a2 = round(d - a1, 3)
                    s.append(f"{gt_txt(Gf[j, i])}:{ds_txt(a1)},{ds_txt(a2)}")
        rows.append((c, int(pos[j]), vid[j], ref[j], alt[j], f"R2={r2[j]}", fields, s))
    return rows

allj = list(range(m))
c1 = [j for j in allj if chrom[j] == "1"]
write_vcf(P("v1.vcf"), main_rows(allj), file_ids, ["1", "2", "3"])
write_vcf(P("v_gtonly.vcf"), main_rows(c1, fields="GT"), file_ids, ["1"], fmt=("GT",))
write_vcf(P("v_hds.vcf"), main_rows(c1, fields="GT:HDS"), file_ids, ["1"], fmt=("GT", "HDS"))
write_vcf(P("v_chr.vcf"), main_rows(c1, chrname="chr1"), file_ids, ["chr1"])
drop_one = file_ids.index(model_ids[17])
keep = [i for i in range(N) if i != drop_one]
write_vcf(P("v_drop.vcf"), main_rows(c1, samples_idx=keep), [file_ids[i] for i in keep], ["1"])
# a record whose ALT is '.', in the middle of normal ones
rows = main_rows(c1[:20])
r = list(rows[10]); r[4] = "."; r[7] = [s.split(":")[0].replace("1", "0") + ":0" for s in r[7]]; rows[10] = tuple(r)
write_vcf(P("v_altdot.vcf"), rows, file_ids, ["1"])

# odd records, chromosome 1
def rare_g(k):
    g = np.zeros(N, dtype=int); g[rng.choice(N, k, replace=False)] = 1; return g
odd = []
def add(posn, idn, r, a, samples, info="R2=0.9", fmt="GT:DS"):
    odd.append(("1", posn, idn, r, a, info, fmt, samples))
def simple(g, miss=None):
    out = []
    for i in range(N):
        if miss is not None and miss[i]: out.append("./.:."); continue
        out.append(f"{gt_txt(g[i])}:{g[i]}")
    return out
gc = np.where(Gf[c1[5]] < 0, 0, Gf[c1[5]])
add(1000, "o_norm", "A", "G", simple(gc))
# multi-allelic G,T
mg = []
for i in range(N):
    u = rng.random()
    a1, a2 = (0, 0) if u < 0.55 else (0, 1) if u < 0.75 else (0, 2) if u < 0.88 else (1, 2) if u < 0.93 else (1, 1) if u < 0.97 else (2, 2)
    mg.append(f"{a1}/{a2}:{(a1 == 1) + (a2 == 1)},{(a1 == 2) + (a2 == 2)}")
add(2000, "o_multi", "A", "G,T", mg)
add(3000, ".", "C", "T", simple(np.where(Gf[c1[6]] < 0, 0, Gf[c1[6]])))
add(4000, "o_splitG", "A", "G", simple(np.where(Gf[c1[7]] < 0, 0, Gf[c1[7]])))
add(4000, "o_splitT", "A", "T", simple(np.where(Gf[c1[8]] < 0, 0, Gf[c1[8]])))
hm = []
g = np.where(Gf[c1[9]] < 0, 0, Gf[c1[9]])
for i in range(N):
    hm.append("0/.:." if rng.random() < 0.05 else f"{gt_txt(g[i])}:{g[i]}")
add(5000, "o_halfmiss", "G", "A", hm)
hp = []
g = np.where(Gf[c1[11]] < 0, 0, Gf[c1[11]])
for i in range(N):
    hp.append(f"{min(g[i], 1)}:{g[i]}" if i % 80 == 3 else f"{gt_txt(g[i])}:{g[i]}")
add(6000, "o_haploid", "T", "C", hp)
add(7000, "o_del", "ACGTACGTAC", "A", simple(np.where(Gf[c1[12]] < 0, 0, Gf[c1[12]])))
add(8000, "o_allmiss", "C", "G", ["./.:."] * N)
add(9000, "o_mono", "G", "C", simple(np.zeros(N, dtype=int)))
add(10000, "o_allalt", "T", "G", simple(np.full(N, 2)))
add(11000, "o_symb", "A", "<DEL>", simple(rare_g(30)))
sc = []
for i in range(N):
    u = rng.random()
    sc.append("0/0:1e-3" if u < 0.3 else "0/1:9.5E-1" if u < 0.5 else "0/0:0")
add(12000, "o_sci", "C", "A", sc)
add(13000, "o_star", "G", "*", simple(rare_g(12)))
ph = []
g = np.where(Gf[c1[13]] < 0, 0, Gf[c1[13]])
for i in range(N):
    ph.append({0: "0|0", 1: "1|0" if i % 2 else "0|1", 2: "1|1"}[int(g[i])] + f":{g[i]}")
add(14000, "o_phased", "A", "C", ph)
add(15000, "o_lower", "a", "g", simple(np.where(Gf[c1[14]] < 0, 0, Gf[c1[14]])))
for k, pp in zip((1, 2, 3, 4, 5, 7), (16000, 17000, 18000, 19000, 20000, 21000)):
    add(pp, f"o_rare{k}", "C", "T", simple(rare_g(k)))
add(250000100, "o_far1", "A", "G", simple(np.where(Gf[c1[15]] < 0, 0, Gf[c1[15]])))
add(250000200, "o_far2", "C", "G", simple(np.where(Gf[c1[16]] < 0, 0, Gf[c1[16]])))
write_vcf(P("v_odd.vcf"), odd, file_ids, ["1"])

# multi-allelic set for PLINK 2: GT only, and GT only for multi-allelic + GT:DS for the others
multi = []
for k in range(30):
    pp = 5000 + 1000 * k
    if k % 3 == 0:
        mg = []
        for i in range(N):
            u = rng.random()
            a1, a2 = (0, 0) if u < 0.6 else (0, 1) if u < 0.78 else (0, 2) if u < 0.9 else (1, 2) if u < 0.95 else (2, 2)
            mg.append((a1, a2))
        multi.append((pp, f"m{k}", "A", "G,T", mg))
    else:
        j = c1[20 + k]
        multi.append((pp, f"m{k}", ref[j], alt[j], [(0, 0) if Gf[j, i] <= 0 else (0, 1) if Gf[j, i] == 1 else (1, 1) for i in range(N)]))
    if k == 4:   # a split pair at one position
        j = c1[60]
        multi.append((pp, f"m{k}b", ref[c1[20 + k]], "TTT", [(0, 1) if Gf[j, i] == 1 else (0, 0) for i in range(N)]))
rows_gt, rows_mix = [], []
for pp, idn, r, a, gg in multi:
    s = [f"{x}/{y}" for x, y in gg]
    rows_gt.append(("1", pp, idn, r, a, "R2=1", "GT", s))
    if "," in a: rows_mix.append(("1", pp, idn, r, a, "R2=1", "GT", s))
    else: rows_mix.append(("1", pp, idn, r, a, "R2=1", "GT:DS", [f"{x}/{y}:{(x > 0) + (y > 0)}" for x, y in gg]))
write_vcf(P("v_multi.vcf"), rows_gt, file_ids, ["1"], fmt=("GT",))
write_vcf(P("v_multids.vcf"), rows_mix, file_ids, ["1"])
write_vcf(P("v_multiph.vcf"), [r[:7] + ([x.replace("/", "|") for x in r[7]],) for r in rows_gt], file_ids, ["1"], fmt=("GT",))

# unsorted, two chromosomes 2 and 10, ties at one position (PLINK 2 from text, and a BGEN)
uns = []
take = [j for j in allj if chrom[j] == "2"][:40]
for k, j in enumerate(take):
    c = "10" if k % 3 == 0 else "2"
    pp = int(rng.integers(1000, 900000))
    uns.append([c, pp, vid[j] if vid[j] != "." else f"u{k}", ref[j], alt[j], j])
uns[7][1] = uns[8][1] = 555555; uns[7][0] = uns[8][0] = "2"
uns[7][2], uns[7][3], uns[7][4] = "rsz9", "T", "G"
uns[8][2], uns[8][3], uns[8][4] = "rsa1", "A", "C"
rng.shuffle(uns)
uns = [u for u in uns if u[0] == "10"] + [u for u in uns if u[0] == "2"]   # chromosome blocks (plink2 refuses split ones): 10 first, positions unsorted
iz =[k for k, u in enumerate(uns) if u[2] == "rsz9"][0]; ia = [k for k, u in enumerate(uns) if u[2] == "rsa1"][0]
if ia < iz: uns[ia], uns[iz] = uns[iz], uns[ia]      # in the file: T>G (rsz9) before A>C (rsa1) at the same position
with open(P("v_uns.vcf"), "w") as f:
    f.write(vcf_header(file_ids, ["2", "10"], ("GT", "DS")))
    for c, pp, idn, r, a, j in uns:
        f.write("\t".join([c, str(pp), idn, r, a, ".", "PASS", f"R2={r2[j]}", "GT:DS"] +
                          [f"{gt_txt(Gf[j, i])}:{ds_txt(DS[j, i])}" for i in range(N)]) + "\n")

# ---------------------------------------------------------------- PLINK 1 for plink2 ------
# hard.bed = the simulated test genotypes (800 people, fam order), with our variant table
os.system(f"cp {SIM}/testg.bed {P('hard.bed')}")
with open(P("hard.bim"), "w") as f:
    for j in allj:   # allele 1 of the .bim (the counted one in the .bed) = ALT
        f.write(f"{chrom[j]}\t{vid[j]}\t0\t{pos[j]}\t{alt[j]}\t{ref[j]}\n")
with open(P("hard.fam"), "w") as f:
    for i in ids: f.write(f"0\t{i}\t0\t0\t0\t-9\n")
with open(P("fid.fam"), "w") as f:
    for r in famt: f.write(f"{r[0]}\t{r[1]}\t0\t0\t0\t-9\n")

# ---------------------------------------------------------------- BGEN writer -------------
def q(p, B):
    return int(round(p * ((1 << B) - 1)))

def probdata(ds_row, K=2, phased=False, B=8, ploidy1=(), multi=None):
    """Uncompressed probability data of layout 2 for one variant."""
    Nn = len(ds_row)
    pl = []
    for i in range(Nn):
        p = 1 if i in ploidy1 else 2
        miss = (multi is None and np.isnan(ds_row[i]))
        pl.append(p | (0x80 if miss else 0))
    out = struct.pack("<IHBB", Nn, K, min(x & 0x7f for x in pl), max(x & 0x7f for x in pl)) + bytes(pl)
    out += struct.pack("<BB", 1 if phased else 0, B)
    bits = []
    mx = (1 << B) - 1
    for i in range(Nn):
        if multi is not None:   # K = 3, diploid unphased: genotypes 00,01,11,02,12,22
            a1, a2 = multi[i]
            order = [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)]
            idx = order.index((min(a1, a2), max(a1, a2)))
            v = [mx if t == idx else 0 for t in range(5)]
            bits += v; continue
        d = ds_row[i]
        if np.isnan(d):
            n_val = (1 if i in ploidy1 else (2 if phased else 2))
            bits += [0] * n_val; continue
        if i in ploidy1:
            bits.append(q(1 - min(d, 1), B)); continue
        if phased:
            h1 = min(d, 1.0); h2 = d - h1
            bits += [q(1 - h1, B), q(1 - h2, B)]; continue
        if d <= 1: p0, p1 = 1 - d, d
        else: p0, p1 = 0.0, 2 - d
        v0 = q(p0, B); v1 = min(q(p1, B), mx - v0)
        bits += [v0, v1]
    if B == 8: out += bytes(bits)
    elif B == 16: out += struct.pack("<%dH" % len(bits), *bits)
    else: raise ValueError(B)
    return out

def write_bgen(path, samples, variants, compression=1, layout=2, with_ids=True):
    """variants: dicts with varid, rsid, chrom, pos, alleles, data (uncompressed probability data)."""
    import zstandard
    f = open(path, "wb")
    Nn = len(samples)
    sblock = b""
    if with_ids:
        body = b"".join(struct.pack("<H", len(s)) + s.encode() for s in samples)
        sblock = struct.pack("<II", 8 + len(body), Nn) + body
    LH = 20
    flags = compression | (layout << 2) | ((1 << 31) if with_ids else 0)
    f.write(struct.pack("<I", LH + len(sblock)))
    f.write(struct.pack("<III", LH, len(variants), Nn) + b"bgen" + struct.pack("<I", flags))
    f.write(sblock)
    for v in variants:
        h = b""
        for s in (v["varid"], v["rsid"], v["chrom"]):
            h += struct.pack("<H", len(s)) + s.encode()
        h += struct.pack("<IH", v["pos"], len(v["alleles"]))
        for a in v["alleles"]:
            h += struct.pack("<I", len(a)) + a.encode()
        d = v["data"]
        if compression == 0: h += struct.pack("<I", len(d)) + d
        else:
            c = zlib.compress(d) if compression == 1 else zstandard.ZstdCompressor(level=3).compress(d)
            h += struct.pack("<II", len(c) + 4, len(d)) + c
        f.write(h)
    f.close()

def bgen_var(j, chromname=None, data=None, rsid=None):
    return {"varid": f"{chrom[j]}_{pos[j]}", "rsid": (vid[j] if rsid is None else rsid),
            "chrom": chrom[j] if chromname is None else chromname, "pos": int(pos[j]),
            "alleles": [ref[j], alt[j]], "data": probdata(DS[j]) if data is None else data}

b1 = [bgen_var(j) for j in allj]
write_bgen(P("b1.bgen"), file_ids, b1)
write_bgen(P("b_zstd.bgen"), file_ids, b1, compression=2)
write_bgen(P("b_noids.bgen"), file_ids, b1, with_ids=False)
write_bgen(P("b_chr01.bgen"), file_ids, [bgen_var(j, chromname="01") for j in c1])
write_bgen(P("b_drop.bgen"), [file_ids[i] for i in keep], [bgen_var(j, data=probdata(DS[j][keep])) for j in c1])
sub = c1[:40]
write_bgen(P("b_phased.bgen"), file_ids, [bgen_var(j, data=probdata(DS[j], phased=True)) for j in sub])
write_bgen(P("b_bits16.bgen"), file_ids, [bgen_var(j, data=probdata(DS[j], B=16)) for j in sub])
write_bgen(P("b_nocomp.bgen"), file_ids, [bgen_var(j) for j in sub], compression=0)
write_bgen(P("b_nocomp_twin.bgen"), file_ids, [bgen_var(j) for j in sub], compression=1)   # its index stands in for one of b_nocomp
pv = []
for k, j in enumerate(sub):
    if k == 10: pv.append(bgen_var(j, data=probdata(DS[j], ploidy1=(5,))))
    else: pv.append(bgen_var(j))
write_bgen(P("b_ploidy.bgen"), file_ids, pv)
mv = []
for k, j in enumerate(sub):
    if k == 29:
        mm = [(0, 0) if rng.random() < 0.7 else (0, 2) for _ in range(N)]
        v = bgen_var(j, data=probdata(DS[j], K=3, multi=mm)); v["alleles"] = [ref[j], alt[j], "TT"]
        mv.append(v)
    else: mv.append(bgen_var(j))
write_bgen(P("b_multi.bgen"), file_ids, mv)
bu = []
for c, pp, idn, r, a, j in uns:
    bu.append({"varid": f"{c}_{pp}", "rsid": idn, "chrom": c, "pos": pp, "alleles": [r, a], "data": probdata(DS[j])})
write_bgen(P("b_uns.bgen"), file_ids, bu)

# sample files
with open(P("s1col.txt"), "w") as f: f.write("\n".join(file_ids) + "\n")
with open(P("s4col.sample"), "w") as f:
    f.write("ID_1 ID_2 missing sex\n0 0 0 D\n")
    for k, s in enumerate(file_ids): f.write(f"fam{k + 1} {s} 0 1\n")
with open(P("s4col_wrong.sample"), "w") as f:
    f.write("ID_1 ID_2 missing sex\n0 0 0 D\n")
    for k, s in enumerate(file_ids): f.write(f"{s} smp{k + 1} 0 1\n")
with open(P("s2col.txt"), "w") as f:
    for s in file_ids: f.write(f"{s} {s}\n")
with open(P("s1col_short.txt"), "w") as f: f.write("\n".join(file_ids[:-1]) + "\n")

# ---------------------------------------------------------------- id and range lists ------
idx1 = sorted(rng.choice(c1, 15, replace=False).tolist(), key=lambda j: pos[j])
vcf_ids = ["1:5:A:C"] + [f"1:{pos[j]}:{ref[j]}:{alt[j]}" for j in idx1]
with open(P("ids_vcf.txt"), "w") as f: f.write("\n".join(vcf_ids) + "\n")
sh = vcf_ids[:]; rng.shuffle(sh)
with open(P("ids_vcf_unsorted.txt"), "w") as f: f.write("\n".join(sh) + "\n")
with open(P("ids_odd.txt"), "w") as f:
    f.write("1:2000:A:T\n1:3000:C:T\n1:4000:A:T\n1:16000:C:T\n1:18000:C:T\n1:250000100:A:G\n")
with open(P("ids_none.txt"), "w") as f: f.write("1:7:A:C\n1:9:G:T\n")
c2 = [j for j in allj if chrom[j] == "2"]
c3 = [j for j in allj if chrom[j] == "3"]
bg = [f"1:{pos[j]}:{ref[j]}:{alt[j]}" for j in idx1[:6]]
bg += [f"1:{pos[j]}:{alt[j]}:{ref[j]}" for j in idx1[6:9]]
rs2 = [j for j in c2 if vid[j] != "."][:2]
bg += [vid[j] for j in rs2]
bg += [f"2:{pos[c2[10]]}:{alt[c2[10]]}:{ref[c2[10]]}"]
bg += [f"3:{pos[c3[5]]}:{ref[c3[5]]}:{alt[c3[5]]}"]
bg += [f"1:{pos[idx1[10]]}_{ref[idx1[10]]}/{alt[idx1[10]]}"]
with open(P("ids_bgen.txt"), "w") as f: f.write("\n".join(bg) + "\n")
with open(P("ids_pgen.txt"), "w") as f: f.write("\n".join(vcf_ids[1:]) + "\n")
lo, hi = int(pos[c1[40]]), int(pos[c1[75]])
with open(P("r_c1.txt"), "w") as f: f.write(f"1\t{lo}\t{hi}\n")
with open(P("r_multi.txt"), "w") as f:
    f.write(f"2\t{int(pos[c2[20]])}\t{int(pos[c2[50]])}\n1\t{lo}\t{hi}\n")
with open(P("r_c2.txt"), "w") as f: f.write(f"2\t{int(pos[c2[0]])}\t{int(pos[c2[30]])}\n")

# ---------------------------------------------------------------- a larger file, chromosome 1 ---
# SAIGE takes --markers_per_chunk >= 1000 only: 2500 variants make chunks of 1000 possible.
# Rows of chromosome 1 reused with the samples permuted (a new permutation per copy), new positions and alleles.
NB = 2500
bpos = 1000000 + np.cumsum(rng.integers(1, 3000, NB))
bref, balt, bid, bG, bD, br2 = [], [], [], [], [], []
perms = [rng.permutation(N) for _ in range(NB // len(c1) + 1)]
for k in range(NB):
    j = c1[k % len(c1)]; pm = perms[k // len(c1)]
    a, b = rng.choice(4, 2, replace=False)
    bref.append(BASES[a]); balt.append(BASES[b]); bid.append(f"rsb{k + 1}")
    bG.append(Gf[j][pm]); bD.append(DS[j][pm]); br2.append(round(float(rng.uniform(0.3, 1.0)), 3))
with open(P("v_big.vcf"), "w") as f:
    f.write(vcf_header(file_ids, ["1"], ("GT", "DS")))
    for k in range(NB):
        f.write("\t".join(["1", str(int(bpos[k])), bid[k], bref[k], balt[k], ".", "PASS", f"R2={br2[k]}", "GT:DS"] +
                          [f"{gt_txt(bG[k][i])}:{ds_txt(bD[k][i])}" for i in range(N)]) + "\n")
bbig = [{"varid": f"1_{int(bpos[k])}", "rsid": bid[k], "chrom": "1", "pos": int(bpos[k]), "alleles": [bref[k], balt[k]],
         "data": probdata(bD[k])} for k in range(NB)]
write_bgen(P("b_big.bgen"), file_ids, bbig)
mm = [(0, 0) if rng.random() < 0.7 else (0, 2) for _ in range(N)]
bmb = list(bbig); bmb[1500] = dict(bbig[1500]); bmb[1500]["alleles"] = [bref[1500], balt[1500], "TT"]
bmb[1500]["data"] = probdata(bD[1500], K=3, multi=mm)
write_bgen(P("b_multibig.bgen"), file_ids, bmb)
sel = sorted(rng.choice(NB, 1200, replace=False).tolist())
with open(P("ids_big.txt"), "w") as f:
    f.write("\n".join(f"1:{int(bpos[k])}:{bref[k]}:{balt[k]}" for k in sel) + "\n")
with open(P("r_big.txt"), "w") as f: f.write(f"1\t{int(bpos[200])}\t{int(bpos[1700])}\n")

with open(P("README_inputs.txt"), "w") as f:
    f.write(f"samples in files: {N} (model: {len(model_ids)}); variants: {m}\n")
print("make_inputs done", N, len(model_ids), m)
