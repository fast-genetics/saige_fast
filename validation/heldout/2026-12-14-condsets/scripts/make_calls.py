#!/usr/bin/env python3
"""Held-out set for conditioning in the set tests (--condition with --groupFile) of saige_fast: the list of calls (seeded).
Writes calls.tsv:  id <TAB> category <TAB> kind <TAB> arguments
kind = compare (files and exit status of SAIGE are the expected result), refuse (the port says it refuses: non-zero exit only),
exact (the same call with --exact for the port; SAIGE is run without --exact).
Placeholders: @D@ data directory, @M@ models, @G@ groups, @O@ output directory of the call.
Reads ex.markers.tsv (derived summary of the cohort: chromosome, position, alleles, counts, which markers were edited)."""
import random, sys, csv, os

SEED = 20261214
rnd = random.Random(SEED)
HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(f"{HERE}/ex.markers.tsv"), delimiter="\t"))
calls, seen = [], set()
def add(cid, cat, args, kind="compare"):
    assert cid not in seen, cid
    seen.add(cid)
    calls.append((cid, cat, kind, " ".join(a for a in args.split() if a)))

M = "@M@"
SPG = "@M@/sp_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.mtx"
SPARSE = f"--sparseGRMFile={SPG} --sparseGRMSampleIDFile={SPG}.sampleIDs.txt"
OUTP = "--SAIGEOutputFile=@O@/res.txt"
CHR = {1: "chr1", 2: "2", 3: "3"}
MODELS = {   # model -> (LOCO, sparse files, ratio file)
    "b3_off0": (0, 0, 1), "b3_fit0": (0, 0, 1), "b10_off0": (0, 0, 1), "b15_off0": (0, 0, 1), "b3_nocov0": (0, 0, 1),
    "b3_nooff0": (0, 0, 1), "b3_catsp": (0, 1, 1), "b3_sp": (0, 1, 0), "q_fit0": (0, 0, 1),
    "b3_off1": (1, 0, 1), "b3_fit1": (1, 0, 1), "b10_fit1": (1, 0, 1), "q_fit1": (1, 0, 1), "b3_nooff1": (1, 0, 1),
}
def mopts(name, chrom=None, fast=False):
    loco, sp, ratio = MODELS[name]
    s = f"--GMMATmodelFile={M}/{name}/{name}.rda"
    if ratio: s += f" --varianceRatioFile={M}/{name}/{name}.varianceRatio.txt"
    s += (" --LOCO=TRUE" + (f" --chrom={chrom}" if chrom else "")) if loco else " --LOCO=FALSE"
    if sp: s += " " + SPARSE
    if fast: s += " --is_fastTest=TRUE"
    return s
FIRTH = "--is_Firth_beta=TRUE"

# ------------------------------------------------------------ markers
def row(c, loc):
    return next(r for r in rows if r["chr"] == str(c) and (int(r["idx"]) - (c - 1) * 600) == loc)
def mid(r, fmt):
    c = int(r["chr"])
    if fmt == "plink": return r["bim_id"]
    return f"{'chr' if (c == 1 and fmt in ('vcf',)) else ''}{r['chr']}:{r['pos']}:{r['ref']}:{r['alt']}"
def ids(rs, fmt): return ",".join(mid(r, fmt) for r in rs)
cz = {c: [r for r in rows if r["chr"] == str(c) and r["causal"] == "1"] for c in (1, 2, 3)}
byloc = lambda c, loc: row(c, loc)
# special markers of chromosome c (see ex.markers.tsv): locs 3..27 are the hand-made ones
def sp(c):
    return dict(common=sorted([r for r in rows if r["chr"] == str(c)], key=lambda r: -float(r["mac"]))[0],
                common2=sorted([r for r in rows if r["chr"] == str(c)], key=lambda r: -float(r["mac"]))[1],
                causal0=cz[c][0], causal1=cz[c][1], ld=row(c, 25), ldsrc=cz[c][2], causal3=cz[c][3],
                sep=row(c, 3), sep9=row(c, 4), quasi=row(c, 5), ctrlonly=row(c, 6), miss15=row(c, 7), miss3=row(c, 8),
                mono0=row(c, 9), mono2=row(c, 10), single=row(c, 11), hom=row(c, 12), all3=row(c, 18), all10=row(c, 19), frac=row(c, 22))
S1, S2, S3 = sp(1), sp(2), sp(3)
# the exact duplicate of causal[2] is loc 25 (copy without missing values): check by counts
assert S1["ld"]["ac_A1"] == S1["ldsrc"]["ac_A1"], (S1["ld"], S1["ldsrc"])
rare_pool = [r for r in rows if r["chr"] == "1" and int(r["idx"]) >= 40 and 2 <= float(r["mac"]) <= 400]
fillers = rnd.sample(rare_pool, 40)

# ------------------------------------------------------------ genotype arguments
def geno(fmt, c=None):
    if fmt == "plink":
        t = f"ex{c}" if c else "ex"
        return f"--bedFile=@D@/{t}.bed --bimFile=@D@/{t}.bim --famFile=@D@/{t}.fam"
    if fmt == "pgen":
        return "--pgenPrefix=@D@/ex --AlleleOrder=ref-first" + (f" --chrom={c}" if c else "")
    if fmt == "bgen":
        return "--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=ref-first" + (f" --chrom={c}" if c else "")
    if fmt == "vcf":
        c = c or 1
        return f"--vcfFile=@D@/ex_c{c}.vcf.gz --vcfFileIndex=@D@/ex_c{c}.vcf.gz.csi --vcfField=DS --chrom={CHR[c]}"
    raise ValueError(fmt)


STYLE = {"plink": "bim", "pgen": "plain", "bgen": "bgen", "vcf": "chr"}
def setcall(cid, cat, name, cond, r, grp="c1.small", fmt="plink", c=None, extra="", firth=None, fast=False, kind="compare", wcond=None):
    loco = MODELS[name][0]
    cc = c if (loco or fmt == "vcf") else None
    g = geno(fmt, cc)
    style = STYLE[fmt] if not (fmt == "vcf" and cc == 2) else "plain"
    chrom = None if fmt == "vcf" else (cc if loco else None)
    fa = f"{FIRTH} {firth}" if firth is not None else ""
    wc = f"--weights_for_condition={wcond}" if wcond else ""
    cs = f"--condition={cond}" if cond is not None else ""
    add(cid, cat, f"{g} --groupFile=@G@/{style}.{grp}.txt {mopts(name, chrom, fast)} {cs} {wc} {fa} --r.corr={r} {extra} {OUTP}".replace("  ", " "), kind)
RN = {1: "burden", 0: "skato"}

# ---------------------------------------------------------------- A: number of conditioning markers
base = [S1["common"], S1["causal0"], S1["ldsrc"], S1["sep"], S1["miss15"], S1["causal1"], S1["all3"], S1["common2"], S1["quasi"], S1["frac"]] + fillers[:15]
for n in (1, 2, 3, 5, 10, 25):
    for r in (1, 0):
        setcall(f"A_n{n}_b3_off0_{RN[r]}", "number", "b3_off0", ids(base[:n], "plink"), r)
for n in (1, 3, 10):
    for r in (1, 0):
        setcall(f"A_n{n}_q_fit0_{RN[r]}", "number", "q_fit0", ids(base[:n], "plink"), r)
setcall("R_n26_skato", "refuse", "b3_off0", ids(base[:25] + [fillers[16]], "plink"), 0, kind="refuse")

# ---------------------------------------------------------------- B: kinds of conditioning markers
kinds = [("ingene_causal", S1["causal0"]), ("ingene_sep", S1["sep"]), ("outside_common", S1["common"]), ("outside_rare", fillers[0]),
         ("ldpartner", S1["ldsrc"]), ("ldcopy", S1["ld"]), ("mono0", S1["mono0"]),
         ("chr2", S2["causal0"])]
for k, m in kinds:
    for r in (1, 0):
        setcall(f"B_{k}_b3_off0_{RN[r]}", "kind", "b3_off0", mid(m, "plink"), r)
for k in ("ingene_causal", "outside_common", "ldpartner", "chr2"):
    m = dict(kinds)[k]
    setcall(f"B_{k}_q_fit0_skato", "kind", "q_fit0", mid(m, "plink"), 0)
setcall("B_absent_b3_off0_skato", "kind", "b3_off0", "1:900011:A:C", 0)
setcall("B_absent_among_b3_off0_burden", "kind", "b3_off0", f"{mid(S1['common'], 'plink')},1:900011:A:C", 1)
setcall("B_dup_same_b3_off0_skato", "kind", "b3_off0", f"{mid(S1['causal0'], 'plink')},{mid(S1['causal0'], 'plink')}", 0)
setcall("B_ldpair_both_b3_off0_skato", "kind", "b3_off0", f"{mid(S1['ldsrc'], 'plink')},{mid(S1['ld'], 'plink')}", 0)
setcall("B_threechr_b3_off0_burden", "kind", "b3_off0", ids([S1["causal0"], S2["causal0"], S3["causal0"]], "plink"), 1)

# ---------------------------------------------------------------- C: models
C3 = [S1["common"], S1["causal0"], S1["sep"]]
for name in ("b3_off0", "b15_off0", "b3_nocov0", "b3_nooff0", "q_fit0", "b3_sp", "b3_catsp"):
    for r in (1, 0):
        setcall(f"C_{name}_{RN[r]}", "model", name, ids(C3, "plink"), r)
for name in ("b3_sp", "b3_catsp"):
    for r in (1, 0):
        setcall(f"C_fast_{name}_{RN[r]}", "model", name, ids(C3, "plink"), r, fast=True)
for name in ("b3_off0", "b15_off0", "b3_nooff0"):
    for r in (1, 0):
        setcall(f"C_firth_{name}_{RN[r]}", "firth", name, ids(C3, "plink"), r, firth="--pCutoffforFirth=1")
for name in ("b3_off1", "q_fit1"):
    for r in (1, 0):
        setcall(f"C_loco_{name}_{RN[r]}", "model", name, ids([S2["causal0"], S2["common"], S2["sep"]], "plink"), r, grp="c2.small", c=2)

# ---------------------------------------------------------------- D: weights of the group file and of the conditioning, ultra-rare collapsing
for name in ("b3_off0", "q_fit0"):
    for r in (1, 0):
        setcall(f"D_gw_{name}_{RN[r]}", "weights", name, ids(C3, "plink"), r, grp="c1.small.w")
for name in ("b3_off0", "q_fit0"):
    for g in ("c1.small", "c1.small.w"):
        for r in (1, 0):
            setcall(f"D_wcond_{name}_{g.replace('.', '_')}_{RN[r]}", "weights", name, ids(C3, "plink"), r, grp=g, wcond="1,2,3")
setcall("D_gw_full_b3_off0_skato", "weights", "b3_off0", ids(C3, "plink"), 0, grp="c1.w")
setcall("D_gw_full_q_fit0_skato", "weights", "q_fit0", ids(C3, "plink"), 0, grp="c1.w")
setcall("D_full_q_fit0_skato", "weights", "q_fit0", ids(C3, "plink"), 0, grp="c1")
for cut in (0, 30):
    for name, g in (("q_fit0", "c1.small.w"), ("b3_off0", "c1.small.w"), ("q_fit0", "c1.small")):
        setcall(f"D_ultra{cut}_{name}_{g.replace('.', '_')}_skato", "ultra", name, ids(C3, "plink"), 0, grp=g, extra=f"--MACCutoff_to_CollapseUltraRare={cut}")
setcall("D_noweight_q_fit0_skato", "weights", "q_fit0", ids(C3, "plink"), 0, grp="c1.small.w", extra="--is_no_weight_in_groupTest=TRUE")
setcall("D_beta_q_fit0_skato", "weights", "q_fit0", ids(C3, "plink"), 0, extra="--weights.beta=1,25")

# ---------------------------------------------------------------- E: genes of one, two, three markers (no collapsing), one pseudo-marker
for name in ("q_fit0", "b3_off0"):
    for g in ("c1.one", "c1.one.w"):
        for r in (1, 0):
            for n in (1, 3):
                if name == "b3_off0" and (n == 3 or g.endswith(".w")): continue
                setcall(f"E_{name}_{g.replace('.', '_')}_n{n}_{RN[r]}", "oneMarker", name, ids(base[:n], "plink"), r, grp=g)
setcall("E_q_fit0_one_ldcond_skato", "oneMarker", "q_fit0", ids([S1["causal0"]], "plink"), 0, grp="c1.one")
setcall("E_q_fit0_one_maxmaf_skato", "oneMarker", "q_fit0", ids(C3, "plink"), 0, grp="c1.small", extra="--maxMAF_in_groupTest=0.0003")
setcall("E_q_fit0_one_maxmac_skato", "oneMarker", "q_fit0", ids(C3, "plink"), 0, grp="c1.small", extra="--maxMAC_in_groupTest=5")
setcall("E_q_fit1_one_loco_skato", "oneMarker", "q_fit1", ids([S1["common"]], "plink"), 0, grp="c1.one", c=1)

# ---------------------------------------------------------------- F: formats
for fmt in ("pgen", "vcf", "bgen"):
    for nm in ("b3_off0", "q_fit0"):
        for r in (1, 0):
            if fmt == "bgen" and (nm == "q_fit0" or r == 1): continue
            setcall(f"F_{fmt}_{nm}_{RN[r]}", "format", nm, ids(C3, fmt), r, fmt=fmt)
setcall("F_vcf_outoforder_b3_off0_skato", "format", "b3_off0", ids([S1["sep"], S1["causal0"], S1["common"]], "vcf"), 0, fmt="vcf")
setcall("F_vcf_w_q_fit0_skato", "format", "q_fit0", ids(C3, "vcf"), 0, grp="c1.small.w", fmt="vcf")
setcall("F_pgen_w_q_fit0_skato", "format", "q_fit0", ids(C3, "pgen"), 0, grp="c1.small.w", fmt="pgen")

# ---------------------------------------------------------------- G: options
OPT = [("maxmaf", "b3_off0", 0, "--maxMAF_in_groupTest=0.0005,0.005,0.02"), ("maxmaf_b", "b3_off0", 1, "--maxMAF_in_groupTest=0.001,0.01"),
       ("anno1", "b3_off0", 1, "--annotation_in_groupTest=lof,lof:missense"), ("anno2", "q_fit0", 0, "--annotation_in_groupTest=missense,lof:missense:synonymous"),
       ("nosingle", "b3_off0", 1, "--is_single_in_groupTest=FALSE"), ("markerlist", "b3_off0", 0, "--is_output_markerList_in_groupTest=TRUE"),
       ("mpc3", "q_fit0", 0, "--markers_per_chunk_in_groupTest=3"),
       ("er0", "b3_off0", 1, "--max_MAC_for_ER=0"), ("er12", "b3_off0", 0, "--max_MAC_for_ER=12"), ("spa1", "b3_off0", 0, "--SPAcutoff=1"),
       ("moredetails", "b3_off0", 0, "--is_output_moreDetails=TRUE"),
       ("noadjcov", "b3_off0", 0, "--is_noadjCov=TRUE")]
for tag, nm, r, extra in OPT:
    setcall(f"G_{tag}_{nm}_{RN[r]}", "option", nm, ids(C3, "plink"), r, extra=extra)

# ---------------------------------------------------------------- R: refusals
add("R_condition_vcffilters", "refuse", f"{geno('vcf')} --groupFile=@G@/chr.c1.small.txt {mopts('b3_off0')} --condition={ids(C3[:1], 'vcf')} --vcfFilters=PASS --r.corr=0 {OUTP}", "refuse")
add("R_condition_subsample", "refuse", f"{geno('plink')} --groupFile=@G@/bim.c1.small.txt {mopts('b3_off0')} --condition={ids(C3, 'plink')} --subSampleFile=@D@/ex.fam --r.corr=0 {OUTP}", "refuse")

# ---------------------------------------------------------------- H: --exact (same call plus --exact; SAIGE is run without it)
EX = ["A_n3_b3_off0_burden", "A_n3_b3_off0_skato", "C_b3_nocov0_burden", "D_gw_b3_off0_skato", "C_firth_b3_off0_burden",
      "A_n1_q_fit0_skato", "A_n3_q_fit0_burden", "A_n10_q_fit0_skato", "D_gw_q_fit0_skato", "D_gw_full_q_fit0_skato", "D_ultra0_q_fit0_c1_small_w_skato",
      "E_q_fit0_c1_one_n1_skato", "E_q_fit0_c1_one_w_n3_skato", "E_q_fit0_one_maxmaf_skato", "G_mpc3_q_fit0_skato", "F_pgen_w_q_fit0_skato"]
d = {c[0]: c for c in calls}
for cid in EX:
    c = d[cid]
    add("H_exact_" + cid, "exact", c[3] + " --exact", "exact")

with open(sys.argv[1] if len(sys.argv) > 1 else "calls.tsv", "w") as f:
    for c in calls: f.write("\t".join(c) + "\n")
from collections import Counter
print(len(calls), "calls", dict(Counter(c[2] for c in calls)))
