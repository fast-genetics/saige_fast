#!/usr/bin/env python3
"""Held-out set for conditioning in the single-variant tests (--condition) of saige_fast: the list of calls (seeded).
Writes calls.tsv:  id <TAB> category <TAB> kind <TAB> arguments
kind = compare (files and exit status of SAIGE are the expected result), refuse (the port says it refuses: non-zero exit only),
exact (the same call with --exact for the port; SAIGE is run without --exact).
Placeholders: @D@ data directory, @M@ models, @G@ groups, @O@ output directory of the call.
Reads ex.markers.tsv (derived summary of the cohort: chromosome, position, alleles, counts, which markers were edited)."""
import random, sys, csv, os

SEED = 20261213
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

def call(cid, cat, name, cond, fmt="plink", c=None, extra="", kind="compare", firth=None, fast=False, cname="--condition"):
    loco = MODELS[name][0]
    cc = c if (loco or fmt == "vcf") else None
    g = geno(fmt, cc)
    chrom = None if fmt == "vcf" else (cc if loco else None)
    fa = f"{FIRTH} {firth}" if firth is not None else ""
    add(cid, cat, f"{g} {mopts(name, chrom, fast)} {cname}={cond} {fa} {extra} {OUTP}".replace("  ", " "), kind)

# ---------------------------------------------------------------- A: number of conditioning markers
base = [S1["common"], S1["causal0"], S1["ldsrc"], S1["sep"], S1["miss15"], S1["causal1"], S1["all3"], S1["common2"], S1["quasi"], S1["frac"]] + fillers[:15]
for n in (1, 2, 3, 5, 10, 25):
    for name in ("b3_off0", "q_fit0", "b10_off0"):
        call(f"A_n{n}_{name}", "number", name, ids(base[:n], "plink"))
call("R_n26_b3_off0", "refuse", "b3_off0", ids(base[:25] + [fillers[16]], "plink"), kind="refuse")
call("R_n26_q_fit0", "refuse", "q_fit0", ids(base[:25] + [fillers[16]], "plink"), kind="refuse")

# ---------------------------------------------------------------- B: kinds of conditioning markers (one each), PLINK
kinds = [("common", S1["common"]), ("rare7", S1["causal0"]), ("ldpartner", S1["ldsrc"]), ("ldcopy", S1["ld"]), ("sep4", S1["sep"]), ("all3cases", S1["all3"]),
         ("miss15", S1["miss15"]), ("ctrlonly", S1["ctrlonly"]), ("mono0", S1["mono0"]), ("mono2", S1["mono2"]), ("single", S1["single"]), ("hom", S1["hom"]),
         ("chr2", S2["causal0"]), ("chr3", S3["common"])]
for k, r in kinds:
    call(f"B_{k}_b3_off0", "kind", "b3_off0", mid(r, "plink"))
for k in ("common", "rare7", "ldpartner", "sep4", "mono0", "chr2"):
    r = dict(kinds)[k]
    call(f"B_{k}_b15_off0", "kind", "b15_off0", mid(r, "plink"))
    call(f"B_{k}_q_fit0", "kind", "q_fit0", mid(r, "plink"))
call("B_notinfile_b3_off0", "kind", "b3_off0", "1:900011:A:C")
call("B_notinfile_among_b3_off0", "kind", "b3_off0", f"{mid(S1['common'], 'plink')},1:900011:A:C,{mid(S1['causal0'], 'plink')}")
call("B_dup_same_b3_off0", "kind", "b3_off0", f"{mid(S1['causal0'], 'plink')},{mid(S1['causal0'], 'plink')}")
call("B_dup_among_b3_off0", "kind", "b3_off0", f"{mid(S1['causal0'], 'plink')},{mid(S1['common'], 'plink')},{mid(S1['causal0'], 'plink')}")
call("B_ldpair_both_b3_off0", "kind", "b3_off0", f"{mid(S1['ldsrc'], 'plink')},{mid(S1['ld'], 'plink')}")
call("B_reverse_order_b3_off0", "kind", "b3_off0", ids([S1["causal1"], S1["common"], S1["causal0"]], "plink"))
call("B_forward_order_b3_off0", "kind", "b3_off0", ids([S1["common"], S1["causal0"], S1["causal1"]], "plink"))
call("B_threechr_b3_off0", "kind", "b3_off0", ids([S1["causal0"], S2["causal0"], S3["causal0"]], "plink"))
add("B_chr2_file_chr1only_cond_chr2", "kind", f"{geno('plink', 1)} {mopts('b3_off1', 1)} --condition={mid(S2['causal0'], 'plink')} {OUTP}")
add("B_empty_condition", "kind", f"{geno('plink')} {mopts('b3_off0')} --condition= {OUTP}")

# ---------------------------------------------------------------- C: models, 3 conditioning markers (common, causal rare, separated)
C3 = [S1["common"], S1["causal0"], S1["sep"]]
for name in MODELS:
    c = 1 if MODELS[name][0] else None
    call(f"C_{name}", "model", name, ids(C3, "plink"), c=c)
# D: with the Firth estimate
for name in ("b3_off0", "b10_off0", "b15_off0", "b3_nooff0"):
    for cut in ("def", "1"):
        call(f"D_firth_{name}_c{cut}", "firth", name, ids(C3, "plink"), firth=("" if cut == "def" else "--pCutoffforFirth=1"))
call("D_firth_loco_b3_fit1", "firth", "b3_fit1", ids(C3, "plink"), c=1, firth="--pCutoffforFirth=0.2")

# ---------------------------------------------------------------- E: formats and lists
for fmt in ("pgen", "vcf", "bgen"):
    for n in (1, 3):
        for name in ("b3_off0", "q_fit0"):
            if fmt == "bgen" and name == "q_fit0" and n == 3: continue
            call(f"E_{fmt}_n{n}_{name}", "format", name, ids(C3[:n], fmt), fmt=fmt)
call("E_vcf_outoforder_b3_off0", "format", "b3_off0", ids([S1["sep"], S1["causal1"], S1["causal0"]], "vcf"), fmt="vcf")
call("E_vcf_outoforder_q_fit0", "format", "q_fit0", ids([S1["common"], S1["sep"]], "vcf"), fmt="vcf")
call("E_vcf_reverse5_b10_off0", "format", "b10_off0", ids([S1["all3"], S1["common"], S1["causal1"], S1["causal0"], S1["sep"]], "vcf"), fmt="vcf")
call("E_vcf_inorder5_b10_off0", "format", "b10_off0", ids(sorted([S1["all3"], S1["common"], S1["causal1"], S1["causal0"], S1["sep"]], key=lambda r: int(r["pos"])), "vcf"), fmt="vcf")
call("E_vcf_c2_b3_off0", "format", "b3_off0", ids([S2["causal0"], S2["common"]], "vcf"), c=2, fmt="vcf")
call("E_vcf_ldpair_b3_off0", "format", "b3_off0", ids(sorted([S1["ldsrc"], S1["ld"]], key=lambda r: int(r["pos"])), "vcf"), fmt="vcf")
call("E_vcf_notinfile_b3_off0", "format", "b3_off0", "chr1:900011:C:A", fmt="vcf")
call("E_vcf_ids_include", "format", "b3_off0", ids(C3, "vcf"), extra="--idstoIncludeFile=@D@/cond_ids_vcf_c1_all.txt", fmt="vcf")
call("E_vcf_ranges_include", "format", "b3_off0", ids(C3, "vcf"), extra="--rangestoIncludeFile=@D@/cond_ranges_vcf_c1.txt", fmt="vcf")
call("E_vcf_loco_b3_off1", "format", "b3_off1", ids(C3, "vcf"), c=1, fmt="vcf")
add("E_vcf_GT_b3_off0", "format", f"{geno('vcf').replace('vcfField=DS', 'vcfField=GT')} {mopts('b3_off0')} --condition={ids(C3, 'vcf')} {OUTP}")
call("E_pgen_loco_b10_fit1", "format", "b10_fit1", ids(C3, "pgen"), c=1, fmt="pgen")
call("E_bgen_loco_b3_off1", "format", "b3_off1", ids(C3, "bgen"), c=1, fmt="bgen")
for lst in ("all", "half"):
    call(f"E_plink_ids_{lst}_b3_off0", "list", "b3_off0", ids(C3, "plink"), extra=f"--idstoIncludeFile=@D@/cond_ids_plink_c1_{lst}.txt")
for rg in ("", "_wide"):
    call(f"E_plink_ranges{rg}_b3_off0", "list", "b3_off0", ids(C3, "plink"), extra=f"--rangestoIncludeFile=@D@/cond_ranges_plink_c1{rg}.txt")
call("E_plink_ids_q_fit0", "list", "q_fit0", ids(C3, "plink"), extra="--idstoIncludeFile=@D@/cond_ids_plink_c1_half.txt")

# ---------------------------------------------------------------- F: options
OPTS = [("minmac5", "b3_off0", "--minMAC=5"), ("minmac20", "b3_off0", "--minMAC=20"), ("minmaf", "b10_off0", "--minMAF=0.01"),
        ("spa05", "b3_off0", "--SPAcutoff=0.5"), ("spa1", "b3_off0", "--SPAcutoff=1"), ("spa3", "b3_off0", "--SPAcutoff=3"), ("spa3_b10", "b10_off0", "--SPAcutoff=3"),
        ("er0", "b3_off0", "--max_MAC_for_ER=0"), ("er2", "b3_off0", "--max_MAC_for_ER=2"), ("er12", "b3_off0", "--max_MAC_for_ER=12"),
        ("moredetails", "b3_off0", "--is_output_moreDetails=TRUE"), ("noadjcov", "b3_off0", "--is_noadjCov=TRUE"),
        ("impute_best", "b3_off0", "--impute_method=best_guess"), ("impute_minor", "b15_off0", "--impute_method=minor"),
        ("chunk1000", "b3_off0", "--markers_per_chunk=1000"), ("maxmiss", "b3_off0", "--maxMissing=0.01"), ("q_minmac5", "q_fit0", "--minMAC=5"),
        ("q_spa1", "q_fit0", "--SPAcutoff=1")]
for tag, name, extra in OPTS:
    call(f"F_{tag}", "option", name, ids(C3, "plink"), extra=extra)
call("F_fast_sp_b3_sp", "option", "b3_sp", ids(C3, "plink"), fast=True)
call("F_nofast_sp_b3_sp", "option", "b3_sp", ids(C3, "plink"))
call("F_fast_catsp", "option", "b3_catsp", ids(C3, "plink"), fast=True)
call("F_sp_n5_b3_sp", "option", "b3_sp", ids(base[:5], "plink"))
call("F_sp_firth_b3_sp", "option", "b3_sp", ids(C3, "plink"), firth="--pCutoffforFirth=1")
for name in ("b3_off1", "b3_fit1", "b10_fit1", "q_fit1", "b3_nooff1"):
    add(f"F_loco_{name}_chr2", "option", f"{geno('plink', 2)} {mopts(name, 2)} --condition={ids([S2['causal0'], S2['common'], S2['sep']], 'plink')} {OUTP}")
add("F_loco_chr3_nocond_marker_here", "option", f"{geno('plink', 3)} {mopts('b3_off1', 3)} --condition={ids([S3['causal0']], 'plink')} {FIRTH} --pCutoffforFirth=1 {OUTP}")
add("F_nocond_reference_b3_off0", "option", f"{geno('plink')} {mopts('b3_off0')} {OUTP}")

# ---------------------------------------------------------------- G: refusals
GRP = "--groupFile=@G@/bim.c1.small.txt"
add("R_groupfile", "refuse", f"{geno('plink')} {GRP} {mopts('b3_off0')} --condition={ids(C3, 'plink')} --r.corr=1 {OUTP}", "refuse")
add("R_vcffilters", "refuse", f"{geno('vcf')} {mopts('b3_off0')} --condition={ids(C3[:1], 'vcf')} --vcfFilters=PASS {OUTP}", "refuse")
add("R_er20", "refuse", f"{geno('plink')} {mopts('b3_off0')} --condition={ids(C3, 'plink')} --max_MAC_for_ER=20 {OUTP}", "refuse")
add("R_subsample", "refuse", f"{geno('plink')} {mopts('b3_off0')} --condition={ids(C3, 'plink')} --subSampleFile=@D@/ex.fam {OUTP}", "refuse")
add("R_nooverwrite", "refuse", f"{geno('plink')} {mopts('b3_off0')} --condition={ids(C3, 'plink')} --is_overwrite_output=FALSE {OUTP}", "refuse")

# ---------------------------------------------------------------- H: --exact on binary calls (port only; SAIGE is run without --exact)
EX = [("A_n3_b3_off0", None), ("A_n10_b10_off0", None), ("B_sep4_b3_off0", None), ("B_common_b15_off0", None), ("C_b3_fit0", None), ("D_firth_b3_off0_c1", None),
      ("F_chunk1000", None), ("F_spa3", None), ("F_er0", None), ("F_sp_n5_b3_sp", None), ("C_q_fit0", None)]
d = {c[0]: c for c in calls}
for cid, _ in EX:
    c = d[cid]
    args = c[3]
    if "--markers_per_chunk" not in args: args += " --markers_per_chunk=1000"
    add("H_exact_" + cid, "exact", args + " --exact", "exact")

with open(sys.argv[1] if len(sys.argv) > 1 else "calls.tsv", "w") as f:
    for c in calls: f.write("\t".join(c) + "\n")
from collections import Counter
print(len(calls), "calls", dict(Counter(c[2] for c in calls)))
