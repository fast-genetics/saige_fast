#!/usr/bin/env python3
"""Held-out set for the Firth estimate of saige_fast: the list of calls (seeded).  Writes calls.tsv:
   id <TAB> category <TAB> kind <TAB> arguments
kind = compare (output files and exit status of SAIGE are the expected result) or refuse (the port says it
refuses this: only a non-zero exit is checked).
Placeholders: @D@ data directory, @M@ models directory, @G@ groups directory, @O@ output directory of the call."""
import random, sys

SEED = 20261212
rnd = random.Random(SEED)
calls = []
seen = set()
def add(cid, cat, args, kind="compare"):
    assert cid not in seen, cid
    seen.add(cid)
    calls.append((cid, cat, kind, " ".join(a for a in args.split() if a)))

M = "@M@"
SPG = "@M@/sp_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.mtx"
SPARSE = f"--sparseGRMFile={SPG} --sparseGRMSampleIDFile={SPG}.sampleIDs.txt"
OUTP = "--SAIGEOutputFile=@O@/res.txt"
CHR = {1: "chr1", 2: "2", 3: "3"}

def model(name, ratio=True):
    s = f"--GMMATmodelFile={M}/{name}/{name}.rda"
    if ratio: s += f" --varianceRatioFile={M}/{name}/{name}.varianceRatio.txt"
    return s

# model -> (is LOCO, needs sparse files, has ratio file in the call)
MODELS = {
    "b3_off0": (0, 0, 1), "b3_fit0": (0, 0, 1), "b10_off0": (0, 0, 1), "b15_off0": (0, 0, 1), "b3_nocov0": (0, 0, 1),
    "b3_nooff0": (0, 0, 1), "b3_cat": (0, 0, 1), "b3_catsp": (0, 1, 1), "b3_sp": (0, 1, 0), "q_fit0": (0, 0, 1),
    "b3_off1": (1, 0, 1), "b3_fit1": (1, 0, 1), "b10_fit1": (1, 0, 1), "b15_fit1": (1, 0, 1), "b3_nocov1": (1, 0, 1),
    "b3_nooff1": (1, 0, 1), "b10_nooff1": (1, 0, 1), "q_fit1": (1, 0, 1),
}
def mopts(name, chrom=None, fast=False):
    loco, sp, ratio = MODELS[name]
    s = model(name, bool(ratio))
    s += " --LOCO=TRUE" + (f" --chrom={chrom}" if chrom else "") if loco else " --LOCO=FALSE"
    if sp: s += " " + SPARSE
    if fast: s += " --is_fastTest=TRUE"
    return s

CUT = {"def": "", "1": "--pCutoffforFirth=1", "0": "--pCutoffforFirth=0", "0.05": "--pCutoffforFirth=0.05",
       "0.001": "--pCutoffforFirth=0.001", "1e-6": "--pCutoffforFirth=0.000001", "0.5": "--pCutoffforFirth=0.5", "0.2": "--pCutoffforFirth=0.2"}
FIRTH = "--is_Firth_beta=TRUE"
def firth(cut): return f"{FIRTH} {CUT[cut]}"

def geno(fmt, c=None):
    """genotype arguments of the single-variant tests (c: chromosome; plink is per chromosome file for LOCO) and group-file style"""
    if fmt == "plink":
        t = f"ex{c}" if c else "ex"
        return f"--bedFile=@D@/{t}.bed --bimFile=@D@/{t}.bim --famFile=@D@/{t}.fam", "bim"
    if fmt == "pgen":
        return "--pgenPrefix=@D@/ex --AlleleOrder=ref-first" + (f" --chrom={c}" if c else ""), "plain"
    if fmt == "bgen":
        return "--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=ref-first" + (f" --chrom={c}" if c else ""), "bgen"
    if fmt == "vcf":
        c = c or 1
        return f"--vcfFile=@D@/ex_c{c}.vcf.gz --vcfFileIndex=@D@/ex_c{c}.vcf.gz.csi --vcfField=DS --chrom={CHR[c]}", ("chr" if c == 1 else "plain")
    raise ValueError(fmt)
def grp(style, name): return f"--groupFile=@G@/{style}.{name}.txt"

def single(cid, cat, name, cut, fmt="plink", chrom=None, extra="", fast=False, isf=True):
    loco = MODELS[name][0]
    c = (chrom or rnd.choice([1, 2, 3])) if loco else None
    g, _ = geno(fmt, c if fmt in ("plink", "pgen", "bgen") else c)
    if fmt == "plink" and not loco: g, _ = geno("plink")
    add(cid, cat, f"{g} {mopts(name, None if fmt == 'vcf' else c, fast)} {firth(cut) if isf else ''} {extra} {OUTP}")

# ---------------------------------------------------------------- S1: every model x cutoff, single-variant, PLINK
for name in MODELS:
    for cut in (("def", "1", "0") if name in ("b3_off0", "b3_fit0", "b10_off0", "b15_off0", "b3_nocov0", "b3_nooff0", "b3_sp", "b3_off1", "b3_fit1", "b3_nooff1") else ("def", "1")):
        single(f"S1_{name}_c{cut}", "single", name, cut)
# S2: cutoffs in between
mids = [("b3_off0", "0.05"), ("b3_off0", "0.001"), ("b3_fit0", "1e-6"), ("b10_off0", "0.5"), ("b10_off0", "0.2"), ("b15_off0", "0.05"),
        ("b3_nocov0", "0.001"), ("b3_nooff0", "0.2"), ("b3_off1", "0.05"), ("b15_fit1", "0.5"),
        ("b3_catsp", "0.05"), ("b3_sp", "0.2"), ("q_fit0", "0.5")]
for name, cut in mids:
    single(f"S2_{name}_c{cut}", "single", name, cut)
# S3: other formats
for fmt in ("pgen", "bgen"):
    for cut in (("def", "1", "0.05") if fmt == "pgen" else ("1", "0.05")):
        single(f"S3_{fmt}_b3_off0_c{cut}", "format", "b3_off0", cut, fmt)
single("S3_pgen_b10_fit1_c1_chr2", "format", "b10_fit1", "1", "pgen", 2)
single("S3_bgen_b15_fit1_c1_chr3", "format", "b15_fit1", "1", "bgen", 3)
single("S3_pgen_b3_nooff1_cdef_chr1", "format", "b3_nooff1", "def", "pgen", 1)
for cut in ("def", "1", "0.05"):
    single(f"S3_vcf_chr1_b3_fit1_c{cut}", "format", "b3_fit1", cut, "vcf", 1)
single("S3_vcf_chr2_b3_nooff1_c1", "format", "b3_nooff1", "1", "vcf", 2)
single("S3_vcf_b3_off0_c1_chr1only", "format", "b3_off0", "1", "vcf", 1)
add("S3_vcf_GT_b3_off0_c1", "format", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=GT --chrom=chr1 {mopts('b3_off0')} {firth('1')} {OUTP}")
# S4: options
S4 = [("moredetails", "b3_off0", "1", "--is_output_moreDetails=TRUE"), ("moredetails_nooff", "b3_nooff0", "def", "--is_output_moreDetails=TRUE"),
      ("er0", "b3_off0", "1", "--max_MAC_for_ER=0"), ("er2", "b15_off0", "1", "--max_MAC_for_ER=2"), ("er12", "b3_off0", "0.05", "--max_MAC_for_ER=12"),
      ("er12_b15", "b15_off0", "1", "--max_MAC_for_ER=12"), ("minmac1", "b3_off0", "1", "--minMAC=1"), ("minmaf", "b10_off0", "1", "--minMAF=0.01"),
      ("spacut1", "b3_off0", "1", "--SPAcutoff=1"), 
      ("noadjcov", "b3_off0", "1", "--is_noadjCov=TRUE"), ("noadjcov_sp", "b3_sp", "1", "--is_noadjCov=TRUE --is_fastTest=TRUE"),
      ("impute_mean", "b3_off0", "1", "--impute_method=mean"), 
      ("impute_best", "b3_off0", "1", "--impute_method=best_guess"), ("chunk1000", "b3_off0", "1", "--markers_per_chunk=1000"), ("chunk1", "b15_off0", "1", "--markers_per_chunk=1")]
for tag, name, cut, extra in S4:
    single(f"S4_{tag}", "option", name, cut, extra=extra)
for name in ("b3_sp", "b3_catsp"):
    for cut in ("def", "1"):
        single(f"S4_fast_{name}_c{cut}", "option", name, cut, fast=True)
single("S4_off_firthfalse_cut1", "option", "b3_off0", "1", extra="--is_Firth_beta=FALSE --pCutoffforFirth=1", isf=False)
single("S4_off_nofirth", "option", "b3_off0", "1", extra="", isf=False)
add("S4_cutoff_only_no_firth", "option", f"{geno('plink')[0]} {mopts('b3_off0')} --pCutoffforFirth=1 {OUTP}")
add("S4_ids_include", "option", f"{geno('plink')[0]} {mopts('b3_off0')} {firth('1')} --idstoIncludeFile=@D@/ex.ids_c1.txt {OUTP}")
add("S4_ranges_include", "option", f"{geno('plink')[0]} {mopts('b3_off0')} {firth('1')} --rangestoIncludeFile=@D@/ex.ranges_c1.txt {OUTP}")

# ---------------------------------------------------------------- T: set tests
def setcall(cid, cat, name, cut, r, fmt="plink", c=1, extra="", gname=None, fast=False, isf=True):
    loco = MODELS[name][0]
    if fmt == "plink":
        g, st = geno("plink")
    else:
        g, st = geno(fmt, c if (loco or fmt == "vcf") else None)
    chrom = c if loco else None
    gn = gname or f"c{c}"
    add(cid, cat, f"{g} {grp(st, gn)} {mopts(name, chrom, fast)} {firth(cut) if isf else ''} --r.corr={r} {extra} {OUTP}")
SETM = ["b3_off0", "b3_fit0", "b10_off0", "b15_off0", "b3_nocov0", "b3_nooff0", "b3_sp", "b3_catsp"]
for name in SETM:
    for cut in ("def", "1"):
        setcall(f"T1_burden_{name}_c{cut}", "set", name, cut, 1, c=1, fast=(name == "b3_sp"))
        setcall(f"T2_skato_{name}_c{cut}", "set", name, cut, 0, c=2, fast=(name == "b3_sp"))
for name in ("b3_off1", "b3_fit1", "b15_fit1", "b3_nooff1"):
    for r, cut in ((1, "1"), (0, "1")):
        setcall(f"T3_loco_{name}_{'burden' if r else 'skato'}_c{cut}", "set", name, cut, r, c=rnd.choice([2, 3]))
setcall("T3_loco_b10_nooff1_burden_c1", "set", "b10_nooff1", "1", 1, c=3)
setcall("T3_loco_nocov1_burden_c1", "set", "b3_nocov1", "1", 1, c=1)
for cut in ("0", "0.05", "0.001"):
    setcall(f"T4_burden_b3_off0_c{cut}", "set", "b3_off0", cut, 1)
    setcall(f"T4_skato_b3_fit0_c{cut}", "set", "b3_fit0", cut, 0, c=3)
for fmt in ("pgen", "bgen", "vcf"):
    setcall(f"T5_{fmt}_burden_b3_off0_c1", "format", "b3_off0", "1", 1, fmt=fmt, c=1)
    if fmt != "pgen": setcall(f"T5_{fmt}_skato_b15_off0_c1", "format", "b15_off0", "1", 0, fmt=fmt, c=1)
setcall("T5_vcf_chr2_loco_burden", "format", "b3_fit1", "1", 1, fmt="vcf", c=2)
setcall("T5_pgen_loco_skato_c3", "format", "b10_fit1", "1", 0, fmt="pgen", c=3)
setcall("T5_bgen_loco_burden_c2", "format", "b3_nooff1", "1", 1, fmt="bgen", c=2)
T6 = [("nosingle", "b3_off0", "1", 1, "--is_single_in_groupTest=FALSE"), ("nosingle_nooff", "b3_nooff0", "1", 1, "--is_single_in_groupTest=FALSE"),
      ("maxmaf", "b3_off0", "1", 1, "--maxMAF_in_groupTest=0.0005,0.005,0.02"), ("maxmac", "b15_off0", "1", 1, "--maxMAC_in_groupTest=2,5,10"), ("ultra5", "b3_off0", "1", 1, "--MACCutoff_to_CollapseUltraRare=5"),
      ("ultra0", "b3_off0", "1", 0, "--MACCutoff_to_CollapseUltraRare=0"), ("anno1", "b3_off0", "1", 1, "--annotation_in_groupTest=lof,lof:missense"),
      ("er0", "b3_off0", "1", 1, "--max_MAC_for_ER=0"),
      ("er12", "b3_off0", "1", 1, "--max_MAC_for_ER=12"), ("markerlist", "b3_off0", "1", 1, "--is_output_markerList_in_groupTest=TRUE"),
      ("gpc2", "b3_off0", "1", 1, "--groups_per_chunk=2"), ("mpc3", "b3_off0", "1", 0, "--markers_per_chunk_in_groupTest=3"),
      ("mingroupmac", "b3_off0", "1", 1, "--minGroupMAC_in_BurdenTest=20"), ("moredetails", "b3_off0", "1", 1, "--is_output_moreDetails=TRUE"),
      ("noadjcov", "b3_off0", "1", 1, "--is_noadjCov=TRUE"), ("minmac", "b3_off0", "1", 1, "--minMAC=3"), ("maxmiss", "b3_off0", "1", 1, "--maxMissing=0.05")]
for tag, name, cut, r, extra in T6:
    setcall(f"T6_{tag}", "set-option", name, cut, r, extra=extra)
setcall("T6_fast_sp_burden", "set-option", "b3_sp", "1", 1, fast=True)
setcall("T6_fast_catsp_skato", "set-option", "b3_catsp", "1", 0, fast=True)
setcall("T6_small_burden_c0.05_nooff", "set-option", "b3_nooff0", "0.05", 1, gname="c1.small")
setcall("T6_allchr_burden_loco0", "set-option", "b3_off0", "1", 1, gname="all")
setcall("T6_single_marker_group_skato", "set-option", "b3_off0", "1", 0, gname="c3.small")
setcall("T7_q_burden", "quant", "q_fit0", "1", 1, c=1)
setcall("T7_q_skato", "quant", "q_fit0", "1", 0, c=2)
setcall("T7_q_loco_burden", "quant", "q_fit1", "1", 1, c=3)

# ---------------------------------------------------------------- E: edges
G, _ = geno("plink")
add("E_cutoff_negative", "edge", f"{G} {mopts('b3_off0')} {FIRTH} --pCutoffforFirth=-0.1 {OUTP}")
add("E_cutoff_two", "edge", f"{G} {mopts('b3_off0')} {FIRTH} --pCutoffforFirth=2 {OUTP}")
add("E_cutoff_text", "edge", f"{G} {mopts('b3_off0')} {FIRTH} --pCutoffforFirth=abc {OUTP}")
add("E_firth_text", "edge", f"{G} {mopts('b3_off0')} --is_Firth_beta=maybe {OUTP}")
add("E_cutoff_tiny", "edge", f"{G} {mopts('b3_off0')} {FIRTH} --pCutoffforFirth=1e-300 {OUTP}")
add("E_cutoff_zero_set", "edge", f"{G} {grp('bim', 'c1')} {mopts('b3_off0')} {FIRTH} --pCutoffforFirth=0 --r.corr=1 {OUTP}")
# groups made of one kind of marker, through a file of IDs per gene
add("E_group_all_edge_burden", "edge", f"{G} {grp('bim', 'c3.small')} {mopts('b3_fit0')} {firth('1')} --r.corr=1 --is_output_markerList_in_groupTest=TRUE {OUTP}")
add("E_group_all_edge_skato", "edge", f"{G} {grp('bim', 'c3.small')} {mopts('b15_off0')} {firth('1')} --r.corr=0 --is_output_markerList_in_groupTest=TRUE {OUTP}")
add("E_group_all_chr2_burden_b15", "edge", f"{G} {grp('bim', 'c2')} {mopts('b15_off0')} {firth('1')} --r.corr=1 --is_output_markerList_in_groupTest=TRUE {OUTP}")
add("E_group_all_chr3_burden_b10_fit", "edge", f"{G} {grp('bim', 'c3')} {mopts('b10_off0')} {firth('0.2')} --r.corr=1 {OUTP}")
add("E_group_chr1_burden_nocov_noadj", "edge", f"{G} {grp('bim', 'c1')} {mopts('b3_nocov0')} {firth('1')} --r.corr=1 --is_noadjCov=TRUE {OUTP}")
add("E_nofirth_but_group", "edge", f"{G} {grp('bim', 'c1')} {mopts('b3_off0')} --r.corr=1 {OUTP}")
add("E_model_sp_but_no_sparse_given", "edge", f"{G} {mopts('b3_sp').replace(' ' + SPARSE, '')} {firth('1')} {OUTP}")
add("E_nooff_model_set_skato_sparse_given", "edge", f"{G} {grp('bim', 'c1.small')} {mopts('b3_nooff0')} {SPARSE} {firth('1')} --r.corr=0 {OUTP}")
add("E_loco_chrom_missing", "edge", f"{geno('plink', 1)[0]} {model('b3_off1')} --LOCO=TRUE {firth('1')} {OUTP}")
add("E_loco_model_loco_false", "edge", f"{G} {model('b3_off1')} --LOCO=FALSE {firth('1')} {OUTP}")
add("E_loco_chrom_wrong", "edge", f"{geno('plink', 1)[0]} {model('b3_fit1')} --LOCO=TRUE --chrom=2 {firth('1')} {OUTP}")
add("E_nocov_nooffset_single_noadj", "edge", f"{G} {mopts('b3_nocov0')} {firth('1')} --is_noadjCov=TRUE {OUTP}")
add("E_q_set_maxmaf", "edge", f"{G} {grp('bim', 'c1')} {mopts('q_fit0')} {firth('1')} --r.corr=0 --maxMAF_in_groupTest=0.5 {OUTP}")

# ---------------------------------------------------------------- R: refused
for nm in ("yname", "dupname", "badname", "collinear"):
    add(f"R_nooff_{nm}", "refuse", f"{G} {model('b3_nooff_' + nm)} --LOCO=FALSE {firth('1')} {OUTP}", "refuse")
add("R_er20", "refuse", f"{G} {mopts('b3_off0')} {firth('1')} --max_MAC_for_ER=20 {OUTP}", "refuse")
add("R_er13_set", "refuse", f"{G} {grp('bim', 'c1.small')} {mopts('b3_off0')} {firth('1')} --max_MAC_for_ER=13 --r.corr=1 {OUTP}", "refuse")
add("R_condition", "refuse", f"{G} {mopts('b3_off0')} {firth('1')} --condition=1:1111:A:C {OUTP}", "refuse")
add("R_nooverwrite", "refuse", f"{G} {mopts('b3_off0')} {firth('1')} --is_overwrite_output=FALSE {OUTP}", "refuse")
add("R_vcffilters", "refuse", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=DS --chrom=chr1 --vcfFilters=PASS {mopts('b3_off0')} {firth('1')} {OUTP}", "refuse")
add("R_subsample", "refuse", f"{G} {mopts('b3_off0')} {firth('1')} --subSampleFile=@D@/ex.ids_c1.txt {OUTP}", "refuse")
add("R_condition_set", "refuse", f"{G} {grp('bim', 'c1.small')} {mopts('b3_off0')} {firth('1')} --condition=1:1111:A:C --r.corr=1 {OUTP}", "refuse")

with open(sys.argv[1] if len(sys.argv) > 1 else "calls.tsv", "w") as f:
    for c in calls: f.write("\t".join(c) + "\n")
print(len(calls), "calls;", sum(1 for c in calls if c[2] == "refuse"), "refusals")
