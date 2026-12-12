#!/usr/bin/env python3
"""Held-out set for the set tests of saige_fast: the list of calls (seeded).  Writes calls.tsv:
   id <TAB> category <TAB> kind <TAB> arguments
kind = compare (output files and exit status of SAIGE are the expected result) or refuse (the port
says it refuses this option together with --groupFile: only a non-zero exit is checked).
Placeholders in the arguments: @D@ data directory, @M@ models directory, @G@ groups directory,
@O@ output directory of the call (SAIGE's output prefix is @O@/res.txt)."""
import random, sys

SEED = 20261211
rnd = random.Random(SEED)
calls = []                     # (id, category, kind, args)
seen = set()
def add(cid, cat, args, kind="compare"):
    assert cid not in seen, cid
    seen.add(cid)
    calls.append((cid, cat, kind, " ".join(a for a in args.split() if a)))

CHR = {1: "chr1", 2: "2", 3: "3"}
M = "@M@"
SPG = "@M@/sp_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.mtx"
SPARSE = f"--sparseGRMFile={SPG} --sparseGRMSampleIDFile={SPG}.sampleIDs.txt"
CAT8 = "--cateVarRatioMinMACVecExclude=0.5,3.5,10.5,20.5 --cateVarRatioMaxMACVecInclude=3.5,10.5,20.5"

def model(name, ratio=True):
    s = f"--GMMATmodelFile={M}/{name}/{name}.rda"
    if ratio: s += f" --varianceRatioFile={M}/{name}/{name}.varianceRatio.txt"
    return s

def geno(fmt, c=1, field="DS", tag="ex"):
    """genotype arguments and the style of marker IDs of the group file"""
    if fmt == "plink":
        return (f"--bedFile=@D@/{tag}.bed --bimFile=@D@/{tag}.bim --famFile=@D@/{tag}.fam", "bim")
    if fmt == "pgen":
        return (f"--pgenPrefix=@D@/{tag} --AlleleOrder=ref-first", "plain")
    if fmt == "bgen":
        return (f"--bgenFile=@D@/{tag}.bgen --bgenFileIndex=@D@/{tag}.bgen.bgi --AlleleOrder=ref-first", "bgen")
    if fmt == "vcf":
        return (f"--vcfFile=@D@/{tag}_c{c}.vcf.gz --vcfFileIndex=@D@/{tag}_c{c}.vcf.gz.csi --vcfField={field} --chrom={CHR[c]}", "chr" if c == 1 else "plain")
    if fmt == "sav":
        return (f"--savFile=@D@/{tag}_c{c}.sav --savFileIndex=@D@/{tag}_c{c}.sav.s1r --vcfField={field} --chrom={CHR[c]}", "chr" if c == 1 else "plain")
    raise ValueError(fmt)

def grp(style, name):
    return f"--groupFile=@G@/{style}.{name}.txt"

def rc(r):                       # BURDEN, SKAT-O (explicit or by default)
    return {"B": "--r.corr=1", "S": "--r.corr=0", "D": ""}[r]

OUTP = "--SAIGEOutputFile=@O@/res.txt"

# ---------------------------------------------------------------- A: every format, both tests, both traits
for fmt in ("plink", "pgen", "bgen", "vcf", "sav"):
    for tr, mdl in (("q", "q_cat"), ("b", "b_cat")):
        for r in ("B", "S"):
            g, st = geno(fmt, 1, rnd.choice(["GT", "DS"]))
            add(f"A_{fmt}_{tr}_{'burden' if r == 'B' else 'skato'}", "format", f"{g} {grp(st, 'c1')} {model(mdl)} --LOCO=FALSE {rc(r)} {OUTP}")

# ---------------------------------------------------------------- B: sparse matrix and the fast test
fmts = ["plink", "pgen", "bgen", "vcf", "sav"]
k = 0
for mdl, ratio in (("q_cat_sp", True), ("q_sptfit", False), ("b_cat_sp", True), ("b_sptfit", False), ("b2_cat_sp", True)):
    for r in ("B", "S"):
        for fast in (False, True):
            fmt = fmts[k % 5]; k += 1
            g, st = geno(fmt, 1, rnd.choice(["GT", "DS"]))
            add(f"B_{mdl}_{'burden' if r == 'B' else 'skato'}_{'fast' if fast else 'nofast'}_{fmt}", "sparse",
                f"{g} {grp(st, 'c1')} {model(mdl, ratio)} --LOCO=FALSE {SPARSE} {rc(r)} {'--is_fastTest=TRUE' if fast else ''} {OUTP}")
# odd combinations
g, st = geno("plink")
add("B_sptfit_withratiofile", "sparse", f"{g} {grp(st, 'c1.small')} {model('q_sptfit', True)} --LOCO=FALSE {SPARSE} --r.corr=1 {OUTP}")
add("B_fullmodel_sparsefile", "sparse", f"{g} {grp(st, 'c1.small')} {model('q_cat', True)} --LOCO=FALSE {SPARSE} --r.corr=1 {OUTP}")
add("B_fast_nosparse_burden", "sparse", f"{g} {grp(st, 'c1.small')} {model('q_cat', True)} --LOCO=FALSE --is_fastTest=TRUE --r.corr=1 {OUTP}")
add("B_fast_noadjcov_nosparse", "sparse", f"{g} {grp(st, 'c1.small')} {model('b_cat', True)} --LOCO=FALSE --is_fastTest=TRUE --is_noadjCov=TRUE --r.corr=1 {OUTP}")
add("B_fast_noratiofile", "sparse", f"{g} {grp(st, 'c1.small')} {model('q_sptfit', False)} --LOCO=FALSE {SPARSE} --is_fastTest=TRUE --r.corr=1 {OUTP}")
add("B_sparse_relcut", "sparse", f"{g} {grp(st, 'c1.small')} {model('b_cat_sp', True)} --LOCO=FALSE {SPARSE} --relatednessCutoff=0.1 --r.corr=0 {OUTP}")
add("B_noadjcov_skato", "sparse", f"{g} {grp(st, 'c1.small')} {model('q_cat', True)} --LOCO=FALSE --is_noadjCov=TRUE --r.corr=0 {OUTP}")

# ---------------------------------------------------------------- C: leave one chromosome out
for tr, mdl in (("q", "q_loco"), ("b", "b_loco")):
    for r in ("B", "S"):
        g, st = geno("plink")
        c = 2
        add(f"C_plink_loco_{tr}_{'burden' if r == 'B' else 'skato'}", "loco", f"{g} {grp(st, 'c2')} {model(mdl)} --LOCO=TRUE --chrom={c} {rc(r)} {OUTP}")
for fmt, c, mdl, r in (("pgen", 3, "b2_loco", "B"), ("pgen", 1, "q_loco", "S"), ("bgen", 2, "q_loco", "B"), ("bgen", 3, "b_loco", "S"),
                       ("vcf", 2, "b_loco", "B"), ("vcf", 3, "q_loco", "S"), ("sav", 2, "q_loco", "S"), ("sav", 1, "b_loco", "B")):
    g, st = geno(fmt, c)
    if fmt in ("pgen", "bgen"): g += f" --chrom={c}"
    if fmt in ("vcf", "sav") and c == 1: g = g.replace(f"--chrom={CHR[1]}", f"--chrom={CHR[1]}")
    add(f"C_{fmt}_loco_c{c}_{mdl}_{r}", "loco", f"{g} {grp(st, 'c%d' % c)} {model(mdl)} --LOCO=TRUE {'' if fmt in ('vcf','sav') else ''} {rc(r)} {OUTP}")
g, st = geno("plink")
add("C_plink_loco_allgroups_chr1", "loco", f"{g} {grp(st, 'all')} {model('q_loco')} --LOCO=TRUE --chrom=1 --r.corr=1 {OUTP}")
add("C_plink_loco_sparse", "loco", f"{g} {grp(st, 'c2.small')} {model('q_loco')} --LOCO=TRUE --chrom=2 {SPARSE} --r.corr=1 {OUTP}")
add("C_plink_locomodel_loco_false", "loco", f"{g} {grp(st, 'c1.small')} {model('q_loco')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("C_plink_cat_model_loco_true", "loco", f"{g} {grp(st, 'c2.small')} {model('q_cat')} --LOCO=TRUE --chrom=2 --r.corr=1 {OUTP}")
add("C_plink_loco_nochrom", "loco", f"{g} {grp(st, 'c2.small')} {model('q_loco')} --LOCO=TRUE --r.corr=1 {OUTP}")
add("C_plink_loco_chr_not_in_file", "loco", f"{g} {grp(st, 'c2.small')} {model('q_loco')} --LOCO=TRUE --chrom=7 --r.corr=1 {OUTP}")
add("C_plink_loco_group_other_chrom", "loco", f"{g} {grp(st, 'c3.small')} {model('b_loco')} --LOCO=TRUE --chrom=2 --r.corr=0 {OUTP}")

# ---------------------------------------------------------------- D: options drawn at random
MENU = {
    "maxMAF": ["--maxMAF_in_groupTest=0.01", "--maxMAF_in_groupTest=0.05", "--maxMAF_in_groupTest=0.001,0.005,0.02,0.1", "--maxMAF_in_groupTest=0.5",
               "--maxMAF_in_groupTest=0.0005", "--maxMAF_in_groupTest=0.00025,0.0005", "--maxMAF_in_groupTest=0.0001,0.001,0.01,0.1"],
    "maxMAC": ["--maxMAC_in_groupTest=1", "--maxMAC_in_groupTest=2,5", "--maxMAC_in_groupTest=3,10,20", "--maxMAC_in_groupTest=0", "--maxMAC_in_groupTest=1,5"],
    "ultra": ["--MACCutoff_to_CollapseUltraRare=0", "--MACCutoff_to_CollapseUltraRare=1", "--MACCutoff_to_CollapseUltraRare=3", "--MACCutoff_to_CollapseUltraRare=5",
              "--MACCutoff_to_CollapseUltraRare=20", "--MACCutoff_to_CollapseUltraRare=30", "--MACCutoff_to_CollapseUltraRare=100"],
    "wbeta": ["--weights.beta=1,1", "--weights.beta=0.5,0.5", "--weights.beta=1,50", "--weights.beta=2,10", "--weights.beta=1,100", "--weights.beta=1,25"],
    "single": ["--is_single_in_groupTest=TRUE", "--is_single_in_groupTest=FALSE"],
    "mlist": ["--is_output_markerList_in_groupTest=TRUE", "--is_output_markerList_in_groupTest=FALSE"],
    "gpc": ["--groups_per_chunk=1", "--groups_per_chunk=3", "--groups_per_chunk=7", "--groups_per_chunk=1000"],
    "mpc": ["--markers_per_chunk_in_groupTest=1", "--markers_per_chunk_in_groupTest=2", "--markers_per_chunk_in_groupTest=10", "--markers_per_chunk_in_groupTest=50", "--markers_per_chunk_in_groupTest=500"],
    "noweight": ["--is_no_weight_in_groupTest=TRUE"],
    "mingroup": ["--minGroupMAC_in_BurdenTest=0", "--minGroupMAC_in_BurdenTest=1", "--minGroupMAC_in_BurdenTest=10", "--minGroupMAC_in_BurdenTest=20", "--minGroupMAC_in_BurdenTest=50"],
    "minMAF": ["--minMAF=0.0005", "--minMAF=0.001", "--minMAF=0.005"],
    "minMAC": ["--minMAC=1", "--minMAC=2", "--minMAC=5", "--minMAC=10"],
    "maxMiss": ["--maxMissing=0.01", "--maxMissing=0.002", "--maxMissing=0.5", "--maxMissing=1", "--maxMissing=0.15"],
    "spa": ["--SPAcutoff=0.5", "--SPAcutoff=1", "--SPAcutoff=3", "--SPAcutoff=2"],
    "more": ["--is_output_moreDetails=TRUE"],
    "impute": ["--impute_method=mean", "--impute_method=minor", "--impute_method=best_guess"],
    "anno": ["--annotation_in_groupTest=lof", "--annotation_in_groupTest=lof:missense", "--annotation_in_groupTest=missense,lof", "--annotation_in_groupTest=synonymous",
             "--annotation_in_groupTest=damaging:benign", "--annotation_in_groupTest=damaging,benign,damaging:benign",
             "--annotation_in_groupTest=lof,lof:missense,lof:missense:synonymous:other", "--annotation_in_groupTest=other", "--annotation_in_groupTest=UTR,lof:UTR",
             "--annotation_in_groupTest=lof:missense,missense:lof", "--annotation_in_groupTest=lof,lof", "--annotation_in_groupTest=LOF", "--annotation_in_groupTest=lof,missense:lof,missense:lof:synonymous"],
    "er": ["--max_MAC_for_ER=0", "--max_MAC_for_ER=2", "--max_MAC_for_ER=8", "--max_MAC_for_ER=12", "--max_MAC_for_ER=4"],
    "imputed": ["--is_imputed_data=TRUE"],
    "zerod": ["--dosage_zerod_cutoff=0", "--dosage_zerod_cutoff=0.1", "--dosage_zerod_cutoff=0.4"],
    "zerodmac": ["--dosage_zerod_MAC_cutoff=5", "--dosage_zerod_MAC_cutoff=50", "--dosage_zerod_MAC_cutoff=100"],
    "allele": ["--AlleleOrder=ref-first"],     # plink only
}
MODES = {   # mode -> (model names by trait, extra arguments)
    "full": ({"q": "q_cat", "b": rnd.choice(["b_cat", "b2_cat"])}, "--LOCO=FALSE", True),
    "sparse": ({"q": "q_cat_sp", "b": rnd.choice(["b_cat_sp", "b2_cat_sp"])}, f"--LOCO=FALSE {SPARSE}", True),
    "sptfit": ({"q": "q_sptfit", "b": "b_sptfit"}, f"--LOCO=FALSE {SPARSE}", False),
    "fast": ({"q": "q_cat_sp", "b": "b_cat_sp"}, f"--LOCO=FALSE {SPARSE} --is_fastTest=TRUE", True),
    "cat8": ({"q": "q_cat8", "b": "b_cat8"}, f"--LOCO=FALSE {CAT8}", True),
    "loco": ({"q": "q_loco", "b": "b_loco"}, "--LOCO=TRUE", True),
}
def random_call(cid, optnames, fmt=None, mode=None, tr=None, r=None, group="c1"):
    fmt = fmt or rnd.choice(["plink", "plink", "pgen", "bgen", "vcf", "sav"])
    mode = mode or rnd.choice(list(MODES))
    tr = tr or rnd.choice("qb")
    r = r or rnd.choice("BSSD")
    names, extra, ratio = MODES[mode]
    c = 2 if mode == "loco" else 1
    g, st = geno(fmt, c, rnd.choice(["GT", "DS"]))
    if mode == "loco" and fmt in ("plink", "pgen", "bgen"): g += f" --chrom={c}"
    opts = []
    for o in optnames:
        v = rnd.choice(MENU[o])
        if o == "noweight" and group.endswith(".w"): continue
        if o == "allele" and fmt != "plink": continue
        if o == "allele" and fmt == "plink": opts.append(v); continue
        opts.append(v)
    if "--annotation_in_groupTest=damaging:benign" in " ".join(opts) or any(x.startswith("--annotation_in_groupTest=damaging") for x in opts): pass
    gname = group.replace("c1", f"c{c}") if mode == "loco" else group
    add(cid, "random", f"{g} {grp(st, gname)} {model(names[tr], ratio)} {extra} {rc(r)} {' '.join(opts)} {OUTP}")

alone = list(MENU)
for n, o in enumerate(alone):
    random_call(f"D_alone_{o}", [o], group="c1.small" if o not in ("gpc", "mpc", "noweight") else "c1")
random_call("D_defaults_skato_default", [], r="D", fmt="plink", mode="full", tr="q")
random_call("D_defaults_burden_default", [], r="B", fmt="plink", mode="full", tr="b")
for n in range(30):
    k = rnd.choice([2, 2, 3, 3, 4, 5, 6])
    names = rnd.sample([x for x in MENU if x != "noweight" or rnd.random() < 0.3], k)
    random_call(f"D_combo_{n:02d}", names, group=rnd.choice(["c1.small", "c1.small", "c1"]))

# ---------------------------------------------------------------- E: dosages (imputed-like data)
for fmt in ("vcf", "sav", "bgen"):
    for tr, mdl in (("q", "q_cat"), ("b", "b_cat")):
        if fmt == "bgen":
            g = "--bgenFile=@D@/exD.bgen --bgenFileIndex=@D@/exD.bgen.bgi --AlleleOrder=ref-first"; gf = "--groupFile=@G@/bgen.d.txt"
        elif fmt == "vcf":
            g = f"--vcfFile=@D@/exD_c1.vcf.gz --vcfFileIndex=@D@/exD_c1.vcf.gz.csi --vcfField=DS --chrom=chr1"; gf = "--groupFile=@G@/chr.d.txt"
        else:
            g = f"--savFile=@D@/exD_c1.sav --savFileIndex=@D@/exD_c1.sav.s1r --vcfField=DS --chrom=chr1"; gf = "--groupFile=@G@/chr.d.txt"
        for r in ("B", "S"):
            extra = rnd.choice(["--is_imputed_data=TRUE", "--is_imputed_data=TRUE --dosage_zerod_cutoff=0.1 --dosage_zerod_MAC_cutoff=20",
                                "--is_imputed_data=FALSE", "--dosage_zerod_cutoff=0.3 --dosage_zerod_MAC_cutoff=100 --is_imputed_data=TRUE --impute_method=mean"])
            add(f"E_dosage_{fmt}_{tr}_{'burden' if r == 'B' else 'skato'}", "dosage", f"{g} {gf} {model(mdl)} --LOCO=FALSE {rc(r)} {extra} {OUTP}")
g, st = geno("plink")

# ---------------------------------------------------------------- F: the group file
for name, r, mdl, kind in (
        ("err_dupmarker", "B", "q_cat", "compare"), ("err_dupmarker", "S", "b_cat", "compare"),
        ("err_dupgene", "B", "q_cat", "compare"), ("crlf", "B", "q_cat", "compare"), ("crlf", "S", "b_cat", "compare"),
        ("trailsp", "B", "q_cat", "compare"), ("nofinalnl", "S", "q_cat", "compare"), ("blankend", "B", "q_cat", "compare"),
        ("one", "B", "q_cat", "compare"), ("one", "S", "b_cat", "compare"), ("err_annoshort", "B", "q_cat", "compare"),
        ("err_weightpartial", "B", "q_cat", "compare"), ("err_noanno", "S", "q_cat", "compare"), ("empty", "B", "q_cat", "compare"),
        ("c1.wzero", "B", "q_cat", "compare"), ("c1.wzero", "S", "b_cat", "compare"), ("rev", "B", "q_cat", "compare"),
        ("c1.space", "S", "q_cat", "compare"), ("c1.w", "B", "q_cat", "compare"), ("c1.w", "S", "b_cat", "compare"),
        ("all", "B", "q_cat", "compare"), ("all", "S", "q_cat", "compare"), ("all.w", "S", "b_cat", "compare"), ("all.w", "B", "b_cat", "compare")):
    for fmt in (("plink",) if name not in ("c1.w", "one", "all", "c1.space") else ("plink", "pgen")):
        gg, st = geno(fmt)
        add(f"F_{name.replace('.', '_')}_{fmt}_{'burden' if r == 'B' else 'skato'}_{mdl[0]}", "groupfile",
            f"{gg} {grp(st, name)} {model(mdl)} --LOCO=FALSE {rc(r)} --is_output_markerList_in_groupTest=TRUE {OUTP}", kind)
add("F_weights_noweight_stop", "groupfile", f"{g} {grp('bim', 'c1.w')} {model('q_cat')} --LOCO=FALSE --r.corr=1 --is_no_weight_in_groupTest=TRUE {OUTP}")
add("F_weights_wbeta_ignored", "groupfile", f"{g} {grp('bim', 'c1.w')} {model('q_cat')} --LOCO=FALSE --r.corr=0 --weights.beta=2,2 {OUTP}")
add("F_groupfile_missing", "groupfile", f"{g} --groupFile=@G@/nothere.txt {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("F_bgen_reversed_alleles", "groupfile", f"--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=ref-first {grp('bgenrev', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("F_bgen_reversed_alleles_skato", "groupfile", f"--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=ref-first {grp('bgenrev', 'c1.small')} {model('b_cat')} --LOCO=FALSE --r.corr=0 {OUTP}")
add("F_vcf_group_without_chr", "groupfile", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=GT --chrom=chr1 {grp('plain', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("F_pgen_group_bimstyle", "groupfile", f"--pgenPrefix=@D@/ex --AlleleOrder=ref-first {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("F_vcf_multi_chrom_group", "groupfile", f"--vcfFile=@D@/ex_c2.vcf.gz --vcfFileIndex=@D@/ex_c2.vcf.gz.csi --vcfField=GT --chrom=2 {grp('plain', 'all')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")

# ---------------------------------------------------------------- G: the genotype files
for fmt in ("plink", "pgen", "bgen", "vcf", "sav"):
    tag = "exP"
    if fmt in ("vcf", "sav"): gg, st = geno(fmt, 1, "GT", tag="exP")
    else: gg, st = geno(fmt, 1, tag=tag)
    for tr, mdl, r in (("q", "q_cat", "S"), ("b", "b_cat", "B")):
        add(f"G_permuted_{fmt}_{tr}_{'burden' if r == 'B' else 'skato'}", "genofile", f"{gg} {grp(st, 'c1.small')} {model(mdl)} --LOCO=FALSE {rc(r)} {OUTP}")
gg, st = geno("plink", tag="exS")
add("G_samples_missing_in_genotypes_plink", "genofile", f"{gg} {grp(st, 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_samples_missing_in_genotypes_plink_sparse", "genofile", f"{gg} {grp(st, 'c1.small')} {model('q_cat_sp')} {SPARSE} --LOCO=FALSE --r.corr=1 {OUTP}")
bg = "--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=ref-first"
add("G_bgen_samplefile_onecolumn", "genofile", f"{bg} --sampleFile=@D@/ex.samples.txt {grp('bgen', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=0 {OUTP}")
add("G_bgen_samplefile_bgenix", "genofile", f"{bg} --sampleFile=@D@/ex.sample {grp('bgen', 'c1.small')} {model('b_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_bgen_permuted_samplefile", "genofile", f"--bgenFile=@D@/exP.bgen --bgenFileIndex=@D@/exP.bgen.bgi --AlleleOrder=ref-first --sampleFile=@D@/exP.samples.txt {grp('bgen', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_bgen_alt_first_stop", "genofile", f"--bgenFile=@D@/ex.bgen --bgenFileIndex=@D@/ex.bgen.bgi --AlleleOrder=alt-first {grp('bgen', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_pgen_alt_first_stop", "genofile", f"--pgenPrefix=@D@/ex {grp('plain', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_plink_ref_first", "genofile", f"{g} --AlleleOrder=ref-first {grp('bim', 'c1.small')} {model('b_cat')} --LOCO=FALSE --r.corr=0 {OUTP}")
add("G_vcf_wrong_chrom", "genofile", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=GT --chrom=1 {grp('chr', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_vcf_no_chrom", "genofile", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=GT {grp('chr', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_vcf_no_index", "genofile", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/nothere.csi --vcfField=GT --chrom=chr1 {grp('chr', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_vcf_field_bad", "genofile", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=HDS --chrom=chr1 {grp('chr', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_plink_bed_missing", "genofile", f"--bedFile=@D@/nothere.bed --bimFile=@D@/ex.bim --famFile=@D@/ex.fam {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_model_missing", "genofile", f"{g} {grp('bim', 'c1.small')} --GMMATmodelFile=@M@/nothere.rda --varianceRatioFile={M}/q_cat/q_cat.varianceRatio.txt --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_ratiofile_missing", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat', False)} --varianceRatioFile=@M@/nothere.txt --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_ratiofile_absent_full", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat', False)} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_cate_mismatch_stop", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat8')} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_cat8_burden_q", "genofile", f"{g} {grp('bim', 'c1')} {model('q_cat8')} {CAT8} --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_cat8_skato_b", "genofile", f"{g} {grp('bim', 'c1')} {model('b_cat8')} {CAT8} --LOCO=FALSE --r.corr=0 {OUTP}")
add("G_loco_model_ratio_single_default_cut", "genofile", f"{g} {grp('bim', 'c1.small')} {model('b2_loco')} --LOCO=FALSE --r.corr=0 {OUTP}")
add("G_idstoinclude_plink", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --idstoIncludeFile=@D@/extra/ids_c1.txt --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_rangestoinclude_plink", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --rangestoIncludeFile=@D@/extra/ranges_c1.txt --LOCO=FALSE --r.corr=1 {OUTP}")
add("G_maxmissing_edges", "genofile", f"{g} {grp('bim', 'c1')} {model('b_cat')} --maxMissing=0.1 --LOCO=FALSE --r.corr=0 --is_output_markerList_in_groupTest=TRUE {OUTP}")
add("G_markers_per_chunk_small", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --markers_per_chunk=1000 --LOCO=FALSE --r.corr=1 --is_single_in_groupTest=TRUE {OUTP}")
add("G_bad_numeric_option", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --maxMAF_in_groupTest=abc --r.corr=1 {OUTP}")
add("G_bad_rcorr", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --r.corr=0.5 {OUTP}")
add("G_maxmaf_over_half", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --maxMAF_in_groupTest=0.6 --r.corr=1 {OUTP}")
add("G_markers_per_chunk_group_zero", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --markers_per_chunk_in_groupTest=0 --r.corr=1 {OUTP}")
add("G_groups_per_chunk_zero", "genofile", f"{g} {grp('bim', 'c1.small')} {model('q_cat')} --LOCO=FALSE --groups_per_chunk=0 --r.corr=1 {OUTP}")

# ---------------------------------------------------------------- H: refused with --groupFile (only the refusal is checked)
for cid, extra, mdl in (("condition", "--condition=1:1000:A:C", "q_cat"), ("firth", "--is_Firth_beta=TRUE --pCutoffforFirth=0.05", "b_cat"),
                        ("vcffilters", "", "q_cat"), ("subsample", "--subSampleFile=@D@/ex.samples.txt", "q_cat"),
                        ("nooverwrite", "--is_overwrite_output=FALSE", "q_cat"), ("maxMACER_over12", "--max_MAC_for_ER=20", "b_cat"),
                        ("condition_weights", "--condition=1:1000:A:C --weights_for_condition=1", "q_cat")):
    if cid == "vcffilters":
        add("H_refuse_vcffilters", "refuse", f"--vcfFile=@D@/ex_c1.vcf.gz --vcfFileIndex=@D@/ex_c1.vcf.gz.csi --vcfField=DS --chrom=chr1 --vcfFilters=DS>0.1 {grp('chr', 'c1.small')} {model(mdl)} --LOCO=FALSE --r.corr=1 {OUTP}", "refuse")
    else:
        add(f"H_refuse_{cid}", "refuse", f"{g} {grp('bim', 'c1.small')} {model(mdl)} {extra} --LOCO=FALSE --r.corr=0 {OUTP}", "refuse")

with open(sys.argv[1] if len(sys.argv) > 1 else "calls.tsv", "w") as f:
    for c in calls:
        f.write("\t".join(c) + "\n")
print(len(calls), "calls", sum(1 for c in calls if c[2] == "compare"), "compared", sum(1 for c in calls if c[2] == "refuse"), "refused")
