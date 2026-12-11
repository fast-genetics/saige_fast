#!/usr/bin/env python3
"""The step 2 calls of the held-out set: writes calls.tsv with the columns
  id, model, vr, arguments of step2_SPAtests.R, src
The runner adds --GMMATmodelFile=model/<model>.rda, --SAIGEOutputFile=out/<id>.txt, --nThreads=<n>, and
  vr = default : --varianceRatioFile=model/<model>.varianceRatio.txt
  vr = none    : no --varianceRatioFile
  vr = <file>  : --varianceRatioFile=model/<file>
src = fixed : the model and ratio file of SAIGE's step 1;  src = chain : the files saige_fast's step 1 wrote (the
expected output is always SAIGE's step 2 on SAIGE's step 1: a call with src=chain repeats a call of src=fixed).
Paths are relative to the set's directory. The random calls are drawn with a seed."""
import random

MAT = {"qSb": "b", "qSd": "d", "qFb": "b", "qFd": "d", "qFp": "c", "qFr": "b", "qFsub": "sub", "bFp": "c"}
LOCO_MODELS = {"qP", "bP", "qF", "bF", "qFc", "bFc", "qFc3", "qF0", "qFb", "qFd", "qFi", "qFr", "qFp", "bFp", "qFsub", "qFo", "qFm", "qFsk", "qNoOpt", "qFq", "qFx", "bFx"}
CATE3 = "--cateVarRatioMinMACVecExclude=5,10.5,20.5 --cateVarRatioMaxMACVecInclude=10.5,20.5"
def spa(x): return f"--sparseGRMFile=in/sp_{x}.mtx --sparseGRMSampleIDFile=in/sp_{x}.ids.txt"
def mat(m): return spa(MAT.get(m, "a"))
def loco(m, c): return f"--LOCO=TRUE --chrom={c}" if m in LOCO_MODELS else "--LOCO=FALSE"

def bed(c=None, f="hard"):
    return f"--bedFile=in/{f}.bed --bimFile=in/{f}.bim --famFile=in/{f}.fam" + (f" --chrom={c}" if c else "")
def pgen(c=None, f="p1"): return f"--pgenPrefix=in/{f} --AlleleOrder=ref-first" + (f" --chrom={c}" if c else "")
def bgen(c=None, f="b1", s=""): return f"--bgenFile=in/{f}.bgen --bgenFileIndex=in/{f}.bgen.bgi --AlleleOrder=ref-first" + s + (f" --chrom={c}" if c else "")
def vcf(c, fld="DS", f="v1"): return f"--vcfFile=in/{f}.vcf.gz --vcfFileIndex=in/{f}.vcf.gz.csi --vcfField={fld} --chrom={c}"
def sav(c, fld="DS"): return f"--savFile=in/s1.sav --savFileIndex=in/s1.sav.s1r --vcfField={fld} --chrom={c}"

calls = []
def add(i, m, vr, a, src="fixed"):
    assert i not in [x[0] for x in calls], i
    calls.append((i, m, vr, " ".join(a.split()), src))

# ---- models fitted on the sparse matrix: with and without a ratio file, PLINK 1
for m in ["qS", "bS", "qSs", "bSs", "qSb", "qSc", "bSc", "qSd", "qSm"]:
    add(f"bed_{m}", m, "none", f"{bed()} {loco(m, 1)} {mat(m)}")
for m in ["qS", "bS", "qSc", "bSc", "qSm", "qSb"]:
    add(f"bed_{m}_vr", m, "default", f"{bed()} {loco(m, 1)} {mat(m)}")
add("bed_qSs_vr", "qSs", "default", f"{bed()} --LOCO=FALSE {spa('a')}")                 # a ratio file that does not exist
add("bed_qS_loco", "qS", "none", f"{bed(2)} --LOCO=TRUE {spa('a')}")                   # LOCO asked, model without it
add("bed_qS_fast", "qS", "none", f"{bed()} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE")
add("bed_bS_fast_vr", "bS", "default", f"{bed()} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE")
add("bed_qSs_fast", "qSs", "none", f"{bed()} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE")
add("bed_bSs_fast_noadj", "bSs", "none", f"{bed()} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE --is_noadjCov=TRUE")
add("bed_qS_noadj", "qS", "none", f"{bed()} --LOCO=FALSE {spa('a')} --is_noadjCov=TRUE")
add("bed_qS_matb", "qS", "none", f"{bed()} --LOCO=FALSE {spa('b')}")                    # model fitted on matrix a, tested with b
add("bed_qS_rc", "qS", "none", f"{bed()} --LOCO=FALSE {spa('a')} --relatednessCutoff=0.2")
add("bed_bS_rc", "bS", "none", f"{bed()} --LOCO=FALSE {spa('b')} --relatednessCutoff=0.1")
add("bed_qS_nomat", "qS", "none", f"{bed()} --LOCO=FALSE")                              # a sparse-fitted model without the matrix
add("bed_qS_nomat_vr", "qS", "default", f"{bed()} --LOCO=FALSE")

# ---- models fitted on the full matrix, ratio file with the rows "sparse"
for m, c in [("qF", 1), ("bF", 2), ("qFc", 3), ("bFc", 1), ("qFc3", 2), ("qFb", 1), ("qFd", 2), ("qFi", 3), ("qFr", 1), ("qFp", 2),
             ("bFp", 1), ("qFsub", 3), ("qFo", 1), ("qFm", 2), ("qF0", 3), ("qFsk", 1), ("qNoOpt", 2), ("qFq", 3)]:
    extra = CATE3 if m == "qFc3" else ""
    add(f"bed_{m}", m, "default", f"{bed(c)} {loco(m, c)} {mat(m)} {extra}")
for m in ["qFn", "bFn", "qFcn"]:
    add(f"bed_{m}", m, "default", f"{bed()} --LOCO=FALSE {spa('a')}")
    add(f"bed_{m}_fast", m, "default", f"{bed()} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE")
    add(f"bed_{m}_fast_chr", m, "default", f"{bed(2)} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE --is_output_moreDetails=TRUE")
for m, c in [("qF", 1), ("bF", 2), ("qFc", 3), ("bFc", 1), ("qFc3", 2), ("qFb", 1), ("qFd", 2), ("qFi", 3), ("qFp", 1), ("qF0", 2), ("qFo", 3), ("qFm", 1), ("qFq", 2)]:
    extra = CATE3 if m == "qFc3" else ""
    add(f"bed_{m}_fast", m, "default", f"{bed(c)} {loco(m, c)} {mat(m)} --is_fastTest=TRUE {extra}")
for m, c in [("qF", 1), ("bF", 2), ("qFc", 3)]:
    add(f"bed_{m}_fast_noadj", m, "default", f"{bed(c)} {loco(m, c)} {mat(m)} --is_fastTest=TRUE --is_noadjCov=TRUE")
    add(f"bed_{m}_noadj", m, "default", f"{bed(c)} {loco(m, c)} {mat(m)} --is_noadjCov=TRUE")
# the ratio file and the matrix
for m, c in [("qF", 1), ("bF", 2)]:
    add(f"bed_{m}_vr_none", m, "none", f"{bed(c)} {loco(m, c)} {mat(m)}")
    add(f"bed_{m}_vr_none_fast", m, "none", f"{bed(c)} {loco(m, c)} {mat(m)} --is_fastTest=TRUE")
    add(f"bed_{m}_vr_1col", m, f"{m}.vr1col.txt", f"{bed(c)} {loco(m, c)} {mat(m)}")
    add(f"bed_{m}_vr_1col_fast", m, f"{m}.vr1col.txt", f"{bed(c)} {loco(m, c)} {mat(m)} --is_fastTest=TRUE")
    add(f"bed_{m}_vr_nosparse", m, f"{m}.vr_nosparse.txt", f"{bed(c)} {loco(m, c)} {mat(m)}")
    add(f"bed_{m}_vr_sparseonly", m, f"{m}.vr_sparseonly.txt", f"{bed(c)} {loco(m, c)} {mat(m)}")
    add(f"bed_{m}_vr_sparseonly_fast", m, f"{m}.vr_sparseonly.txt", f"{bed(c)} {loco(m, c)} {mat(m)} --is_fastTest=TRUE")
    add(f"bed_{m}_vr_empty", m, "empty.vr.txt", f"{bed(c)} {loco(m, c)} {mat(m)}")
    add(f"bed_{m}_nomat_vr", m, "default", f"{bed(c)} {loco(m, c)}")                   # a model with sparse rows, matrix not given
    add(f"bed_{m}_nomat_fast_noadj", m, "default", f"{bed(c)} {loco(m, c)} --is_fastTest=TRUE --is_noadjCov=TRUE")
    add(f"bed_{m}_nomat_fast", m, "default", f"{bed(c)} {loco(m, c)} --is_fastTest=TRUE")
add("bed_qFc_vr_trunc", "qFc", "qFc.vr_trunc.txt", f"{bed(1)} {loco('qFc', 1)} {spa('a')}")
add("bed_qFc_vr_1col", "qFc", "qFc.vr1col.txt", f"{bed(1)} {loco('qFc', 1)} {spa('a')}")
add("bed_qFc3_nocate_args", "qFc3", "default", f"{bed(1)} {loco('qFc3', 1)} {spa('a')}")     # categories of the file, default vectors
add("bed_qFc_cate3_args", "qFc", "default", f"{bed(1)} {loco('qFc', 1)} {spa('a')} {CATE3}")
add("bed_qFc_cate_one", "qFc", "default", f"{bed(2)} {loco('qFc', 2)} {spa('a')} --cateVarRatioMinMACVecExclude=10 --cateVarRatioMaxMACVecInclude=")
add("bed_qF_cate_args_on_plain", "qF", "default", f"{bed(2)} {loco('qF', 2)} {spa('a')} {CATE3}")
# models without sparse rows
for m in ["qP", "bP"]:
    add(f"bed_{m}_nomat", m, "default", f"{bed(1)} {loco(m, 1)}")
    add(f"bed_{m}_nomat_noadj", m, "default", f"{bed(2)} {loco(m, 2)} --is_noadjCov=TRUE")
    add(f"bed_{m}_nomat_fast_noadj", m, "default", f"{bed(1)} {loco(m, 1)} --is_fastTest=TRUE --is_noadjCov=TRUE")
    add(f"bed_{m}_nomat_fast", m, "default", f"{bed(1)} {loco(m, 1)} --is_fastTest=TRUE")
    add(f"bed_{m}_mat", m, "default", f"{bed(1)} {loco(m, 1)} {spa('a')}")
    add(f"bed_{m}_mat_vr_none", m, "none", f"{bed(1)} {loco(m, 1)} {spa('a')}")
    add(f"bed_{m}_mat_vr_none_fast", m, "none", f"{bed(1)} {loco(m, 1)} {spa('a')} --is_fastTest=TRUE")
    add(f"bed_{m}_nomat_vr_1col", m, f"{m}.vr1col.txt", f"{bed(1)} {loco(m, 1)}")
    add(f"bed_{m}_nomat_vr_1col_fast_noadj", m, f"{m}.vr1col.txt", f"{bed(1)} {loco(m, 1)} --is_fastTest=TRUE --is_noadjCov=TRUE")
    add(f"bed_{m}_mat_vr_1col", m, f"{m}.vr1col.txt", f"{bed(1)} {loco(m, 1)} {spa('a')}")
add("bed_qP_nomat_noloco_fast_noadj", "qP", "default", f"{bed()} --LOCO=FALSE --is_fastTest=TRUE --is_noadjCov=TRUE")
add("bed_bP_nomat_noloco_fast_noadj_more", "bP", "default", f"{bed()} --LOCO=FALSE --is_fastTest=TRUE --is_noadjCov=TRUE --is_output_moreDetails=TRUE")

# ---- an extreme effect (a variant on chromosome 1 explains the trait): p-values below the smallest double
for m in ["qFx", "bFx", "qSx", "bSx"]:
    vr = "default" if m[1] == "F" else "none"
    add(f"bed_{m}_c1", m, vr, f"{bed(1)} {loco(m, 1)} {mat(m)}")
    add(f"bed_{m}_c1_fast", m, vr, f"{bed(1)} {loco(m, 1)} {mat(m)} --is_fastTest=TRUE --is_output_moreDetails=TRUE")
    add(f"vcf_{m}_c1", m, vr, f"{vcf(1)} {loco(m, 1)} {mat(m)} --is_fastTest=TRUE")
    add(f"bgen_{m}_c1", m, vr, f"{bgen(1)} {loco(m, 1)} {mat(m)}")
add("bed_qFx_c2", "qFx", "default", f"{bed(2)} {loco('qFx', 2)} {spa('a')} --is_fastTest=TRUE")
add("bed_qFx_nomat", "qFx", "default", f"{bed(1)} {loco('qFx', 1)}")
# ---- the five genotype formats (PLINK 1 above), sparse matrix, with and without the fast test
for m, c in [("qF", 1), ("bF", 2), ("qFc", 3), ("bFc", 1), ("qS", 1), ("bS", 2)]:
    lc = loco(m, c)
    for fast in ("", " --is_fastTest=TRUE"):
        t = "_fast" if fast else ""
        add(f"pgen_{m}{t}", m, "default" if m[1] == "F" else "none", f"{pgen(c)} {lc} {mat(m)}{fast}")
        add(f"bgen_{m}{t}", m, "default" if m[1] == "F" else "none", f"{bgen(c)} {lc} {mat(m)}{fast}")
        add(f"vcf_{m}{t}", m, "default" if m[1] == "F" else "none", f"{vcf(c)} {lc} {mat(m)}{fast}")
        add(f"vcfgt_{m}{t}", m, "default" if m[1] == "F" else "none", f"{vcf(c, 'GT')} {lc} {mat(m)}{fast}")
        add(f"sav_{m}{t}", m, "default" if m[1] == "F" else "none", f"{sav(c)} {lc} {mat(m)}{fast}")
        add(f"savgt_{m}{t}", m, "default" if m[1] == "F" else "none", f"{sav(c, 'GT')} {lc} {mat(m)}{fast}")
# no matrix, the fast test without covariate adjustment, on every format
for m, c in [("qP", 1), ("bP", 2), ("qF", 3), ("bFc", 1)]:
    for fmt, g in [("pgen", pgen(c)), ("bgen", bgen(c)), ("vcf", vcf(c)), ("sav", sav(c, "GT"))]:
        add(f"{fmt}_{m}_nomat_fast_noadj", m, "default", f"{g} {loco(m, c)} --is_fastTest=TRUE --is_noadjCov=TRUE")
add("pgen_qF_hard_noloco", "qFn", "default", f"{pgen(None, 'p_hard')} --LOCO=FALSE {spa('a')} --is_fastTest=TRUE")
add("pgen_bF_perm_more", "bFn", "default", f"{pgen(None, 'p_perm')} --LOCO=FALSE {spa('a')} --is_output_moreDetails=TRUE")
add("bed_qF_perm_extra", "qF", "default", f"{bed(1, 'hard_perm')} --LOCO=TRUE {spa('a')}")
add("bed_bF_perm_extra_fast", "bF", "default", f"{bed(2, 'hard_perm')} --LOCO=TRUE {spa('a')} --is_fastTest=TRUE")
add("bgen_qF_noids_sample", "qF", "default", f"{bgen(1, 'b_noids', ' --sampleFile=in/s1col.txt')} --LOCO=TRUE {spa('a')} --is_fastTest=TRUE")
add("vcf_qF_sample_missing", "qF", "default", f"{vcf(1, 'DS', 'v_drop')} --LOCO=TRUE {spa('a')}")
add("vcf_bF_ids_fast", "bF", "default", f"{vcf(1)} --LOCO=TRUE {spa('a')} --is_fastTest=TRUE --idstoIncludeFile=in/ids_vcf.txt")
add("vcf_qF_ranges", "qF", "default", f"{vcf(1)} --LOCO=TRUE {spa('a')} --rangestoIncludeFile=in/r_c1.txt")
add("vcf_qFn_nochrom_loco_off", "qFn", "default", f"{vcf(1)} --LOCO=FALSE {spa('a')} --markers_per_chunk=1000")

# ---- the filters and options of step 2
OPT = [("minmaf", "--minMAF=0.02"), ("minmac", "--minMAC=5"), ("maxmiss", "--maxMissing=0.005"), ("spacut", "--SPAcutoff=1"),
       ("er8", "--max_MAC_for_ER=8"), ("er0", "--max_MAC_for_ER=0"), ("er12", "--max_MAC_for_ER=12"), ("er20", "--max_MAC_for_ER=20"),
       ("more", "--is_output_moreDetails=TRUE"), ("noadj", "--is_noadjCov=TRUE"), ("immean", "--impute_method=mean"),
       ("iminor", "--impute_method=minor"), ("rc05", "--relatednessCutoff=0.05"), ("rc2", "--relatednessCutoff=0.2"),
       ("rc9", "--relatednessCutoff=0.9"), ("minmac0", "--minMAC=0")]
for tag, o in OPT:
    add(f"opt_{tag}_qF", "qF", "default", f"{bed(1)} --LOCO=TRUE {spa('a')} {o} --is_fastTest=TRUE")
    add(f"opt_{tag}_bF", "bF", "default", f"{bed(2)} --LOCO=TRUE {spa('b')} {o}")
for tag, o in [("er8", "--max_MAC_for_ER=8"), ("spacut", "--SPAcutoff=0.5"), ("more", "--is_output_moreDetails=TRUE"), ("rc1", "--relatednessCutoff=0.1")]:
    add(f"opt_{tag}_bS", "bS", "none", f"{vcf(2, 'GT')} --LOCO=FALSE {spa('a')} {o}")
    add(f"opt_{tag}_qS", "qS", "none", f"{bgen(3)} --LOCO=FALSE {spa('a')} {o} --is_fastTest=TRUE")
for tag, o in [("minmaf", "--minMAF=0.01"), ("maxmiss", "--maxMissing=0.003 --minMAC=2")]:
    add(f"opt_{tag}_bS_sav", "bS", "none", f"{sav(1, 'GT')} --LOCO=FALSE {spa('a')} {o}")
    add(f"opt_{tag}_qF_pgen", "qF", "default", f"{pgen(2)} --LOCO=TRUE {spa('a')} {o}")
# out-of-range values SAIGE stops on
for tag, o in [("maf6", "--minMAF=0.6"), ("miss2", "--maxMissing=2"), ("mac0", "--minMAC=0.2"), ("spacut0", "--SPAcutoff=0.1"), ("chunk5", "--markers_per_chunk=5")]:
    add(f"stop_{tag}", "qF", "default", f"{bed(1)} --LOCO=TRUE {spa('a')} {o}")

# ---- the matrix and its ID file
add("mat_c_permuted_ids_qF", "qF", "default", f"{bed(1)} --LOCO=TRUE {spa('c')}")           # same people, ID file in another order
add("mat_c_permuted_ids_bF_fast", "bF", "default", f"{vcf(2)} --LOCO=TRUE {spa('c')} --is_fastTest=TRUE")
add("mat_c_permuted_ids_qFp", "qFp", "default", f"{bgen(1)} --LOCO=TRUE {spa('c')}")
add("mat_c_for_a_model", "qFp", "default", f"{bed(1)} --LOCO=TRUE {spa('a')}")             # model fitted with matrix c, tested with a
add("mat_sub_qF", "qF", "default", f"{bed(1)} --LOCO=TRUE {spa('sub')}")                   # people of the model missing from the matrix
add("mat_sub_bF_fast", "bF", "default", f"{pgen(2)} --LOCO=TRUE {spa('sub')} --is_fastTest=TRUE")
add("mat_sub_qS", "qS", "none", f"{bed(1)} --LOCO=FALSE {spa('sub')}")
add("mat_a_for_model_sub", "qFsub", "default", f"{bed(1)} --LOCO=TRUE {spa('a')} --is_fastTest=TRUE")   # people of the matrix not in the model
add("mat_sub_for_model_sub", "qFsub", "default", f"{bed(1)} --LOCO=TRUE {spa('sub')}")
add("mat_d_diag", "qFd", "default", f"{bed(1)} --LOCO=TRUE {spa('d')} --is_fastTest=TRUE")
add("mat_d_for_qF", "qF", "default", f"{bed(2)} --LOCO=TRUE {spa('d')}")
add("mat_b_for_qS", "qS", "none", f"{vcf(1)} --LOCO=FALSE {spa('b')} --is_fastTest=TRUE")
add("mat_ids_of_c_mtx_of_a", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_c.ids.txt")
add("mat_ids_of_sub_mtx_of_a", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_sub.ids.txt")
add("mat_ids_duplicated", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_dup.ids.txt")
add("mat_ids_unknown", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_unk.ids.txt")
add("mat_ids_short_lines", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_blank.ids.txt")
add("mat_mtx_truncated", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_trunc.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt")
add("mat_mtx_empty", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_empty.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt")
add("mat_mtx_missing", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_nonexistent.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt")
add("mat_ids_missing", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/sp_nonexistent.ids.txt")
add("mat_ids_arg_absent", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx")
add("mat_ids_only", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMSampleIDFile=in/sp_a.ids.txt")
add("mat_offdiag_shifted", "qF", "default", f"{bed(1)} --LOCO=TRUE --sparseGRMFile=in/sp_shift.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt")

# ---- the same calls through step 1 of saige_fast (chain): the expected output is SAIGE's
for base in ["bed_qS", "bed_bS", "bed_qSs", "bed_qF", "bed_bF", "bed_qFc", "bed_bFc", "bed_qFc3", "bed_qFn", "bed_qF_fast", "bed_bF_fast",
             "bed_qFc_fast", "bed_bFn_fast", "bed_qFb_fast", "bed_qFi", "bed_qFp_fast", "bed_qFo", "bed_qF0_fast", "bed_qFm_fast",
             "vcf_qF_fast", "pgen_bF_fast", "bgen_qFc_fast", "sav_bFc_fast", "vcfgt_qS", "sav_bS_fast", "bed_qP_nomat_fast_noadj", "bed_bP_nomat_fast_noadj",
             "bed_qP_nomat", "bed_bP_nomat", "bed_qF_nomat_fast_noadj", "bed_qF_vr_none_fast", "bed_qS_fast", "bed_qSb", "bed_qSd", "bed_qSc", "bed_qSm", "bed_qFd", "bed_qFr"]:
    r = [x for x in calls if x[0] == base]
    assert len(r) == 1, base
    i, m, vr, a, _ = r[0]
    add(f"chain_{base}", m, vr, a, "chain")

# ---- random option sets (seeded)
rnd = random.Random(20261211)
MODELS = ["qS", "bS", "qF", "bF", "qFc", "bFc", "qFn", "bFn", "qSc", "bSc", "qFb", "qFi", "bFp", "qSs", "qFo", "qFq", "qFcn"]
for k in range(24):
    m = rnd.choice(MODELS)
    c = rnd.choice([1, 2, 3])
    fmt = rnd.choice(["bed", "pgen", "bgen", "vcf", "vcfgt", "sav", "savgt"])
    g = {"bed": bed(c), "pgen": pgen(c), "bgen": bgen(c), "vcf": vcf(c), "vcfgt": vcf(c, "GT"), "sav": sav(c), "savgt": sav(c, "GT")}[fmt]
    x = mat(m) if rnd.random() < 0.85 else spa(rnd.choice(["a", "b", "c"]))
    o = []
    if rnd.random() < 0.5: o.append(f"--minMAF={rnd.choice([0.005, 0.01, 0.03])}")
    if rnd.random() < 0.5: o.append(f"--minMAC={rnd.choice([1, 3, 10])}")
    if rnd.random() < 0.3: o.append(f"--maxMissing={rnd.choice([0.002, 0.01, 0.05])}")
    if rnd.random() < 0.3: o.append(f"--SPAcutoff={rnd.choice([0.5, 1, 3])}")
    if rnd.random() < 0.4: o.append(f"--max_MAC_for_ER={rnd.choice([0, 2, 8, 10])}")
    if rnd.random() < 0.4: o.append("--is_output_moreDetails=TRUE")
    if rnd.random() < 0.3: o.append("--is_noadjCov=TRUE")
    if rnd.random() < 0.55: o.append("--is_fastTest=TRUE")
    if rnd.random() < 0.25: o.append(f"--impute_method={rnd.choice(['mean', 'minor'])}")
    if rnd.random() < 0.3: o.append(f"--relatednessCutoff={rnd.choice([0.02, 0.1, 0.3])}")
    if fmt in ("pgen", "bgen") and rnd.random() < 0.3: o.append("--markers_per_chunk=1000")
    vr = ("default" if m[1] == "F" else rnd.choice(["none", "default"])) if m != "qSs" else "none"
    cate = CATE3 if m == "qFc3" else ""
    add(f"rnd{k:02d}_{fmt}_{m}", m, vr, f"{g} {loco(m, c)} {x} {' '.join(o)} {cate}")

with open("calls.tsv", "w") as f:
    for r in calls: f.write("\t".join(r) + "\n")
print(len(calls), "step 2 calls,", sum(1 for r in calls if r[4] == "chain"), "of them chained")
