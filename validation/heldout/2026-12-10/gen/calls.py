#!/usr/bin/env python3
"""The calls of the held-out set: writes calls.tsv (id, model, arguments of step2_SPAtests.R
without the model, the output and the threads). Paths are relative to the set's directory.
The runner adds --GMMATmodelFile=model/<m>.rda --varianceRatioFile=model/<m>.varianceRatio.txt
--SAIGEOutputFile=out/<id>.txt --nThreads=<n>."""
import random, sys

V = lambda f: f"--vcfFile=in/{f}.vcf.gz --vcfFileIndex=in/{f}.vcf.gz.csi"
S = lambda f: f"--savFile=in/{f}.sav --savFileIndex=in/{f}.sav.s1r"
PG = lambda f: f"--pgenPrefix=in/{f} --AlleleOrder=ref-first"
BG = lambda f: f"--bgenFile=in/{f}.bgen --bgenFileIndex=in/{f}.bgen.bgi --AlleleOrder=ref-first"
calls = []
def c(i, m, a): calls.append((i, m, a))

# ---- VCF
c("vcf_q_ds_c1", "q", f"{V('v1')} --vcfField=DS --chrom=1")
c("vcf_b_ds_c2", "b", f"{V('v1')} --vcfField=DS --chrom=2")
c("vcf_q_gt_c1", "q", f"{V('v1')} --vcfField=GT --chrom=1")
c("vcf_b_gt_c3_more", "b", f"{V('v1')} --vcfField=GT --chrom=3 --is_output_moreDetails=TRUE")
c("vcf_q_imputed_info", "q", f"{V('v1')} --chrom=1 --is_imputed_data=TRUE --minInfo=0.6")
c("vcf_b_noloco_c2", "b", f"{V('v1')} --chrom=2 --LOCO=FALSE")
c("vcf_q_noloco_nochrom", "q", f"{V('v1')} --LOCO=FALSE")
c("vcf_q_no_index_arg", "q", "--vcfFile=in/v1.vcf.gz --chrom=1")
c("vcf_q_tbi_index", "q", "--vcfFile=in/v_tbi.vcf.gz --vcfFileIndex=in/v_tbi.vcf.gz.tbi --chrom=1")
c("vcf_q_ids_sorted", "q", f"{V('v1')} --chrom=1 --idstoIncludeFile=in/ids_vcf.txt")
c("vcf_q_ids_unsorted", "q", f"{V('v1')} --chrom=1 --idstoIncludeFile=in/ids_vcf_unsorted.txt")
c("vcf_b_ids_odd", "b", f"{V('v_odd')} --chrom=1 --idstoIncludeFile=in/ids_odd.txt")
c("vcf_q_ranges", "q", f"{V('v1')} --chrom=1 --rangestoIncludeFile=in/r_c1.txt")
c("vcf_q_ids_nomatch", "q", f"{V('v1')} --chrom=1 --idstoIncludeFile=in/ids_none.txt")
c("vcf_q_chunk7", "q", f"{V('v1')} --chrom=1 --markers_per_chunk=7")
c("vcf_q_big_chunk1000", "q", f"{V('v_big')} --chrom=1 --markers_per_chunk=1000")
c("vcf_b_big_ids_chunk1000", "b", f"{V('v_big')} --chrom=1 --idstoIncludeFile=in/ids_big.txt --markers_per_chunk=1000")
c("vcf_q_truncated_in_chrom", "q", f"{V('v_trunc30')} --chrom=1")
c("vcf_b_minmac5_er2", "b", f"{V('v1')} --chrom=1 --minMAC=5 --max_MAC_for_ER=2")
c("vcf_q_gt_maf_maxmiss", "q", f"{V('v1')} --vcfField=GT --chrom=2 --minMAF=0.02 --maxMissing=0.005")
c("vcf_q_gt_impmean", "q", f"{V('v1')} --vcfField=GT --chrom=1 --impute_method=mean")
c("vcf_b_impminor_zerod", "b", f"{V('v1')} --chrom=1 --impute_method=minor --dosage_zerod_cutoff=0.3 --dosage_zerod_MAC_cutoff=20")
c("vcf_q_chrname", "q", f"{V('v_chr')} --chrom=chr1")
c("vcf_q_chrname_mismatch", "q", f"{V('v_chr')} --chrom=1")
c("vcf_q_gtonly_field_ds", "q", f"{V('v_gtonly')} --vcfField=DS --chrom=1")
c("vcf_q_gtonly_field_gt", "q", f"{V('v_gtonly')} --vcfField=GT --chrom=1")
c("vcf_q_hds_only", "q", f"{V('v_hds')} --vcfField=DS --chrom=1")
c("vcf_q_odd_ds", "q", f"{V('v_odd')} --vcfField=DS --chrom=1")
c("vcf_b_odd_gt", "b", f"{V('v_odd')} --vcfField=GT --chrom=1")
c("vcf_q_odd_gt_noloco", "q", f"{V('v_odd')} --vcfField=GT --chrom=1 --LOCO=FALSE")
c("vcf_q_minmac0", "q", f"{V('v1')} --chrom=1 --minMAC=0")
c("vcf_q_alt_dot", "q", f"{V('v_altdot')} --chrom=1")
c("vcf_q_truncated", "q", f"{V('v_trunc')} --chrom=1")
c("vcf_q_plain_text", "q", "--vcfFile=in/v1.vcf --chrom=1")
c("vcf_q_sample_missing", "q", f"{V('v_drop')} --chrom=1")
c("vcf_q_field_gp", "q", f"{V('v1')} --vcfField=GP --chrom=1")
c("vcf_b_spacut05", "b", f"{V('v1')} --chrom=2 --SPAcutoff=0.5")
c("vcf_b_multi_gt", "b", f"{V('v_multi')} --vcfField=GT --chrom=1")
# ---- SAV
c("sav_q_ds_c1", "q", f"{S('s1')} --vcfField=DS --chrom=1")
c("sav_b_gt_c2", "b", f"{S('s1')} --vcfField=GT --chrom=2")
c("sav_q_no_index_arg", "q", "--savFile=in/s1.sav --chrom=1")
c("sav_q_wrong_index", "q", "--savFile=in/s1.sav --savFileIndex=in/s_odd.sav.s1r --chrom=1")
c("sav_b_odd_ds", "b", f"{S('s_odd')} --vcfField=DS --chrom=1")
c("sav_q_odd_gt", "q", f"{S('s_odd')} --vcfField=GT --chrom=1")
c("sav_q_ids", "q", f"{S('s1')} --chrom=1 --idstoIncludeFile=in/ids_vcf.txt")
c("sav_q_imputed_info", "q", f"{S('s1')} --chrom=1 --is_imputed_data=TRUE --minInfo=0.5")
c("sav_q_big_chunk1000", "q", f"{S('s_big')} --chrom=1 --markers_per_chunk=1000")
c("sav_q_truncated_in_chrom", "q", f"{S('s_trunc30')} --chrom=1")
c("sav_q_ranges", "q", f"{S('s1')} --chrom=1 --rangestoIncludeFile=in/r_c1.txt")
c("sav_q_truncated", "q", f"{S('s_trunc')} --chrom=1")
c("sav_b_noloco_more", "b", f"{S('s1')} --chrom=3 --LOCO=FALSE --is_output_moreDetails=TRUE")
# ---- PLINK 2
c("pgen_q_ds_c1", "q", f"{PG('p1')} --chrom=1")
c("pgen_b_ds_c2_more", "b", f"{PG('p1')} --chrom=2 --is_output_moreDetails=TRUE")
c("pgen_q_hard_c1", "q", f"{PG('p_hard')} --chrom=1")
c("pgen_b_hard_noloco_all", "b", f"{PG('p_hard')} --LOCO=FALSE")
c("pgen_q_allele_order_default", "q", "--pgenPrefix=in/p1 --chrom=1")
c("pgen_q_alt_first", "q", "--pgenPrefix=in/p1 --AlleleOrder=alt-first --chrom=1")
c("pgen_q_psam_fid", "q", f"{PG('p_fid')} --chrom=1")
c("pgen_q_ids", "q", f"{PG('p1')} --chrom=1 --idstoIncludeFile=in/ids_pgen.txt")
c("pgen_q_ranges", "q", f"{PG('p1')} --chrom=1 --rangestoIncludeFile=in/r_c1.txt")
c("pgen_q_unsorted_noloco", "q", f"{PG('p_uns')} --LOCO=FALSE")
c("pgen_q_unsorted_c2", "q", f"{PG('p_uns')} --chrom=2")
c("pgen_b_multi_c1", "b", f"{PG('p_multi')} --chrom=1")
c("pgen_q_multi_phased", "q", f"{PG('p_multiph')} --chrom=1")
c("pgen_q_multi_with_dosage", "q", f"{PG('p_mixdos')} --LOCO=FALSE")
c("pgen_q_lowercase_alleles", "q", f"{PG('p_lower')} --chrom=1")
c("pgen_q_pvar_zst_only", "q", f"{PG('p_zst')} --chrom=1")
c("pgen_q_truncated", "q", f"{PG('p_trunc')} --chrom=1")
c("pgen_q_imputed_flag", "q", f"{PG('p1')} --chrom=1 --is_imputed_data=TRUE --minInfo=0.5")
c("pgen_b_big_chunk1000_er10", "b", f"{PG('p_big')} --chrom=1 --markers_per_chunk=1000 --max_MAC_for_ER=10")
c("pgen_q_big_noloco_chunk1000", "q", f"{PG('p_big')} --LOCO=FALSE --markers_per_chunk=1000")
c("pgen_q_sample_missing", "q", f"{PG('p_drop')} --chrom=1")
c("pgen_q_hard_maxmiss", "q", f"{PG('p_hard')} --chrom=2 --maxMissing=0.009")
c("pgen_q_c3_minmaf", "q", f"{PG('p1')} --chrom=3 --minMAF=0.01")
# ---- BGEN
c("bgen_q_c1", "q", f"{BG('b1')} --chrom=1")
c("bgen_b_c2_more", "b", f"{BG('b1')} --chrom=2 --is_output_moreDetails=TRUE")
c("bgen_q_zstd_c3", "q", f"{BG('b_zstd')} --chrom=3")
c("bgen_q_allele_order_default", "q", "--bgenFile=in/b1.bgen --bgenFileIndex=in/b1.bgen.bgi --chrom=1")
c("bgen_q_noloco_all", "q", f"{BG('b1')} --LOCO=FALSE")
c("bgen_q_unsorted_noloco", "q", f"{BG('b_uns')} --LOCO=FALSE")
c("bgen_q_unsorted_c2", "q", f"{BG('b_uns')} --chrom=2")
c("bgen_q_noids_samplefile", "q", f"{BG('b_noids')} --sampleFile=in/s1col.txt --chrom=1")
c("bgen_q_noids_no_samplefile", "q", f"{BG('b_noids')} --chrom=1")
c("bgen_q_samplefile_4col", "q", f"{BG('b1')} --sampleFile=in/s4col.sample --chrom=1")
c("bgen_q_samplefile_4col_id2", "q", f"{BG('b1')} --sampleFile=in/s4col_wrong.sample --chrom=1")
c("bgen_q_samplefile_2col", "q", f"{BG('b1')} --sampleFile=in/s2col.txt --chrom=1")
c("bgen_q_samplefile_short", "q", f"{BG('b1')} --sampleFile=in/s1col_short.txt --chrom=1")
c("bgen_q_chr01_chrom1", "q", f"{BG('b_chr01')} --chrom=1")
c("bgen_q_chr01_chrom01", "q", f"{BG('b_chr01')} --chrom=01")
c("bgen_q_ids_loco", "q", f"{BG('b1')} --chrom=1 --idstoIncludeFile=in/ids_bgen.txt")
c("bgen_q_big_ids_loco_chunk1000", "q", f"{BG('b_big')} --chrom=1 --idstoIncludeFile=in/ids_big.txt --markers_per_chunk=1000")
c("bgen_q_big_ids_noloco_chunk1000", "q", f"{BG('b_big')} --LOCO=FALSE --idstoIncludeFile=in/ids_big.txt --markers_per_chunk=1000")
c("bgen_b_big_chunk1000", "b", f"{BG('b_big')} --chrom=1 --markers_per_chunk=1000")
c("bgen_q_big_ranges_noloco_chunk1000", "q", f"{BG('b_big')} --LOCO=FALSE --rangestoIncludeFile=in/r_big.txt --markers_per_chunk=1000")
c("bgen_q_truncated_in_chrom", "q", f"{BG('b_trunc30')} --chrom=1")
c("bgen_q_layout1_samplefile", "q", f"{BG('b_layout1')} --sampleFile=in/b_layout1.sample --chrom=1")
c("bgen_q_ids_noloco", "q", f"{BG('b1')} --LOCO=FALSE --idstoIncludeFile=in/ids_bgen.txt")
c("bgen_q_ranges_loco", "q", f"{BG('b1')} --chrom=1 --rangestoIncludeFile=in/r_c1.txt")
c("bgen_q_ranges_two_lines_noloco", "q", f"{BG('b1')} --LOCO=FALSE --rangestoIncludeFile=in/r_multi.txt")
c("bgen_q_ranges_other_chrom", "q", f"{BG('b1')} --chrom=1 --rangestoIncludeFile=in/r_c2.txt")
c("bgen_q_imputed_info", "q", f"{BG('b1')} --chrom=1 --is_imputed_data=TRUE --minInfo=0.7")
c("bgen_b_chunk9", "b", f"{BG('b1')} --chrom=1 --markers_per_chunk=9")
c("bgen_q_layout1", "q", f"{BG('b_layout1')} --chrom=1")
c("bgen_q_phased", "q", f"{BG('b_phased')} --chrom=1")
c("bgen_q_bits16", "q", f"{BG('b_bits16')} --chrom=1")
c("bgen_q_multiallelic_at30", "q", f"{BG('b_multi')} --chrom=1")
c("bgen_q_multiallelic_at1500_chunk1000", "q", f"{BG('b_multibig')} --chrom=1 --markers_per_chunk=1000")
c("bgen_q_ploidy1", "q", f"{BG('b_ploidy')} --chrom=1")
c("bgen_q_uncompressed", "q", f"{BG('b_nocomp')} --chrom=1")
c("bgen_q_truncated", "q", f"{BG('b_trunc')} --chrom=1")
c("bgen_q_sample_missing", "q", f"{BG('b_drop')} --chrom=1")
c("bgen_b_zerod_mean", "b", f"{BG('b1')} --chrom=1 --dosage_zerod_cutoff=0.35 --dosage_zerod_MAC_cutoff=15 --impute_method=mean")

# ---- option sets drawn at random (seed 31337), each format, both traits
rnd = random.Random(31337)
pool = [("--minMAF", ["0.005", "0.05"]), ("--minMAC", ["3", "10"]), ("--maxMissing", ["0.01", "0.5"]),
        ("--impute_method", ["mean", "minor"]), ("--markers_per_chunk", ["1000", "2000"]),
        ("--is_output_moreDetails", ["TRUE"]), ("--SPAcutoff", ["1", "3"]), ("--max_MAC_for_ER", ["0", "8"]),
        ("--dosage_zerod_cutoff", ["0", "0.5"]), ("--dosage_zerod_MAC_cutoff", ["3", "40"]),
        ("--is_imputed_data", ["TRUE"]), ("--minInfo", ["0.8"]), ("--LOCO", ["FALSE"])]
geno = {"vcf": lambda ch: f"{V('v1')} --chrom={ch} --vcfField={rnd.choice(['DS', 'GT'])}",
        "sav": lambda ch: f"{S('s1')} --chrom={ch} --vcfField={rnd.choice(['DS', 'GT'])}",
        "pgen": lambda ch: f"{PG(rnd.choice(['p1', 'p_hard']))} --chrom={ch}",
        "bgen": lambda ch: f"{BG(rnd.choice(['b1', 'b_zstd']))} --chrom={ch}"}
k = 0
for fmt in ("vcf", "sav", "pgen", "bgen"):
    for m in ("q", "b"):
        for rep in range(2):
            k += 1
            ch = rnd.choice(["1", "2", "3"])
            opts = rnd.sample(pool, rnd.choice([1, 3, 5]))
            a = geno[fmt](ch) + "".join(f" {o}={rnd.choice(v)}" for o, v in sorted(opts))
            c(f"rnd{k:02d}_{fmt}_{m}", m, a)

ids = [x[0] for x in calls]
assert len(ids) == len(set(ids))
with open(sys.argv[1] if len(sys.argv) > 1 else "calls.tsv", "w") as f:
    for i, m, a in calls: f.write(f"{i}\t{m}\t{a}\n")
print(len(calls), "calls")
