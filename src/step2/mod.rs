// SPDX-License-Identifier: GPL-3.0-or-later
//! SAIGE's step 2, the single-variant association tests (`SPAGMMATtest()` of SAIGE 1.5.3
//! without a sparse relationship matrix; the PLINK binary fileset here, the other genotype
//! formats in `source.rs` and the readers beside it): the score test of every
//! marker against the null model of step 1, with the saddlepoint approximation for a binary
//! trait and the exact test for its rarest variants, written as SAIGE writes its result file.
pub mod bgen;
pub mod er;
pub mod num;
pub mod pgen;
pub mod source;
pub mod spa;
pub mod vcf;

use fast_base::fread::{parse_double_regular, Version};
use fast_rlib::nmath::pchisq;
use fast_rlib::nmath::qnorm;
use fast_rstats::serialize::{read_rda, Robj};
use num::{accu, chisq1_sf, dot, dot_loop, dot_loop_by, fmt_e6, fmt_g, fmt_logp, gemv, gemv_into, mean};
use std::collections::HashMap;
use std::io::{Read, Seek, SeekFrom, Write};

pub const HELP: &str = "  saige_fast SPAtests <genotype file> --GMMATmodelFile=<.rda> --varianceRatioFile=<file> --SAIGEOutputFile=<file> [options]
      Step 2 of SAIGE 1.5.3 (step2_SPAtests.R), the single-variant tests: the result file of SAIGE.
      The model and the variance ratios are those of step 1, from SAIGE or from saige_fast fitNULLGLMM.
      The genotype file, with SAIGE's options:
      --bedFile=<.bed> [--bimFile --famFile]                        a PLINK 1 fileset
      --pgenPrefix=<prefix>                                         a PLINK 2 fileset (<prefix>.pgen, .pvar, .psam); needs --AlleleOrder=ref-first
      --bgenFile=<.bgen> --bgenFileIndex=<.bgen.bgi> [--sampleFile] BGEN with the index of bgenix
      --vcfFile=<.vcf.gz> --vcfFileIndex=<.vcf.gz.csi> --vcfField=GT|DS (DS)   a bgzip-compressed VCF with a CSI index; needs --chrom
      --savFile=<.sav> --savFileIndex=<.sav.s1r> --vcfField=GT|DS (DS)         a SAV file with its S1R index; needs --chrom
      The other options have SAIGE's names and defaults:
      --AlleleOrder=alt-first|ref-first (alt-first), --chrom, --LOCO (TRUE), --minMAF (0), --minMAC (0.5),
      --maxMissing (0.15), --minInfo (0), --impute_method=best_guess|mean|minor, --SPAcutoff (2),
      --max_MAC_for_ER (4), --dosage_zerod_cutoff (0.2), --dosage_zerod_MAC_cutoff (10), --is_noadjCov (FALSE),
      --is_imputed_data (FALSE), --is_output_moreDetails (FALSE), --markers_per_chunk (10000), --idstoIncludeFile,
      --rangestoIncludeFile, --nThreads (1)
      Not ported, and refused when asked for: BCF and VCF files that are not bgzip-compressed, --vcfFilters,
      set-based tests (--groupFile), a sparse relationship matrix, conditioning, Firth estimates, --is_fastTest,
      sample subsets, the X chromosome rewrite for males, restarting an interrupted run.";

/// The null model as step 2 uses it (`ReadModel()` and `setSAIGEobjInCPP()`).
pub struct Model {
    pub binary: bool,
    pub n: usize,
    pub p: usize,
    pub tau: [f64; 2],
    pub sample_ids: Vec<String>,
    pub y: Vec<f64>,
    /// n x p by columns
    pub x: Vec<f64>,
    pub mu: Vec<f64>,
    pub mu2: Vec<f64>,
    pub res: Vec<f64>,
    /// p x n
    pub xv: Vec<f64>,
    pub xvx: Vec<f64>,
    /// n x p
    pub xxvx_inv: Vec<f64>,
    /// n x p
    pub xvx_inv_xv: Vec<f64>,
    pub s_a: Vec<f64>,
    pub case_idx: Vec<usize>,
    pub ctrl_idx: Vec<usize>,
    pub sum_mu2: f64,
    pub sum_res: f64,
}

fn field<'a>(o: &'a Robj, name: &str) -> Result<&'a Robj, String> { o.get(name).ok_or_else(|| format!("the model file has no {name}")) }
fn nums(o: &Robj, name: &str) -> Result<Vec<f64>, String> { field(o, name)?.to_f64().ok_or_else(|| format!("{name} of the model file is not numeric")) }

/// `getChromNumber(chrom)`: the number in the chromosome's name, if it has one.
fn chrom_number(chrom: &str) -> Option<f64> {
    // gsub("CHR", "", x, ignore.case = TRUE), then every character that is not a digit or a point
    let mut s = String::new();
    let b = chrom.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if i + 3 <= b.len() && b[i..i + 3].eq_ignore_ascii_case(b"chr") { i += 3; continue; }
        s.push(b[i] as char);
        i += 1;
    }
    let digits: String = s.chars().filter(|c| c.is_ascii_digit() || *c == '.').collect();
    digits.parse::<f64>().ok()
}

impl Model {
    pub fn load(path: &str, chrom: &str, loco: bool) -> Result<Model, String> {
        let bytes = std::fs::read(path).map_err(|_| format!("GMMATmodelFile {path} does not exist"))?;
        let (_, objs) = read_rda(&bytes).map_err(|e| format!("{path}: {e}"))?;
        let m = &objs.first().ok_or_else(|| format!("{path} holds no object"))?.1;
        let trait_type = field(m, "traitType")?.as_strs().and_then(|s| s[0].as_str().map(|s| s.to_string())).ok_or("traitType of the model file is not text")?;
        let binary = match trait_type.as_str() { "binary" => true, "quantitative" => false, t => return Err(format!("a model of trait type {t} is not ported: binary and quantitative are")) };
        let theta = nums(m, "theta")?;
        let y = nums(m, "y")?;
        let n = y.len();
        let xo = field(m, "X")?;
        let x = xo.to_f64().ok_or("X of the model file is not numeric")?;
        let p = x.len() / n.max(1);
        let sample_ids: Vec<String> = field(m, "sampleID")?.as_strs().ok_or("sampleID of the model file is not text")?.iter().map(|s| s.as_str().unwrap_or("NA").to_string()).collect();
        let model_loco = field(m, "LOCO")?.as_lgl().map(|v| v[0] == 1).unwrap_or(false);
        // which fit: the one without the chromosome, or the overall one
        let mut src: &Robj = m;
        if loco {
            if !model_loco {
                return Err("LOCO is TRUE but the null model file .rda does not contain LOCO results. In order to apply Leave-one-chromosome-out, please run Step 1 using LOCO. Otherwise, please set LOCO=FALSE in Step 2".to_string());
            }
            if chrom.is_empty() { return Err("chrom needs to be specified in order to apply Leave-one-chromosome-out on gene- or region-based tests".to_string()); }
            if let Some(c) = chrom_number(chrom) {
                if (1.0..=22.0).contains(&c) {
                    if c.fract() != 0.0 { return Err(format!("--chrom={chrom}: not a chromosome")); }
                    let list = field(m, "LOCOResult")?.as_list().ok_or("LOCOResult of the model file is not a list")?;
                    let entry = list.get(c as usize - 1).ok_or("LOCOResult of the model file is too short")?;
                    if entry.get("fitted.values").is_none() {
                        return Err(format!("the model has no fit without chromosome {} (step 1 saw no markers on it): SAIGE cannot test it with LOCO=TRUE either", c as usize));
                    }
                    src = entry;
                }
            }
        }
        let mu = nums(src, "fitted.values")?;
        let res = nums(src, "residuals")?;
        let nk = field(src, "obj.noK")?;
        let tau = [theta[0], theta[1]];
        let mu2: Vec<f64> = if binary { mu.iter().map(|&m| m * (1.0 - m)).collect() } else { vec![(1.0 / tau[0]) * 1.0; n] };
        let case_idx: Vec<usize> = (0..n).filter(|&i| y[i] == 1.0).collect();
        let ctrl_idx: Vec<usize> = (0..n).filter(|&i| y[i] == 0.0).collect();
        let (sum_mu2, sum_res) = (accu(&mu2), accu(&res));
        Ok(Model { binary, n, p, tau, sample_ids, y, x, mu, mu2, res, xv: nums(nk, "XV")?, xvx: nums(nk, "XVX")?, xxvx_inv: nums(nk, "XXVX_inv")?,
                   xvx_inv_xv: nums(nk, "XVX_inv_XV")?, s_a: nums(nk, "S_a")?, case_idx, ctrl_idx, sum_mu2, sum_res })
    }
}

/// The variance ratios of step 1 (`Get_Variance_Ratio()` without a sparse matrix).
pub struct Ratios { pub null: Vec<f64>, pub null_noxadj: Vec<f64> }

fn read_ratios(path: &str) -> Result<Ratios, String> {
    if path.is_empty() { return Ok(Ratios { null: vec![1.0], null_noxadj: vec![1.0] }); }
    let text = std::fs::read_to_string(path).map_err(|_| format!("varianceRatioFile is specified but the file {path} does not exist\n"))?;
    let rows: Vec<Vec<&str>> = text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split_whitespace().collect()).collect();
    let val = |t: &str| -> Result<f64, String> { match parse_double_regular(t.as_bytes(), b'.', Version::V1_18_6_1) { Some((v, used)) if used == t.len() => Ok(v), _ => Err(format!("{path}: not a number: {t}")) } };
    if rows.iter().all(|r| r.len() == 3) {
        if rows.iter().any(|r| r[1] == "sparse") { return Err("the variance ratios were estimated with a sparse relationship matrix: step 2 with one is not ported yet".to_string()); }
        let pick = |kind: &str| -> Result<Vec<f64>, String> { rows.iter().filter(|r| r[1] == kind).map(|r| val(r[0])).collect() };
        Ok(Ratios { null: pick("null")?, null_noxadj: pick("null_noXadj")? })
    } else {
        let v: Vec<f64> = rows.iter().map(|r| val(r[0])).collect::<Result<_, _>>()?;
        Ok(Ratios { null: v, null_noxadj: Vec::new() })
    }
}

#[derive(Clone)]
pub struct Opts {
    /// the PLINK fileset; empty when another format is given
    pub bed: String,
    pub bgen: String,
    pub bgen_index: String,
    pub sample_file: String,
    pub vcf: String,
    pub vcf_index: String,
    pub vcf_field: String,
    pub sav: String,
    pub sav_index: String,
    /// `--pgenPrefix`: the PLINK 2 fileset without its extensions
    pub pgen: String,
    pub bim: String,
    pub fam: String,
    pub alt_first: bool,
    pub chrom: String,
    pub loco: bool,
    pub min_maf: f64,
    pub min_mac: f64,
    pub min_info: f64,
    pub max_missing: f64,
    pub impute: String,
    pub model_file: String,
    pub vr_file: String,
    pub out: String,
    pub chunk: usize,
    pub more: bool,
    pub imputed: bool,
    pub spa_cutoff: f64,
    pub zerod_cutoff: f64,
    pub zerod_mac_cutoff: f64,
    pub max_mac_er: f64,
    pub noadj: bool,
    pub ids_file: String,
    pub ranges_file: String,
    pub threads: usize,
    pub cate_min: Vec<f64>,
    pub cate_max: Vec<f64>,
}

fn logical(v: &str, name: &str) -> Result<bool, String> {
    match v { "TRUE" | "T" | "true" | "True" => Ok(true), "FALSE" | "F" | "false" | "False" => Ok(false), _ => Err(format!("--{name}={v}: TRUE or FALSE is needed")) }
}

pub fn parse(mut a: HashMap<String, String>) -> Result<Opts, String> {
    let mut take = |k: &str| a.remove(k);
    let (bgen, bgen_index, sample_file) = (take("bgenFile").unwrap_or_default(), take("bgenFileIndex").unwrap_or_default(), take("sampleFile").unwrap_or_default());
    let (vcf, vcf_index, vcf_field) = (take("vcfFile").unwrap_or_default(), take("vcfFileIndex").unwrap_or_default(), take("vcfField").unwrap_or_else(|| "DS".to_string()));
    let (sav, sav_index) = (take("savFile").unwrap_or_default(), take("savFileIndex").unwrap_or_default());
    let pgen = take("pgenPrefix").unwrap_or_default();
    for k in ["groupFile", "sparseGRMFile", "sparseGRMSampleIDFile",
              "condition", "subSampleFile", "sampleFile_male", "X_PARregion"] {
        if let Some(v) = take(k) { if !v.is_empty() { return Err(format!("--{k} is not ported yet: step 2 makes the single-variant tests, without a sparse matrix, conditioning or a subset of the samples")); } }
    }
    for k in ["is_Firth_beta", "is_fastTest", "is_rewrite_XnonPAR_forMales", "is_single_in_groupTest", "is_no_weight_in_groupTest", "is_output_markerList_in_groupTest"] {
        if let Some(v) = take(k) { if logical(&v, k)? { return Err(format!("--{k}=TRUE is not ported yet")); } }
    }
    if let Some(v) = take("is_overwrite_output") { if !logical(&v, "is_overwrite_output")? { return Err("--is_overwrite_output=FALSE (restarting an interrupted run) is not ported: the output file is always written anew".to_string()); } }
    if let Some(v) = take("vcfFilters") { if !v.is_empty() { return Err("--vcfFilters is not ported yet".to_string()); } }
    for k in ["minGroupMAC_in_BurdenTest", "groups_per_chunk", "maxMAF_in_groupTest", "maxMAC_in_groupTest", "annotation_in_groupTest", "relatednessCutoff",
              "MACCutoff_to_CollapseUltraRare", "markers_per_chunk_in_groupTest", "pCutoffforFirth", "weights.beta"] { let _ = take(k); }
    let bed = take("bedFile").unwrap_or_default();
    if bed.is_empty() && bgen.is_empty() && vcf.is_empty() && sav.is_empty() && pgen.is_empty() { return Err("a genotype file is required: --bedFile, --pgenPrefix, --bgenFile, --vcfFile or --savFile".to_string()); }
    let swap = |ext: &str| -> String { match bed.strip_suffix("bed") { Some(s) => format!("{s}{ext}"), None => bed.clone() } };
    let bim = take("bimFile").filter(|s| !s.is_empty()).unwrap_or_else(|| swap("bim"));
    let fam = take("famFile").filter(|s| !s.is_empty()).unwrap_or_else(|| swap("fam"));
    let num = |v: Option<String>, name: &str, d: f64| -> Result<f64, String> { match v { Some(s) => s.parse::<f64>().map_err(|_| format!("--{name}={s}: a number is needed")), None => Ok(d) } };
    let flag = |v: Option<String>, name: &str, d: bool| -> Result<bool, String> { match v { Some(s) => logical(&s, name), None => Ok(d) } };
    let list = |v: Option<String>, name: &str, d: Vec<f64>| -> Result<Vec<f64>, String> { match v { Some(s) => s.split(',').filter(|t| !t.is_empty()).map(|t| t.trim().parse::<f64>().map_err(|_| format!("{name} is not numeric\n"))).collect(), None => Ok(d) } };
    let order = take("AlleleOrder").unwrap_or_else(|| "alt-first".to_string());
    let alt_first = match order.as_str() { "alt-first" => true, "ref-first" => false, o => return Err(format!("--AlleleOrder={o}: alt-first or ref-first")) };
    let impute = take("impute_method").unwrap_or_else(|| "best_guess".to_string());
    if !matches!(impute.as_str(), "best_guess" | "mean" | "minor") { return Err("impute_method should be 'best_guess', 'mean' or 'minor'.".to_string()); }
    let o = Opts {
        bed, bim, fam, alt_first, bgen, bgen_index, sample_file, vcf, vcf_index, vcf_field, sav, sav_index, pgen,
        chrom: take("chrom").unwrap_or_default(),
        loco: flag(take("LOCO"), "LOCO", true)?,
        min_maf: num(take("minMAF"), "minMAF", 0.0)?,
        min_mac: num(take("minMAC"), "minMAC", 0.5)?,
        min_info: num(take("minInfo"), "minInfo", 0.0)?,
        max_missing: num(take("maxMissing"), "maxMissing", 0.15)?,
        impute,
        model_file: take("GMMATmodelFile").ok_or("--GMMATmodelFile is required")?,
        vr_file: take("varianceRatioFile").unwrap_or_default(),
        out: take("SAIGEOutputFile").filter(|s| !s.is_empty()).ok_or("Argument of 'OutputFile' is required.")?,
        chunk: {
            let c = num(take("markers_per_chunk"), "markers_per_chunk", 10000.0)?;
            if c < 1000.0 { return Err("markers_per_chunk should be a numeric value greater than or equal to 1000".to_string()); }
            c as usize
        },
        more: flag(take("is_output_moreDetails"), "is_output_moreDetails", false)?,
        imputed: flag(take("is_imputed_data"), "is_imputed_data", false)?,
        spa_cutoff: num(take("SPAcutoff"), "SPAcutoff", 2.0)?,
        zerod_cutoff: num(take("dosage_zerod_cutoff"), "dosage_zerod_cutoff", 0.2)?,
        zerod_mac_cutoff: num(take("dosage_zerod_MAC_cutoff"), "dosage_zerod_MAC_cutoff", 10.0)?,
        max_mac_er: num(take("max_MAC_for_ER"), "max_MAC_for_ER", 4.0)?,
        noadj: flag(take("is_noadjCov"), "is_noadjCov", false)?,
        ids_file: take("idstoIncludeFile").unwrap_or_default(),
        ranges_file: take("rangestoIncludeFile").unwrap_or_default(),
        threads: num(take("nThreads"), "nThreads", 1.0)?.max(1.0) as usize,
        cate_min: list(take("cateVarRatioMinMACVecExclude"), "cateVarRatioMinMACVecExclude", vec![10.5, 20.5])?,
        cate_max: list(take("cateVarRatioMaxMACVecInclude"), "cateVarRatioMaxMACVecInclude", vec![20.5])?,
    };
    // checkArgsListNumeric: checkArgNumeric(dosage_zerod_MAC_cutoff, ..., dosage_zerod_cutoff, 100)
    // the checks of checkArgsListNumeric before it, in its order (SAIGE stops before anything is read)
    let range = |v: f64, name: &str, lo: f64, hi: Option<f64>| -> Result<(), String> {
        if v.is_nan() { return Err(format!("{name} should be a numeric value.")); }
        if v < lo { return Err(format!("{name} should be a numeric value greater than or equal to {lo}\n")); }
        if let Some(hi) = hi { if v > hi { return Err(format!("{name} should be a numeric value less than or equal to {hi}\n")); } }
        Ok(())
    };
    range(o.max_missing, "max_missing", 0.0, Some(1.0))?;
    range(o.min_mac, "min_MAC", 0.5, None)?;
    range(o.min_maf, "min_MAF", 0.0, Some(0.5))?;
    range(o.min_info, "min_Info", 0.0, Some(1.0))?;
    range(o.spa_cutoff, "SPAcutoff", 0.5, None)?;
    range(o.zerod_cutoff, "dosage_zerod_cutoff", 0.0, Some(0.5))?;
    if o.zerod_mac_cutoff < o.zerod_cutoff { return Err(format!("dosage_zerod_MAC_cutoff should be a numeric value greater than or equal to {}\n", o.zerod_cutoff)); }
    if o.zerod_mac_cutoff > 100.0 { return Err("dosage_zerod_MAC_cutoff should be a numeric value less than or equal to 100\n".to_string()); }
    range(o.max_mac_er, "max_MAC_use_ER", 0.0, None)?;
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    Ok(o)
}

/// A line of the marker table, as PLINK.cpp splits it (at every single tab or space).
pub(crate) struct BimLine { pub(crate) chr: String, pub(crate) id: String, pub(crate) pos: i64, pub(crate) a5: String, pub(crate) a6: String }

fn read_bim(path: &str) -> Result<Vec<BimLine>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut v = Vec::new();
    for (k, line) in text.lines().enumerate() {
        if line.is_empty() { continue; }
        let f: Vec<&str> = line.split(['\t', ' ']).collect();
        if f.len() < 6 { return Err(format!("{path}, line {}: six columns are needed", k + 1)); }
        let last = f[5].replace('\r', "");
        let pos: i64 = f[3].trim().parse().map_err(|_| format!("{path}, line {}: the position {} is not a whole number", k + 1, f[3]))?;
        v.push(BimLine { chr: f[0].to_string(), id: f[1].to_string(), pos, a5: f[4].to_ascii_uppercase(), a6: last.to_ascii_uppercase() });
    }
    Ok(v)
}

/// The markers to test in SAIGE's order: `setGenoInput()` sorts the table by the marker ID
/// and `SPAGMMATtest()` then by chromosome and position (ties keep the order of the IDs);
/// chromosomes are compared as numbers when every one is a whole number, as text otherwise.
pub(crate) fn marker_order(bim: &[BimLine], o: &Opts) -> Result<Vec<(String, Vec<usize>)>, String> {
    let numeric = bim.iter().all(|b| !b.chr.is_empty() && b.chr.len() <= 9 && b.chr.bytes().all(|c| c.is_ascii_digit()));
    let chr_text = |b: &BimLine| -> String { if numeric { b.chr.parse::<u64>().unwrap().to_string() } else { b.chr.clone() } };
    let mut idx: Vec<usize> = (0..bim.len()).collect();
    if !o.chrom.is_empty() { idx.retain(|&i| chr_text(&bim[i]) == o.chrom); }
    idx.sort_by(|&a, &b| bim[a].id.as_bytes().cmp(bim[b].id.as_bytes()));
    if !o.ranges_file.is_empty() {
        // SAIGE applies ranges to VCF input only and is left without markers for a PLINK fileset
        idx.clear();
    } else if !o.ids_file.is_empty() {
        let text = std::fs::read_to_string(&o.ids_file).map_err(|e| format!("cannot read {}: {e}", o.ids_file))?;
        let want: std::collections::HashSet<&str> = text.lines().map(|l| l.trim()).filter(|l| !l.is_empty()).collect();
        idx.retain(|&i| want.contains(bim[i].id.as_str()));
    }
    if numeric {
        idx.sort_by(|&a, &b| (bim[a].chr.parse::<u64>().unwrap(), bim[a].pos).cmp(&(bim[b].chr.parse::<u64>().unwrap(), bim[b].pos)));
    } else {
        idx.sort_by(|&a, &b| (bim[a].chr.as_bytes(), bim[a].pos).cmp(&(bim[b].chr.as_bytes(), bim[b].pos)));
    }
    if o.loco { idx.retain(|&i| chr_text(&bim[i]) == o.chrom); }
    // splitMarker: chunks within each chromosome, the chromosomes in their order of first appearance
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for &i in &idx {
        let c = chr_text(&bim[i]);
        match groups.iter_mut().find(|g| g.0 == c) { Some(g) => g.1.push(i), None => groups.push((c, vec![i])) }
    }
    Ok(groups)
}

/// What the tests of one marker write.
pub struct Line { pub text: String }

/// One marker as a reader of dosages hands it over: what SAIGE's `getOneMarker` returns.
pub struct Variant {
    pub chr: String,
    /// the position as SAIGE prints it
    pub pos: String,
    pub id: String,
    /// the two alleles in the order of the columns Allele1 and Allele2
    pub allele1: String,
    pub allele2: String,
    /// frequency and count of Allele2 over the samples with a genotype, as the reader computes them
    pub alt_freq: f64,
    pub alt_counts: f64,
    pub missing_rate: f64,
    /// the imputation information of the marker (1 where the format has none)
    pub info: f64,
    /// the dosage of Allele2 of every sample of the model, in the order of the model
    pub g: Vec<f64>,
    /// the samples without a genotype (places in `g`, ascending)
    pub missing: Vec<usize>,
}

struct Meta<'a> { chr: &'a str, pos: &'a str, id: &'a str, allele1: &'a str, allele2: &'a str }
struct Groups { case_mean: f64, ctrl_mean: f64, case_hom: f64, case_het: f64, ctrl_hom: f64, ctrl_het: f64 }

/// Vectors of the score test, kept between markers.
#[derive(Default)]
pub struct Work {
    x1: Vec<f64>, a1: Vec<f64>, res1: Vec<f64>, b: Vec<f64>, gt: Vec<f64>,
    /// of a marker given as dosages: the carriers, their values, the values of the cases or of the controls
    nonzero: Vec<usize>, g1: Vec<f64>, d: Vec<f64>,
    /// of a marker that gets the saddlepoint approximation: the genotypes adjusted for the covariates
    prod: Vec<f64>, adj: Vec<f64>,
}

/// What a thread keeps between markers.
#[derive(Default)]
struct Scratch { codes: Vec<u8>, nonzero: Vec<usize>, g1: Vec<f64>, work: Work }

pub struct Ctx<'a> {
    pub(crate) m: &'a Model,
    pub(crate) o: &'a Opts,
    pub(crate) ratios: &'a Ratios,
    pub(crate) cate_max: Vec<f64>,
    /// for every sample of the model its place in the fileset
    pub(crate) pos_in_fam: &'a [usize],
    /// for every sample of the model: 0 a control, 1 a case, 2 neither (a quantitative trait: 0)
    pub(crate) group: &'a [u8],
    pub(crate) tol1: f64,
}

struct Score { beta: f64, se: f64, pval_str: String, pval: f64, islog: bool, tstat: f64, var1: f64, var2: f64 }

impl Ctx<'_> {
    fn var_ratio(&self, mac: f64) -> f64 {
        let v = if self.o.noadj { &self.ratios.null_noxadj } else { &self.ratios.null };
        if self.ratios.null.len() == 1 { return v[0]; }
        // assignVarianceRatio
        let (mut val, mut has) = (f64::NAN, false);
        for i in 0..self.cate_max.len() {
            if mac <= self.cate_max[i] && mac > self.o.cate_min[i] { val = v[i]; has = true; }
        }
        if !has && mac <= self.o.cate_min[0] { val = v[0]; has = true; }
        if !has && mac > *self.cate_max.last().unwrap() { val = *v.last().unwrap(); }
        val
    }

    fn finish(&self, s: f64, var2: f64, ratio: f64) -> Score {
        let var1 = var2 * ratio;
        let mut stat = s * s / var1;
        let mut pval;
        if var1 <= f64::MIN_POSITIVE {
            pval = 1.0;
        } else if !stat.is_nan() && stat.is_finite() {
            pval = chisq1_sf(stat);
        } else {
            pval = 1.0;
            stat = 0.0;
        }
        let (pval_str, islog);
        if pval != 0.0 {
            pval_str = fmt_e6(pval);
            islog = false;
        } else {
            let logp = pchisq(stat, 1.0, false, true);
            pval_str = fmt_logp(logp);
            pval = logp;
            islog = true;
        }
        let beta = s / var1;
        Score { beta, se: beta.abs() / stat.abs().sqrt(), pval_str, pval, islog, tstat: s, var1, var2 }
    }

    /// `scoreTestFast`
    fn score_fast(&self, g1: &[f64], idx: &[usize], ratio: f64, w: &mut Work) -> Score {
        let (m, k, p, n) = (self.m, idx.len(), self.m.p, self.m.n);
        let Work { x1, a1, res1, b, gt, .. } = w;
        x1.resize(k * p, 0.0);
        a1.resize(k * p, 0.0);
        res1.resize(k, 0.0);
        b.resize(k, 0.0);
        gt.resize(k, 0.0);
        for j in 0..p {
            let (xc, ac) = (&m.x[j * n..(j + 1) * n], &m.xvx_inv_xv[j * n..(j + 1) * n]);
            let (xo, ao) = (&mut x1[j * k..(j + 1) * k], &mut a1[j * k..(j + 1) * k]);
            for (r, &i) in idx.iter().enumerate() { xo[r] = xc[i]; ao[r] = ac[i]; }
        }
        for (r, &i) in idx.iter().enumerate() { res1[r] = m.res[i]; }
        let z = gemv(true, k, p, a1, g1);
        gemv_into(false, k, p, x1, &z, b);
        for r in 0..k { gt[r] = g1[r] - b[r]; }
        // Z' XVX Z: (Z' XVX) first, then times Z
        let tmp = gemv(true, p, p, &m.xvx, &z);
        let ztxvxz = gemv(true, p, 1, &z, &tmp)[0];
        let var2 = if m.binary {
            let g1tildemu2 = dot_loop_by(k, |r| (gt[r] * gt[r], m.mu2[idx[r]]));
            let bmu2 = dot_loop_by(k, |r| (b[r] * b[r], m.mu2[idx[r]]));
            ztxvxz - bmu2 + g1tildemu2
        } else {
            let bmu2 = dot(g1, b);
            ztxvxz * m.tau[0] + dot(g1, g1) - 2.0 * bmu2
        };
        let s1 = dot(res1, gt);
        let res1x1 = gemv(true, k, p, x1, res1);
        let s_a2: Vec<f64> = (0..p).map(|j| m.s_a[j] - res1x1[j]).collect();
        let s2 = -dot(&s_a2, &z);
        let s = (s1 + s2) / m.tau[0];
        self.finish(s, var2, ratio)
    }

    /// `scoreTestFast_noadjCov`
    fn score_noadj(&self, g1: &[f64], idx: &[usize], ratio: f64) -> Score {
        let m = self.m;
        let mu21: Vec<f64> = idx.iter().map(|&i| m.mu2[i]).collect();
        let res1: Vec<f64> = idx.iter().map(|&i| m.res[i]).collect();
        let freq = accu(&g1) / (2.0 * m.n as f64);
        let g1sq: Vec<f64> = g1.iter().map(|&v| fast_libm::pow(v, 2.0)).collect();
        let var2_a = dot_loop(&mu21, &g1sq);
        let var2_b = dot(&mu21, &g1) * 1.0 * (2.0 * 2.0 * freq);
        let var2_c = m.sum_mu2 * fast_libm::pow(2.0 * freq, 2.0);
        let var2 = (var2_a - var2_b + var2_c) * m.tau[0];
        let s = (dot(&g1, &res1) - m.sum_res * (2.0 * freq)) / m.tau[0];
        self.finish(s, var2, ratio)
    }

    /// `getadjGFast`: `g1` are the genotypes of the samples `idx`, everyone else has none of the allele.
    /// The result is left in `gt`; `prod` is a vector to work in.
    fn adj_g(&self, g1: &[f64], idx: &[usize], prod: &mut Vec<f64>, gt: &mut Vec<f64>) {
        let (m, p, n) = (self.m, self.m.p, self.m.n);
        let mut xvg = vec![0.0f64; p];
        for (r, &i) in idx.iter().enumerate() { for j in 0..p { xvg[j] += m.xv[j + i * p] * g1[r]; } }
        prod.resize(n, 0.0);
        gemv_into(false, n, p, &m.xxvx_inv, &xvg, prod);
        gt.clear();
        gt.extend(prod.iter().map(|&v| 0.0 - v));
        for (r, &i) in idx.iter().enumerate() { gt[i] = g1[r] - prod[i]; }
    }

    /// One marker: its raw bytes to the line of the result file, or nothing when a filter drops it.
    ///
    /// The genotypes are never written out as numbers for everyone: a sample's value is one of
    /// four (by its two bits: the three genotypes, after the flip to the minor allele, and what
    /// replaces a missing one), so the sums SAIGE takes over all samples are sums of whole
    /// numbers, exact in any order, and come from the counts of the four codes among the
    /// cases and the controls. With `impute_method=mean` and missing genotypes the value of a
    /// missing genotype is a fraction, and the sums are then taken in SAIGE's order.
    fn marker(&self, raw: &[u8], b: &BimLine, scratch: &mut Scratch) -> Result<Option<Line>, String> {
        let Scratch { codes, nonzero, g1, work } = scratch;
        let (m, o, n) = (self.m, self.o, self.m.n);
        let map: [f64; 4] = if o.alt_first { [2.0, -1.0, 1.0, 0.0] } else { [0.0, -1.0, 1.0, 2.0] };
        let (t_ref, t_alt) = if o.alt_first { (&b.a6, &b.a5) } else { (&b.a5, &b.a6) };
        // the codes of the samples of the model, counted by group (controls, cases, neither)
        codes.resize(n, 0);
        let mut by = [[0usize; 4]; 3];
        for i in 0..n {
            let ind = self.pos_in_fam[i];
            let code = (raw[ind / 4] >> (2 * (ind % 4))) & 3;
            codes[i] = code;
            by[self.group[i] as usize][code as usize] += 1;
        }
        let counts: [usize; 4] = std::array::from_fn(|c| by[0][c] + by[1][c] + by[2][c]);
        let num_missing = counts[1];
        let count = n - num_missing;
        let missing_rate = num_missing as f64 / n as f64;
        // the frequency of the allele counted (PLINK.cpp; with ref-first the other allele's)
        let mut alt_freq = if count > 0 { (counts[2] + 2 * counts[0]) as f64 / count as f64 / 2.0 } else { 0.0 };
        if !o.alt_first { alt_freq = 1.0 - alt_freq; }
        let info = 1.0f64;
        let mut maf = alt_freq.min(1.0 - alt_freq);
        let mut mac = maf * n as f64 * (1.0 - missing_rate) * 2.0;
        if missing_rate > o.max_missing || maf < o.min_maf || mac < o.min_mac || info < o.min_info { return Ok(None); }
        // imputeGenoAndFlip: the value of each of the four codes
        let mut val = map;
        let mut flip = false;
        if alt_freq > 0.5 {
            flip = true;
            for v in val.iter_mut() { *v = 2.0 - *v; }
            alt_freq = 1.0 - alt_freq;
        }
        if num_missing > 0 {
            let impute_g = match o.impute.as_str() { "best_guess" => (2.0 * alt_freq).round(), "mean" => 2.0 * alt_freq, _ => 0.0 };
            val[1] = impute_g;
            mac += impute_g * num_missing as f64;
        }
        if o.zerod_cutoff > 0.0 && mac <= o.zerod_mac_cutoff {
            for v in val.iter_mut() { if v.abs() <= o.zerod_cutoff { *v = 0.0; } }
        }
        // sums of whole numbers are exact; a fractional value for the missing genotypes needs SAIGE's order
        let whole = (0..4).all(|c| counts[c] == 0 || val[c].fract() == 0.0);
        let sum_of = |cnt: &[usize; 4]| -> f64 { (0..4).filter(|&c| cnt[c] > 0).map(|c| cnt[c] as f64 * val[c]).sum() };
        let mut alt_counts = if whole { sum_of(&counts) } else { accu(&codes.iter().map(|&c| val[c as usize]).collect::<Vec<f64>>()) };
        alt_freq = alt_counts / (2 * n) as f64;
        if flip {
            alt_freq = 1.0 - alt_freq;
            alt_counts = (2 * n) as f64 - alt_counts;
        }
        mac = alt_counts.min((2 * n) as f64 - alt_counts);
        maf = alt_freq.min(1.0 - alt_freq);
        if maf < o.min_maf || mac < o.min_mac { return Ok(None); }
        // the carriers and their genotypes
        let n_nonzero: usize = (0..4).filter(|&c| val[c] != 0.0).map(|c| counts[c]).sum();
        nonzero.clear();
        g1.clear();
        nonzero.reserve(n_nonzero);
        g1.reserve(n_nonzero);
        let (nonzero, g1): (&[usize], &[f64]) = {
            let is_carrier: [bool; 4] = std::array::from_fn(|c| val[c] != 0.0);
            for (i, &c) in codes.iter().enumerate() { if is_carrier[c as usize] { nonzero.push(i); g1.push(val[c as usize]); } }
            (&nonzero[..], &g1[..])
        };
        let is_carrier: [bool; 4] = std::array::from_fn(|c| val[c] != 0.0);
        let codes: &[u8] = codes;
        let zero = || -> Vec<usize> { codes.iter().enumerate().filter(|(_, &c)| !is_carrier[c as usize]).map(|(i, _)| i).collect() };
        // the mean dosage and the genotype counts of the cases and of the controls (group 1 and group 0)
        let groups = if m.binary {
            let mean_of = |grp: usize, idx: &[usize]| -> f64 {
                if whole { sum_of(&by[grp]) / idx.len() as f64 } else { mean(&idx.iter().map(|&i| val[codes[i] as usize]).collect::<Vec<f64>>()) }
            };
            let hom = |grp: usize| (0..4).filter(|&c| val[c] <= 2.0 && val[c] >= 1.5).map(|c| by[grp][c]).sum::<usize>() as f64;
            let het = |grp: usize| (0..4).filter(|&c| val[c] < 1.5 && val[c] >= 0.5).map(|c| by[grp][c]).sum::<usize>() as f64;
            Some(Groups { case_mean: mean_of(1, &m.case_idx), ctrl_mean: mean_of(0, &m.ctrl_idx), case_hom: hom(1), case_het: het(1), ctrl_hom: hom(0), ctrl_het: het(0) })
        } else { None };
        let pos = b.pos.to_string();
        let meta = Meta { chr: &b.chr, pos: &pos, id: &b.id, allele1: t_ref, allele2: t_alt };
        self.tail(&meta, g1, nonzero, &zero, flip, alt_counts, alt_freq, missing_rate, info, mac, groups, work)
    }

    /// One marker given as dosages (BGEN, VCF, SAV, PGEN): `imputeGenoAndFlip` and the sums over
    /// all samples in SAIGE's order, then the tests. The values of the marker (`v.g`) are
    /// changed in place: flipped to the minor allele, the missing ones filled.
    pub fn marker_dosage(&self, v: &mut Variant, work: &mut Work) -> Result<Option<Line>, String> {
        let (m, o, n) = (self.m, self.o, self.m.n);
        let g: &mut Vec<f64> = &mut v.g;
        let num_missing = v.missing.len();
        let (missing_rate, info) = (v.missing_rate, v.info);
        let mut alt_freq = v.alt_freq;
        let mut maf = alt_freq.min(1.0 - alt_freq);
        let mut mac = maf * n as f64 * (1.0 - missing_rate) * 2.0;
        if missing_rate > o.max_missing || maf < o.min_maf || mac < o.min_mac || info < o.min_info { return Ok(None); }
        // imputeGenoAndFlip
        let mut flip = false;
        if alt_freq > 0.5 {
            flip = true;
            for x in g.iter_mut() { *x = 2.0 - *x; }
            alt_freq = 1.0 - alt_freq;
        }
        if num_missing > 0 {
            let impute_g = match o.impute.as_str() { "best_guess" => (2.0 * alt_freq).round(), "mean" => 2.0 * alt_freq, _ => 0.0 };
            for &j in &v.missing { g[j] = impute_g; }
            mac += impute_g * num_missing as f64;
        }
        if o.zerod_cutoff > 0.0 && mac <= o.zerod_mac_cutoff {
            for x in g.iter_mut() { if x.abs() <= o.zerod_cutoff { *x = 0.0; } }
        }
        let g: &[f64] = g;
        let mut alt_counts = accu(g);
        alt_freq = alt_counts / (2 * n) as f64;
        if flip {
            alt_freq = 1.0 - alt_freq;
            alt_counts = (2 * n) as f64 - alt_counts;
        }
        mac = alt_counts.min((2 * n) as f64 - alt_counts);
        maf = alt_freq.min(1.0 - alt_freq);
        if maf < o.min_maf || mac < o.min_mac { return Ok(None); }
        // the carriers and their values, in vectors the thread keeps between markers
        let (mut nonzero, mut g1, mut d) = (std::mem::take(&mut work.nonzero), std::mem::take(&mut work.g1), std::mem::take(&mut work.d));
        nonzero.clear();
        nonzero.extend((0..n).filter(|&i| g[i] != 0.0));
        g1.clear();
        g1.extend(nonzero.iter().map(|&i| g[i]));
        let zero = || -> Vec<usize> { (0..n).filter(|&i| g[i] == 0.0).collect() };
        let groups = if m.binary {
            // the mean and the genotype counts of a group: (mean, two copies, one copy)
            let mut of = |idx: &[usize]| -> (f64, f64, f64) {
                d.clear();
                d.extend(idx.iter().map(|&i| g[i]));
                let hom = d.iter().filter(|&&x| x <= 2.0 && x >= 1.5).count() as f64;
                let het = d.iter().filter(|&&x| x < 1.5 && x >= 0.5).count() as f64;
                (mean(&d), hom, het)
            };
            let (case_mean, case_hom, case_het) = of(&m.case_idx);
            let (ctrl_mean, ctrl_hom, ctrl_het) = of(&m.ctrl_idx);
            Some(Groups { case_mean, ctrl_mean, case_hom, case_het, ctrl_hom, ctrl_het })
        } else { None };
        let meta = Meta { chr: &v.chr, pos: &v.pos, id: &v.id, allele1: &v.allele1, allele2: &v.allele2 };
        let line = self.tail(&meta, &g1, &nonzero, &zero, flip, alt_counts, alt_freq, missing_rate, info, mac, groups, work);
        (work.nonzero, work.g1, work.d) = (nonzero, g1, d);
        line
    }

    /// The tests of one marker and its line (`getMarkerPval` and what `mainMarkerInCPP` writes):
    /// `g1` the genotypes of the carriers `nonzero`, `zero` everyone else on demand.
    #[allow(clippy::too_many_arguments)]
    fn tail(&self, meta: &Meta, g1: &[f64], nonzero: &[usize], zero: &dyn Fn() -> Vec<usize>, flip: bool, alt_counts: f64, alt_freq: f64,
            missing_rate: f64, info: f64, mac: f64, groups: Option<Groups>, work: &mut Work) -> Result<Option<Line>, String> {
        let (m, o, n) = (self.m, self.o, self.m.n);
        let n_zero = n - nonzero.len();
        let ratio = self.var_ratio(mac);
        let er_allowed = mac <= o.max_mac_er && m.binary;
        // getMarkerPval
        let mut sc = if o.noadj { self.score_noadj(g1, nonzero, ratio) } else { self.score_fast(g1, nonzero, ratio, work) };
        let pval_nospa = sc.pval_str.clone();
        let std_stat = sc.tstat.abs() / sc.var1.sqrt();
        let mut converged = false;
        let mut pval_text = pval_nospa.clone();
        let is_er = (std_stat > o.spa_cutoff || std_stat.is_nan()) && m.binary && er_allowed;
        if !is_er {
            if !std_stat.is_nan() && std_stat > o.spa_cutoff && m.binary {
                let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
                self.adj_g(g1, nonzero, &mut prod, &mut gt);
                let p_comp = n_zero as f64 / n as f64;
                let m1 = dot(&m.mu, &gt);
                let q = sc.tstat / (sc.var1 / sc.var2).sqrt() + m1;
                let qinv = if (q - m1) > 0.0 { -1.0 * (q - m1).abs() + m1 } else if (q - m1) == 0.0 { m1 } else { (q - m1).abs() + m1 };
                let (spa_p, conv) = if p_comp >= 0.5 {
                    let g_nb: Vec<f64> = nonzero.iter().map(|&i| gt[i]).collect();
                    let mu_nb: Vec<f64> = nonzero.iter().map(|&i| m.mu[i]).collect();
                    let gmu_nb = dot(&g_nb, &mu_nb);
                    let na_mu = m1 - gmu_nb;
                    let terms: Vec<f64> = (0..g_nb.len()).map(|r| (mu_nb[r] * (1.0 - mu_nb[r])) * fast_libm::pow(g_nb[r], 2.0)).collect();
                    let na_sigma = sc.var2 - accu(&terms);
                    let c = spa::Cgf { mu: &mu_nb, g: &g_nb, na_mu, na_sigma, fast: true };
                    spa::spa(&c, &gt, q, qinv, sc.pval, self.tol1, sc.islog)
                } else {
                    let c = spa::Cgf { mu: &m.mu, g: &gt, na_mu: 0.0, na_sigma: 0.0, fast: false };
                    spa::spa(&c, &gt, q, qinv, sc.pval, self.tol1, sc.islog)
                };
                (work.prod, work.adj) = (prod, gt);
                converged = conv;
                if converged {
                    let qval = qnorm(spa_p / 2.0, 0.0, 1.0, false, sc.islog).abs();
                    sc.se = sc.beta.abs() / qval;
                }
                if !sc.islog && spa_p == 0.0 { converged = false; }
                if converged { pval_text = if !sc.islog { fmt_e6(spa_p) } else { fmt_logp(spa_p) }; }
            }
        } else {
            let zero = zero();
            let p_er = er::exact_pvalue(g1, &m.res, &m.mu, m.case_idx.len(), nonzero, &zero)?;
            pval_text = fmt_e6(p_er);
            if p_er / 2.0 > 0.0 {
                let q = num::boost_qnorm(p_er / 2.0).abs();
                sc.se = sc.beta.abs() / q;
                converged = true;
            } else {
                sc.se = 0.0;
            }
        }
        let sgn = if flip { -1.0 } else { 1.0 };
        let mut t = String::with_capacity(160);
        let mut put = |s: &str| { if !t.is_empty() { t.push('\t'); } t.push_str(s); };
        put(meta.chr); put(meta.pos); put(meta.id); put(meta.allele1); put(meta.allele2);
        put(&fmt_g(alt_counts)); put(&fmt_g(alt_freq));
        put(&fmt_g(if o.imputed { info } else { missing_rate }));
        put(&fmt_g(sc.beta * sgn)); put(&fmt_g(sc.se)); put(&fmt_g(sc.tstat * sgn)); put(&fmt_g(sc.var1)); put(&pval_text);
        if let Some(gr) = groups {
            put(&pval_nospa);
            put(if converged { "true" } else { "false" });
            let (n_case, n_ctrl) = (m.case_idx.len(), m.ctrl_idx.len());
            let (mut af_case, mut af_ctrl) = (gr.case_mean / 2.0, gr.ctrl_mean / 2.0);
            if flip { af_case = 1.0 - af_case; af_ctrl = 1.0 - af_ctrl; }
            put(&fmt_g(af_case)); put(&fmt_g(af_ctrl));
            put(&n_case.to_string()); put(&n_ctrl.to_string());
            if o.more {
                let (mut ca_hom, ca_het, mut ct_hom, ct_het) = (gr.case_hom, gr.case_het, gr.ctrl_hom, gr.ctrl_het);
                if flip { ca_hom = n_case as f64 - ca_het - ca_hom; ct_hom = n_ctrl as f64 - ct_het - ct_hom; }
                put(&fmt_g(ca_hom)); put(&fmt_g(ca_het)); put(&fmt_g(ct_hom)); put(&fmt_g(ct_het));
            }
        } else {
            put(&n.to_string());
        }
        t.push('\n');
        Ok(Some(Line { text: t }))
    }
}

pub(crate) fn header(binary: bool, imputed: bool, more: bool) -> String {
    let mut h = String::from("CHR\tPOS\tMarkerID\tAllele1\tAllele2\tAC_Allele2\tAF_Allele2\t");
    h.push_str(if imputed { "imputationInfo\t" } else { "MissingRate\t" });
    h.push_str("BETA\tSE\tTstat\tvar\tp.value\t");
    if binary {
        h.push_str("p.value.NA\tIs.SPA\t");
        h.push_str("AF_case\tAF_ctrl\tN_case\tN_ctrl");
        if more { h.push_str("\tN_case_hom\tN_case_het\tN_ctrl_hom\tN_ctrl_het"); }
        h.push('\n');
    } else {
        h.push_str("N\n");
    }
    h
}

/// Step 2: reads the model, tests the markers and writes SAIGE's result file.
pub fn run(a: HashMap<String, String>) -> Result<(), String> {
    let o = parse(a)?;
    let t0 = std::time::Instant::now();
    let m = Model::load(&o.model_file, &o.chrom, o.loco)?;
    if m.binary && o.max_mac_er > er::MAX_CARRIERS as f64 { return Err(format!("--max_MAC_for_ER above {} is not ported (SAIGE itself warns above 4)", er::MAX_CARRIERS)); }
    let ratios = read_ratios(&o.vr_file)?;
    if ratios.null.is_empty() { return Err(format!("{}: no variance ratio of the kind 'null'", o.vr_file)); }
    if o.noadj && ratios.null_noxadj.len() != ratios.null.len() { return Err("--is_noadjCov=TRUE needs the variance ratios of the kind 'null_noXadj' (step 1 of SAIGE 1.5.3 or of saige_fast writes them)".to_string()); }
    if ratios.null.len() > 1 {
        if ratios.null.len() != o.cate_min.len() { return Err("ERROR! The number of variance ratios are different from the length of cateVarRatioMinMACVecExclude\n".to_string()); }
        if o.cate_min.len() != o.cate_max.len() + 1 { return Err("ERROR! The length of cateVarRatioMaxMACVecInclude does not match with the lenght of cateVarRatioMinMACVecExclude (-1)\n".to_string()); }
    }
    let mut cate_max = o.cate_max.clone();
    cate_max.push(m.n as f64);
    if o.bed.is_empty() { return source::run(&o, &m, &ratios, cate_max, t0); }
    let bim = read_bim(&o.bim)?;
    // the samples of the model in the fileset
    let fam_text = std::fs::read_to_string(&o.fam).map_err(|e| format!("cannot read {}: {e}", o.fam))?;
    let fam_ids: Vec<&str> = fam_text.lines().filter(|l| !l.is_empty()).map(|l| l.split(['\t', ' ']).nth(1).unwrap_or("")).collect();
    let mut first: HashMap<&str, usize> = HashMap::with_capacity(fam_ids.len());
    for (i, id) in fam_ids.iter().enumerate() { first.entry(id).or_insert(i); }
    let pos_in_fam: Vec<usize> = m.sample_ids.iter().map(|s| first.get(s.as_str()).copied().ok_or_else(|| "At least one subject requested is not in Plink file.".to_string())).collect::<Result<_, _>>()?;
    let bpm = (fam_ids.len() + 3) / 4;
    let groups = marker_order(&bim, &o)?;
    let mut bed = std::fs::File::open(&o.bed).map_err(|e| format!("cannot read {}: {e}", o.bed))?;
    let size = bed.metadata().map_err(|e| e.to_string())?.len();
    if size != 3 + (bpm as u64) * (bim.len() as u64) { return Err(format!("{}: its size does not fit {} samples and {} markers", o.bed, fam_ids.len(), bim.len())); }
    let group: Vec<u8> = (0..m.n).map(|i| if !m.binary { 0 } else if m.y[i] == 1.0 { 1 } else if m.y[i] == 0.0 { 0 } else { 2 }).collect();
    let ctx = Ctx { m: &m, o: &o, ratios: &ratios, cate_max, pos_in_fam: &pos_in_fam, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25) };
    let file = std::fs::File::create(&o.out).map_err(|_| format!("Output file {} can't be opened\n", o.out))?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    out.write_all(header(m.binary, o.imputed, o.more).as_bytes()).map_err(|e| e.to_string())?;
    if groups.is_empty() {
        // SAIGE has opened its output and written the header by now
        out.flush().map_err(|e| e.to_string())?;
        return Err(format!("No markers on chrom {} are found\n", o.chrom));
    }
    // SAIGE's place in the file: it starts after the three leading bytes and moves as PLINK.cpp seeks
    let mut at: u64 = 3;
    let (mut tested, mut written) = (0usize, 0usize);
    const BATCH: usize = 2048;
    type Lines = Vec<Result<Option<Line>, String>>;
    /// A part of a batch for a thread: the bytes of the markers of the batch, the markers, which of them.
    struct Part<'a> { raws: std::sync::Arc<Vec<u8>>, batch: &'a [usize], lo: usize, hi: usize }
    std::thread::scope(|sc| -> Result<(), String> {
        // The threads of the tests live as long as the run, and each gets its part of every
        // batch: what a thread keeps between markers is asked for once, not anew for every batch.
        let mut to: Vec<std::sync::mpsc::Sender<Part>> = Vec::new();
        let mut from: Vec<std::sync::mpsc::Receiver<Lines>> = Vec::new();
        if o.threads > 1 {
            for _ in 0..o.threads {
                let (send_part, parts) = std::sync::mpsc::channel::<Part>();
                let (send_lines, lines) = std::sync::mpsc::channel::<Lines>();
                let (ctx, bim) = (&ctx, &bim);
                sc.spawn(move || {
                    let mut scratch = Scratch::default();
                    for Part { raws, batch, lo, hi } in parts {
                        let lines: Lines = (lo..hi).map(|k| ctx.marker(&raws[k * bpm..(k + 1) * bpm], &bim[batch[k]], &mut scratch)).collect();
                        // the bytes go back before the lines: they are filled again for the next batch
                        drop(raws);
                        if send_lines.send(lines).is_err() { break; }
                    }
                });
                to.push(send_part);
                from.push(lines);
            }
        }
        let gone = || "a worker thread ended early".to_string();
        let mut scratch = Scratch::default();
        let mut shared: std::sync::Arc<Vec<u8>> = std::sync::Arc::new(Vec::new());
        for (_, list) in &groups {
            for chunk in list.chunks(o.chunk) {
                for (bstart, batch) in chunk.chunks(BATCH).enumerate().map(|(k, b)| (k * BATCH, b)) {
                    if std::sync::Arc::get_mut(&mut shared).is_none() { shared = std::sync::Arc::new(Vec::new()); }
                    let raws = std::sync::Arc::get_mut(&mut shared).expect("bytes of its own");
                    raws.resize(batch.len() * bpm, 0);
                    for (k, &gi) in batch.iter().enumerate() {
                        let i = bstart + k;
                        let g_index = gi as u64;
                        let prev = if i == 0 { 0 } else { chunk[i - 1] as u64 };
                        if g_index > 0 {
                            if prev == 0 {
                                at = 3 + bpm as u64 * g_index;
                            } else {
                                let step = (bpm as u64).wrapping_mul(g_index.wrapping_sub(prev).wrapping_sub(1));
                                if step > 0 { at = at.wrapping_add(step); }
                            }
                        }
                        if at < 3 || at + bpm as u64 > size { return Err(format!("marker {} cannot be read where SAIGE would read it (the markers of the fileset are not in an order SAIGE handles)", bim[gi].id)); }
                        bed.seek(SeekFrom::Start(at)).map_err(|e| e.to_string())?;
                        bed.read_exact(&mut raws[k * bpm..(k + 1) * bpm]).map_err(|e| e.to_string())?;
                        at += bpm as u64;
                    }
                    let lines: Lines = if o.threads > 1 && batch.len() >= 2 * o.threads {
                        let per = batch.len().div_ceil(o.threads);
                        for (t, send) in to.iter().enumerate() {
                            let (lo, hi) = ((t * per).min(batch.len()), ((t + 1) * per).min(batch.len()));
                            send.send(Part { raws: shared.clone(), batch, lo, hi }).map_err(|_| gone())?;
                        }
                        let mut lines: Lines = Vec::with_capacity(batch.len());
                        for r in &from { lines.extend(r.recv().map_err(|_| gone())?); }
                        lines
                    } else {
                        (0..batch.len()).map(|k| ctx.marker(&shared[k * bpm..(k + 1) * bpm], &bim[batch[k]], &mut scratch)).collect()
                    };
                    for l in lines {
                        tested += 1;
                        if let Some(l) = l? { out.write_all(l.text.as_bytes()).map_err(|e| e.to_string())?; written += 1; }
                    }
                }
            }
        }
        Ok(())
    })?;
    out.flush().map_err(|e| e.to_string())?;
    eprintln!("saige_fast {}: {} samples, {} markers read, {} pass the filters and are written, {} thread{}, {:.1} s", env!("CARGO_PKG_VERSION"), m.n, tested, written, o.threads, if o.threads == 1 { "" } else { "s" }, t0.elapsed().as_secs_f64());
    eprintln!("Wrote {}", o.out);
    Ok(())
}
