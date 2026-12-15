// SPDX-License-Identifier: GPL-3.0-or-later
//! SAIGE's step 2, the single-variant association tests (`SPAGMMATtest()` of SAIGE 1.5.3
//! the PLINK binary fileset here, the other genotype formats in `source.rs` and the readers
//! beside it, the sparse relationship matrix in `sigma.rs`): the score test of every
//! marker against the null model of step 1, with the saddlepoint approximation for a binary
//! trait and the exact test for its rarest variants, written as SAIGE writes its result file.
pub mod bgen;
pub mod cond;
pub mod er;
pub mod firth;
pub mod num;
pub mod pgen;
pub mod region;
pub mod sigma;
pub mod source;
pub mod spa;
pub mod vcf;

use fast_base::fread::{parse_double_regular, Version};
use fast_rlib::nmath::pchisq;
use fast_rlib::nmath::qnorm;
use fast_r_openblas::glm::{glm_fit, Family};
use fast_r_openblas::{matprod, Matrix};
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
      With several inputs, SAIGE uses the first in this order: BGEN, VCF, SAV, BED, PGEN.
      The other options have SAIGE's names and defaults:
      --AlleleOrder=alt-first|ref-first (alt-first), --chrom, --LOCO (TRUE), --minMAF (0), --minMAC (0.5),
      --maxMissing (0.15), --minInfo (0), --impute_method=best_guess|mean|minor, --SPAcutoff (2),
      --max_MAC_for_ER (4), --dosage_zerod_cutoff (0.2), --dosage_zerod_MAC_cutoff (10), --is_noadjCov (FALSE),
      --is_imputed_data (FALSE), --is_output_moreDetails (FALSE), --markers_per_chunk (10000), --idstoIncludeFile,
      --rangestoIncludeFile, --nThreads (1)
      --is_Firth_beta (FALSE), --pCutoffforFirth (0.01)   binary traits: SAIGE's approximate Firth estimate of BETA
                                            (and SE from it) for the markers whose p-value is at most the cut-off
      With a sparse relationship matrix (the variance ratio file needs the rows \"sparse\" of step 1 with
      --useSparseGRMforVarRatio=TRUE, or is left out):
      --sparseGRMFile=<.mtx> --sparseGRMSampleIDFile=<file> [--relatednessCutoff (0)]
      --is_fastTest (FALSE)                 the test without the matrix first; with it when p is below the cut-off
      --pval_cutoff_for_fastTest (0.05)     that cut-off (an argument of SAIGE's function; its script has no such option)
      The set tests of SAIGE-GENE+ (BURDEN with --r.corr=1, SKAT-O with --r.corr=0; the region file, and
      the files .singleAssoc.txt, .markerList.txt and .index as SAIGE writes them):
      --groupFile=<file> [--annotation_in_groupTest (lof,missense:lof,missense:lof:synonymous)]
      [--maxMAF_in_groupTest (0.0001,0.001,0.01)] [--maxMAC_in_groupTest (0)] [--MACCutoff_to_CollapseUltraRare (10)]
      [--weights.beta (1,25)] [--is_no_weight_in_groupTest (FALSE)] [--is_single_in_groupTest (FALSE)]
      [--is_output_markerList_in_groupTest (FALSE)] [--markers_per_chunk_in_groupTest (100)] [--groups_per_chunk (100)]
      [--minGroupMAC_in_BurdenTest (5)] [--r.corr (0)]
      The tests conditioned on markers: the single-variant tests (the columns BETA_c ... p.value_c, and
      p.value.NA_c of a binary trait) and the set tests (the columns _c of BURDEN, _cond of SKAT-O, and those
      of .singleAssoc.txt):
      --condition=<ID,ID,...>               at most 25 markers: the IDs of the marker file (PLINK 1), CHROM:POS:REF:ALT
                                            (PLINK 2, VCF, SAV; a VCF list out of the order of the file loses
                                            markers, as in SAIGE); a BGEN file stops, as SAIGE does
      --weights_for_condition=<w,w,...>     the weights of the conditioning markers in the set tests (the beta
                                            density of their frequency without it)
      A binary test whose conditional statistic is above SPAcutoff^2 while its unconditional test ran no
      saddlepoint approximation (the exact test, or a statistic at most SPAcutoff) gets the conditional
      approximation from its own values, with a line Note: (SAIGE 1.5.3 reads values never set for it).
      In the set tests, each with a line Note: the pseudo-marker of the ultra-rare markers gets the weight 1
      in the conditioning of SKAT-O with the weights of a group file (SAIGE never sets it; its build reads
      0), and a conditional SKAT-O test of one marker of a quantitative trait gets BETA_Burden_cond =
      Score/Phi (SAIGE divides by the integer part of Phi, through an identity matrix of that order):
      --exact                               SAIGE's values instead; stop at a test whose approximation SAIGE
                                            makes from values never set, or whose identity matrix would need
                                            more than 64 GiB (what was finished before is written)
      Not ported, and refused when asked for: BCF and VCF files that are not bgzip-compressed, --vcfFilters,
      sample subsets, the X chromosome rewrite for males, restarting an interrupted run, survival traits.";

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
    /// n x p, of a model fitted with a sparse matrix and without variance ratios (`m_isVarPsadj`)
    pub sigma_ixx: Option<Vec<f64>>,
    /// the offset of the Firth estimate (`m_offset`); empty unless `--is_Firth_beta=TRUE` and a binary trait
    pub offset: Vec<f64>,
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
    pub fn load(path: &str, chrom: &str, loco: bool, firth: bool) -> Result<Model, String> {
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
        // Sigma_iXXSigma_iX: used by the test with a sparse matrix unless it is absent (ReadModel() then puts a 1 x 1 matrix there)
        let sigma_ixx = match m.get("Sigma_iXXSigma_iX").and_then(|s| s.to_f64()) {
            Some(v) if v.len() == n * p && !(n == 1 && p == 1) => Some(v),
            Some(v) if v.len() > 1 => return Err(format!("Sigma_iXXSigma_iX of the model file has {} values, not {n} x {p}", v.len())),
            _ => None,
        };
        let offset = if firth && binary { firth_offset(m, src, n, p, &x, &y)? } else { Vec::new() };
        Ok(Model { binary, n, p, tau, sample_ids, y, x, mu, mu2, res, xv: nums(nk, "XV")?, xvx: nums(nk, "XVX")?, xxvx_inv: nums(nk, "XXVX_inv")?,
                   xvx_inv_xv: nums(nk, "XVX_inv_XV")?, s_a: nums(nk, "S_a")?, case_idx, ctrl_idx, sum_mu2, sum_res, sigma_ixx, offset })
    }
}

/// Whether R reads the name as one variable in a formula: a syntactic name of ASCII letters,
/// digits, points and underscores that is not a reserved word (and not `.`, which a formula
/// reads as every column).
fn formula_name(s: &str) -> bool {
    let b = s.as_bytes();
    let Some(&c0) = b.first() else { return false };
    let start_ok = c0.is_ascii_alphabetic() || (c0 == b'.' && b.len() > 1 && !b[1].is_ascii_digit());
    let reserved = ["if", "else", "repeat", "while", "function", "for", "next", "break", "in", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA",
                    "NA_integer_", "NA_real_", "NA_character_", "NA_complex_"];
    start_ok && b.iter().all(|c| c.is_ascii_alphanumeric() || *c == b'.' || *c == b'_') && !reserved.contains(&s)
}

/// The offset `ReadModel(is_Firth_beta = TRUE)` leaves for a binary trait (readInGLMM.R): that
/// of the fit without the chromosome where step 1 saved one, else the model's, else (a model
/// of a step 1 older than the offset) the covariates times their coefficients in
/// `glm(y ~ covariates, family = binomial)`, zeros without covariates.
fn firth_offset(m: &Robj, src: &Robj, n: usize, p: usize, x: &[f64], y: &[f64]) -> Result<Vec<f64>, String> {
    let of = |o: &Robj| -> Result<Option<Vec<f64>>, String> {
        match o.get("offset") {
            None => Ok(None),
            Some(v) => match v.to_f64() {
                Some(v) if v.len() == n => Ok(Some(v)),
                Some(v) if v.is_empty() => Ok(None),
                Some(v) => Err(format!("the offset of the model file has {} values, not {n}", v.len())),
                None => Ok(None),
            },
        }
    };
    if !std::ptr::eq(src, m) { if let Some(v) = of(src)? { return Ok(v); } }
    if let Some(v) = of(m)? { return Ok(v); }
    println!("Applying is_Firth_beta = TRUE and note the results would be more accurate withe Step 1 results using the more rencet version of SAIGE/SAIGE-GENE. ");
    if p == 1 { return Ok(vec![0.0; n]); }
    // glm(y ~ <the names of the columns of X but the first>, binomial): the formula must name the columns
    let names: Vec<String> = field(m, "X")?.attr("dimnames").and_then(|d| d.as_list()).and_then(|d| d.get(1)).and_then(|c| c.as_strs())
        .map(|c| c.iter().map(|s| s.as_str().unwrap_or("NA").to_string()).collect()).unwrap_or_default();
    if names.len() != p { return Err("--is_Firth_beta=TRUE with a model without offset whose covariates have no names: SAIGE stops on such a model as well (its formula is empty)".to_string()); }
    let rest = &names[1..];
    if let Some(bad) = rest.iter().find(|s| !formula_name(s) || s.as_str() == "y" || rest.iter().filter(|t| t == s).count() > 1) {
        return Err(format!("--is_Firth_beta=TRUE with a model without offset and a covariate named '{bad}': the formula SAIGE builds from the names is not ported for such a name (a name that is not syntactic in R, y, or one given twice)"));
    }
    let mut design = vec![1.0f64; n];
    design.extend_from_slice(&x[n..n * p]);
    let g = glm_fit(&Matrix::new(n, p, design), y, None, None, Family::Binomial)?;
    if g.coefficients[1..].iter().any(|c| c.is_nan()) { return Err("--is_Firth_beta=TRUE with a model without offset whose covariates are collinear (a coefficient of glm() is NA): not ported".to_string()); }
    Ok(matprod(&Matrix::new(n, p - 1, x[n..n * p].to_vec()), &Matrix::new(p - 1, 1, g.coefficients[1..].to_vec()))?.data)
}

/// The variance ratios of step 1 (`Get_Variance_Ratio()`): for the test with the sparse matrix,
/// for the test without it, and for the test without it and without covariate adjustment.
pub struct Ratios { pub sparse: Vec<f64>, pub null: Vec<f64>, pub null_noxadj: Vec<f64> }

fn read_ratios(path: &str, sparse_grm: bool) -> Result<Ratios, String> {
    if !std::path::Path::new(path).exists() {
        if !path.is_empty() { return Err(format!("varianceRatioFile is specified but the file {path} does not exist\n")); }
        // no file: the ratio is 1 for the test that is made, and -1 marks the others as absent
        return Ok(if sparse_grm { Ratios { sparse: vec![1.0], null: vec![-1.0], null_noxadj: vec![-1.0] } } else { Ratios { sparse: vec![-1.0], null: vec![1.0], null_noxadj: vec![1.0] } });
    }
    let text = std::fs::read_to_string(path).map_err(|_| format!("varianceRatioFile is specified but the file {path} does not exist\n"))?;
    let rows: Vec<Vec<&str>> = text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split_whitespace().collect()).collect();
    let val = |t: &str| -> Result<f64, String> { match parse_double_regular(t.as_bytes(), b'.', Version::V1_18_6_1) { Some((v, used)) if used == t.len() => Ok(v), _ => Err(format!("{path}: not a number: {t}")) } };
    if rows.iter().all(|r| r.len() == 3) {
        let pick = |kind: &str| -> Result<Vec<f64>, String> { rows.iter().filter(|r| r[1] == kind).map(|r| val(r[0])).collect() };
        let mut sparse = pick("sparse")?;
        if sparse.is_empty() {
            if sparse_grm { return Err("sparse GRM is specified but the variance ratio for sparse GRM was not estimatedin Step 1. Pleae remove --sparseGRMFile and --sparseGRMSampleIDFile\n".to_string()); }
            sparse = vec![-1.0];
        }
        Ok(Ratios { sparse, null: pick("null")?, null_noxadj: pick("null_noXadj")? })
    } else {
        // Get_Variance_Ratio() never sets the ratios without covariate adjustment for such a file, and stops where it prints them
        Err(ONE_COLUMN.to_string())
    }
}

const ONE_COLUMN: &str = "a variance ratio file of one column (written before SAIGE 1.0.6): SAIGE 1.5.3 stops on it as well (object 'ratioVec_null_noXadj' not found). Run step 1 again";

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
    /// `--sparseGRMFile`, `--sparseGRMSampleIDFile`, `--relatednessCutoff`
    pub sparse_grm: String,
    pub sparse_ids: String,
    pub relatedness_cutoff: f64,
    /// `--is_fastTest` as given (SAIGE switches it off in places: `fast_test_on`), `--pval_cutoff_for_fastTest`
    pub fast_test: bool,
    pub pval_cutoff: f64,
    pub ids_file: String,
    pub ranges_file: String,
    pub threads: usize,
    pub cate_min: Vec<f64>,
    pub cate_max: Vec<f64>,
    /// the set tests (`--groupFile`); `None` for the single-variant tests
    pub group: Option<region::GroupOpts>,
    /// `--is_Firth_beta`, `--pCutoffforFirth`
    pub firth: bool,
    pub firth_cutoff: f64,
    /// `--condition`, split at the commas; empty without conditioning
    pub condition: Vec<String>,
    /// `--weights_for_condition`
    pub weights_cond: Option<Vec<f64>>,
    /// `--weights.beta`, which SAIGE also reads for the conditioning markers
    pub weights_beta: Vec<f64>,
    /// `--exact`: with conditioning, stop where SAIGE reads values it never set (see `cond::block`)
    pub exact: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Input { Bgen, Vcf, Bed, Pgen }

impl Opts {
    /// `checkGenoInput()` in Geno.R. VCF and SAV share a reader, which tries VCF first.
    fn input(&self) -> Input {
        if !self.bgen.is_empty() { Input::Bgen }
        else if !self.vcf.is_empty() || !self.sav.is_empty() { Input::Vcf }
        else if !self.bed.is_empty() { Input::Bed }
        else { Input::Pgen }
    }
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
    let group_file = take("groupFile").unwrap_or_default();
    let condition_text = take("condition").unwrap_or_default();
    // the script converts the weights whether or not there is anything to condition on
    let weights_cond = match take("weights_for_condition") { Some(v) => Some(cond::parse_weights(&v)?), None => None };
    for k in ["subSampleFile", "sampleFile_male", "X_PARregion"] {
        if let Some(v) = take(k) { if !v.is_empty() { return Err(format!("--{k} is not ported yet: step 2 makes the single-variant tests and the set tests, without a subset of the samples")); } }
    }
    if let Some(v) = take("is_rewrite_XnonPAR_forMales") { if logical(&v, "is_rewrite_XnonPAR_forMales")? { return Err("--is_rewrite_XnonPAR_forMales=TRUE is not ported yet".to_string()); } }
    let firth = match take("is_Firth_beta") { Some(v) => logical(&v, "is_Firth_beta")?, None => false };
    let firth_cutoff_text = take("pCutoffforFirth");
    // the options of the set tests: read as step2_SPAtests.R converts them, used with --groupFile only
    let group_raw = region::GroupRaw::take(&mut take)?;
    if let Some(v) = take("is_overwrite_output") { if !logical(&v, "is_overwrite_output")? { return Err("--is_overwrite_output=FALSE (restarting an interrupted run) is not ported: the output file is always written anew".to_string()); } }
    if let Some(v) = take("vcfFilters") { if !v.is_empty() { return Err("--vcfFilters is not ported yet".to_string()); } }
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
            // SAIGE's chunks of a number that is not whole leave markers out (splitMarker's seq())
            if c.fract() != 0.0 || c > 1e15 { return Err(format!("--markers_per_chunk={c}: a number of markers that is not a whole number is not ported")); }
            c as usize
        },
        more: flag(take("is_output_moreDetails"), "is_output_moreDetails", false)?,
        imputed: flag(take("is_imputed_data"), "is_imputed_data", false)?,
        spa_cutoff: num(take("SPAcutoff"), "SPAcutoff", 2.0)?,
        zerod_cutoff: num(take("dosage_zerod_cutoff"), "dosage_zerod_cutoff", 0.2)?,
        zerod_mac_cutoff: num(take("dosage_zerod_MAC_cutoff"), "dosage_zerod_MAC_cutoff", 10.0)?,
        max_mac_er: num(take("max_MAC_for_ER"), "max_MAC_for_ER", 4.0)?,
        noadj: flag(take("is_noadjCov"), "is_noadjCov", false)?,
        sparse_grm: take("sparseGRMFile").unwrap_or_default(),
        sparse_ids: take("sparseGRMSampleIDFile").unwrap_or_default(),
        relatedness_cutoff: num(take("relatednessCutoff"), "relatednessCutoff", 0.0)?,
        fast_test: flag(take("is_fastTest"), "is_fastTest", false)?,
        pval_cutoff: num(take("pval_cutoff_for_fastTest"), "pval_cutoff_for_fastTest", 0.05)?,
        ids_file: take("idstoIncludeFile").unwrap_or_default(),
        ranges_file: take("rangestoIncludeFile").unwrap_or_default(),
        threads: num(take("nThreads"), "nThreads", 1.0)?.max(1.0) as usize,
        // the default of the script is 10,20.5; the single-variant tests were released with 10.5,20.5
        cate_min: list(take("cateVarRatioMinMACVecExclude"), "cateVarRatioMinMACVecExclude", if group_file.is_empty() { vec![10.5, 20.5] } else { vec![10.0, 20.5] })?,
        cate_max: list(take("cateVarRatioMaxMACVecInclude"), "cateVarRatioMaxMACVecInclude", vec![20.5])?,
        group: None,
        firth,
        firth_cutoff: num(firth_cutoff_text, "pCutoffforFirth", 0.01)?,
        condition: if condition_text.is_empty() { Vec::new() } else { cond::tokens(&condition_text) },
        weights_cond,
        weights_beta: group_raw.weights_beta().to_vec(),
        exact: flag(take("exact"), "exact", false)?,
    };
    let mut o = o;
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
    if group_raw.groups_per_chunk < 1.0 { return Err("groups_per_chunk should be a numeric value greater than or equal to 1\n".to_string()); }
    range(o.max_mac_er, "max_MAC_use_ER", 0.0, None)?;
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    if !condition_text.is_empty() {
        if o.condition.len() > cond::MAX_MARKERS { return Err(format!("--condition with {} markers is not ported: at most {} (Armadillo's pinv() takes another route above)", o.condition.len(), cond::MAX_MARKERS)); }
    }
    if !group_file.is_empty() { o.group = Some(group_raw.check(group_file)?); }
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

struct PlinkFiles {
    file: std::fs::File,
    size: u64,
    bpm: usize,
    bim: Vec<BimLine>,
    n_fam: usize,
    pos_in_fam: Vec<usize>,
}

/// Open and check the fileset before any markers are read, including conditioning markers.
fn open_plink(o: &Opts, m: &Model) -> Result<PlinkFiles, String> {
    let bim = read_bim(&o.bim)?;
    let fam_text = std::fs::read_to_string(&o.fam).map_err(|e| format!("cannot read {}: {e}", o.fam))?;
    let fam_ids: Vec<&str> = fam_text.lines().filter(|l| !l.is_empty()).map(|l| l.split(['\t', ' ']).nth(1).unwrap_or("")).collect();
    let n_fam = fam_ids.len();
    let bpm = n_fam.div_ceil(4);
    let mut file = std::fs::File::open(&o.bed).map_err(|e| format!("cannot read {}: {e}", o.bed))?;
    let size = file.metadata().map_err(|e| e.to_string())?.len();
    // A sample-major file can have exactly the expected size. PLINK.cpp checks byte three;
    // as in step 1, also require the PLINK magic bytes.
    let mut magic = [0u8; 3];
    file.read_exact(&mut magic).map_err(|e| format!("cannot read PLINK BED header of {}: {e}", o.bed))?;
    if magic[..2] != [0x6c, 0x1b] { return Err(format!("{}: invalid PLINK BED header", o.bed)); }
    if magic[2] != 1 { return Err("The third magic number of the plink bed file is not 00000001. Please use SNP-major plink (plink version >= 1.9) files.".to_string()); }
    if size != 3 + bpm as u64 * bim.len() as u64 { return Err(format!("{}: its size does not fit {n_fam} samples and {} markers", o.bed, bim.len())); }
    let mut first: HashMap<&str, usize> = HashMap::with_capacity(n_fam);
    for (i, id) in fam_ids.iter().enumerate() { first.entry(id).or_insert(i); }
    let pos_in_fam = m.sample_ids.iter().map(|s| first.get(s.as_str()).copied().ok_or_else(|| "At least one subject requested is not in Plink file.".to_string())).collect::<Result<_, _>>()?;
    Ok(PlinkFiles { file, size, bpm, bim, n_fam, pos_in_fam })
}

/// `setGenoInput()` reads a single character column with fread. A double-quoted ID
/// loses its outer quotes, keeping spaces, separators and doubled quotes inside.
pub(crate) fn read_marker_ids(path: &str) -> Result<Vec<String>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut ids = Vec::new();
    let columns = || format!("'idstoIncludeFile' of {path} should only include one column.");
    for line in text.trim_start_matches('\u{feff}').lines() {
        let field = line.trim_matches(' ');
        if field.is_empty() && ids.is_empty() { continue; }
        let id = if let Some(quoted) = field.strip_prefix('"') {
            let inner = quoted.strip_suffix('"').ok_or_else(|| format!("{path}: unterminated quote in idstoIncludeFile"))?;
            if inner.contains('"') && inner.replace("\"\"", "").replace("\\\"", "").contains('"') { return Err(columns()); }
            inner
        } else {
            if field.contains([' ', '\t', ',', ';', '|']) { return Err(columns()); }
            field
        };
        ids.push(id.to_string());
    }
    if ids.is_empty() { return Err(columns()); }
    Ok(ids)
}

/// The rows of PLINK's `markerInfo`, keyed by ID. Geno.R reads and checks a range
/// file but adds no PLINK markers from it. Any markers selected by ID remain.
fn plink_indices(bim: &[BimLine], o: &Opts) -> Result<(bool, Vec<usize>), String> {
    let numeric = bim.iter().all(|b| !b.chr.is_empty() && b.chr.len() <= 9 && b.chr.bytes().all(|c| c.is_ascii_digit()));
    let mut idx: Vec<usize> = (0..bim.len()).collect();
    if !o.chrom.is_empty() { idx.retain(|&i| bim[i].chrom(numeric) == o.chrom); }
    if !o.ids_file.is_empty() {
        let want: std::collections::HashSet<String> = read_marker_ids(&o.ids_file)?.into_iter().collect();
        idx.retain(|&i| want.contains(bim[i].id.as_str()));
    }
    if !o.ranges_file.is_empty() {
        let text = std::fs::read_to_string(&o.ranges_file).map_err(|e| format!("cannot read {}: {e}", o.ranges_file))?;
        let first = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
        let cols = if first.contains(['\t', ',', ';', '|']) { first.split(['\t', ',', ';', '|']).count() } else { first.split_whitespace().count() };
        if cols != 3 { return Err("rangestoIncludeFile should only include three columns.".to_string()); }
        if o.ids_file.is_empty() { idx.clear(); }
    }
    idx.sort_by(|&a, &b| bim[a].id.as_bytes().cmp(bim[b].id.as_bytes()));
    Ok((numeric, idx))
}

impl BimLine {
    fn chrom(&self, numeric: bool) -> String {
        if numeric { self.chr.parse::<u64>().unwrap().to_string() } else { self.chr.clone() }
    }
}

/// Both kinds of test look up conditioning markers in the same filtered table as the tests.
fn lookup_plink(bim: &[BimLine], o: &Opts, indices: impl Iterator<Item = usize>) -> Result<Vec<u64>, String> {
    if bim.iter().all(|b| !b.id.is_empty() && b.id.bytes().all(|c| c.is_ascii_digit() || c == b'.' || c == b'-')) {
        return Err("--condition with a PLINK fileset whose marker IDs are all numbers is not ported: R reads them as numbers, and the merge with the names of --condition is not the one of text".to_string());
    }
    cond::lookup(&o.condition, indices.map(|i| (bim[i].id.as_str(), i as u64)))
}

/// The PLINK 2 reader also uses the order of the single-marker tests.
pub(crate) fn marker_order(bim: &[BimLine], o: &Opts) -> Result<Vec<(String, Vec<usize>)>, String> {
    let (numeric, idx) = plink_indices(bim, o)?;
    Ok(by_position(bim, o, numeric, idx))
}

/// `SPAGMMATtest()` sorts by chromosome and position after the conditioning lookup.
/// Ties keep the order of the IDs. Chromosomes are compared as numbers when every
/// one is a whole number, as text otherwise.
fn by_position(bim: &[BimLine], o: &Opts, numeric: bool, mut idx: Vec<usize>) -> Vec<(String, Vec<usize>)> {
    if numeric {
        idx.sort_by(|&a, &b| (bim[a].chr.parse::<u64>().unwrap(), bim[a].pos).cmp(&(bim[b].chr.parse::<u64>().unwrap(), bim[b].pos)));
    } else {
        idx.sort_by(|&a, &b| (bim[a].chr.as_bytes(), bim[a].pos).cmp(&(bim[b].chr.as_bytes(), bim[b].pos)));
    }
    if o.loco { idx.retain(|&i| bim[i].chrom(numeric) == o.chrom); }
    // splitMarker: chunks within each chromosome, the chromosomes in their order of first appearance
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for &i in &idx {
        let c = bim[i].chrom(numeric);
        match groups.iter_mut().find(|g| g.0 == c) { Some(g) => g.1.push(i), None => groups.push((c, vec![i])) }
    }
    groups
}

/// What the tests of one marker write, and whether the Firth estimate was made for it (and
/// ended by its rule).
pub struct Line { pub text: String, pub firth: Option<bool>, pub corrected: Option<String>, pub er: Option<(String, usize)> }

/// The line `Note:` of a marker whose conditional saddlepoint approximation is corrected
/// (`cond::block`), on standard error in the order of the markers, and the count at the end.
pub(crate) fn corrected_note(id: &str) {
    CORRECTED.with(|c| c.borrow_mut().push(id.to_string()));
    eprintln!("Note: marker {id}: the conditional saddlepoint approximation is made with this marker's own values, where SAIGE 1.5.3 reads values it never set for the marker (--exact stops here instead)");
}

thread_local! {
    /// The markers of `corrected_note`, in order: the lines are written on the thread that called `run`.
    static CORRECTED: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// `run`, and the markers whose conditional saddlepoint approximation was corrected (those of
/// the lines `Note:`), also where the run stops: for the tests.
pub fn run_corrected(a: HashMap<String, String>) -> (Result<(), String>, Vec<String>) {
    CORRECTED.with(|c| c.borrow_mut().clear());
    let r = run(a);
    (r, CORRECTED.with(|c| std::mem::take(&mut *c.borrow_mut())))
}

/// The same for the BURDEN test of a set (`what`: region, annotation and cut-off) in the set tests.
pub(crate) fn corrected_note_burden(what: &str) {
    CORRECTED.with(|c| c.borrow_mut().push(format!("burden {what}")));
    eprintln!("Note: the BURDEN test of {what}: the conditional saddlepoint approximation is made with this test's own values, where SAIGE 1.5.3 reads values it never set for it (--exact stops here instead)");
}

/// The Cauchy line of the BURDEN tests of region `r`, which combines a corrected BURDEN test.
pub(crate) fn corrected_note_burden_cauchy(r: &str) {
    CORRECTED.with(|c| c.borrow_mut().push(format!("burdencauchy {r}")));
    eprintln!("Note: the BURDEN test of {r} Cauchy NA: the Cauchy combination of the conditional p-values of this region, which combines a BURDEN test with the corrected conditional saddlepoint approximation (--exact stops at that test instead)");
}

/// The count of the set tests: markers, pseudo-markers of ultra-rare markers and BURDEN tests.
pub(crate) fn corrected_count_sets(k: usize) {
    if k > 0 { eprintln!("Note: {k} test{} got the corrected conditional saddlepoint approximation (docs/SAIGE_NOTES.md, section 14)", if k == 1 { "" } else { "s" }); }
}

/// The SKAT-O test of a set (`what`: region, annotation and cut-off) whose conditioning holds the
/// pseudo-marker of the ultra-rare markers with the weights of the group file, and their count.
pub(crate) fn corrected_note_skato(f: region::SkFix, what: &str) {
    match f {
        region::SkFix::UrWeight => {
            CORRECTED.with(|c| c.borrow_mut().push(format!("skato {what}")));
            eprintln!("Note: the SKAT-O test of {what}: the pseudo-marker of the ultra-rare markers has the weight 1 in the conditioning, where SAIGE 1.5.3 multiplies it by a weight it never set (--exact gives SAIGE's, which its build reads as 0)");
        }
        region::SkFix::Beta1 => {
            CORRECTED.with(|c| c.borrow_mut().push(format!("skatobeta {what}")));
            eprintln!("Note: the SKAT-O test of {what}: BETA_Burden_cond and SE_Burden_cond are Score/Phi of this test of one marker, where SAIGE 1.5.3 divides by the order of the identity matrix diag(Phi), the integer part of Phi (--exact gives SAIGE's)");
        }
        region::SkFix::Cauchy => {
            // `what` is "<region> Cauchy NA"
            CORRECTED.with(|c| c.borrow_mut().push(format!("skatocauchy {}", what.split(' ').next().unwrap_or(""))));
            eprintln!("Note: the SKAT-O test of {what}: the Cauchy combination of the conditional p-values of this region, which combines corrected SKAT-O tests (--exact gives SAIGE's)");
        }
        region::SkFix::PhiCond => {
            CORRECTED.with(|c| c.borrow_mut().push(format!("skatophi {what}")));
            eprintln!("Note: the SKAT-O test of {what}: Phi_cond is Phi minus the whole matrix VarMatAdjCond, as in SAIGE 1.5.4, where SAIGE 1.5.3 subtracts the vector of its diagonal, recycled down the columns (--exact gives SAIGE 1.5.3's)");
        }
    }
}

pub(crate) fn corrected_count_skato(k: [usize; 4]) {
    let s = |k: usize| if k == 1 { "" } else { "s" };
    if k[0] > 0 { eprintln!("Note: {} SKAT-O test{} got the weight 1 for the pseudo-marker of the ultra-rare markers in the conditioning (docs/SAIGE_NOTES.md, section 14)", k[0], s(k[0])); }
    if k[1] > 0 { eprintln!("Note: {} conditional SKAT-O test{} of one marker got BETA_Burden_cond and SE_Burden_cond from Score/Phi (docs/SAIGE_NOTES.md, section 14)", k[1], s(k[1])); }
    if k[3] > 0 { eprintln!("Note: {} conditional SKAT-O test{} of a binary trait got Phi_cond = Phi - VarMatAdjCond (docs/SAIGE_NOTES.md, section 14)", k[3], s(k[3])); }
    if k[2] > 0 { eprintln!("Note: {} Cauchy line{} of SKAT-O combine{} corrected tests (docs/SAIGE_NOTES.md, section 14)", k[2], s(k[2]), if k[2] == 1 { "s" } else { "" }); }
}

/// The line `Note:` of an exact test of 13 to 20 carriers, which SAIGE 1.5.3 cannot count
/// (docs/SAIGE_NOTES.md, section 9); `what` names the marker or the BURDEN test.
pub(crate) fn er_note(what: &str, k: usize) {
    eprintln!("Note: {what}: the exact test of {k} carriers enumerates its 2^{k} configurations, where SAIGE 1.5.3 counts them with factorials in int, which overflow from 13 carriers on, and stops or crashes (saigegit/SAIGE#133; --exact stops here instead)");
}

/// The count of `er_note` at the end of a run.
pub(crate) fn er_count(k: usize) {
    if k > 0 { eprintln!("Note: {k} exact test{} of more than 12 carriers computed (docs/SAIGE_NOTES.md, section 9)", if k == 1 { "" } else { "s" }); }
}

pub(crate) fn corrected_count(k: usize) {
    if k > 0 { eprintln!("Note: {k} marker{} got the corrected conditional saddlepoint approximation (docs/SAIGE_NOTES.md, section 14)", if k == 1 { "" } else { "s" }); }
}

/// SAIGE's line on standard output at the end of a chunk of markers with `--is_Firth_beta=TRUE`
/// and a binary trait (`writeOutfile_single`).
pub(crate) fn firth_note(applied: usize, converged: usize) {
    println!("Firth approx was applied to {applied} markers. {converged} sucessfully converged.");
}

/// SAIGE's `<output>.index` of the single-variant tests (`writeOutputFileIndex`): after each
/// chunk of markers, once its lines are in the result file, a line for it, the three lines
/// of the head before the first and a closing line after the last. A chunk in which the run
/// stops gets no line, and a stop before the first chunk leaves the file as it was.
pub(crate) struct MarkerIndex { path: String, each: usize, done: usize }

impl MarkerIndex {
    /// `each`: nEachChunk as SAIGE writes it (`format(nMarkersEachChunk, scientific = F)`).
    pub(crate) fn new(out: &str, each: usize) -> Self { MarkerIndex { path: format!("{out}.index"), each, done: 0 } }

    pub(crate) fn chunk_done(&mut self, last: bool) -> Result<(), String> {
        let mut text = String::new();
        if self.done == 0 {
            text.push_str("This is the output index file for SAIGE package to record the end point in case users want to restart the analysis. Please do not modify this file.\nThis is a Marker level analysis.\n");
            text.push_str(&format!("nEachChunk = {}\n", self.each));
        }
        self.done += 1;
        text.push_str(&format!("Have completed the analysis of chunk {}\n", self.done));
        if last { text.push_str("Have completed the analyses of all chunks.\n"); }
        let first = self.done == 1;
        let mut f = std::fs::OpenOptions::new().create(true).write(true).append(!first).truncate(first).open(&self.path)
            .map_err(|e| format!("cannot open file '{}': {e}", self.path))?;
        f.write_all(text.as_bytes()).map_err(|e| e.to_string())
    }
}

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
    /// of the test with the sparse matrix: the solve, and whether `adj` holds the adjusted genotypes of this marker
    pcg: sigma::Pcg, has_adj: bool,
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
    /// the covariance matrix of the test with a sparse relationship matrix
    pub(crate) sigma: Option<&'a sigma::Sigma>,
    /// the fast test, after SAIGE's conditions for it
    pub(crate) fast: bool,
    /// the conditioning markers (`--condition`), once their own tests are done
    pub(crate) cond: Option<&'a cond::Cond>,
}

struct Score { beta: f64, se: f64, pval_str: String, pval: f64, islog: bool, tstat: f64, var1: f64, var2: f64 }

/// What `getMarkerPval` hands back: the score test, the p-value as text, the one without the
/// saddlepoint approximation, whether the approximation (or the exact test) gave the p-value,
/// and whether the Firth estimate replaced BETA and SE (with whether it ended by its rule).
pub(crate) struct Pv { sc: Score, text: String, nospa: String, converged: bool, firth: Option<bool>, cond: Option<cond::CondOut>, er: Option<usize> }

/// The refusal of the conditional saddlepoint approximation that reads what was never set.
pub(crate) const COND_SPA_UNSET: &str = "the conditional test statistic is above SPAcutoff^2 while the unconditional test of this binary trait ran no saddlepoint approximation (its statistic at most --SPAcutoff, or the exact test): SAIGE 1.5.3 then computes the conditional saddlepoint approximation from values that were never set for this marker (left in memory by earlier ones), so there is nothing to reproduce. Stopped because of --exact; without it the approximation is made with this marker's own values";

/// `std::stod` of a p-value as SAIGE printed it, 0 where it throws (a value below the smallest
/// normal double is out of range for it).
fn stod(text: &str) -> f64 {
    match text.parse::<f64>() { Ok(v) if v != 0.0 && v.abs() < f64::MIN_POSITIVE => 0.0, Ok(v) => v, Err(_) => 0.0 }
}

impl Ctx<'_> {
    /// `assignSingleVarianceRatio(issparseforVR, isnoXadj)` and `assignVarianceRatio(MAC, issparseforVR, isnoXadj)`
    fn var_ratio(&self, mac: f64, sparse: bool, noxadj: bool) -> Result<f64, String> {
        let v = if sparse { &self.ratios.sparse } else if noxadj { &self.ratios.null_noxadj } else { &self.ratios.null };
        let at = |i: usize| -> Result<f64, String> {
            v.get(i).copied().ok_or_else(|| format!("the variance ratio file has no ratio {} of the kind '{}' (SAIGE stops here as well: index out of bounds)", i + 1, if sparse { "sparse" } else if noxadj { "null_noXadj" } else { "null" }))
        };
        if self.ratios.null.len() == 1 {
            // one ratio of the kind 'null': SAIGE copies the vector into a row vector, which takes one number only
            if v.len() != 1 { return Err(format!("the variance ratio file has one ratio of the kind 'null' and {} of the kind '{}' (SAIGE stops here as well: Mat::init(): requested size is not compatible with row vector layout)", v.len(), if sparse { "sparse" } else if noxadj { "null_noXadj" } else { "null" })); }
            return Ok(v[0]);
        }
        let (mut val, mut has) = (f64::NAN, false);
        for i in 0..self.cate_max.len() {
            if mac <= self.cate_max[i] && mac > *self.o.cate_min.get(i).ok_or("cateVarRatioMinMACVecExclude is too short")? { val = at(i)?; has = true; }
        }
        if !has && mac <= self.o.cate_min[0] { val = at(0)?; has = true; }
        if !has && mac > *self.cate_max.last().unwrap() { val = at(v.len().max(1) - 1)?; }
        Ok(val)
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
        if k == 1 {
            // Armadillo: a product whose left side is one row is the transposed product of the
            // right side, dgemv('T') of Z: another kernel than dgemv('N') of the row
            b[0] = gemv(true, p, 1, &z, x1)[0];
        } else {
            gemv_into(false, k, p, x1, &z, b);
        }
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

    /// `scoreTest` with the sparse covariance matrix: the genotypes adjusted for the covariates
    /// (left in `w.adj`), Sigma x = g by conjugate gradients, the variance g' x.
    fn score_sparse(&self, g1: &[f64], idx: &[usize], ratio: f64, w: &mut Work) -> Score {
        let m = self.m;
        let sigma = self.sigma.expect("a sparse matrix");
        let (mut prod, mut gt) = (std::mem::take(&mut w.prod), std::mem::take(&mut w.adj));
        self.adj_g(g1, idx, &mut prod, &mut gt);
        let s = dot(&gt, &m.res) / m.tau[0];
        let p2 = sigma.solve(&gt, &mut w.pcg);
        let mut var2 = dot(p2, &gt);
        if let Some(sx) = &m.sigma_ixx {
            // var2m - t_gtilde.t() * m_Sigma_iXXSigma_iX * m_X.t() * t_P2Vec, as Armadillo orders the product: ((g' S) X') P2
            let (n, p) = (m.n, m.p);
            let t1 = gemv(true, n, p, sx, &gt);
            gemv_into(false, n, p, &m.x, &t1, &mut prod);
            var2 -= gemv(true, n, 1, p2, &prod)[0];
        }
        (w.prod, w.adj) = (prod, gt);
        w.has_adj = true;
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

    /// `getMarkerPval`: the score test (with the sparse matrix, without covariate adjustment, or
    /// the usual one), then the saddlepoint approximation or the exact test.
    #[allow(clippy::too_many_arguments)]
    fn marker_pval(&self, g1: &[f64], nonzero: &[usize], zero: &dyn Fn() -> Vec<usize>, er_allowed: bool, noadj: bool, sparse: bool, ratio: f64, work: &mut Work) -> Result<Pv, String> {
        let (m, o, n) = (self.m, self.o, self.m.n);
        let n_zero = n - nonzero.len();
        work.has_adj = false;
        if sparse { if let Some(sg) = self.sigma { sg.check(self.m.n)?; } }
        let mut sc = if !sparse && noadj { self.score_noadj(g1, nonzero, ratio) } else if sparse { self.score_sparse(g1, nonzero, ratio, work) } else { self.score_fast(g1, nonzero, ratio, work) };
        let pval_nospa = sc.pval_str.clone();
        let std_stat = sc.tstat.abs() / sc.var1.sqrt();
        let mut converged = false;
        let mut pval_text = pval_nospa.clone();
        let is_er = (std_stat > o.spa_cutoff || std_stat.is_nan()) && m.binary && er_allowed;
        let mut er_k: Option<usize> = None;
        // the quantile of the Firth estimate's SE, where the estimate is made
        let mut firth_q: Option<f64> = None;
        // whether work.adj holds the adjusted genotypes of this marker (is_gtilde)
        let mut have_adj = work.has_adj;
        // what the saddlepoint approximation leaves for the conditional test (where it runs)
        let mut main_spa: Option<cond::MainSpa> = None;
        if !is_er {
            let mut spa_p = f64::NAN;
            if !std_stat.is_nan() && std_stat > o.spa_cutoff && m.binary {
                let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
                if !work.has_adj { self.adj_g(g1, nonzero, &mut prod, &mut gt); }
                let p_comp = n_zero as f64 / n as f64;
                let m1 = dot(&m.mu, &gt);
                let q = sc.tstat / (sc.var1 / sc.var2).sqrt() + m1;
                let qinv = if (q - m1) > 0.0 { -1.0 * (q - m1).abs() + m1 } else if (q - m1) == 0.0 { m1 } else { (q - m1).abs() + m1 };
                let (p_spa, conv) = if p_comp >= 0.5 && !sparse {
                    let g_nb: Vec<f64> = nonzero.iter().map(|&i| gt[i]).collect();
                    let mu_nb: Vec<f64> = nonzero.iter().map(|&i| m.mu[i]).collect();
                    let gmu_nb = dot(&g_nb, &mu_nb);
                    let na_mu = m1 - gmu_nb;
                    let terms: Vec<f64> = (0..g_nb.len()).map(|r| (mu_nb[r] * (1.0 - mu_nb[r])) * fast_libm::pow(g_nb[r], 2.0)).collect();
                    let na_sigma = sc.var2 - accu(&terms);
                    let c = spa::Cgf { mu: &mu_nb, g: &g_nb, na_mu, na_sigma, fast: true };
                    let r = spa::spa(&c, &gt, q, qinv, sc.pval, self.tol1, sc.islog);
                    if self.cond.is_some() { main_spa = Some(cond::MainSpa { m1, fast: Some(cond::FastParts { g_nb, mu_nb, na_mu, na_sigma }) }); }
                    r
                } else {
                    let c = spa::Cgf { mu: &m.mu, g: &gt, na_mu: 0.0, na_sigma: 0.0, fast: false };
                    if self.cond.is_some() { main_spa = Some(cond::MainSpa { m1, fast: None }); }
                    spa::spa(&c, &gt, q, qinv, sc.pval, self.tol1, sc.islog)
                };
                (work.prod, work.adj) = (prod, gt);
                spa_p = p_spa;
                have_adj = true;
                converged = conv;
                if converged {
                    let qval = qnorm(spa_p / 2.0, 0.0, 1.0, false, sc.islog).abs();
                    sc.se = sc.beta.abs() / qval;
                }
                if !sc.islog && spa_p == 0.0 { converged = false; }
                if converged { pval_text = if !sc.islog { fmt_e6(spa_p) } else { fmt_logp(spa_p) }; }
            }
            if m.binary && o.firth {
                // the p-value of the line (that of the approximation where it converged), a logarithm where the score test's is;
                // with a logarithm the logarithm is halved, as SAIGE does
                let pval = if converged { spa_p } else { sc.pval };
                if !sc.islog {
                    if pval <= o.firth_cutoff { firth_q = Some(qnorm(pval / 2.0, 0.0, 1.0, false, false)); }
                } else if pval <= fast_libm::log(o.firth_cutoff) {
                    firth_q = Some(qnorm(pval / 2.0, 0.0, 1.0, false, true));
                }
            }
        } else {
            let zero = zero();
            let (p_er, er_corr) = er::exact_pvalue(g1, &m.res, &m.mu, m.case_idx.len(), nonzero, &zero, !o.exact)?;
            if er_corr { er_k = Some(nonzero.len()); }
            pval_text = fmt_e6(p_er);
            let q_er;
            if p_er / 2.0 > 0.0 {
                q_er = num::boost_qnorm(p_er / 2.0).abs();
                sc.se = sc.beta.abs() / q_er;
                converged = true;
            } else {
                q_er = f64::INFINITY;
                sc.se = 0.0;
            }
            if o.firth && p_er <= o.firth_cutoff { firth_q = Some(q_er); }
        }
        let mut firth = None;
        if let Some(q) = firth_q {
            // fast_logistf_fit_simple on [1, gtilde], then SE from the p-value
            let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
            if !have_adj { self.adj_g(g1, nonzero, &mut prod, &mut gt); }
            let f = firth::fit(&gt, &m.y, &m.offset);
            (work.prod, work.adj) = (prod, gt);
            have_adj = true;
            let f = f?;
            sc.beta = f.beta;
            sc.se = f.beta.abs() / q.abs();
            firth = Some(f.converged);
        }
        // the conditional test, after the Firth estimate
        let mut cond_out = None;
        if let Some(c) = self.cond {
            let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
            if !have_adj { self.adj_g(g1, nonzero, &mut prod, &mut gt); }
            // where the saddlepoint approximation did not run: what it would have set for this marker
            let own = |gt: &[f64]| -> cond::MainSpa {
                let m1 = dot(&m.mu, gt);
                let fast = if n_zero as f64 / n as f64 >= 0.5 && !sparse {
                    let g_nb: Vec<f64> = nonzero.iter().map(|&i| gt[i]).collect();
                    let mu_nb: Vec<f64> = nonzero.iter().map(|&i| m.mu[i]).collect();
                    let na_mu = m1 - dot(&g_nb, &mu_nb);
                    let terms: Vec<f64> = (0..g_nb.len()).map(|r| (mu_nb[r] * (1.0 - mu_nb[r])) * fast_libm::pow(g_nb[r], 2.0)).collect();
                    let na_sigma = sc.var2 - accu(&terms);
                    Some(cond::FastParts { g_nb, mu_nb, na_mu, na_sigma })
                } else { None };
                cond::MainSpa { m1, fast }
            };
            let r = cond::block(self, c, &sc, ratio, &gt, main_spa.as_ref(), &own);
            (work.prod, work.adj) = (prod, gt);
            cond_out = Some(r.map_err(|e| e.unwrap_or_else(|| COND_SPA_UNSET.to_string()))?);
        }
        Ok(Pv { sc, text: pval_text, nospa: pval_nospa, converged, firth, cond: cond_out, er: er_k })
    }

    /// The tests of one marker and its line (`getMarkerPval` and what `mainMarkerInCPP` writes):
    /// `g1` the genotypes of the carriers `nonzero`, `zero` everyone else on demand.
    #[allow(clippy::too_many_arguments)]
    fn tail(&self, meta: &Meta, g1: &[f64], nonzero: &[usize], zero: &dyn Fn() -> Vec<usize>, flip: bool, alt_counts: f64, alt_freq: f64,
            missing_rate: f64, info: f64, mac: f64, groups: Option<Groups>, work: &mut Work) -> Result<Option<Line>, String> {
        let (m, o, n) = (self.m, self.o, self.m.n);
        // mainMarkerInCPP: with the fast test the first test is the one without the matrix
        let has_sigma = self.sigma.is_some();
        let sparse_cur = has_sigma && !self.fast;
        let er_allowed = mac <= o.max_mac_er && m.binary;
        let ratio = self.var_ratio(mac, sparse_cur, o.noadj)?;
        let mut pv = self.marker_pval(g1, nonzero, zero, er_allowed, o.noadj, sparse_cur, ratio, work).map_err(|e| if (self.cond.is_some() && e == COND_SPA_UNSET) || e.starts_with(er::ER_OVERFLOW) { format!("marker {}: {e}", meta.id) } else { e })?;
        if self.fast && !er_allowed && stod(&pv.text) < o.pval_cutoff {
            // the test again, with the covariates and, for the rarer markers, with the matrix
            let sparse_cur = has_sigma && !(mac > o.cate_min.last().copied().unwrap_or(f64::NAN));
            let ratio = self.var_ratio(mac, sparse_cur, false)?;
            pv = self.marker_pval(g1, nonzero, zero, false, false, sparse_cur, ratio, work)?;
        }
        #[cfg(feature = "cond_dump")]
        if let Some(c) = &pv.cond { if c.corrected { cond::dump(meta.id, &work.adj, &m.mu, c, pv.sc.var2, nonzero); } }
        let Pv { sc, text: pval_text, nospa: pval_nospa, converged, firth, cond: cond_out, er: er_k } = pv;
        let corrected = cond_out.as_ref().filter(|c| c.corrected).map(|_| meta.id.to_string());
        let er = er_k.map(|k| (format!("marker {}", meta.id), k));
        let sgn = if flip { -1.0 } else { 1.0 };
        let mut t = String::with_capacity(160);
        let mut put = |s: &str| { if !t.is_empty() { t.push('\t'); } t.push_str(s); };
        put(meta.chr); put(meta.pos); put(meta.id); put(meta.allele1); put(meta.allele2);
        put(&fmt_g(alt_counts)); put(&fmt_g(alt_freq));
        put(&fmt_g(if o.imputed { info } else { missing_rate }));
        put(&fmt_g(sc.beta * sgn)); put(&fmt_g(sc.se)); put(&fmt_g(sc.tstat * sgn)); put(&fmt_g(sc.var1)); put(&pval_text);
        if groups.is_some() {
            put(&pval_nospa);
            put(if converged { "true" } else { "false" });
        }
        if let Some(c) = &cond_out {
            put(&fmt_g(c.beta * sgn)); put(&fmt_g(c.se)); put(&fmt_g(c.tstat * sgn)); put(&fmt_g(c.var)); put(&c.pval);
            if groups.is_some() { put(&c.pval_na); }
        }
        if let Some(gr) = groups {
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
        Ok(Some(Line { text: t, firth, corrected, er }))
    }
}

pub(crate) fn header(binary: bool, imputed: bool, more: bool, cond: bool) -> String {
    let mut h = String::from("CHR\tPOS\tMarkerID\tAllele1\tAllele2\tAC_Allele2\tAF_Allele2\t");
    h.push_str(if imputed { "imputationInfo\t" } else { "MissingRate\t" });
    h.push_str("BETA\tSE\tTstat\tvar\tp.value\t");
    if binary { h.push_str("p.value.NA\tIs.SPA\t"); }
    if cond {
        h.push_str("BETA_c\tSE_c\tTstat_c\tvar_c\tp.value_c\t");
        if binary { h.push_str("p.value.NA_c\t"); }
    }
    if binary {
        h.push_str("AF_case\tAF_ctrl\tN_case\tN_ctrl");
        if more { h.push_str("\tN_case_hom\tN_case_het\tN_ctrl_hom\tN_ctrl_het"); }
        h.push('\n');
    } else {
        h.push_str("N\n");
    }
    h
}

/// `PlinkClass::getOneMarker(gIndex_prev, gIndex)` up to the read: a marker after the first of
/// the fileset is sought from the start when it is the first of its list (`gIndex_prev` 0), and
/// otherwise from where the file stands by the markers between (`fseek(SEEK_CUR)` of the
/// product in 64 bits, which goes back when negative); the first marker is read where the file stands.
fn plink_seek(at: &mut u64, g_index: u64, prev: u64, bpm: usize) {
    if g_index > 0 {
        if prev == 0 {
            *at = 3 + bpm as u64 * g_index;
        } else {
            let step = (bpm as u64).wrapping_mul(g_index.wrapping_sub(prev).wrapping_sub(1));
            if step > 0 { *at = at.wrapping_add(step); }
        }
    }
}

/// `fread()` of one marker where the file stands. At the end of the file nothing is read and
/// the place stays: SAIGE's buffer keeps the marker read last, which is the last of the
/// fileset (only a read of it leaves the file at its end, every place sought is that of a marker).
fn plink_read(bed: &mut std::fs::File, at: &mut u64, size: u64, buf: &mut [u8]) -> Result<(), String> {
    let bpm = buf.len() as u64;
    let end = *at >= size;
    let from = if end { size - bpm } else { *at };
    if from < 3 || from + bpm > size { return Err("SAIGE would read it outside the genotype file (the markers are in an order SAIGE does not handle)".to_string()); }
    bed.seek(SeekFrom::Start(from)).map_err(|e| e.to_string())?;
    bed.read_exact(buf).map_err(|e| e.to_string())?;
    if !end { *at += bpm; }
    Ok(())
}

/// Step 2: reads the model, tests the markers and writes SAIGE's result file.
pub fn run(a: HashMap<String, String>) -> Result<(), String> {
    let o = parse(a)?;
    let t0 = std::time::Instant::now();
    let m = Model::load(&o.model_file, &o.chrom, o.loco, o.firth)?;
    if o.firth && m.binary && m.n <= 2 { return Err("--is_Firth_beta=TRUE with a model of at most two samples is not ported (Armadillo takes another QR route there)".to_string()); }
    // above 20 carriers SAIGE resamples at random (er.rs); 13 to 20 are counted in the default
    // mode, and stop --exact at the marker, where SAIGE 1.5.3 stops or crashes
    if m.binary && o.max_mac_er > er::MAX_CARRIERS_ENUM as f64 { return Err(format!("--max_MAC_for_ER above {} is not ported: SAIGE draws the exact test of more than {} carriers at random (SAIGE itself warns above 4)", er::MAX_CARRIERS_ENUM, er::MAX_CARRIERS_ENUM)); }
    // setSparseSigma_new(), before the variance ratios are read
    let sigma = if o.sparse_grm.is_empty() { None } else { Some(sigma::Sigma::load(&o.sparse_grm, &o.sparse_ids, o.relatedness_cutoff, &m)?) };
    let ratios = read_ratios(&o.vr_file, sigma.is_some())?;
    if ratios.null.is_empty() { return Err(format!("{}: no variance ratio of the kind 'null'", o.vr_file)); }
    // SPAGMMATtest(): where the fast test is switched off, and where it stops
    let mut fast = o.fast_test;
    if fast && (!std::path::Path::new(&o.vr_file).exists() || o.pval_cutoff == 0.0) { fast = false; }
    if sigma.is_none() && !o.noadj { fast = false; }
    if fast && sigma.is_some() && ratios.null[0] == -1.0 {
        return Err("Variance ratios estimated without GRM are not found, so the fast tests can't be performed.\n Please set is_fastTest=FALSE or re-run the variance ratio estimation in Step 1 with --skipModelFitting=TRUE using the most recent version of the program.\n".to_string());
    }
    if sigma.is_none() && o.noadj && ratios.null_noxadj.len() != ratios.null.len() { return Err("--is_noadjCov=TRUE needs the variance ratios of the kind 'null_noXadj' (step 1 of SAIGE 1.5.3 or of saige_fast writes them)".to_string()); }
    if ratios.null.len() > 1 {
        if ratios.null.len() != o.cate_min.len() { return Err("ERROR! The number of variance ratios are different from the length of cateVarRatioMinMACVecExclude\n".to_string()); }
        if o.cate_min.len() != o.cate_max.len() + 1 { return Err("ERROR! The length of cateVarRatioMaxMACVecInclude does not match with the lenght of cateVarRatioMinMACVecExclude (-1)\n".to_string()); }
    }
    let mut cate_max = o.cate_max.clone();
    cate_max.push(m.n as f64);
    if o.group.is_some() { return region::run(&o, &m, &ratios, cate_max, sigma.as_ref(), fast, t0); }
    // SPAGMMATtest(): conditioning switches the fast test off
    let fast_off = !o.condition.is_empty() && fast;
    if fast_off { fast = false; }
    if o.input() != Input::Bed { return source::run(&o, &m, &ratios, cate_max, sigma.as_ref(), fast, fast_off, t0); }
    let PlinkFiles { file: mut bed, size, bpm, bim, pos_in_fam, .. } = open_plink(&o, &m)?;
    let (numeric, indices) = plink_indices(&bim, &o)?;
    let group: Vec<u8> = (0..m.n).map(|i| if !m.binary { 0 } else if m.y[i] == 1.0 { 1 } else if m.y[i] == 0.0 { 0 } else { 2 }).collect();
    // SAIGE's place in the file: it starts after the three leading bytes and moves as PLINK.cpp
    // seeks, through the conditioning markers first and then the markers tested
    let mut at: u64 = 3;
    let cond = if o.condition.is_empty() { None } else {
        cond::announce(fast_off);
        let gis = lookup_plink(&bim, &o, indices.iter().copied())?;
        cond::check_weights(&o, gis.len())?;
        let mut raw = vec![0u8; bpm];
        let mut vars = Vec::with_capacity(gis.len());
        for (i, &gi) in gis.iter().enumerate() {
            plink_seek(&mut at, gi, if i == 0 { 0 } else { gis[i - 1] }, bpm);
            plink_read(&mut bed, &mut at, size, &mut raw).map_err(|e| format!("conditioning marker {}: {e}", bim[gi as usize].id))?;
            vars.push(cond::plink_variant(&raw, &pos_in_fam, o.alt_first));
        }
        let ctx0 = Ctx { m: &m, o: &o, ratios: &ratios, cate_max: cate_max.clone(), pos_in_fam: &pos_in_fam, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25), sigma: sigma.as_ref(), fast, cond: None };
        Some(cond::build(&ctx0, vars, gis.len())?)
    };
    let groups = by_position(&bim, &o, numeric, indices);
    let ctx = Ctx { m: &m, o: &o, ratios: &ratios, cate_max, pos_in_fam: &pos_in_fam, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25), sigma: sigma.as_ref(), fast, cond: cond.as_ref() };
    let file = std::fs::File::create(&o.out).map_err(|_| format!("Output file {} can't be opened\n", o.out))?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    out.write_all(header(m.binary, o.imputed, o.more, cond.is_some()).as_bytes()).map_err(|e| e.to_string())?;
    if groups.is_empty() {
        // SAIGE has opened its output and written the header by now
        out.flush().map_err(|e| e.to_string())?;
        return Err(format!("No markers on chrom {} are found\n", o.chrom));
    }
    let (mut tested, mut written, mut n_corrected, mut n_er) = (0usize, 0usize, 0usize, 0usize);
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
        // SAIGE writes its result file a chunk of markers at a time: the lines of a chunk in
        // which a marker stops the run (the Firth estimate) are never written
        let firth_log = o.firth && m.binary;
        let chunks: usize = groups.iter().map(|(_, list)| list.len().div_ceil(o.chunk)).sum();
        let mut index = MarkerIndex::new(&o.out, o.chunk);
        for (_, list) in &groups {
            for chunk in list.chunks(o.chunk) {
                let mut pending = String::new();
                let (mut applied, mut conv) = (0usize, 0usize);
                for (bstart, batch) in chunk.chunks(BATCH).enumerate().map(|(k, b)| (k * BATCH, b)) {
                    if std::sync::Arc::get_mut(&mut shared).is_none() { shared = std::sync::Arc::new(Vec::new()); }
                    let raws = std::sync::Arc::get_mut(&mut shared).expect("bytes of its own");
                    raws.resize(batch.len() * bpm, 0);
                    for (k, &gi) in batch.iter().enumerate() {
                        let i = bstart + k;
                        plink_seek(&mut at, gi as u64, if i == 0 { 0 } else { chunk[i - 1] as u64 }, bpm);
                        plink_read(&mut bed, &mut at, size, &mut raws[k * bpm..(k + 1) * bpm]).map_err(|e| format!("marker {}: {e}", bim[gi].id))?;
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
                        if let Some(l) = l? {
                            if let Some(c) = l.firth { applied += 1; conv += c as usize; }
                            if let Some(id) = &l.corrected { corrected_note(id); n_corrected += 1; }
                            if let Some((w, k)) = &l.er { er_note(w, *k); n_er += 1; }
                            pending.push_str(&l.text);
                            written += 1;
                        }
                    }
                }
                out.write_all(pending.as_bytes()).map_err(|e| e.to_string())?;
                if firth_log { firth_note(applied, conv); }
                index.chunk_done(index.done + 1 == chunks)?;
            }
        }
        Ok(())
    })?;
    out.flush().map_err(|e| e.to_string())?;
    corrected_count(n_corrected);
    er_count(n_er);
    eprintln!("saige_fast {}: {} samples, {} markers read, {} pass the filters and are written, {} thread{}, {:.1} s", env!("CARGO_PKG_VERSION"), m.n, tested, written, o.threads, if o.threads == 1 { "" } else { "s" }, t0.elapsed().as_secs_f64());
    eprintln!("Wrote {}", o.out);
    Ok(())
}
