// SPDX-License-Identifier: GPL-3.0-or-later
//! `saige_fast fitNULLGLMM`: the options of SAIGE's `step1_fitNULLGLMM.R`, by their names.
use super::fit::NoHook;
use super::{fit_full, model, varratio, Opts};
use std::collections::HashMap;

pub const HELP: &str = "  saige_fast fitNULLGLMM --plinkFile=<prefix> --phenoFile=<file> --phenoCol=<name> --outputPrefix=<prefix> [options]
      Step 1 of SAIGE 1.5.3 (step1_fitNULLGLMM.R) with the full relationship matrix, or with a sparse one
      (--useSparseGRMtoFitNULL=TRUE --sparseGRMFile=<.mtx> --sparseGRMSampleIDFile=<file> [--relatednessCutoff]): the null model
      <prefix>.rda and the variance ratios <prefix>.varianceRatio.txt, both read by step 2 of SAIGE.
      With --useSparseGRMforVarRatio=TRUE --sparseGRMFile=<.mtx> --sparseGRMSampleIDFile=<file> the model is
      fitted with the full matrix, and the variance ratio file also gets the rows \"sparse\" that step 2 with a
      sparse matrix needs.
      The options have SAIGE's names and defaults:
      --plinkFile | --bedFile --bimFile --famFile, --phenoFile, --phenoCol, --sampleIDColinphenoFile (IID),
      --traitType=binary|quantitative (binary), --invNormalize (FALSE), --covarColList=a,b, --qCovarColList=a,
      --isCovariateOffset (TRUE), --isCovariateTransform (TRUE), --LOCO (TRUE), --tol (0.02), --maxiter (20),
      --tolPCG (1e-5), --maxiterPCG (500), --tauInit (0,0), --nrun (30), --traceCVcutoff (0.0025),
      --numRandomMarkerforVarianceRatio (30), --ratioCVcutoff (0.001), --skipVarianceRatioEstimation (FALSE),
      --isCateVarianceRatio (FALSE), --cateVarRatioMinMACVecExclude (10,20.5), --cateVarRatioMaxMACVecInclude (20.5),
      --includeNonautoMarkersforVarRatio (FALSE), --minMAFforGRM (0.01), --maxMissingRateforGRM (0.15),
      --minCovariateCount (-1), --isDiagofKinSetAsOne (FALSE), --SampleIDIncludeFile,
      --outputPrefix_varRatio, --IsOverwriteVarianceRatioFile (FALSE), --nThreads, --memoryChunk, --SPAcutoff
      Not ported, and refused when asked for: survival traits, --useSparseGRMforVarRatio=TRUE together with
      --useSparseGRMtoFitNULL=TRUE, --skipVarianceRatioEstimation=TRUE with --useSparseGRMtoFitNULL=TRUE,
      --sparseGRMFile without either option, --usePCGwithSparseGRM=TRUE, sex-specific runs, --isLowMemLOCO=TRUE,
      --skipModelFitting=TRUE.";

fn logical(v: &str, name: &str) -> Result<bool, String> {
    match v { "TRUE" | "T" | "true" | "True" => Ok(true), "FALSE" | "F" | "false" | "False" => Ok(false), _ => Err(format!("--{name}={v}: TRUE or FALSE is needed")) }
}

fn list(v: &str) -> Vec<String> { v.split(',').filter(|s| !s.is_empty()).map(|s| s.to_string()).collect() }

fn numbers(v: &str, name: &str) -> Result<Vec<f64>, String> {
    v.split(',').filter(|s| !s.is_empty()).map(|s| s.trim().parse::<f64>().map_err(|_| format!("{name} is not numeric\n"))).collect()
}

/// The options as given, into `Opts`; an option that is not ported stops with a message.
pub fn parse(mut a: HashMap<String, String>) -> Result<Opts, String> {
    let mut o = Opts::default();
    let mut take = |k: &str| a.remove(k);
    match take("plinkFile") {
        Some(p) if !p.is_empty() => { o.bed = format!("{p}.bed"); o.bim = format!("{p}.bim"); o.fam = format!("{p}.fam"); }
        _ => {
            o.bed = take("bedFile").ok_or("--plinkFile or --bedFile, --bimFile and --famFile are required")?;
            o.bim = take("bimFile").ok_or("--bimFile is required")?;
            o.fam = take("famFile").ok_or("--famFile is required")?;
        }
    }
    for k in ["bedFile", "bimFile", "famFile"] { let _ = take(k); }
    o.pheno_file = take("phenoFile").ok_or("--phenoFile is required")?;
    o.pheno_col = take("phenoCol").ok_or("--phenoCol is required")?;
    o.output_prefix = take("outputPrefix").ok_or("--outputPrefix is required")?;
    let num = |v: Option<String>, name: &str, d: f64| -> Result<f64, String> { match v { Some(s) => s.parse::<f64>().map_err(|_| format!("--{name}={s}: a number is needed")), None => Ok(d) } };
    let whole = |v: Option<String>, name: &str, d: usize| -> Result<usize, String> { match v { Some(s) => s.parse::<usize>().map_err(|_| format!("--{name}={s}: a whole number is needed")), None => Ok(d) } };
    let flag = |v: Option<String>, name: &str, d: bool| -> Result<bool, String> { match v { Some(s) => logical(&s, name), None => Ok(d) } };
    if let Some(v) = take("traitType") { o.trait_type = v; }
    if !matches!(o.trait_type.as_str(), "binary" | "quantitative") { return Err(format!("--traitType={}: binary and quantitative are ported", o.trait_type)); }
    o.inv_normalize = flag(take("invNormalize"), "invNormalize", false)?;
    o.covars = list(&take("covarColList").unwrap_or_default());
    o.qcovars = list(&take("qCovarColList").unwrap_or_default());
    if let Some(v) = take("sampleIDColinphenoFile") { o.id_col = v; }
    o.tol = num(take("tol"), "tol", o.tol)?;
    o.maxiter = whole(take("maxiter"), "maxiter", o.maxiter)?;
    o.tol_pcg = num(take("tolPCG"), "tolPCG", o.tol_pcg)?;
    o.maxiter_pcg = whole(take("maxiterPCG"), "maxiterPCG", o.maxiter_pcg)?;
    o.n_threads = whole(take("nThreads"), "nThreads", 1)?.max(1);
    o.num_markers_vr = whole(take("numRandomMarkerforVarianceRatio"), "numRandomMarkerforVarianceRatio", o.num_markers_vr)?;
    o.skip_variance_ratio = flag(take("skipVarianceRatioEstimation"), "skipVarianceRatioEstimation", false)?;
    if let Some(v) = take("tauInit") {
        let t = numbers(&v, "tauInit")?;
        if t.len() != 2 { return Err("--tauInit: two numbers are needed, as in 0,0".to_string()); }
        o.tau_init = [t[0], t[1]];
    }
    o.loco = flag(take("LOCO"), "LOCO", true)?;
    o.trace_cv_cutoff = num(take("traceCVcutoff"), "traceCVcutoff", o.trace_cv_cutoff)?;
    o.nrun = num(take("nrun"), "nrun", o.nrun as f64)? as usize;
    o.ratio_cv_cutoff = num(take("ratioCVcutoff"), "ratioCVcutoff", o.ratio_cv_cutoff)?;
    o.output_prefix_vr = take("outputPrefix_varRatio").unwrap_or_default();
    o.overwrite_vr = flag(take("IsOverwriteVarianceRatioFile"), "IsOverwriteVarianceRatioFile", false)?;
    o.cate_vr = flag(take("isCateVarianceRatio"), "isCateVarianceRatio", false)?;
    if let Some(v) = take("cateVarRatioMinMACVecExclude") { o.cate_min_mac = numbers(&v, "cateVarRatioMinMACVecExclude")?; }
    if let Some(v) = take("cateVarRatioMaxMACVecInclude") { o.cate_max_mac = numbers(&v, "cateVarRatioMaxMACVecInclude")?; }
    o.covariate_transform = flag(take("isCovariateTransform"), "isCovariateTransform", true)?;
    o.diag_one = flag(take("isDiagofKinSetAsOne"), "isDiagofKinSetAsOne", false)?;
    o.min_maf_grm = num(take("minMAFforGRM"), "minMAFforGRM", o.min_maf_grm)?;
    o.max_missing_grm = num(take("maxMissingRateforGRM"), "maxMissingRateforGRM", o.max_missing_grm)?;
    o.min_covariate_count = num(take("minCovariateCount"), "minCovariateCount", o.min_covariate_count)?;
    o.include_nonauto_vr = flag(take("includeNonautoMarkersforVarRatio"), "includeNonautoMarkersforVarRatio", false)?;
    o.covariate_offset = flag(take("isCovariateOffset"), "isCovariateOffset", true)?;
    if let Some(v) = take("SampleIDIncludeFile") { o.include_file = v; }
    // `.Random.seed` of an R session, one number per line: what r/saige_fast.R passes
    if let Some(f) = take("randomSeedFile") {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("cannot read {f}: {e}"))?;
        o.seed_state = Some(text.split_whitespace().map(|t| t.parse::<i32>().map_err(|_| format!("{f}: not a whole number: {t}"))).collect::<Result<_, _>>()?);
    }
    // accepted and without effect on the result
    for k in ["memoryChunk", "SPAcutoff"] { let _ = take(k); }
    // not ported: refused when they ask for something else than the default
    o.use_sparse_grm_null = flag(take("useSparseGRMtoFitNULL"), "useSparseGRMtoFitNULL", false)?;
    o.sparse_grm_file = take("sparseGRMFile").unwrap_or_default();
    o.sparse_grm_ids = take("sparseGRMSampleIDFile").unwrap_or_default();
    o.relatedness_cutoff = num(take("relatednessCutoff"), "relatednessCutoff", 0.0)?;
    // without variance ratios SAIGE sets useSparseGRMforVarRatio to FALSE
    o.use_sparse_grm_vr = flag(take("useSparseGRMforVarRatio"), "useSparseGRMforVarRatio", false)? && !o.skip_variance_ratio;
    if o.use_sparse_grm_null {
        if o.skip_variance_ratio { return Err("--skipVarianceRatioEstimation=TRUE with a sparse matrix is not ported yet".to_string()); }
        if o.use_sparse_grm_vr { return Err("--useSparseGRMforVarRatio=TRUE together with --useSparseGRMtoFitNULL=TRUE is not ported yet".to_string()); }
        o.n_threads = 1;
    } else if !o.use_sparse_grm_vr && !o.sparse_grm_file.is_empty() {
        return Err("--sparseGRMFile without --useSparseGRMtoFitNULL=TRUE or --useSparseGRMforVarRatio=TRUE is not ported yet".to_string());
    }
    for (k, default) in [("usePCGwithSparseGRM", "FALSE"), ("isLowMemLOCO", "FALSE"),
                         ("skipModelFitting", "FALSE"), ("FemaleOnly", "FALSE"), ("MaleOnly", "FALSE"), ("pcgforUhatforSurvAnalysis", "FALSE")] {
        if let Some(v) = take(k) { if logical(&v, k)? != (default == "TRUE") { return Err(format!("--{k}={v} is not ported yet")); } }
    }
    for k in ["eventTimeCol", "eventTimeBinSize", "sexCol"] {
        if let Some(v) = take(k) { if !v.is_empty() { return Err(format!("--{k} is not ported yet")); } }
    }
    for k in ["FemaleCode", "MaleCode"] { let _ = take(k); }
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    // the stops of fitNULLGLMM() itself (the files of the sparse matrix, the categorical
    // covariates, ...) come after it has created its output files: in run() and fit_full()
    Ok(o)
}

/// Step 1: fits the model and writes SAIGE's two files.
pub fn run(mut a: HashMap<String, String>) -> Result<(), String> {
    // where to leave the state of R's generator for the R session that calls
    let seed_out = a.remove("randomSeedOut");
    let o = parse(a)?;
    let model_out = format!("{}.rda", o.output_prefix);
    let vr_prefix = if o.output_prefix_vr.is_empty() { o.output_prefix.clone() } else { o.output_prefix_vr.clone() };
    let vr_out = format!("{vr_prefix}.varianceRatio.txt");
    // fitNULLGLMM() first creates the model file (empty, also when one is there) and the variance
    // ratio file (when none is there): every stop after this leaves them, as SAIGE's do
    let create = |f: &str| if let Err(e) = std::fs::File::create(f) { eprintln!("Warning: cannot create file '{f}', reason '{e}'"); };
    create(&model_out);
    let exists = |f: &str| std::path::Path::new(f).exists();
    if !o.skip_variance_ratio && !exists(&vr_out) { create(&vr_out); }
    else if !o.skip_variance_ratio && !o.overwrite_vr {
        return Err(format!("WARNING: The variance ratio file {vr_out} already exists. The new variance ratios will be output to {vr_out}. In order to avoid overwriting the file, please remove the {vr_out} or use the argument outputPrefix_varRatio to specify a different prefix to output the variance ratio(s). Otherwise, specify --IsOverwriteVarianceRatioFile=TRUE so the file will be overwritten with new variance ratio(s)"));
    }
    if o.use_sparse_grm_null || o.use_sparse_grm_vr {
        if !exists(&o.sparse_grm_file) { return Err(format!("sparseGRMFile {} does not exist!", o.sparse_grm_file)); }
        if !exists(&o.sparse_grm_ids) { return Err(format!("sparseGRMSampleIDFile {} does not exist!", o.sparse_grm_ids)); }
    }
    let t = std::time::Instant::now();
    let run = fit_full(&o, &mut NoHook)?;
    for l in &run.log { eprintln!("{l}"); }
    let obj = model::model_object(&run, &o)?;
    std::fs::write(&model_out, model::model_file(&obj)).map_err(|e| format!("cannot write {model_out}: {e}"))?;
    eprintln!("saige_fast {}: {} samples, variance components {} {}, {}converged, {:.1} s", env!("CARGO_PKG_VERSION"), run.prep.y.len(),
              run.fitted.tau[0], run.fitted.tau[1], if run.fitted.converged { "" } else { "NOT " }, t.elapsed().as_secs_f64());
    eprintln!("Wrote {model_out}");
    if let Some(f) = seed_out {
        let text: String = run.rng_final.random_seed().iter().map(|v| format!("{v}\n")).collect();
        std::fs::write(&f, text).map_err(|e| format!("cannot write {f}: {e}"))?;
    }
    // a stop in the variance ratios: the model is saved, the ratio file stays as it was
    if let Some(e) = run.vr_error { return Err(e); }
    if let Some(lines) = &run.var_ratio {
        std::fs::write(&vr_out, varratio::file_text(lines)).map_err(|e| format!("cannot write {vr_out}: {e}"))?;
        eprintln!("Wrote {vr_out}");
    }
    Ok(())
}
