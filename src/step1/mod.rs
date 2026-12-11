// SPDX-License-Identifier: GPL-3.0-or-later
//! SAIGE's step 1: the null mixed model (`fitNULLGLMM()` of SAIGE 1.5.3) and the variance
//! ratios, for a binary or a quantitative trait.
pub mod arma;
pub mod cli;
pub mod fit;
pub mod frame;
pub mod geno1;
pub mod kernel;
pub mod model;
pub mod prep;
pub mod solver;
pub mod sparse_grm;
pub mod varratio;

use crate::geno::Fileset;
use fast_rlib::rng::Rng;
use fit::{FitOpts, Fitted, Hook};

/// The options of `step1_fitNULLGLMM.R`, with its defaults.
#[derive(Clone, Debug)]
pub struct Opts {
    pub bed: String,
    pub bim: String,
    pub fam: String,
    pub pheno_file: String,
    pub pheno_col: String,
    pub trait_type: String,
    pub inv_normalize: bool,
    pub covars: Vec<String>,
    pub qcovars: Vec<String>,
    pub id_col: String,
    pub tol: f64,
    pub maxiter: usize,
    pub tol_pcg: f64,
    pub maxiter_pcg: usize,
    pub n_threads: usize,
    pub num_markers_vr: usize,
    pub skip_model_fitting: bool,
    pub skip_variance_ratio: bool,
    pub tau_init: [f64; 2],
    pub loco: bool,
    pub low_mem_loco: bool,
    pub trace_cv_cutoff: f64,
    pub nrun: usize,
    pub ratio_cv_cutoff: f64,
    pub output_prefix: String,
    pub output_prefix_vr: String,
    pub overwrite_vr: bool,
    pub sparse_grm_file: String,
    pub sparse_grm_ids: String,
    pub cate_vr: bool,
    pub relatedness_cutoff: f64,
    pub cate_min_mac: Vec<f64>,
    pub cate_max_mac: Vec<f64>,
    pub covariate_transform: bool,
    pub diag_one: bool,
    pub use_sparse_grm_null: bool,
    pub use_pcg_sparse: bool,
    pub use_sparse_grm_vr: bool,
    pub min_maf_grm: f64,
    pub max_missing_grm: f64,
    pub min_covariate_count: f64,
    pub include_nonauto_vr: bool,
    pub include_file: String,
    pub covariate_offset: bool,
    /// `.Random.seed` of the R session that calls (r/saige_fast.R); without it `set.seed(1)`, as SAIGE's script does
    pub seed_state: Option<Vec<i32>>,
}

impl Default for Opts {
    fn default() -> Opts {
        Opts {
            bed: String::new(), bim: String::new(), fam: String::new(), pheno_file: String::new(), pheno_col: String::new(),
            trait_type: "binary".into(), inv_normalize: false, covars: Vec::new(), qcovars: Vec::new(), id_col: "IID".into(),
            tol: 0.02, maxiter: 20, tol_pcg: 1e-5, maxiter_pcg: 500, n_threads: 1, num_markers_vr: 30, skip_model_fitting: false,
            skip_variance_ratio: false, tau_init: [0.0, 0.0], loco: true, low_mem_loco: false, trace_cv_cutoff: 0.0025, nrun: 30,
            ratio_cv_cutoff: 0.001, output_prefix: "~/".into(), output_prefix_vr: String::new(), overwrite_vr: false,
            sparse_grm_file: String::new(), sparse_grm_ids: String::new(), cate_vr: false, relatedness_cutoff: 0.0,
            cate_min_mac: vec![10.0, 20.5], cate_max_mac: vec![20.5], covariate_transform: true, diag_one: false,
            use_sparse_grm_null: false, use_pcg_sparse: false, use_sparse_grm_vr: false, min_maf_grm: 0.01, max_missing_grm: 0.15,
            min_covariate_count: -1.0, include_nonauto_vr: false, include_file: String::new(), covariate_offset: true, seed_state: None,
        }
    }
}

/// The fit with one chromosome left out of the relationship matrix.
pub struct LocoFit {
    pub alpha: Vec<f64>,
    pub eta: Vec<f64>,
    pub mu: Vec<f64>,
    pub y_work: Vec<f64>,
    pub cov: Vec<f64>,
}

/// Everything computed up to the fitted model.
pub struct Run {
    pub frame: frame::Frame,
    pub prep: prep::Prep,
    pub geno: Option<geno1::Geno1>,
    pub fitted: Fitted,
    /// Leave-one-chromosome-out was applied; then one entry per chromosome 1 to 22 (`None` for a
    /// chromosome without markers).
    pub loco: Option<Vec<Option<LocoFit>>>,
    /// The score-test matrices of the fitted model.
    pub score: model::ScoreNull,
    /// The lines of the variance ratio file, when the ratios were estimated.
    pub var_ratio: Option<Vec<varratio::VrLine>>,
    /// Where the variance ratios stopped: SAIGE has saved the model by then.
    pub vr_error: Option<String>,
    /// R's random number generator as the whole step leaves it.
    pub rng_final: Rng,
    pub log: Vec<String>,
}

/// The first column of the marker table of the fileset, one entry per marker.
fn chromosomes(path: &str) -> Result<Vec<String>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    Ok(text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split_whitespace().next().unwrap_or("").to_string()).collect())
}

/// `updateChrStartEndIndexVec(chrVec)`: for the chromosomes 1 to 22 the first and the last
/// place (from 0) among the given markers, and whether leave-one-chromosome-out can be done.
pub fn chr_ranges(chr: &[&String], log: &mut Vec<String>) -> Result<(bool, Vec<Option<(usize, usize)>>), String> {
    // data.table reads the column as numbers when every entry is a whole number, else as text
    let numeric = chr.iter().all(|c| !c.is_empty() && c.len() <= 9 && c.bytes().all(|b| b.is_ascii_digit()));
    let is = |c: &String, i: usize| if numeric { c.parse::<usize>().ok() == Some(i) } else { *c == i.to_string() };
    log.push("WARNING: Genetic variants needs to be ordered by chromosome and position in the Plink file".to_string());
    let mut v: Vec<Option<(usize, usize)>> = Vec::with_capacity(22);
    for i in 1..=22usize {
        let first = chr.iter().position(|c| is(c, i));
        match first {
            Some(lo) => {
                let hi = chr.iter().rposition(|c| is(c, i)).unwrap();
                if i > 1 {
                    if let Some((plo, phi)) = v[i - 2] {
                        if lo <= plo || hi <= phi { return Err("ERROR! chromosomes need to be ordered from 1 to 22 in the bim file.\n".to_string()); }
                    }
                }
                v.push(Some((lo, hi)));
            }
            None => v.push(None),
        }
    }
    let show = |f: &dyn Fn(&(usize, usize)) -> usize| v.iter().map(|r| r.as_ref().map(|r| f(r).to_string()).unwrap_or_else(|| "NA".to_string())).collect::<Vec<_>>().join(" ");
    log.push(format!("chromosomeStartIndexVec:  {} ", show(&|r| r.0)));
    log.push(format!("chromosomeEndIndexVec:  {} ", show(&|r| r.1)));
    let loco = v.iter().filter(|r| r.is_some()).count() > 1;
    if !loco { log.push("WARNING: The number of autosomal chromosomes is less than 2 and leave-one-chromosome-out can't be conducted! ".to_string()); }
    Ok((loco, v))
}

/// SAIGE's stop where `arma::spsolve` finds no solution for the sparse covariance matrix (one
/// with a sample without a diagonal entry, or with a value R read as NA). It is raised inside a
/// solve, as Armadillo's exception is, and comes out of [`fit_full`] as its error.
pub struct SolveFailed(pub String);

/// `f()`, with a [`SolveFailed`] raised in it as the error.
fn stops_of_solves<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    static QUIET: std::sync::Once = std::sync::Once::new();
    QUIET.call_once(|| {
        let shown = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| if !info.payload().is::<SolveFailed>() { shown(info) }));
    });
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(r) => r,
        Err(p) => match p.downcast::<SolveFailed>() { Ok(e) => Err(e.0), Err(p) => std::panic::resume_unwind(p) },
    }
}

/// The null model and the variance ratios (`fitNULLGLMM()` after its checks of the options).
/// A stop in the variance ratios is returned in `vr_error`, with the model.
pub fn fit_full(o: &Opts, hook: &mut dyn Hook) -> Result<Run, String> {
    stops_of_solves(|| fit_inner(o, hook))
}

fn fit_inner(o: &Opts, hook: &mut dyn Hook) -> Result<Run, String> {
    let mut log = Vec::new();
    let binary = match o.trait_type.as_str() { "binary" => true, "quantitative" => false, t => return Err(format!("traitType {t} is not ported: binary and quantitative are")) };
    let mut fs = Fileset::open(&o.bed, &o.bim, &o.fam)?;
    log.push(format!("{}  samples have genotypes", fs.n));
    // with a sparse matrix only its samples are analysed, and no chromosome is left out
    let sparse_ids: Option<Vec<String>> = if o.use_sparse_grm_null || o.use_sparse_grm_vr {
        if !std::path::Path::new(&o.sparse_grm_file).exists() { return Err(format!("sparseGRMFile {} does not exist!", o.sparse_grm_file)); }
        if !std::path::Path::new(&o.sparse_grm_ids).is_file() { return Err(format!("sparseGRMSampleIDFile {} does not exist!", o.sparse_grm_ids)); }
        // mmat_nomissing$IID %in% the IDs as fread() reads them
        Some(crate::rsparse::read_ids(&o.sparse_grm_ids)?.into_iter().flatten().collect())
    } else { None };
    let fo = frame::FrameOpts { pheno_file: &o.pheno_file, pheno_col: &o.pheno_col, covars: &o.covars, qcovars: &o.qcovars, id_col: &o.id_col,
                                include_file: &o.include_file, geno_ids: &fs.ids, grm_ids: sparse_ids.as_deref() };
    let chr_all = chromosomes(&o.bim)?;
    let mut loco = o.loco && !o.use_sparse_grm_null;
    if o.use_sparse_grm_null { log.push("Leave-one-chromosome-out is not applied".to_string()); }
    if loco { loco = chr_ranges(&chr_all.iter().collect::<Vec<_>>(), &mut log)?.0; }
    let mut fr = frame::build(&fo, &mut log)?;
    let po = prep::PrepOpts { binary, inv_normalize: o.inv_normalize, covariate_transform: o.covariate_transform, covariate_offset: o.covariate_offset, min_covariate_count: o.min_covariate_count };
    let pr = prep::prepare(&mut fr, &po, &o.pheno_col, &mut log)?;
    // step1_fitNULLGLMM.R: set.seed(1)
    let mut rng = match &o.seed_state { Some(v) => Rng::from_random_seed(v)?, None => Rng::set_seed(1) };
    let (min_mac_vr, max_mac_vr) = if o.cate_vr {
        (o.cate_min_mac.iter().cloned().fold(f64::INFINITY, f64::min) as f32, o.cate_max_mac.iter().cloned().fold(f64::NEG_INFINITY, f64::max) as f32)
    } else { (20.0, -1.0) };
    let go = geno1::GenoOpts { min_maf: o.min_maf_grm as f32, max_missing: o.max_missing_grm as f32, var_ratio: !o.skip_variance_ratio, min_mac_vr, max_mac_vr };
    let g = geno1::load(&mut fs, &fr.index_geno, &go, &mut rng)?;
    log.push(format!("{} markers with MAF >= {} and missing rate <= {}", g.grm.len(), o.min_maf_grm as f32, o.max_missing_grm as f32));
    let fopts = FitOpts { maxiter: o.maxiter, tol: o.tol, nrun: o.nrun, tol_pcg: o.tol_pcg, maxiter_pcg: o.maxiter_pcg, trace_cv_cutoff: o.trace_cv_cutoff, tau_init: o.tau_init };
    let n = fr.y.len();
    let x = arma::FMat::from_f64(n, pr.x.names.len(), &pr.x.m.data);
    let offset = pr.offset.clone().unwrap_or_else(|| vec![0.0; n]);
    // the chromosomes of the markers of the relationship matrix
    let mut ranges = Vec::new();
    if loco {
        let kept: Vec<&String> = g.grm.index.iter().map(|&i| &chr_all[i as usize]).collect();
        let r = chr_ranges(&kept, &mut log)?;
        loco = r.0;
        ranges = r.1;
    }
    let (mut full, mut sparse);
    let s: &mut dyn solver::Sigma = if o.use_sparse_grm_null {
        sparse = sparse_grm::SparseGrm::load(&o.sparse_grm_file, &o.sparse_grm_ids, o.relatedness_cutoff, &fr.ids, &mut log)?;
        // an ID that is there twice: more rows than samples, and SAIGE's fit stops at its first product
        if sparse.n != fr.ids.len() { return Err("Mat::operator(): index out of bounds".to_string()); }
        &mut sparse
    } else {
        full = solver::FullGrm::new(&g, o.diag_one, o.maxiter_pcg, o.tol_pcg as f32);
        full.threads = o.n_threads.max(1);
        &mut full
    };
    // getsubGRM() is also called when the sparse matrix is for the variance ratios only: its stops
    if o.use_sparse_grm_vr { sparse_grm::SparseGrm::load(&o.sparse_grm_file, &o.sparse_grm_ids, o.relatedness_cutoff, &fr.ids, &mut log)?; }
    let fitted = if binary {
        fit::fit_binary(s, pr.family, &pr.y, &x, &offset, &pr.fit0.coefficients, &pr.fit0.linear_predictors, &fopts, hook)?
    } else {
        fit::fit_quantitative(s, pr.family, &pr.y, &x, &offset, &pr.fit0.coefficients, &pr.fit0.linear_predictors, &pr.fit0.fitted_values, &fopts, hook)?
    };
    // leave one chromosome out: the coefficients again for each, each starting from the one before
    let loco_fits = if loco && !o.low_mem_loco {
        let (mut alpha, mut eta) = (fitted.alpha.clone(), fitted.eta.clone());
        let mut v = Vec::with_capacity(22);
        for (j, r) in ranges.iter().enumerate() {
            match r {
                Some((lo, hi)) => {
                    log.push(format!("leave chromosome  {}  out", j + 1));
                    s.set_loco(Some((*lo, *hi)));
                    let rc = fit::get_coef_loco(s, pr.family, &pr.y, &x, fitted.tau, &alpha, &eta, &offset, o.maxiter, if binary { o.tol } else { 0.1 }, hook)?;
                    alpha = rc.alpha.clone();
                    eta = rc.eta.clone();
                    v.push(Some(LocoFit { alpha: rc.alpha, eta: rc.eta, mu: rc.mu, y_work: rc.y_work, cov: rc.c.cov }));
                }
                None => v.push(None),
            }
        }
        s.set_loco(None);
        Some(v)
    } else { None };
    let x_score = pr.xorig.as_ref().unwrap_or(&pr.x);
    let score = model::score_null(&fitted.mu, &model::mu2_of(binary, &fitted.mu, fitted.tau), &pr.y, x_score)?;
    // the generator after the fit: where the last trace estimate left it, or untouched since the markers were drawn
    let mut rng = fitted.rng.clone().unwrap_or(rng);
    // SAIGE saves the model here, before the variance ratios
    let (mut var_ratio, mut vr_error) = (None, None);
    if !o.skip_variance_ratio {
        log.push("Start estimating variance ratios".to_string());
        let vo = varratio::VrOpts { num_markers: o.num_markers_vr, ratio_cv_cutoff: o.ratio_cv_cutoff, cate: o.cate_vr, cate_min_mac: o.cate_min_mac.clone(), cate_max_mac: o.cate_max_mac.clone(), include_nonauto: o.include_nonauto_vr };
        let sv = varratio::SparseVr { mtx: &o.sparse_grm_file, ids_file: &o.sparse_grm_ids, model_ids: &fr.ids };
        match stops_of_solves(|| varratio::variance_ratios(s, if o.use_sparse_grm_vr { Some(&sv) } else { None }, &g.vr, pr.family, binary, &pr.y, x_score, &score.xv, &score.xxvx_inv, &fitted.eta, &fitted.mu, fitted.tau, &chr_all, &mut rng, &vo, hook, &mut log)) {
            Ok(v) => var_ratio = Some(v),
            Err(e) => vr_error = Some(e),
        }
    }
    Ok(Run { frame: fr, prep: pr, geno: Some(g), fitted, loco: loco_fits, score, var_ratio, vr_error, rng_final: rng, log })
}
