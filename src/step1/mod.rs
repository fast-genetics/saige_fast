// SPDX-License-Identifier: GPL-3.0-or-later
//! SAIGE's step 1: the null mixed model (`fitNULLGLMM()` of SAIGE 1.5.3) and the variance
//! ratios, for a binary or a quantitative trait.
pub mod arma;
pub mod fit;
pub mod frame;
pub mod geno1;
pub mod prep;
pub mod solver;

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
            min_covariate_count: -1.0, include_nonauto_vr: false, include_file: String::new(), covariate_offset: true,
        }
    }
}

/// Everything computed up to the fitted model.
pub struct Run {
    pub frame: frame::Frame,
    pub prep: prep::Prep,
    pub geno: Option<geno1::Geno1>,
    pub fitted: Fitted,
    pub log: Vec<String>,
}

/// The fit of the null model with the full relationship matrix, without the
/// leave-one-chromosome-out fits and without the variance ratios.
pub fn fit_full(o: &Opts, hook: &mut dyn Hook) -> Result<Run, String> {
    let mut log = Vec::new();
    let binary = match o.trait_type.as_str() { "binary" => true, "quantitative" => false, t => return Err(format!("traitType {t} is not ported: binary and quantitative are")) };
    let mut fs = Fileset::open(&o.bed, &o.bim, &o.fam)?;
    log.push(format!("{}  samples have genotypes", fs.n));
    let fo = frame::FrameOpts { pheno_file: &o.pheno_file, pheno_col: &o.pheno_col, covars: &o.covars, qcovars: &o.qcovars, id_col: &o.id_col,
                                include_file: &o.include_file, geno_ids: &fs.ids, grm_ids: None };
    let mut fr = frame::build(&fo, &mut log)?;
    let po = prep::PrepOpts { binary, inv_normalize: o.inv_normalize, covariate_transform: o.covariate_transform, covariate_offset: o.covariate_offset, min_covariate_count: o.min_covariate_count };
    let pr = prep::prepare(&mut fr, &po, &o.pheno_col, &mut log)?;
    // step1_fitNULLGLMM.R: set.seed(1)
    let mut rng = Rng::set_seed(1);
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
    let fitted = {
        let mut s = solver::FullGrm::new(&g, o.diag_one, o.maxiter_pcg, o.tol_pcg as f32);
        if binary {
            fit::fit_binary(&mut s, pr.family, &pr.y, &x, &offset, &pr.fit0.coefficients, &pr.fit0.linear_predictors, &fopts, hook)?
        } else {
            fit::fit_quantitative(&mut s, pr.family, &pr.y, &x, &offset, &pr.fit0.coefficients, &pr.fit0.linear_predictors, &pr.fit0.fitted_values, &fopts, hook)?
        }
    };
    Ok(Run { frame: fr, prep: pr, geno: Some(g), fitted, log })
}
