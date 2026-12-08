// SPDX-License-Identifier: GPL-3.0-or-later
//! The fit of the null mixed model: `glmmkin.ai_PCG_Rcpp_Binary()`,
//! `glmmkin.ai_PCG_Rcpp_Quantitative()` and `Get_Coef()` of R/SAIGE_fitGLMM_fast.R, and
//! `getCoefficients`, `getAIScore`, `GetTrace`, `fitglmmaiRPCG` (and their `_q` forms) of
//! src/SAIGE_fitGLMM_fast.cpp.
//!
//! SAIGE alternates between R, which computes in double, and its C++ code, which computes
//! in `float`: every vector handed to C++ is rounded to float, every result comes back as
//! the double of a float. The functions here keep that boundary where SAIGE has it.
use super::arma::{cal_cv, dot, dvec, fvec, inv_sympd, mean, mul, symmatu, FMat};
use super::solver::Sigma;
use fast_r_openblas::glm::Family;
use fast_rlib::rng::Rng;

/// Called with the result of every inner function, in SAIGE's order: for the comparison with
/// a recorded run of SAIGE (validation/step1/record.R), and for nothing otherwise.
pub trait Hook {
    fn at(&mut self, _name: &str, _values: &[(&str, &[f64])]) {}
    fn note(&mut self, _line: String) {}
}
pub struct NoHook;
impl Hook for NoHook {}

pub struct FitOpts {
    pub maxiter: usize,
    pub tol: f64,
    pub nrun: usize,
    pub tol_pcg: f64,
    pub maxiter_pcg: usize,
    pub trace_cv_cutoff: f64,
    pub tau_init: [f64; 2],
}

/// What `getCoefficients` returns (doubles of the floats).
#[derive(Clone)]
pub struct Coef {
    pub sigma_iy: Vec<f64>,
    /// n x p
    pub sigma_ix: Vec<f64>,
    /// p x p
    pub cov: Vec<f64>,
    pub alpha: Vec<f64>,
    pub eta: Vec<f64>,
}

/// What `Get_Coef` returns.
#[derive(Clone)]
pub struct GetCoef {
    pub y_work: Vec<f64>,
    pub alpha: Vec<f64>,
    pub eta: Vec<f64>,
    pub w: Vec<f64>,
    pub mu: Vec<f64>,
    pub c: Coef,
}

fn inv_or_stop(a: &FMat) -> Result<FMat, String> {
    match inv_sympd(&symmatu(a))? {
        Some(m) => Ok(m),
        None => Err("the matrix X' Sigma^-1 X of the covariates is not positive definite; SAIGE turns to a pseudo-inverse here (arma::pinv), which is not reproduced".to_string()),
    }
}

/// `getCoefficients(Yvec, Xmat, wVec, tauVec, maxiterPCG, tolPCG)`
pub fn get_coefficients(s: &mut dyn Sigma, y: &[f64], x: &FMat, w: &[f64], tau: [f64; 2], hook: &mut dyn Hook) -> Result<Coef, String> {
    get_coefficients_named(s, y, x, w, tau, "getCoefficients", hook)
}

fn get_coefficients_named(s: &mut dyn Sigma, y: &[f64], x: &FMat, w: &[f64], tau: [f64; 2], name: &str, hook: &mut dyn Hook) -> Result<Coef, String> {
    let (n, p) = (x.r, x.c);
    let (yf, wf, tf) = (fvec(y), fvec(w), [tau[0] as f32, tau[1] as f32]);
    let sigma_iy = s.solve(&wf, tf, &yf);
    let mut sigma_ix = FMat::zeros(n, p);
    for j in 0..p {
        let col = s.solve(&wf, tf, x.col(j));
        sigma_ix.col_mut(j).copy_from_slice(&col);
    }
    let xt = x.t();
    let cov = inv_or_stop(&mul(&xt, &sigma_ix))?;
    let sigma_ixt = sigma_ix.t();
    let ym = FMat { r: n, c: 1, d: yf.clone() };
    let sixty = mul(&sigma_ixt, &ym);
    let alpha = mul(&cov, &sixty);
    let t = mul(&sigma_ix, &alpha);
    let eta: Vec<f32> = (0..n).map(|i| yf[i] - tf[0] * (sigma_iy[i] - t.d[i]) / wf[i]).collect();
    let c = Coef { sigma_iy: dvec(&sigma_iy), sigma_ix: sigma_ix.to_f64(), cov: cov.to_f64(), alpha: alpha.to_f64(), eta: dvec(&eta) };
    hook.at(name, &[("Sigma_iY", &c.sigma_iy), ("Sigma_iX", &c.sigma_ix), ("cov", &c.cov), ("alpha", &c.alpha), ("eta", &c.eta)]);
    Ok(c)
}

/// The working response and weights of the family at a linear predictor.
fn working(family: Family, y: &[f64], eta: &[f64], offset: &[f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = y.len();
    let mu: Vec<f64> = eta.iter().map(|&e| family.linkinv(e)).collect();
    let mut yw = Vec::with_capacity(n);
    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        let me = family.mu_eta(eta[i]);
        yw.push(eta[i] - offset[i] + (y[i] - mu[i]) / me);
        let sw = me / family.variance(mu[i]).sqrt();
        w.push(sw * sw);
    }
    (mu, yw, w)
}

/// `Get_Coef(y, X, tau, family, alpha0, eta0, offset, ...)`: the fixed effects for a given tau,
/// iterated until they settle (within `tol_coef`).
#[allow(clippy::too_many_arguments)]
pub fn get_coef(s: &mut dyn Sigma, family: Family, y: &[f64], x: &FMat, tau: [f64; 2], alpha0: &[f64], eta0: &[f64], offset: &[f64], maxiter: usize, tol_coef: f64, hook: &mut dyn Hook) -> Result<GetCoef, String> {
    get_coef_named(s, family, y, x, tau, alpha0, eta0, offset, maxiter, tol_coef, false, hook)
}

/// `Get_Coef_LOCO(...)`: the same with the chromosome that the solver leaves out.
#[allow(clippy::too_many_arguments)]
pub fn get_coef_loco(s: &mut dyn Sigma, family: Family, y: &[f64], x: &FMat, tau: [f64; 2], alpha0: &[f64], eta0: &[f64], offset: &[f64], maxiter: usize, tol_coef: f64, hook: &mut dyn Hook) -> Result<GetCoef, String> {
    get_coef_named(s, family, y, x, tau, alpha0, eta0, offset, maxiter, tol_coef, true, hook)
}

#[allow(clippy::too_many_arguments)]
fn get_coef_named(s: &mut dyn Sigma, family: Family, y: &[f64], x: &FMat, tau: [f64; 2], alpha0: &[f64], eta0: &[f64], offset: &[f64], maxiter: usize, tol_coef: f64, loco: bool, hook: &mut dyn Hook) -> Result<GetCoef, String> {
    let n = y.len();
    let (mut mu, mut yw, mut w) = working(family, y, eta0, offset);
    let mut alpha0 = alpha0.to_vec();
    let mut last: Option<(Coef, Vec<f64>, Vec<f64>)> = None;
    for _ in 0..maxiter {
        let c = get_coefficients_named(s, &yw, x, &w, tau, if loco { "getCoefficients_LOCO" } else { "getCoefficients" }, hook)?;
        let alpha = c.alpha.clone();
        let eta: Vec<f64> = (0..n).map(|i| c.eta[i] + offset[i]).collect();
        let r = working(family, y, &eta, offset);
        mu = r.0; yw = r.1; w = r.2;
        let crit = alpha.iter().zip(&alpha0).map(|(a, a0)| (a - a0).abs() / (a.abs() + a0.abs() + tol_coef)).fold(f64::NEG_INFINITY, f64::max);
        let done = crit < tol_coef;
        last = Some((c, alpha.clone(), eta));
        if done { break; }
        alpha0 = alpha;
    }
    let (c, alpha, eta) = last.ok_or("maxiter is 0")?;
    hook.at(if loco { "Get_Coef_LOCO" } else { "Get_Coef" }, &[("Y", &yw), ("alpha", &alpha), ("eta", &eta), ("W", &w), ("mu", &mu)]);
    Ok(GetCoef { y_work: yw, alpha, eta, w, mu, c })
}

/// The random signs of the trace estimator: `nb(n) * 2 - 1`, that is `rbinom(n, 1, 0.5)` of R.
fn signs(rng: &mut Rng, n: usize) -> Vec<f32> {
    // R's rbinom with one trial and probability one half takes one uniform number per draw: 1 when it is not below one half
    (0..n).map(|_| if rng.unif_rand() < 0.5 { -1.0f32 } else { 1.0f32 }).collect()
}

/// `Sigma_iv - Sigma_iX * (cov * (Sigma_iXt * v))` for `Sigma_iv` already solved: the
/// projection P applied to a vector.
fn project(sigma_iv: &[f32], sigma_ix: &FMat, sigma_ixt: &FMat, cov: &FMat, v: &[f32]) -> Vec<f32> {
    let vm = FMat { r: v.len(), c: 1, d: v.to_vec() };
    let t = mul(sigma_ix, &mul(cov, &mul(sigma_ixt, &vm)));
    (0..v.len()).map(|i| sigma_iv[i] - t.d[i]).collect()
}

/// `GetTrace` (and `GetTrace_q`, which also returns the trace of P itself): the trace of P K
/// by Hutchinson's estimator with `nrun` vectors of random signs after `set.seed(200)`, ten
/// more at a time while the coefficient of variation is above the cut-off.
#[allow(clippy::too_many_arguments)]
fn get_trace(s: &mut dyn Sigma, sigma_ix: &FMat, w: &[f32], tau: [f32; 2], cov: &FMat, nrun: usize, cutoff: f32, both: bool, last: &mut Option<Rng>) -> (f32, f32) {
    let n = s.n();
    let mut rng = Rng::set_seed(200);
    let sigma_ixt = sigma_ix.t();
    let (mut t1, mut t0): (Vec<f32>, Vec<f32>) = (vec![0.0; nrun], vec![0.0; nrun]);
    let (mut start, mut end) = (0usize, nrun);
    loop {
        for i in start..end {
            let u = signs(&mut rng, n);
            let sigma_iu = s.solve(w, tau, &u);
            let pu = project(&sigma_iu, sigma_ix, &sigma_ixt, cov, &u);
            let au = s.kin(&u);
            t1[i] = dot(&au, &pu);
            if both { t0[i] = dot(&u, &pu); }
        }
        let cv1 = cal_cv(&t1);
        let cv0 = if both { cal_cv(&t0) } else { 0.0 };
        if cv1 > cutoff || (both && cv0 > cutoff) {
            start = end;
            end += 10;
            t1.resize(end, 0.0);
            t0.resize(end, 0.0);
        } else {
            break;
        }
    }
    // what R's generator is left at: the variance ratios draw their markers from here
    *last = Some(rng);
    (mean(&t1), if both { mean(&t0) } else { 0.0 })
}

pub struct AiScore {
    pub ypapy: f64,
    pub trace: f64,
    pub ai: f64,
}

/// `getAIScore` (binary traits).
#[allow(clippy::too_many_arguments)]
fn get_ai_score(s: &mut dyn Sigma, yw: &[f64], w: &[f64], tau: [f64; 2], c: &Coef, p: usize, o: &FitOpts, last: &mut Option<Rng>, hook: &mut dyn Hook) -> AiScore {
    let n = yw.len();
    let (yf, wf, tf) = (fvec(yw), fvec(w), [tau[0] as f32, tau[1] as f32]);
    let sigma_iy = fvec(&c.sigma_iy);
    let sigma_ix = FMat::from_f64(n, p, &c.sigma_ix);
    let cov = FMat::from_f64(p, p, &c.cov);
    let sigma_ixt = sigma_ix.t();
    let py1 = project(&sigma_iy, &sigma_ix, &sigma_ixt, &cov, &yf);
    let apy = s.kin(&py1);
    let ypapy = dot(&py1, &apy);
    let (trace, _) = get_trace(s, &sigma_ix, &wf, tf, &cov, o.nrun, o.trace_cv_cutoff as f32, false, last);
    let papy_1 = s.solve(&wf, tf, &apy);
    let papy = project(&papy_1, &sigma_ix, &sigma_ixt, &cov, &papy_1);
    let ai = dot(&apy, &papy);
    let r = AiScore { ypapy: ypapy as f64, trace: trace as f64, ai: ai as f64 };
    hook.at("getAIScore", &[("YPAPY", &[r.ypapy]), ("Trace", &[r.trace]), ("PY", &dvec(&py1)), ("AI", &[r.ai])]);
    r
}

/// `fitglmmaiRPCG` (binary traits): one step of the variance component of the relationship matrix.
#[allow(clippy::too_many_arguments)]
fn fit_ai_binary(s: &mut dyn Sigma, yw: &[f64], w: &[f64], tau: [f64; 2], c: &Coef, p: usize, o: &FitOpts, last: &mut Option<Rng>, hook: &mut dyn Hook) -> [f64; 2] {
    let mut silent = NoHook;
    let re = get_ai_score(s, yw, w, tau, c, p, o, last, &mut silent);
    let tol = o.tol as f32;
    let (ypapy, trace, ai) = (re.ypapy as f32, re.trace as f32, re.ai as f32);
    let score1 = ypapy - trace;
    let dtau = score1 / ai;
    let tau0 = [tau[0] as f32, tau[1] as f32];
    let mut t = tau0;
    t[1] = tau0[1] + dtau;
    for v in t.iter_mut() { if *v < tol { *v = 0.0; } }
    let mut step = 1.0f32;
    while t[1] < 0.0 {
        step *= 0.5;
        t[1] = tau0[1] + step * dtau;
    }
    for v in t.iter_mut() { if *v < tol { *v = 0.0; } }
    let out = [t[0] as f64, t[1] as f64];
    hook.at("fitglmmaiRPCG", &[("tau", &out)]);
    out
}

pub struct AiScoreQ {
    pub ypapy: f64,
    pub ypa0py: f64,
    pub trace: [f64; 2],
    pub ai: [f32; 4],
}

/// `getAIScore_q` (quantitative traits): both variance components.
#[allow(clippy::too_many_arguments)]
fn get_ai_score_q(s: &mut dyn Sigma, yw: &[f64], x: &FMat, w: &[f64], tau: [f64; 2], c: &Coef, o: &FitOpts, last: &mut Option<Rng>, hook: &mut dyn Hook) -> Result<AiScoreQ, String> {
    let (n, p) = (x.r, x.c);
    let (yf, wf, tf) = (fvec(yw), fvec(w), [tau[0] as f32, tau[1] as f32]);
    let sigma_iy = fvec(&c.sigma_iy);
    let sigma_ix = FMat::from_f64(n, p, &c.sigma_ix);
    let sigma_ixt = sigma_ix.t();
    let cov1 = inv_or_stop(&mul(&x.t(), &sigma_ix))?;
    let py1 = project(&sigma_iy, &sigma_ix, &sigma_ixt, &cov1, &yf);
    let apy = s.kin(&py1);
    let ypapy = dot(&py1, &apy);
    let a0py = py1.clone();
    let ypa0py = dot(&py1, &a0py);
    let (tr1, tr0) = get_trace(s, &sigma_ix, &wf, tf, &cov1, o.nrun, o.trace_cv_cutoff as f32, true, last);
    let pa0py_1 = s.solve(&wf, tf, &a0py);
    let pa0py = project(&pa0py_1, &sigma_ix, &sigma_ixt, &cov1, &pa0py_1);
    let ai00 = dot(&a0py, &pa0py);
    let papy_1 = s.solve(&wf, tf, &apy);
    let papy = project(&papy_1, &sigma_ix, &sigma_ixt, &cov1, &papy_1);
    let ai11 = dot(&apy, &papy);
    let ai01 = dot(&a0py, &papy);
    let r = AiScoreQ { ypapy: ypapy as f64, ypa0py: ypa0py as f64, trace: [tr0 as f64, tr1 as f64], ai: [ai00, ai01, ai01, ai11] };
    hook.at("getAIScore_q", &[("YPAPY", &[r.ypapy]), ("YPA0PY", &[r.ypa0py]), ("Trace", &r.trace), ("PY", &dvec(&py1)), ("AI", &dvec(&r.ai))]);
    Ok(r)
}

/// `arma::solve(AI, score)` of a 2 x 2 system in `float`: LAPACK's `sgesv` as OpenBLAS runs it
/// for a matrix this small (the column-by-column factorisation with the first largest pivot,
/// then the two triangular solves).
fn solve2(ai: [f32; 4], b: [f32; 2]) -> Result<[f32; 2], String> {
    // a[i + 2 j]
    let mut a = ai;
    let mut x = b;
    let jp = if a[1].abs() > a[0].abs() { 1 } else { 0 };
    if a[jp] == 0.0 { return Err("the average information matrix is singular".to_string()); }
    let t = 1.0f32 / a[jp];
    if jp == 1 { a.swap(0, 1); }
    a[1] *= t;
    if jp == 1 { a.swap(2, 3); }
    a[3] += -(a[1] * a[2]);
    if a[3] == 0.0 { return Err("the average information matrix is singular".to_string()); }
    if jp == 1 { x.swap(0, 1); }
    x[1] += -x[0] * a[1];
    x[1] /= a[3];
    x[0] += -x[1] * a[2];
    x[0] /= a[0];
    Ok(x)
}

/// `fitglmmaiRPCG_q` (quantitative traits): one step of both variance components.
#[allow(clippy::too_many_arguments)]
fn fit_ai_quant(s: &mut dyn Sigma, yw: &[f64], x: &FMat, w: &[f64], tau: [f64; 2], c: &Coef, o: &FitOpts, last: &mut Option<Rng>, hook: &mut dyn Hook) -> Result<[f64; 2], String> {
    let tol = o.tol as f32;
    let tau0 = [tau[0] as f32, tau[1] as f32];
    let zero = [tau0[0] < tol, tau0[1] < tol];
    let mut silent = NoHook;
    let re = get_ai_score_q(s, yw, x, w, tau, c, o, last, &mut silent)?;
    let score = [re.ypa0py as f32 - re.trace[0] as f32, re.ypapy as f32 - re.trace[1] as f32];
    let dtau = solve2(re.ai, score)?;
    let mut t = [tau0[0] + dtau[0], tau0[1] + dtau[1]];
    for k in 0..2 { if zero[k] && t[k] < tol { t[k] = 0.0; } }
    let mut step = 1.0f32;
    while t[0] < 0.0 || t[1] < 0.0 {
        step *= 0.5;
        t = [tau0[0] + step * dtau[0], tau0[1] + step * dtau[1]];
        for k in 0..2 { if zero[k] && t[k] < tol { t[k] = 0.0; } }
    }
    for v in t.iter_mut() { if *v < tol { *v = 0.0; } }
    let out = [t[0] as f64, t[1] as f64];
    hook.at("fitglmmaiRPCG_q", &[("tau", &out)]);
    Ok(out)
}

/// The fitted null model, before the score-test quantities are added.
pub struct Fitted {
    pub tau: [f64; 2],
    pub alpha: Vec<f64>,
    pub eta: Vec<f64>,
    pub mu: Vec<f64>,
    pub y_work: Vec<f64>,
    pub w: Vec<f64>,
    /// p x p
    pub cov: Vec<f64>,
    pub converged: bool,
    /// R's random number generator as the fit leaves it (after the last trace estimate).
    pub rng: Option<Rng>,
}

fn rel_change(tau: [f64; 2], tau0: [f64; 2], tol: f64) -> f64 {
    (0..2).map(|k| (tau[k] - tau0[k]).abs() / (tau[k].abs() + tau0[k].abs() + tol)).fold(f64::NEG_INFINITY, f64::max)
}

/// `glmmkin.ai_PCG_Rcpp_Binary()` up to the final coefficients.
#[allow(clippy::too_many_arguments)]
pub fn fit_binary(s: &mut dyn Sigma, family: Family, y: &[f64], x: &FMat, offset: &[f64], coef0: &[f64], eta_glm: &[f64], o: &FitOpts, hook: &mut dyn Hook) -> Result<Fitted, String> {
    let n = y.len();
    let p = x.c;
    let mut tau = [1.0f64, 0.0];
    if o.tau_init[1] != 0.0 { tau[1] = o.tau_init[1]; }
    hook.note(format!("inital tau is  {} {} ", fast_rstats::text::as_character(tau[0]), fast_rstats::text::as_character(tau[1])));
    let tau0 = tau;
    let mut last: Option<Rng> = None;
    let mut eta = eta_glm.to_vec();
    let mut rc = get_coef(s, family, y, x, tau, coef0, &eta, offset, o.maxiter, o.tol, hook)?;
    let re = get_ai_score(s, &rc.y_work, &rc.w, tau, &rc.c, p, o, &mut last, hook);
    tau[1] = (tau0[1] + tau0[1] * tau0[1] * (re.ypapy - re.trace) / n as f64).max(0.0);
    let mut alpha = rc.alpha.clone();
    let mut i_end = 0;
    for i in 1..=o.maxiter {
        i_end = i;
        let alpha0 = rc.alpha.clone();
        let tau_before = tau;
        let eta0 = eta.clone();
        rc = get_coef(s, family, y, x, tau, &alpha0, &eta0, offset, o.maxiter, o.tol, hook)?;
        let t = fit_ai_binary(s, &rc.y_work, &rc.w, tau, &rc.c, p, o, &mut last, hook);
        tau = t;
        alpha = rc.alpha.clone();
        eta = rc.eta.clone();
        if tau[1] == 0.0 { break; }
        if rel_change(tau, tau_before, o.tol) < o.tol { break; }
        if tau[0].max(tau[1]) > o.tol.powi(-2) {
            hook.note("Large variance estimate observed in the iterations, model not converged...".to_string());
            i_end = o.maxiter;
            break;
        }
    }
    let rc = get_coef(s, family, y, x, tau, &alpha, &eta, offset, o.maxiter, o.tol, hook)?;
    Ok(Fitted { tau, alpha: rc.alpha.clone(), eta: rc.eta.clone(), mu: rc.mu.clone(), y_work: rc.y_work.clone(), w: rc.w.clone(), cov: rc.c.cov.clone(), converged: i_end < o.maxiter, rng: last.clone() })
}

/// `glmmkin.ai_PCG_Rcpp_Quantitative()` up to the final coefficients.
#[allow(clippy::too_many_arguments)]
pub fn fit_quantitative(s: &mut dyn Sigma, family: Family, y: &[f64], x: &FMat, offset: &[f64], coef0: &[f64], eta_glm: &[f64], mu_glm: &[f64], o: &FitOpts, hook: &mut dyn Hook) -> Result<Fitted, String> {
    let n = y.len();
    let mut tau;
    if o.tau_init[0] + o.tau_init[1] == 0.0 {
        tau = [1.0f64, 0.0];
        let yw: Vec<f64> = (0..n).map(|i| eta_glm[i] - offset[i] + (y[i] - mu_glm[i]) / family.mu_eta(eta_glm[i])).collect();
        if fast_rstats::stats::cov::var(&yw, false).abs() < 0.1 {
            return Err("WARNING: variance of the phenotype is much smaller than 1. Please consider invNormalize=T\n".to_string());
        }
    } else {
        tau = o.tau_init;
    }
    let tau0 = tau;
    hook.note(format!("initial tau is  {} {} ", fast_rstats::text::as_character(tau[0]), fast_rstats::text::as_character(tau[1])));
    let mut alpha = coef0.to_vec();
    let mut eta = eta_glm.to_vec();
    // Get_Coef is called without tol.coef here: its default, 0.1
    let mut last: Option<Rng> = None;
    let mut rc = get_coef(s, family, y, x, tau, &alpha, &eta, offset, o.maxiter, 0.1, hook)?;
    let re = get_ai_score_q(s, &rc.y_work, x, &rc.w, tau, &rc.c, o, &mut last, hook)?;
    tau[1] = (tau0[1] + tau0[1] * tau0[1] * (re.ypapy - re.trace[1]) / n as f64).max(0.0);
    tau[0] = (tau0[0] + tau0[0] * tau0[0] * (re.ypa0py - re.trace[0]) / n as f64).max(0.0);
    let mut i_end = 0;
    for i in 1..=o.maxiter {
        i_end = i;
        let alpha0 = alpha.clone();
        let tau_before = tau;
        let eta0 = eta.clone();
        rc = get_coef(s, family, y, x, tau, &alpha0, &eta0, offset, o.maxiter, 0.1, hook)?;
        let t = fit_ai_quant(s, &rc.y_work, x, &rc.w, tau, &rc.c, o, &mut last, hook)?;
        if t[0] != 0.0 {
            tau = t;
            alpha = rc.alpha.clone();
            eta = rc.eta.clone();
            if tau[0] <= 0.0 || tau[1] <= 0.0 { break; }
            if rel_change(tau, tau_before, o.tol) < o.tol { break; }
            if tau[0].max(tau[1]) > o.tol.powi(-2) {
                hook.note("Large variance estimate observed in the iterations, model not converged...".to_string());
                i_end = o.maxiter;
                break;
            }
        } else {
            break;
        }
    }
    let rc = get_coef(s, family, y, x, tau, &alpha, &eta, offset, o.maxiter, 0.1, hook)?;
    Ok(Fitted { tau, alpha: rc.alpha.clone(), eta: rc.eta.clone(), mu: rc.mu.clone(), y_work: rc.y_work.clone(), w: rc.w.clone(), cov: rc.c.cov.clone(), converged: i_end < o.maxiter, rng: last.clone() })
}
