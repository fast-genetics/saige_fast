// SPDX-License-Identifier: GPL-3.0-or-later
//! The fitted null model as SAIGE saves it: the quantities of the score test
//! (`ScoreTest_NULL_Model()`), and the list `modglmm` with the names, dimensions and
//! attributes R gives each part, so that the file written here is read by SAIGE's step 2 and
//! holds, object for object, what SAIGE's own file holds.
use super::prep::{transform_back, Named, Prep};
use super::{LocoFit, Opts, Run};
use fast_r_openblas::{matprod, solve_inverse, t, Matrix};
use fast_rstats::serialize::{rda_stream, write_rda, Altrep, Header, Robj, Value};
use fast_rstats::stats::summary::col_sums;

fn chr(v: &[String]) -> Robj { Robj::strs(v) }

fn dimnames(rows: Option<&Robj>, cols: Option<&Robj>) -> Robj {
    Robj::new(Value::List(vec![rows.cloned().unwrap_or_else(Robj::null), cols.cloned().unwrap_or_else(Robj::null)]))
}

/// The row names of the analysis frame as R holds them in the dimnames of the matrices made
/// from it: whole numbers whose conversion to text R has put off (`as.character()` of an
/// integer vector is a deferred string, and `save()` writes it in that form).
pub fn row_names_object(row_names: &[String]) -> Robj {
    let ranks: Vec<i32> = row_names.iter().map(|s| s.parse().expect("row names are whole numbers")).collect();
    let mut o = chr(row_names);
    o.altrep = Some(Altrep::Deferred(Box::new(Robj::int(ranks)), Box::new(Robj::int(vec![0]))));
    o
}

fn matrix(data: Vec<f64>, r: usize, c: usize) -> Robj { Robj::matrix(data, r, c) }

/// The matrices of `ScoreTest_NULL_Model(mu, mu2, y, X)`.
pub struct ScoreNull {
    pub xv: Matrix,
    pub xvx: Matrix,
    pub xxvx_inv: Matrix,
    pub xvx_inv: Matrix,
    pub s_a: Vec<f64>,
    pub xvx_inv_xv: Matrix,
    pub v: Vec<f64>,
}

/// `ScoreTest_NULL_Model(mu, mu2, y, X)`.
pub fn score_null(mu: &[f64], mu2: &[f64], y: &[f64], x: &Named) -> Result<ScoreNull, String> {
    let (n, p) = (x.m.nrow, x.m.ncol);
    let v = mu2.to_vec();
    let res: Vec<f64> = (0..n).map(|i| y[i] - mu[i]).collect();
    // X * V
    let mut xvm = Matrix::zeros(n, p);
    for j in 0..p { for i in 0..n { xvm.data[i + j * n] = x.m.data[i + j * n] * v[i]; } }
    let xv = t(&xvm);
    let xvx = matprod(&t(&x.m), &xvm)?;
    let xvx_inv = solve_inverse(&xvx)?;
    let xxvx_inv = matprod(&x.m, &xvx_inv)?;
    let mut xvx_inv_xv = xxvx_inv.clone();
    for j in 0..p { for i in 0..n { xvx_inv_xv.data[i + j * n] *= v[i]; } }
    let mut xres = Matrix::zeros(n, p);
    for j in 0..p { for i in 0..n { xres.data[i + j * n] = x.m.data[i + j * n] * res[i]; } }
    let s_a = col_sums(&xres, false);
    Ok(ScoreNull { xv, xvx, xxvx_inv, xvx_inv, s_a, xvx_inv_xv, v })
}

/// The list `obj.noK` with R's names and attributes.
pub fn score_object(sn: &ScoreNull, x: &Named, rows: &Robj) -> Robj {
    let (n, p) = (x.m.nrow, x.m.ncol);
    let cols = &chr(&x.names);
    let assign = Robj::int(x.assign.clone());
    let o = Robj::named_list(vec![
        ("XV", matrix(sn.xv.data.clone(), p, n).with_attr("dimnames", dimnames(Some(cols), Some(rows))).with_attr("assign", assign)),
        ("XVX", matrix(sn.xvx.data.clone(), p, p).with_attr("dimnames", dimnames(Some(cols), Some(cols)))),
        ("XXVX_inv", matrix(sn.xxvx_inv.data.clone(), n, p).with_attr("dimnames", dimnames(Some(rows), Some(cols)))),
        ("XVX_inv", matrix(sn.xvx_inv.data.clone(), p, p).with_attr("dimnames", dimnames(Some(cols), Some(cols)))),
        ("S_a", Robj::real(sn.s_a.clone()).with_attr("names", chr(&x.names))),
        ("XVX_inv_XV", matrix(sn.xvx_inv_xv.data.clone(), n, p).with_attr("dimnames", dimnames(Some(rows), Some(cols)))),
        ("V", Robj::real(sn.v.clone())),
    ]);
    o.with_attr("class", Robj::strs(&["SA_NULL"]))
}

/// The coefficients as SAIGE stores them: those of the covariates themselves when the
/// covariates were transformed and are estimated (not an offset), else as fitted.
fn coefficients(pr: &Prep, alpha: &[f64], covar_names: &[String]) -> Result<Robj, String> {
    let p = alpha.len();
    match (&pr.transform, pr.is_covariate_offset) {
        (Some(tr), false) => {
            let back = transform_back(alpha, tr)?;
            // solve(qrr, coef) names the rows after the columns of qrr: the covariates before their renaming
            let mut qr_names: Vec<String> = vec!["(Intercept)".to_string()];
            qr_names.extend(covar_names.iter().cloned());
            let kept: Vec<String> = (0..qr_names.len()).filter(|j| !tr.idx_na.iter().any(|(k, _)| k == j)).map(|j| qr_names[j].clone()).collect();
            Ok(matrix(back, p, 1).with_attr("dimnames", dimnames(Some(&chr(&kept)), None)).with_attr("names", chr(&tr.x_name)))
        }
        _ => Ok(matrix(alpha.to_vec(), p, 1)),
    }
}

/// `X[, -1] %*% alpha[-1]`: the linear predictor of the covariates without the intercept.
fn covariate_part(x: &Named, alpha: &[f64], rows: &Robj) -> Result<Robj, String> {
    let (n, p) = (x.m.nrow, x.m.ncol);
    let rest = Matrix::new(n, p - 1, x.m.data[n..].to_vec());
    let prod = matprod(&rest, &Matrix::new(p - 1, 1, alpha[1..].to_vec()))?;
    Ok(matrix(prod.data, n, 1).with_attr("dimnames", dimnames(Some(rows), None)))
}

pub fn mu2_of(binary: bool, mu: &[f64], tau: [f64; 2]) -> Vec<f64> {
    if binary { mu.iter().map(|&m| m * (1.0 - m)).collect() } else { vec![1.0 / tau[0]; mu.len()] }
}

/// The list `modglmm` that `fitNULLGLMM()` saves.
pub fn model_object(run: &Run, o: &Opts) -> Result<Robj, String> {
    let pr = &run.prep;
    let f = &run.fitted;
    let binary = o.trait_type == "binary";
    let n = pr.y.len();
    // How R happens to hold the row names when it saves: as text it has not written out yet
    // (see `row_names_object`), except for a binary trait whose covariates were transformed and
    // are not an offset, where the text exists; the names of y are text for a binary trait and
    // not yet written out for a quantitative one (seen in 37 runs of SAIGE over its options).
    // A file that differs in this holds the same object for R.
    let rn = &(if binary && !pr.is_covariate_offset && pr.transform.is_some() { chr(&run.frame.row_names) } else { row_names_object(&run.frame.row_names) });
    let y_names = if binary { chr(&run.frame.row_names) } else { row_names_object(&run.frame.row_names) };
    let p = f.alpha.len();
    // the matrix of the score test: the transformed covariates when they are an offset
    let x_score = pr.xorig.as_ref().unwrap_or(&pr.x);
    let res: Vec<f64> = (0..n).map(|i| pr.y[i] - f.mu[i]).collect();
    let x_obj = |x: &Named| matrix(x.m.data.clone(), n, x.names.len()).with_attr("dimnames", dimnames(Some(rn), Some(&chr(&x.names)))).with_attr("assign", Robj::int(x.assign.clone()));
    let mut items: Vec<(&str, Robj)> = vec![
        ("theta", Robj::real(f.tau.to_vec())),
        ("coefficients", coefficients(pr, &f.alpha, &run.frame.covar_names)?),
        ("linear.predictors", matrix(f.eta.clone(), n, 1)),
        ("fitted.values", matrix(f.mu.clone(), n, 1)),
        ("Y", matrix(f.y_work.clone(), n, 1)),
        ("residuals", matrix(res, n, 1)),
        ("cov", matrix(f.cov.clone(), p, p)),
        ("converged", Robj::lgl(vec![f.converged])),
        ("sampleID", chr(&run.frame.ids)),
        ("obj.noK", score_object(&run.score, x_score, rn)),
        ("y", Robj::real(pr.y.clone()).with_attr("names", y_names)),
        ("X", x_obj(x_score)),
        ("traitType", Robj::strs(&[o.trait_type.as_str()])),
        ("isCovariateOffset", Robj::lgl(vec![pr.is_covariate_offset])),
        ("LOCO", Robj::lgl(vec![run.loco.is_some()])),
    ];
    let with_cov_offset = !pr.is_covariate_offset && pr.has_covariate;
    if let Some(fits) = &run.loco {
        let mut list = Vec::with_capacity(22);
        for fit in fits {
            match fit {
                None => list.push(Robj::named_list(vec![("isLOCO", Robj::lgl(vec![false]))])),
                Some(LocoFit { alpha, eta, mu, y_work, cov }) => {
                    let res: Vec<f64> = (0..n).map(|i| pr.y[i] - mu[i]).collect();
                    let mut it = vec![
                        ("isLOCO", Robj::lgl(vec![true])),
                        ("coefficients", coefficients(pr, alpha, &run.frame.covar_names)?),
                        ("linear.predictors", matrix(eta.clone(), n, 1)),
                        ("fitted.values", matrix(mu.clone(), n, 1)),
                        ("Y", matrix(y_work.clone(), n, 1)),
                        ("residuals", matrix(res, n, 1)),
                        ("cov", matrix(cov.clone(), p, p)),
                        ("obj.noK", score_object(&score_null(mu, &mu2_of(binary, mu, f.tau), &pr.y, x_score)?, x_score, rn)),
                        ("alpha0", matrix(alpha.clone(), p, 1)),
                    ];
                    if with_cov_offset { it.push(("offset", covariate_part(&pr.x, alpha, rn)?)); }
                    list.push(Robj::named_list(it));
                }
            }
        }
        // R grew this list one chromosome at a time, and save() writes the mark of a vector that was
        // grown, unless the list was copied since (when an offset is added to each chromosome's fit)
        let mut l = Robj::new(Value::List(list));
        if !with_cov_offset { l.levels = 32; }
        items.push(("LOCOResult", l));
    }
    let empty_frame = Robj::named_list(vec![]).with_attr("class", Robj::strs(&["data.frame"])).with_attr("row.names", Robj::int(vec![]));
    items.push(("obj.glm.null", Robj::named_list(vec![("model", empty_frame)])));
    let offset = if pr.is_covariate_offset {
        matrix(pr.covoffset.clone(), n, 1).with_attr("dimnames", dimnames(Some(rn), None))
    } else if pr.has_covariate {
        covariate_part(&pr.x, &f.alpha, rn)?
    } else {
        Robj::real(pr.covoffset.clone())
    };
    items.push(("offset", offset));
    items.push(("useSparseGRMtoFitNULL", Robj::lgl(vec![o.use_sparse_grm_null])));
    Ok(Robj::named_list(items))
}

/// The stream inside the file `save(modglmm, file = ...)` writes (uncompressed).
pub fn model_stream(model: &Robj) -> Vec<u8> { rda_stream(&Header::r452(), &[("modglmm".to_string(), model.clone())]) }

/// The file `save(modglmm, file = ...)` writes.
pub fn model_file(model: &Robj) -> Vec<u8> { write_rda(&Header::r452(), &[("modglmm".to_string(), model.clone())]) }
