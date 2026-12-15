// SPDX-License-Identifier: GPL-3.0-or-later
//! From the analysis frame to the model without relatedness (`fit0`), as `fitNULLGLMM()` and
//! `Covariate_Transform()` of R/SAIGE_fitGLMM_fast.R compute them: the inverse normal
//! transformation of the phenotype, the covariates dropped for too few carriers, the QR
//! transformation of the covariates, the fit with covariates (`glm`), the offset made from it,
//! and the fit the mixed model starts from.
use super::frame::{rank_average, Frame};
use fast_r_openblas::glm::{glm_fit, Family, Glm};
use fast_r_openblas::{lm_fit, matprod, qr, qr_q, qr_r, Matrix};
use fast_rlib::nmath::qnorm;

/// A matrix with the names R gives its columns and the `assign` attribute of `model.matrix`.
#[derive(Clone, Debug)]
pub struct Named {
    pub m: Matrix,
    pub names: Vec<String>,
    pub assign: Vec<i32>,
}

/// What `Covariate_Transform()` keeps to carry coefficients back.
#[derive(Clone, Debug)]
pub struct Transform {
    /// R of the QR decomposition of the covariates.
    pub qrr: Matrix,
    pub n: usize,
    pub x_name: Vec<String>,
    /// The columns (from 0, the intercept is 0) left out as collinear, with their names.
    pub idx_na: Vec<(usize, String)>,
}

pub struct Prep {
    pub family: Family,
    pub y: Vec<f64>,
    /// `model.matrix(fit0)`: the columns the mixed model estimates.
    pub x: Named,
    /// With the covariates as an offset: the transformed covariates, which the score tests use.
    pub xorig: Option<Named>,
    /// `fit0$offset`: the linear predictor of the covariates, when they are an offset.
    pub offset: Option<Vec<f64>>,
    /// `covoffset` (zeros without the offset).
    pub covoffset: Vec<f64>,
    pub fit0: Glm,
    /// The names of the coefficients of `fit0`.
    pub transform: Option<Transform>,
    pub has_covariate: bool,
    pub is_covariate_offset: bool,
}

pub struct PrepOpts {
    pub binary: bool,
    pub inv_normalize: bool,
    pub covariate_transform: bool,
    pub covariate_offset: bool,
    pub min_covariate_count: f64,
}

fn design(n: usize, intercept: bool, cols: &[&Vec<f64>], names: &[String]) -> Named {
    let p = cols.len() + intercept as usize;
    let mut m = Matrix::zeros(n, p);
    let mut nm = Vec::with_capacity(p);
    if intercept { for v in m.data[..n].iter_mut() { *v = 1.0; } nm.push("(Intercept)".to_string()); }
    for (j, c) in cols.iter().enumerate() {
        let at = (j + intercept as usize) * n;
        m.data[at..at + n].copy_from_slice(c);
        nm.push(names[j].clone());
    }
    let assign = (0..p).map(|j| if intercept { j as i32 } else { j as i32 + 1 }).collect();
    Named { m, names: nm, assign }
}

pub fn prepare(frame: &mut Frame, o: &PrepOpts, pheno_col: &str, log: &mut Vec<String>) -> Result<Prep, String> {
    let n = frame.y.len();
    let family = if o.binary { Family::Binomial } else { Family::Gaussian };
    if !o.binary && o.inv_normalize {
        log.push(format!("Perform the inverse nomalization for  {pheno_col}"));
        let r = rank_average(&frame.y);
        frame.y = r.iter().map(|&k| qnorm((k - 0.5) / n as f64, 0.0, 1.0, true, false)).collect();
    }
    let mut has_covariate = !frame.covar.is_empty();
    // checkPerfectSep: a covariate with two values of which one meets a phenotype value fewer than minCovariateCount times is left out
    if o.binary && has_covariate {
        let mut drop = Vec::new();
        for (j, c) in frame.covar.iter().enumerate() {
            let mut u: Vec<f64> = c.clone();
            u.sort_by(|a, b| a.partial_cmp(b).unwrap());
            u.dedup();
            if u.len() != 2 { continue; }
            let mut yu: Vec<f64> = frame.y.clone();
            yu.sort_by(|a, b| a.partial_cmp(b).unwrap());
            yu.dedup();
            let low = yu.iter().any(|&yv| u.iter().any(|&xv| ((0..n).filter(|&i| frame.y[i] == yv && c[i] == xv).count() as f64) < o.min_covariate_count));
            if low {
                log.push(format!("less than  {}  samples in a covariate  detected!  {}  will be excluded in the model", fast_rstats::text::as_character(o.min_covariate_count), frame.covar_names[j]));
                drop.push(j);
            }
        }
        for &j in drop.iter().rev() { frame.covar.remove(j); frame.covar_names.remove(j); }
        if frame.covar.is_empty() { return Err("every covariate was excluded for too few samples in a group; SAIGE stops here with an error of R".to_string()); }
        has_covariate = frame.covar.len() != 1;
    }
    let mut is_covariate_offset = o.covariate_offset;
    if !has_covariate {
        log.push("[1] \"No covariate is included so isCovariateOffset = FALSE\"".to_string());
        is_covariate_offset = false;
    }
    let cols: Vec<&Vec<f64>> = frame.covar.iter().collect();
    // the design of formula.new and the data it is fitted on
    let (full, transform) = if o.covariate_transform && has_covariate {
        log.push("qr transformation has been performed on covariates".to_string());
        let x1 = design(n, true, &cols, &frame.covar_names);
        // lm(Y ~ X1 - 1): a covariate whose coefficient is NA is collinear with those before it
        let f = lm_fit(&x1.m, &frame.y, 1e-7)?;
        let idx_na: Vec<usize> = (0..x1.names.len()).filter(|&j| f.coefficients[j].is_nan()).collect();
        let mut names = x1.names.clone();
        let mut kept = x1.m.clone();
        if !idx_na.is_empty() {
            let keep: Vec<usize> = (0..names.len()).filter(|j| !idx_na.contains(j)).collect();
            let mut m = Matrix::zeros(n, keep.len());
            for (c, &j) in keep.iter().enumerate() { m.data[c * n..(c + 1) * n].copy_from_slice(&x1.m.data[j * n..(j + 1) * n]); }
            log.push(format!("Warning: multi collinearity is detected in covariates!  {}  will be excluded in the model", idx_na.iter().map(|&j| names[j].clone()).collect::<Vec<_>>().join(" ")));
            names = keep.iter().map(|&j| names[j].clone()).collect();
            kept = m;
        }
        if !idx_na.contains(&0) { names[0] = "minus1".to_string(); }
        let q = qr(&kept, 1e-7);
        if q.pivot.iter().enumerate().any(|(i, &j)| i != j) { return Err("the covariates are collinear in a way the QR transformation of SAIGE handles by reordering them, which is not reproduced here".to_string()); }
        let mut x_new = qr_q(&q);
        let s = (n as f64).sqrt();
        for v in x_new.data.iter_mut() { *v *= s; }
        let p = names.len();
        let t = Transform { qrr: qr_r(&q), n, x_name: names.clone(), idx_na: idx_na.iter().map(|&j| (j, x1.names[j].clone())).collect() };
        (Named { m: x_new, names, assign: (1..=p as i32).collect() }, Some(t))
    } else {
        (design(n, true, &cols, &frame.covar_names), None)
    };
    // modwitcov: the fit with the covariates
    let modwitcov = glm_fit(&full.m, &frame.y, None, None, family)?;
    // glm accepts proportions. fitNULLGLMM also checks the sorted distinct outcomes
    // in dataMerge_sort, after complete cases, sample selection and the genotype merge.
    if o.binary {
        if frame.y.iter().all(|&y| y == 0.0) {
            // R's uniqPheno[2] is NA when the only value is zero.
            return Err("missing value where TRUE/FALSE needed (binary phenotype has no cases)".to_string());
        }
        if !frame.y.contains(&0.0) || frame.y.iter().any(|&y| y != 0.0 && y != 1.0) {
            return Err("ERROR! phenotype value needs to be 0 or 1 \n".to_string());
        }
    }
    let (x, xorig, offset, covoffset, fit0) = if is_covariate_offset {
        let p = full.names.len();
        let rest = Matrix::new(n, p - 1, full.m.data[n..].to_vec());
        let coef = Matrix::new(p - 1, 1, modwitcov.coefficients[1..].to_vec());
        let covoffset = matprod(&rest, &coef)?.data;
        log.push("[1] \"isCovariateOffset=TRUE, so fixed effects coefficients won't be estimated.\"".to_string());
        has_covariate = false;
        let x = design(n, true, &[], &[]);
        let fit0 = glm_fit(&x.m, &frame.y, None, Some(&covoffset), family)?;
        (x, Some(full), Some(covoffset.clone()), covoffset, fit0)
    } else {
        // glm(formula.new, data.new) once more: the same fit
        (full, None, None, vec![0.0; n], modwitcov)
    };
    Ok(Prep { family, y: frame.y.clone(), x, xorig, offset, covoffset, fit0, transform, has_covariate, is_covariate_offset })
}

/// `Covariate_Transform_Back()`: the coefficients of the transformed covariates as coefficients
/// of the covariates themselves, `solve(qrr, coef * sqrt(N))`.
pub fn transform_back(coef: &[f64], t: &Transform) -> Result<Vec<f64>, String> {
    let s = (t.n as f64).sqrt();
    let b = Matrix::new(coef.len(), 1, coef.iter().map(|&c| c * s).collect());
    Ok(fast_r_openblas::solve(&t.qrr, &b)?.data)
}
