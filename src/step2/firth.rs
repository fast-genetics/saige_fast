// SPDX-License-Identifier: GPL-3.0-or-later
//! The approximate Firth estimate of SAIGE 1.5.3's step 2 (`--is_Firth_beta=TRUE`):
//! `SAIGEClass::fast_logistf_fit_simple` (SAIGE_test.cpp) on the matrix `[1, gtilde]` (the
//! genotypes adjusted for the covariates), the trait and the offset of the null model, from the
//! start (0, 0), with at most 50 steps, each cut to a largest element of 15, and no halving.
//!
//! Every Armadillo 15.6 expression of the function is computed as Armadillo dispatches it when
//! linked to OpenBLAS 0.3.34 (one thread):
//! * `-x * beta - offset`: `dgemv('N')` with `alpha = -1` (the minus is folded into the
//!   product), then the offset subtracted element by element;
//! * `1 / (exp(.) + 1)`, `pi % (1 - pi)`, `sqrt`: element by element, `exp` of glibc;
//! * `qr_econ(Q, R, XW2)` of the n x 2 matrix: `dgeqrf` then `dorgqr` (unblocked, two columns);
//! * `(Q % Q) * ones(2, 1)` and `x.t() * ypih`: `dgemv('N')` and `dgemv('T')`;
//! * `XX_XW2.t() * XX_XW2`, the same matrix on both sides: `syrk`, that is the two dot
//!   products of Armadillo's own loop for at most 48 elements, else `dsyrk('U', 'T')` and the
//!   upper triangle copied to the lower one;
//! * `inv_sympd`: the 2 x 2 formula where its determinant lies in `[eps, 1/eps]`, else for a
//!   diagonal matrix the inverse of the diagonal, else `dpotrf` and `dpotri` of the lower
//!   triangle and `symmatl`;
//! * `XX_covs * U_star`: Armadillo's product of a 2 x 2 matrix with a vector.
//!
//! Where `inv_sympd` fails, Armadillo empties the matrix, the loop ends, and SAIGE's next read
//! of it (`XX_covs(1,1)`) throws: the run stops with an R error. [`fit`] returns that error.
use super::num::{dot, gemv_into};
use fast_openblas::v0334 as ob;
use fast_openblas::v0334::lapack;

/// The error with which SAIGE's run stops where `inv_sympd` failed in the fit.
pub const STOP: &str = "Mat::operator(): index out of bounds";

/// The fit of one marker: the effect (NaN where the last inverse holds a NaN) and whether the
/// loop ended by its rule (it always does unless the fit stops the run).
pub struct Fit { pub beta: f64, pub converged: bool }

/// `-x * beta - offset`, then `pi = 1 / (exp(.) + 1)`.
fn probabilities(x: &[f64], n: usize, beta: &[f64; 2], offset: &[f64], eta: &mut [f64], pi: &mut [f64]) {
    ob::dgemv(b'N', n, 2, -1.0, x, n, beta, 0.0, eta);
    for i in 0..n {
        let e = fast_libm::exp(eta[i] - offset[i]) + 1.0;
        pi[i] = 1.0 / e;
    }
}

/// `inv_sympd(out, a)` of a symmetric 2 x 2 matrix (by columns): the inverse, or `None`.
pub fn inv_sympd_2x2(a: &[f64; 4]) -> Option<[f64; 4]> {
    // op_inv_spd_full::apply_tiny_2x2
    let (aa, c, d) = (a[0], a[1], a[3]);
    let det = aa * d - c * c;
    let (det_min, det_max) = (f64::EPSILON, 1.0 / f64::EPSILON);
    if !(aa <= 0.0) && !(det < det_min || det > det_max || det.is_nan()) {
        let (d, c, aa) = (d / det, c / det, aa / det);
        return Some([d, -c, -c, aa]);
    }
    // a diagonal matrix (an element off the diagonal that is not zero, or a NaN, is not one)
    if a[1] == 0.0 && a[2] == 0.0 {
        let mut out = *a;
        for i in [0usize, 3] {
            if out[i] <= 0.0 { return None; }
            out[i] = 1.0 / out[i];
        }
        return Some(out);
    }
    // auxlib::inv_sympd: dpotrf and dpotri of the lower triangle, then symmatl
    let mut out = *a;
    if lapack::dpotrf_lower_small(2, &mut out, 2) != 0 { return None; }
    if lapack::dpotri_lower_small(2, &mut out, 2) != 0 { return None; }
    out[2] = out[1];
    Some(out)
}

/// `max(abs(v))` of Armadillo for two elements: a NaN is passed over, two give -inf.
fn max_abs(v: &[f64; 2]) -> f64 {
    let (mut mi, mut mj) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let (a, b) = (v[0].abs(), v[1].abs());
    if a > mi { mi = a; }
    if b > mj { mj = b; }
    if mi > mj { mi } else { mj }
}

/// `fast_logistf_fit_simple(x = [1, gtilde], y, offset, firth = true, init = (0, 0), maxit = 50,
/// maxstep = 15, maxhs = 15, lconv = gconv = xconv = 1e-5)`; the effect `beta_G`, or the stop.
pub fn fit(gtilde: &[f64], y: &[f64], offset: &[f64]) -> Result<Fit, String> {
    let r = fit_raw(gtilde, y, offset);
    let Some(cv) = r.covs else { return Err(STOP.to_string()) };
    let beta = if cv.iter().any(|v| v.is_nan()) { f64::NAN } else { r.beta[1] };
    Ok(Fit { beta, converged: r.converged })
}

/// What the loop leaves: both coefficients, the last inverse (`None` where `inv_sympd` failed and
/// ended the loop) and whether the loop ended by its rule.
pub struct Raw { pub beta: [f64; 2], pub covs: Option<[f64; 4]>, pub converged: bool }

/// The loop of `fast_logistf_fit_simple` (see [`fit`]).
pub fn fit_raw(gtilde: &[f64], y: &[f64], offset: &[f64]) -> Raw {
    let n = gtilde.len();
    // x: n x 2 by columns, the first column ones
    let mut x = vec![1.0f64; 2 * n];
    x[n..].copy_from_slice(gtilde);
    let (maxit, maxstep, xconv, gconv) = (50usize, 15.0f64, 1e-5f64, 1e-5f64);
    let mut beta = [0.0f64; 2];
    let (mut eta, mut pi) = (vec![0.0f64; n], vec![0.0f64; n]);
    probabilities(&x, n, &beta, offset, &mut eta, &mut pi);
    let mut xw2 = vec![0.0f64; 2 * n];
    let mut q = vec![0.0f64; 2 * n];
    let mut h = vec![0.0f64; n];
    let mut ypih = vec![0.0f64; n];
    let mut covs: Option<[f64; 4]> = Some([0.0; 4]);
    let mut converged = false;
    let mut iter = 0usize;
    while iter <= maxit {
        // W2 = sqrt(pi % (1 - pi)); XW2 = x % W2 by columns (the same matrix as XX_XW2)
        for i in 0..n {
            let w2 = (pi[i] * (1.0 - pi[i])).sqrt();
            xw2[i] = x[i] * w2;
            xw2[n + i] = x[n + i] * w2;
        }
        // qr_econ: Q of the n x 2 matrix
        q.copy_from_slice(&xw2);
        let mut tau = [0.0f64; 2];
        lapack::dgeqrf(n, 2, &mut q, n, &mut tau);
        lapack::dorgqr(n, 2, 2, &mut q, n, &tau);
        // h = (Q % Q) * ones
        for v in q.iter_mut() { *v = *v * *v; }
        ob::dgemv(b'N', n, 2, 1.0, &q, n, &[1.0, 1.0], 0.0, &mut h);
        for i in 0..n { ypih[i] = (y[i] - pi[i]) + h[i] * (0.5 - pi[i]); }
        // U_star = x' ypih
        let mut u = [0.0f64; 2];
        ob::dgemv(b'T', n, 2, 1.0, &x, n, &ypih, 0.0, &mut u);
        // XX_Fisher = XX_XW2' XX_XW2
        let fisher: [f64; 4] = if 2 * n <= 48 {
            let (c0, c1) = (&xw2[..n], &xw2[n..]);
            let (f00, f01, f11) = (dot(c0, c0), dot(c0, c1), dot(c1, c1));
            [f00, f01, f01, f11]
        } else {
            let mut c = [0.0f64; 4];
            lapack::dsyrk(b'U', b'T', 2, n, 1.0, &xw2, n, 0.0, &mut c, 2);
            c[1] = c[2];
            c
        };
        covs = inv_sympd_2x2(&fisher);
        let Some(cv) = covs else { break };
        // delta = XX_covs * U_star, cut to a largest element of maxstep
        let mut delta = [0.0f64; 2];
        gemv_into(false, 2, 2, &cv, &u, &mut delta);
        let mx = max_abs(&delta) / maxstep;
        if mx > 1.0 { delta = [delta[0] / mx, delta[1] / mx]; }
        iter += 1;
        beta = [beta[0] + delta[0], beta[1] + delta[1]];
        probabilities(&x, n, &beta, offset, &mut eta, &mut pi);
        // is_zero(gconv) of |U_star|: every element at most gconv (a NaN is not)
        let u_zero = u.iter().all(|v| v.abs() <= gconv);
        if iter == maxit || (max_abs(&delta) <= xconv && u_zero) {
            converged = true;
            break;
        }
    }
    Raw { beta, covs, converged }
}
