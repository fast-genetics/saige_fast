// SPDX-License-Identifier: GPL-3.0-or-later
//! The operations of Armadillo (RcppArmadillo 15.6.2, linked to OpenBLAS 0.3.34) that SAIGE's
//! C++ code applies to its `float` vectors and matrices, each in Armadillo's order: which
//! products go to the BLAS (`sgemv`, `sgemm`, `sdot`) and which are Armadillo's own loops (a
//! square matrix of at most 4 x 4, a dot product of at most 32 elements), how sums, means
//! and variances are accumulated (two running sums over the even and the odd elements), and
//! `inv_sympd`.
use fast_openblas::v0330::{arma_dot_f32_haswell, arma_dot_f32_haswell_rows};
use fast_openblas::v0334 as ob;

/// A matrix of floats stored by columns.
#[derive(Clone, Debug, PartialEq)]
pub struct FMat {
    pub r: usize,
    pub c: usize,
    pub d: Vec<f32>,
}

impl FMat {
    pub fn zeros(r: usize, c: usize) -> FMat { FMat { r, c, d: vec![0.0; r * c] } }
    pub fn from_f64(r: usize, c: usize, x: &[f64]) -> FMat { assert_eq!(x.len(), r * c); FMat { r, c, d: x.iter().map(|&v| v as f32).collect() } }
    pub fn col(&self, j: usize) -> &[f32] { &self.d[j * self.r..(j + 1) * self.r] }
    pub fn col_mut(&mut self, j: usize) -> &mut [f32] { &mut self.d[j * self.r..(j + 1) * self.r] }
    pub fn to_f64(&self) -> Vec<f64> { self.d.iter().map(|&v| v as f64).collect() }
    /// `A.t()` as a matrix of its own.
    pub fn t(&self) -> FMat {
        let mut o = FMat::zeros(self.c, self.r);
        for j in 0..self.c { for i in 0..self.r { o.d[j + i * self.c] = self.d[i + j * self.r]; } }
        o
    }
}

pub fn fvec(x: &[f64]) -> Vec<f32> { x.iter().map(|&v| v as f32).collect() }
pub fn dvec(x: &[f32]) -> Vec<f64> { x.iter().map(|&v| v as f64).collect() }

/// `arma::dot(a, b)`, and with it `sum(a % b)` and `accu(a % b)` of two vectors.
pub fn dot(a: &[f32], b: &[f32]) -> f32 {
    // the form for many rows uses the processor's vector instructions where it has them; the bits are the same
    let n = a.len().min(b.len());
    if n > 32 { let mut o = [0.0f32]; arma_dot_f32_haswell_rows(&a[..n], &b[..n], &mut o); o[0] } else { arma_dot_f32_haswell(a, b) }
}

/// `arrayops::accumulate`: the sum of the elements, even and odd places apart.
pub fn accumulate(x: &[f32]) -> f32 {
    let (mut a1, mut a2) = (0.0f32, 0.0f32);
    let mut i = 0;
    while i + 1 < x.len() { a1 += x[i]; a2 += x[i + 1]; i += 2; }
    if i < x.len() { a1 += x[i]; }
    a1 + a2
}

/// `arma::mean` of a vector (the direct form; a mean that is not finite is not expected here).
pub fn mean(x: &[f32]) -> f32 { accumulate(x) / x.len() as f32 }

/// `arma::var` of a vector with the divisor n - 1.
pub fn var(x: &[f32]) -> f32 {
    let n = x.len();
    if n < 2 { return 0.0; }
    let acc1 = mean(x);
    let (mut acc2, mut acc3) = (0.0f32, 0.0f32);
    let mut i = 0;
    while i + 1 < n {
        let ti = acc1 - x[i];
        let tj = acc1 - x[i + 1];
        acc2 += ti * ti + tj * tj;
        acc3 += ti + tj;
        i += 2;
    }
    if i < n { let ti = acc1 - x[i]; acc2 += ti * ti; acc3 += ti; }
    (acc2 - acc3 * acc3 / n as f32) / (n - 1) as f32
}

pub fn stddev(x: &[f32]) -> f32 { var(x).sqrt() }

/// `calCV()` of SAIGE: the coefficient of variation of the mean, as SAIGE computes it.
pub fn cal_cv(x: &[f32]) -> f32 { (stddev(x) / mean(x)) / x.len() as i32 as f32 }

/// Armadillo's product of a square matrix of at most 4 x 4 with a vector (`gemv_emul_tinysq`).
fn tiny_gemv(trans: bool, a: &FMat, x: &[f32], y: &mut [f32]) {
    let n = a.r;
    for i in 0..n {
        let mut acc = 0.0f32;
        for j in 0..n {
            let v = if trans { a.d[j + i * n] } else { a.d[i + j * n] };
            acc = if j == 0 { v * x[0] } else { acc + v * x[j] };
        }
        y[i] = acc;
    }
}

/// `gemv<trans>::apply(y, A, x)`: `y = A x` or `y = A' x`.
pub fn gemv(trans: bool, a: &FMat, x: &[f32]) -> Vec<f32> {
    let len = if trans { a.c } else { a.r };
    let mut y = vec![0.0f32; len];
    if a.r <= 4 && a.r == a.c {
        tiny_gemv(trans, a, x, &mut y);
    } else {
        ob::sgemv(if trans { b'T' } else { b'N' }, a.r, a.c, 1.0, &a.d, a.r, x, 0.0, &mut y);
    }
    y
}

/// `A * B` of two matrices, neither transposed (`glue_times::apply`).
pub fn mul(a: &FMat, b: &FMat) -> FMat {
    assert_eq!(a.c, b.r, "matrix product of incompatible sizes");
    let mut out = FMat::zeros(a.r, b.c);
    if a.d.is_empty() || b.d.is_empty() { return out; }
    if a.r == 1 {
        out.d = gemv(true, b, &a.d);
    } else if b.c == 1 {
        out.d = gemv(false, a, &b.d);
    } else if a.r <= 4 && a.r == a.c && a.r == b.r && b.r == b.c {
        for j in 0..b.c { let (bc, oc) = (b.col(j).to_vec(), j * a.r); let mut y = vec![0.0f32; a.r]; tiny_gemv(false, a, &bc, &mut y); out.d[oc..oc + a.r].copy_from_slice(&y); }
    } else {
        ob::sgemm(b'N', b'N', a.r, b.c, a.c, 1.0, &a.d, a.r, &b.d, b.r, 0.0, &mut out.d, a.r);
    }
    out
}

/// `a.t() * b` of two column vectors, written with `.t()` inside the product: Armadillo sees
/// at compile time that a row meets a column and computes the dot product (`op_dot`).
pub fn tdot(a: &[f32], b: &[f32]) -> f32 { dot(a, b) }

/// `arma::symmatu(A)`: the upper triangle copied onto the lower.
pub fn symmatu(a: &FMat) -> FMat {
    let n = a.r;
    let mut o = a.clone();
    for j in 0..n { for i in j + 1..n { o.d[i + j * n] = a.d[j + i * n]; } }
    o
}

/// `arma::inv_sympd(A)`: `None` where Armadillo throws (SAIGE then turns to `pinv`).
pub fn inv_sympd(a: &FMat) -> Result<Option<FMat>, String> {
    let n = a.r;
    let mut out = a.clone();
    if n == 0 { return Ok(Some(out)); }
    if n == 1 {
        let v = a.d[0];
        out.d[0] = 1.0f32 / v;
        return Ok(if v > 0.0 { Some(out) } else { None });
    }
    if n == 2 {
        let (det_min, det_max) = (f32::EPSILON, 1.0f32 / f32::EPSILON);
        let (mut aa, mut c, mut d) = (a.d[0], a.d[1], a.d[3]);
        let det = aa * d - c * c;
        if aa > 0.0 && !(det < det_min || det > det_max || det.is_nan()) {
            d /= det; c /= det; aa /= det;
            out.d = vec![d, -c, -c, aa];
            return Ok(Some(out));
        }
    }
    let diag = (0..n).all(|j| (0..n).all(|i| i == j || a.d[i + j * n] == 0.0));
    if diag {
        for i in 0..n {
            let v = a.d[i + i * n];
            if v <= 0.0 { return Ok(None); }
            out.d[i + i * n] = 1.0f32 / v;
        }
        return Ok(Some(out));
    }
    if n > 32 {
        return Err(format!("the inverse of a {n} x {n} matrix of the covariates in single precision is reproduced for at most 32 covariates when they are not an offset: run with --isCovariateOffset=TRUE (the default)"));
    }
    // auxlib::inv_sympd: spotrf and spotri on the lower triangle, then symmatl
    if ob::spotrf_lower_small(n, &mut out.d, n) != 0 { return Ok(None); }
    if ob::spotri_lower_small(n, &mut out.d, n) != 0 { return Ok(None); }
    for j in 0..n { for i in 0..j { out.d[i + j * n] = out.d[j + i * n]; } }
    Ok(Some(out))
}
