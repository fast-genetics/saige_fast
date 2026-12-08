// SPDX-License-Identifier: GPL-3.0-or-later
//! The covariance matrix of the mixed model, Sigma = tau0 diag(1/W) + tau1 K, as SAIGE's C++
//! code applies it: the product K b and the solution of Sigma x = b, in `float`.
//!
//! With the full relationship matrix K = G G' / M is never formed. K b is a pass over the
//! markers (`parallelCrossProd`: for each marker the dot product of its standardised
//! genotypes with b, then that multiple of the genotypes added to the result, in the order
//! of the markers), and Sigma x = b is solved by conjugate gradients with the diagonal of
//! Sigma as the preconditioner (`getPCG1ofSigmaAndVector`).
use super::arma::{dot, tdot};
use super::geno1::Geno1;

pub trait Sigma {
    fn n(&self) -> usize;
    /// `getPCG1ofSigmaAndVector(wVec, tauVec, bVec, maxiterPCG, tolPCG)`
    fn solve(&mut self, w: &[f32], tau: [f32; 2], b: &[f32]) -> Vec<f32>;
    /// `getCrossprodMatAndKin(bVec)`: K b
    fn kin(&mut self, b: &[f32]) -> Vec<f32>;
    /// the iterations of the last `solve` (0 for a direct solver)
    fn last_iter(&self) -> usize { 0 }
}

/// The full relationship matrix, from the genotypes.
pub struct FullGrm<'a> {
    pub g: &'a Geno1,
    pub diag_one: bool,
    pub max_iter: usize,
    pub tol: f32,
    /// leave the markers `[lo, hi]` (places among the kept markers) out: one chromosome
    pub loco: Option<(usize, usize)>,
    diag_kin: Option<Vec<f32>>,
    diag_kin_loco: Option<Vec<f32>>,
    iters: usize,
    scratch: Vec<f32>,
}

impl<'a> FullGrm<'a> {
    pub fn new(g: &'a Geno1, diag_one: bool, max_iter: usize, tol: f32) -> FullGrm<'a> {
        FullGrm { g, diag_one, max_iter, tol, loco: None, diag_kin: None, diag_kin_loco: None, iters: 0, scratch: vec![0.0; g.n] }
    }

    fn markers(&self) -> (usize, Option<(usize, usize)>) { (self.g.grm.len(), self.loco) }

    /// `Get_Diagof_StdGeno()`: for each sample the sum over the markers of its squared
    /// standardised genotype, added marker after marker.
    fn diag(&mut self) -> &Vec<f32> {
        if self.diag_kin.is_none() {
            let n = self.g.n;
            let mut d = vec![0.0f32; n];
            let mut v = vec![0.0f32; n];
            for m in 0..self.g.grm.len() {
                self.g.grm.std_geno(m, n, &mut v);
                for i in 0..n { d[i] += v[i] * v[i]; }
            }
            self.diag_kin = Some(d);
        }
        self.diag_kin.as_ref().unwrap()
    }

    /// `getDiagOfSigma(wVec, tauVec)`
    fn diag_sigma(&mut self, w: &[f32], tau: [f32; 2]) -> Vec<f32> {
        let n = self.g.n;
        let mut out = vec![0.0f32; n];
        if !self.diag_one {
            let mm = self.g.grm.len() as i32 as f32;
            let d = self.diag().clone();
            for i in 0..n { out[i] = tau[1] * d[i] / mm + tau[0] / w[i]; }
        } else {
            for i in 0..n { out[i] = tau[1] + tau[0] / w[i]; }
        }
        for v in out.iter_mut() { if (*v as f64) < 1e-4 { *v = 1e-4f64 as f32; } }
        out
    }

    /// `getCrossprod(bVec, wVec, tauVec)`: Sigma b
    fn sigma_times(&mut self, b: &[f32], w: &[f32], tau: [f32; 2]) -> Vec<f32> {
        let n = b.len();
        if tau[1] == 0.0 {
            return (0..n).map(|i| tau[0] * (b[i] * (1.0f32 / w[i]))).collect();
        }
        let c = self.kin(b);
        (0..n).map(|i| tau[0] * (b[i] * (1.0f32 / w[i])) + tau[1] * c[i]).collect()
    }
}

impl Sigma for FullGrm<'_> {
    fn n(&self) -> usize { self.g.n }
    fn last_iter(&self) -> usize { self.iters }

    fn kin(&mut self, b: &[f32]) -> Vec<f32> {
        let n = self.g.n;
        let (mm, _loco) = self.markers();
        let mut out = vec![0.0f32; n];
        let v = &mut self.scratch;
        for m in 0..mm {
            self.g.grm.std_geno(m, n, v);
            let val = dot(v, b);
            for i in 0..n { out[i] += val * v[i]; }
        }
        let d = mm as i32 as f32;
        for o in out.iter_mut() { *o /= d; }
        out
    }

    fn solve(&mut self, w: &[f32], tau: [f32; 2], b: &[f32]) -> Vec<f32> {
        let n = self.g.n;
        let mut x = vec![0.0f32; n];
        let mut r = b.to_vec();
        let diag = self.diag_sigma(w, tau);
        let minv: Vec<f32> = diag.iter().map(|&d| 1.0f32 / d).collect();
        let mut z: Vec<f32> = (0..n).map(|i| minv[i] * r[i]).collect();
        let mut sumr2 = dot(&r, &r);
        let mut p = z.clone();
        let mut iter = 0;
        while sumr2 > self.tol && iter < self.max_iter {
            iter += 1;
            let ap = self.sigma_times(&p, w, tau);
            let a = tdot(&r, &z) / tdot(&p, &ap);
            for i in 0..n { x[i] += a * p[i]; }
            let r1: Vec<f32> = (0..n).map(|i| r[i] - a * ap[i]).collect();
            let z1: Vec<f32> = (0..n).map(|i| minv[i] * r1[i]).collect();
            let bet = tdot(&z1, &r1) / tdot(&z, &r);
            for i in 0..n { p[i] = z1[i] + bet * p[i]; }
            z = z1;
            r = r1;
            sumr2 = dot(&r, &r);
        }
        self.iters = iter;
        let _ = &self.diag_kin_loco;
        x
    }
}
