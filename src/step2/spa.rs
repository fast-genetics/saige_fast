// SPDX-License-Identifier: GPL-3.0-or-later
//! The saddlepoint approximation of the score test for a binary trait (src/SPA.cpp and
//! src/SPA_binary.cpp of SAIGE 1.5.3): the root of the first derivative of the cumulant
//! generating function by Newton's method with SAIGE's safeguards, and the tail probability.
//! The "fast" form treats the samples without the allele through their mean and variance.
use super::num::accu;
use fast_libm::{exp, log, pow};
use fast_rlib::nmath::pnorm;

/// What is summed exactly (the carriers, or everyone) and the normal part of the rest.
pub struct Cgf<'a> {
    pub mu: &'a [f64],
    pub g: &'a [f64],
    /// mean and variance of the part treated as normal (0 in the plain form)
    pub na_mu: f64,
    pub na_sigma: f64,
    pub fast: bool,
}

fn sign(x: f64) -> f64 { if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 } }

impl Cgf<'_> {
    fn k0(&self, t: f64) -> f64 {
        let temp: Vec<f64> = self.mu.iter().zip(self.g).map(|(&m, &g)| log(1.0 - m + m * exp(g * t))).collect();
        let out = accu(&temp);
        if self.fast { out + self.na_mu * t + 0.5 * self.na_sigma * pow(t, 2.0) } else { out }
    }
    fn k1_adj(&self, t: f64, q: f64) -> f64 {
        let temp: Vec<f64> = self.mu.iter().zip(self.g).map(|(&m, &g)| (m * g) / ((1.0 - m) * exp(-g * t) + m)).collect();
        if self.fast {
            let temp3 = self.na_mu + self.na_sigma * t;
            accu(&temp) + temp3 - q
        } else {
            accu(&temp) - q
        }
    }
    fn k2(&self, t: f64) -> f64 {
        // sum_arma1: one sum in order over the finite terms
        let mut sum = 0.0f64;
        for (&m, &g) in self.mu.iter().zip(self.g) {
            let temp0 = exp(-g * t);
            let temp1 = pow((1.0 - m) * temp0 + m, 2.0);
            let temp2 = ((1.0 - m) * m) * (pow(g, 2.0) * temp0);
            let v = temp2 / temp1;
            if v.is_finite() { sum += v; }
        }
        if self.fast { sum + self.na_sigma } else { sum }
    }
}

/// `getroot_K1_Binom` / `getroot_K1_fast_Binom`: (root, converged). `g_all` is the whole
/// adjusted genotype vector, whose positive and negative sums bound q.
pub fn get_root(c: &Cgf, g_all: &[f64], q: f64, tol: f64) -> (f64, bool) {
    let maxiter = 1000;
    let pos: Vec<f64> = g_all.iter().copied().filter(|&v| v > 0.0).collect();
    let neg: Vec<f64> = g_all.iter().copied().filter(|&v| v < 0.0).collect();
    let (gpos, gneg) = (accu(&pos), accu(&neg));
    if q >= gpos || q <= gneg { return (f64::INFINITY, true); }
    let mut t = 0.0f64;
    let mut k1_eval = c.k1_adj(t, q);
    let mut prev_jump = f64::INFINITY;
    let mut rep = 1;
    let conv;
    loop {
        // while(rep <= maxiter)
        let k2_eval = c.k2(t);
        let mut tnew = t - k1_eval / k2_eval;
        if (tnew - t).abs() < tol { conv = true; break; }
        if rep == maxiter { conv = false; break; }
        let mut new_k1 = c.k1_adj(tnew, q);
        if sign(k1_eval) != sign(new_k1) {
            if (tnew - t).abs() > (prev_jump - tol) {
                tnew = t + sign(new_k1 - k1_eval) * prev_jump / 2.0;
                new_k1 = c.k1_adj(tnew, q);
                prev_jump /= 2.0;
            } else {
                prev_jump = (tnew - t).abs();
            }
        }
        rep += 1;
        t = tnew;
        k1_eval = new_k1;
    }
    (t, conv)
}

/// `Get_Saddle_Prob_Binom` / `_fast_`: (p-value or its logarithm, whether the saddlepoint held).
pub fn saddle_prob(c: &Cgf, zeta: f64, q: f64, logp: bool) -> (f64, bool) {
    let k1 = c.k0(zeta);
    let k2 = c.k2(zeta);
    let temp1 = zeta * q - k1;
    let (mut w, mut v) = (0.0, 0.0);
    let mut run = false;
    if k1.is_finite() && k2.is_finite() && temp1 >= 0.0 && k2 >= 0.0 {
        w = sign(zeta) * (2.0 * temp1).sqrt();
        v = zeta * k2.sqrt();
        if w != 0.0 { run = true; }
    }
    if run {
        let z = w + (1.0 / w) * log(v / w);
        if z > 0.0 { (pnorm(z, 0.0, 1.0, false, logp), true) } else { (-pnorm(z, 0.0, 1.0, true, logp), true) }
    } else {
        (if logp { f64::NEG_INFINITY } else { 0.0 }, false)
    }
}

fn add_logp(p1: f64, p2: f64) -> f64 {
    let (p1, p2) = (-p1.abs(), -p2.abs());
    let (maxp, minp) = (p1.max(p2), p1.min(p2));
    maxp + log(1.0 + exp(minp - maxp))
}

/// `SPA()` / `SPA_fast()`: (p-value or its logarithm, converged).
pub fn spa(c: &Cgf, g_all: &[f64], q: f64, qinv: f64, pval_noadj: f64, tol: f64, logp: bool) -> (f64, bool) {
    let (r1, c1) = get_root(c, g_all, q, tol);
    let (r2, c2) = get_root(c, g_all, qinv, tol);
    if !(c1 && c2) { return (pval_noadj, false); }
    let mut converged = true;
    let (s1, ok1) = saddle_prob(c, r1, q, logp);
    let (s2, ok2) = saddle_prob(c, r2, qinv, logp);
    let fallback = if logp { pval_noadj - log(2.0) } else { pval_noadj / 2.0 };
    let p1 = if ok1 { s1 } else { converged = false; fallback };
    let p2 = if ok2 { s2 } else { converged = false; fallback };
    let pval = if logp { add_logp(p1, p2) } else { p1.abs() + p2.abs() };
    (pval, converged)
}
