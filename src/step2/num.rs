// SPDX-License-Identifier: GPL-3.0-or-later
//! Numbers of step 2: how C++ prints them, Armadillo's sums of doubles, the tail of the
//! chi-square distribution with one degree of freedom and the normal quantile to the last
//! digit (SAIGE takes both from Boost, which computes them in extended precision), and R's
//! `lchoose`.
use fast_openblas::v0334 as ob;
use fast_rlib::nmath::lbeta;
use fast_rlib::nmath::qnorm;

// ---------------------------------------------------------------- text

/// A double as `std::ostream << x` prints it: C's `%g` with six significant digits.
pub fn fmt_g(x: f64) -> String {
    if x.is_nan() { return if x.is_sign_negative() { "-nan".into() } else { "nan".into() }; }
    if x.is_infinite() { return if x < 0.0 { "-inf".into() } else { "inf".into() }; }
    if x == 0.0 { return if x.is_sign_negative() { "-0".into() } else { "0".into() }; }
    let s = format!("{:.5e}", x);
    let (mant, exp) = s.split_once('e').unwrap();
    let e: i32 = exp.parse().unwrap();
    let strip = |t: &str| -> String { if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').to_string() } else { t.to_string() } };
    if (-4..6).contains(&e) {
        strip(&format!("{:.*}", (5 - e) as usize, x))
    } else {
        format!("{}e{}{:02}", strip(mant), if e < 0 { '-' } else { '+' }, e.abs())
    }
}

/// `sprintf("%.6E", x)`.
pub fn fmt_e6(x: f64) -> String {
    if x.is_nan() { return if x.is_sign_negative() { "-NAN".into() } else { "NAN".into() }; }
    if x.is_infinite() { return if x < 0.0 { "-INF".into() } else { "INF".into() }; }
    let s = format!("{:.6E}", x);
    let (mant, exp) = s.split_once('E').unwrap();
    let e: i32 = exp.parse().unwrap();
    format!("{mant}E{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// The text SAIGE writes for a p-value kept as its natural logarithm: `%.1fE%d` of the
/// fraction and the exponent of ten.
pub fn fmt_logp(logp: f64) -> String {
    let log10p = logp / fast_libm::log(10.0);
    let mut exponent = log10p.floor() as i32;
    let mut fraction = fast_libm::pow(10.0, log10p - exponent as f64);
    if fraction >= 9.95 { fraction = 1.0; exponent += 1; }
    format!("{:.1}E{}", fraction, exponent)
}

// ---------------------------------------------------------------- Armadillo, doubles

/// `arrayops::accumulate`: the sum, even and odd places apart (`accu` and `sum` of a vector).
pub fn accu(x: &[f64]) -> f64 {
    let (mut a1, mut a2) = (0.0f64, 0.0f64);
    let mut i = 0;
    while i + 1 < x.len() { a1 += x[i]; a2 += x[i + 1]; i += 2; }
    if i < x.len() { a1 += x[i]; }
    a1 + a2
}

/// `arma::mean` of a vector.
pub fn mean(x: &[f64]) -> f64 {
    let r = accu(x) / x.len() as f64;
    if r.is_finite() { return r; }
    // op_mean::direct_mean_robust
    let mut m = 0.0f64;
    for (i, &v) in x.iter().enumerate() { m += (v - m) / (i + 1) as f64; }
    m
}

/// `arma::dot` of two vectors held in memory: a loop with two sums up to 32 elements, the
/// BLAS above.
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    debug_assert_eq!(n, b.len());
    if n <= 32 { dot_loop(a, b) } else { ob::ddot(n, a, 1, b, 1) }
}

/// The dot product of two expressions (`op_dot::apply_proxy_linear`): two sums whatever the length.
pub fn dot_loop(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    let (mut v1, mut v2) = (0.0f64, 0.0f64);
    let mut i = 0;
    while i + 1 < n { v1 += a[i] * b[i]; v2 += a[i + 1] * b[i + 1]; i += 2; }
    if i < n { v1 += a[i] * b[i]; }
    v1 + v2
}

/// `y = A x` (or `A' x`) of Armadillo for a matrix stored by columns with `r` rows and `c` columns.
pub fn gemv(trans: bool, r: usize, c: usize, a: &[f64], x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0f64; if trans { c } else { r }];
    gemv_into(trans, r, c, a, x, &mut y);
    y
}

/// `gemv` into a vector of the caller (which is set to zero first).
pub fn gemv_into(trans: bool, r: usize, c: usize, a: &[f64], x: &[f64], y: &mut [f64]) {
    for v in y.iter_mut() { *v = 0.0; }
    if r == 0 || c == 0 { return; }
    if r <= 4 && r == c {
        for i in 0..r {
            let mut acc = 0.0f64;
            for j in 0..r {
                let v = if trans { a[j + i * r] } else { a[i + j * r] };
                acc = if j == 0 { v * x[0] } else { acc + v * x[j] };
            }
            y[i] = acc;
        }
    } else {
        ob::dgemv(if trans { b'T' } else { b'N' }, r, c, 1.0, a, r, x, 0.0, y);
    }
}

/// `dot_loop` of two sequences given by a function of the place.
pub fn dot_loop_by(n: usize, f: impl Fn(usize) -> (f64, f64)) -> f64 {
    let (mut v1, mut v2) = (0.0f64, 0.0f64);
    let mut i = 0;
    while i + 1 < n {
        let (a0, b0) = f(i);
        let (a1, b1) = f(i + 1);
        v1 += a0 * b0;
        v2 += a1 * b1;
        i += 2;
    }
    if i < n { let (a0, b0) = f(i); v1 += a0 * b0; }
    v1 + v2
}

// ---------------------------------------------------------------- double-double

/// A number as the unevaluated sum of two doubles (about 31 digits).
#[derive(Clone, Copy, Debug)]
pub struct Dd(pub f64, pub f64);

#[inline] fn two_sum(a: f64, b: f64) -> (f64, f64) { let s = a + b; let bb = s - a; (s, (a - (s - bb)) + (b - bb)) }
#[inline] fn quick_two_sum(a: f64, b: f64) -> (f64, f64) { let s = a + b; (s, b - (s - a)) }
#[inline] fn two_prod(a: f64, b: f64) -> (f64, f64) { let p = a * b; (p, a.mul_add(b, -p)) }

impl Dd {
    pub const ZERO: Dd = Dd(0.0, 0.0);
    pub const ONE: Dd = Dd(1.0, 0.0);
    pub fn from(x: f64) -> Dd { Dd(x, 0.0) }
    pub fn to_f64(self) -> f64 { self.0 + self.1 }
    pub fn neg(self) -> Dd { Dd(-self.0, -self.1) }
    pub fn add(self, o: Dd) -> Dd {
        let (s, e) = two_sum(self.0, o.0);
        let (t, f) = two_sum(self.1, o.1);
        let (s, e) = quick_two_sum(s, e + t);
        let (s, e) = quick_two_sum(s, e + f);
        Dd(s, e)
    }
    pub fn sub(self, o: Dd) -> Dd { self.add(o.neg()) }
    pub fn mul(self, o: Dd) -> Dd {
        let (p, e) = two_prod(self.0, o.0);
        let e = e + (self.0 * o.1 + self.1 * o.0);
        let (p, e) = quick_two_sum(p, e);
        Dd(p, e)
    }
    pub fn mul_f(self, b: f64) -> Dd { self.mul(Dd::from(b)) }
    pub fn div(self, o: Dd) -> Dd {
        let q1 = self.0 / o.0;
        let r = self.sub(o.mul_f(q1));
        let q2 = r.0 / o.0;
        let r = r.sub(o.mul_f(q2));
        let q3 = r.0 / o.0;
        let (q, e) = quick_two_sum(q1, q2);
        Dd(q, e).add(Dd::from(q3))
    }
    pub fn sqrt(self) -> Dd {
        if self.0 <= 0.0 { return Dd::ZERO; }
        let x = 1.0 / self.0.sqrt();
        let ax = self.0 * x;
        let (p, e) = two_prod(ax, ax);
        let d = self.sub(Dd(p, e)).0 * (x * 0.5);
        let (s, e) = quick_two_sum(ax, d);
        Dd(s, e)
    }
    /// e^x, zero below the smallest double.
    pub fn exp(self) -> Dd {
        const LN2: Dd = Dd(6.931471805599452862e-01, 2.319046813846299558e-17);
        if self.0 < -760.0 { return Dd::ZERO; }
        if self.0 > 709.0 { return Dd(f64::INFINITY, 0.0); }
        let k = (self.0 / LN2.0).round();
        let r = self.sub(LN2.mul_f(k)).mul_f(1.0 / 512.0);
        // e^r - 1 by its series, then nine squarings: (1 + s)^2 - 1 = 2 s + s^2
        let mut term = r;
        let mut s = r;
        for i in 2..=14 {
            term = term.mul(r).div(Dd::from(i as f64));
            s = s.add(term);
        }
        for _ in 0..9 { s = s.mul_f(2.0).add(s.mul(s)); }
        let v = s.add(Dd::ONE);
        // times 2^k, in two steps so that a result below the normal numbers is rounded once
        let k = k as i32;
        if k < -1000 {
            let w = Dd(v.0 * 2f64.powi(k + 200), v.1 * 2f64.powi(k + 200));
            return Dd(w.to_f64() * 2f64.powi(-200), 0.0);
        }
        Dd(v.0 * 2f64.powi(k), v.1 * 2f64.powi(k))
    }
}

const PI: Dd = Dd(3.141592653589793116e+00, 1.224646799147353207e-16);

/// erfc(z) for z >= 0, to about 28 digits.
pub fn erfc_dd(z: Dd) -> Dd {
    let sqrt_pi = PI.sqrt();
    if z.0 < 2.0 {
        // erf by its series: 2/sqrt(pi) * sum (-1)^n z^(2n+1) / (n! (2n+1))
        let z2 = z.mul(z);
        let mut t = z;
        let mut sum = z;
        let mut n = 0.0f64;
        loop {
            n += 1.0;
            t = t.mul(z2).div(Dd::from(n)).neg();
            let add = t.div(Dd::from(2.0 * n + 1.0));
            sum = sum.add(add);
            if add.0.abs() < 1e-36 * sum.0.abs() || n > 400.0 { break; }
        }
        return Dd::ONE.sub(sum.mul_f(2.0).div(sqrt_pi));
    }
    // the continued fraction exp(-z^2) / (z sqrt(pi)) * 1 / (1 + a1 / (1 + a2 / (1 + ...))), a_k = k / (2 z^2)
    let z2 = z.mul(z);
    let inv = Dd::ONE.div(z2.mul_f(2.0));
    let terms = if z.0 < 3.0 { 420 } else if z.0 < 6.0 { 200 } else { 80 };
    let mut f = Dd::ONE;
    for k in (1..=terms).rev() { f = Dd::ONE.add(inv.mul_f(k as f64).div(f)); }
    z2.neg().exp().div(z.mul(sqrt_pi)).div(f)
}

/// The upper tail of the chi-square distribution with one degree of freedom at `stat`: what
/// `boost::math::cdf(complement(chi_squared(1), stat))` returns. Boost computes it in
/// extended precision and rounds to double; this is the value itself rounded to double.
pub fn chisq1_sf(stat: f64) -> f64 {
    if stat <= 0.0 { return 1.0; }
    erfc_dd(Dd::from(stat).mul_f(0.5).sqrt()).to_f64()
}

/// `boost::math::quantile(normal(0, 1), p)` for 0 < p <= 1/2: the normal quantile to the
/// last digit (R's `qnorm`, then Newton steps in higher precision).
pub fn boost_qnorm(p: f64) -> f64 {
    if p == 0.5 { return 0.0; }
    let mut x = Dd::from(qnorm(p, 0.0, 1.0, true, false));
    let (sqrt_2pi, sqrt1_2) = (PI.mul_f(2.0).sqrt(), Dd::from(0.5).sqrt());
    for _ in 0..2 {
        // lower tail at x < 0: erfc(-x / sqrt 2) / 2
        let cdf = erfc_dd(x.neg().mul(sqrt1_2)).mul_f(0.5);
        let pdf = x.mul(x).mul_f(-0.5).exp().div(sqrt_2pi);
        if pdf.0 == 0.0 { break; }
        x = x.sub(cdf.sub(Dd::from(p)).div(pdf));
    }
    x.to_f64()
}

// ---------------------------------------------------------------- R

/// R's `lchoose(n, k)` for whole numbers n >= 0 and k (src/nmath/choose.c).
pub fn lchoose(n: f64, k: f64) -> f64 {
    let k = k.round();
    if k < 2.0 {
        if k < 0.0 { return f64::NEG_INFINITY; }
        if k == 0.0 { return 0.0; }
        return fast_libm::log(n.abs());
    }
    let n = n.round();
    if n < k { return f64::NEG_INFINITY; }
    if n - k < 2.0 { return lchoose(n, n - k); }
    -fast_libm::log(n + 1.0) - lbeta(n - k + 1.0, k + 1.0)
}
