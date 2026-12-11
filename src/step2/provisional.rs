// SPDX-License-Identifier: GPL-3.0-or-later
//! PROVISIONAL: numerical routines of other programs that the set tests need and that
//! fast_core does not hold yet. Each belongs in fast_core, with a key of its own from the
//! original; here they are held to SAIGE's result files only (validation/step2/cases_sets.txt).
//!
//! * [`dbeta`]: R's `dbeta(x, a, b)` (src/nmath/dbeta.c of R 4.5), with the `log1p` of glibc 2.31
//!   that R calls in SAIGE's image.
//! * [`qnchisq_log`]: R's `qchisq(p, df, ncp = , lower.tail = , log.p = TRUE)`; fast_rlib has
//!   the routine without `log.p`.
//! * [`BetaPdf`]: `boost::math::pdf(beta_distribution<>(a, b), x)` of Boost 1.90, computed in
//!   `long double`: Boost's operations on [`fast_base::f80::F80`], with the `long double`
//!   functions of glibc 2.31 in [`x87`] (their instructions `fyl2x`, `fyl2xp1`, `f2xm1`
//!   correctly rounded through `fast_mpfr`).
//! * [`cauchy_upper`]: `boost::math::cdf(complement(cauchy(0, 1), x))` of Boost 1.90.
//! * [`fwrite_double`]: a double as `data.table::fwrite` writes it (`writeFloat64` of
//!   src/fwrite.c, data.table 1.17).
//! * [`r_decimal`]: R's `as.numeric()` of a text (`R_strtod`), for plain decimal numbers.
use super::num::Dd;
use fast_rlib::nmath::lbeta;
use fast_rlib::nmath::r452::{pnchisq_raw, qchisq};

/// `dbeta(x, a, b)`, not as a logarithm.
pub fn dbeta(x: f64, a: f64, b: f64) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() { return x + a + b; }
    if a < 0.0 || b < 0.0 { return f64::NAN; }
    if !(0.0..=1.0).contains(&x) { return 0.0; }
    if a == 0.0 || b == 0.0 || !a.is_finite() || !b.is_finite() {
        if a == 0.0 && b == 0.0 { return if x == 0.0 || x == 1.0 { f64::INFINITY } else { 0.0 }; }
        if a == 0.0 || a / b == 0.0 { return if x == 0.0 { f64::INFINITY } else { 0.0 }; }
        if b == 0.0 || b / a == 0.0 { return if x == 1.0 { f64::INFINITY } else { 0.0 }; }
        return if x == 0.5 { f64::INFINITY } else { 0.0 };
    }
    if x == 0.0 { return if a > 1.0 { 0.0 } else if a < 1.0 { f64::INFINITY } else { b }; }
    if x == 1.0 { return if b > 1.0 { 0.0 } else if b < 1.0 { f64::INFINITY } else { a }; }
    let lval = if a <= 2.0 || b <= 2.0 {
        (a - 1.0) * fast_libm::log(x) + (b - 1.0) * fast_libm::v231::log1p(-x) - lbeta(a, b)
    } else {
        fast_libm::log(a + b - 1.0) + fast_rlib::nmath::dbinom_raw(a - 1.0, a + b - 2.0, x, 1.0 - x, true)
    };
    fast_libm::exp(lval)
}

/// `qchisq(p, df, ncp, lower.tail, log.p = TRUE)` (src/nmath/qnchisq.c): `p` is a logarithm.
pub fn qnchisq_log(p: f64, df: f64, ncp: f64, lower_tail: bool) -> f64 {
    const ACCU: f64 = 1e-13;
    const RACC: f64 = 4.0 * f64::EPSILON;
    const EPS: f64 = 1e-11;
    const REPS: f64 = 1e-10;
    if p.is_nan() || df.is_nan() || ncp.is_nan() { return p + df + ncp; }
    if !df.is_finite() { return f64::NAN; }
    if df < 0.0 || ncp < 0.0 { return f64::NAN; }
    // R_Q_P01_boundaries(p, 0, ML_POSINF) for a logarithm
    if p > 0.0 { return f64::NAN; }
    if p == 0.0 { return if lower_tail { f64::INFINITY } else { 0.0 }; }
    if p == f64::NEG_INFINITY { return if lower_tail { 0.0 } else { f64::INFINITY }; }
    let mut pp = fast_libm::exp(p);
    if pp > 1.0 - f64::EPSILON { return if lower_tail { f64::INFINITY } else { 0.0 }; }
    let mut ux;
    let ux0;
    {
        let b = (ncp * ncp) / (df + 3.0 * ncp);
        let c = (df + 3.0 * ncp) / (df + 2.0 * ncp);
        let ff = (df + 2.0 * ncp) / (c * c);
        ux = b + c * qchisq(p, ff, lower_tail, true);
        if ux <= 0.0 { ux = 1.0; }
        ux0 = ux;
    }
    let mut lower_tail = lower_tail;
    let p = if !lower_tail && ncp >= 80.0 {
        lower_tail = true;
        -fast_libm::expm1(p)
    } else {
        pp
    };
    let raw = |x: f64, e: f64, r: f64, it: i32, lower: bool| pnchisq_raw(x, df, ncp, e, r, it, lower).0;
    pp = (1.0 - f64::EPSILON).min(p * (1.0 + EPS));
    let mut lx;
    if lower_tail {
        while ux < f64::MAX && raw(ux, EPS, REPS, 10000, true) < pp { ux *= 2.0; }
        pp = p * (1.0 - EPS);
        lx = ux0.min(f64::MAX);
        while lx > f64::MIN_POSITIVE && raw(lx, EPS, REPS, 10000, true) > pp { lx *= 0.5; }
    } else {
        while ux < f64::MAX && raw(ux, EPS, REPS, 10000, false) > pp { ux *= 2.0; }
        pp = p * (1.0 - EPS);
        lx = ux0.min(f64::MAX);
        while lx > f64::MIN_POSITIVE && raw(lx, EPS, REPS, 10000, false) < pp { lx *= 0.5; }
    }
    let mut nx;
    if lower_tail {
        loop {
            nx = 0.5 * (lx + ux);
            if raw(nx, ACCU, RACC, 100000, true) > p { ux = nx } else { lx = nx }
            if !((ux - lx) / nx > ACCU) { break; }
        }
    } else {
        loop {
            nx = 0.5 * (lx + ux);
            if raw(nx, ACCU, RACC, 100000, false) < p { ux = nx } else { lx = nx }
            if !((ux - lx) / nx > ACCU) { break; }
        }
    }
    0.5 * (ux + lx)
}

/// The functions of glibc 2.31's libm for `long double` on x86-64 that Boost's beta density
/// calls (`expl`, `expm1l`, `logl`, `log1pl`, `powl`), as the x87 operations of their sources
/// (sysdeps/x86_64/fpu/e_expl.S, e_logl.S, s_log1pl.S, e_powl.S, sysdeps/x86/fpu/powl_helper.c)
/// on [`F80`]. The instructions `fyl2x`, `fyl2xp1` and `f2xm1` are taken to return the
/// correctly rounded value; a processor that returns the neighbour of that value changes a last
/// bit of the 64-bit significand, which the rounding to double hides in most cases. (The
/// processors do differ: Boost's density of SAIGE's image gave one value of 4,960 differently
/// on an AMD and an Intel machine.)
pub mod x87 {
    use fast_base::f80::F80;
    use fast_mpfr::{Kind, Mpfr};
    use std::sync::OnceLock;

    pub fn ld(x: f64) -> F80 { F80::from_f64(x) }
    pub fn one() -> F80 { ld(1.0) }

    /// A finite non-zero value at 128 bits, exactly.
    fn to_mp(x: F80) -> Mpfr {
        let (man, se) = x.to_x87();
        assert!(man >> 63 == 1 && se & 0x7fff != 0, "x87: a normal number is expected");
        Mpfr { kind: Kind::Finite, neg: se >> 15 == 1, mant: (man as u128) << 64, exp: (se & 0x7fff) as i64 - 16383 + 1, prec: 128 }
    }
    /// Rounded to 64 bits, to nearest even.
    fn from_mp(m: &Mpfr) -> F80 {
        match m.kind {
            Kind::Zero => if m.neg { F80::ZERO.neg() } else { F80::ZERO },
            Kind::Finite => {
                let sh = m.prec - 64;
                let mut hi = (m.mant >> sh) as u64;
                let rem = m.mant & ((1u128 << sh) - 1);
                let half = 1u128 << (sh - 1);
                let mut e = m.exp - 1;
                if rem > half || (rem == half && hi & 1 == 1) {
                    hi = hi.wrapping_add(1);
                    if hi == 0 { hi = 1 << 63; e += 1; }
                }
                F80::from_parts(m.neg, hi, e as i32)
            }
            _ => panic!("x87: a finite value is expected"),
        }
    }
    fn ln2() -> Mpfr {
        static L: OnceLock<Mpfr> = OnceLock::new();
        *L.get_or_init(|| Mpfr::from_i64(2, 128).log())
    }
    /// ln(1 + t) at 128 bits, t > -1 exact.
    fn ln1p(t: F80) -> Mpfr {
        let tm = to_mp(t);
        if tm.exp < -40 {
            // t below 2^-41: 1 + t does not fit 128 bits; the series to t^4 is enough
            let t2 = tm.mul(&tm);
            let t3 = t2.mul(&tm);
            let t4 = t3.mul(&tm);
            return tm.sub(&t2.div_f64(2.0)).add(&t3.div_f64(3.0)).sub(&t4.div_f64(4.0));
        }
        Mpfr::from_i64(1, 128).add(&tm).log()
    }
    /// `fyl2x`: y log2(x), x > 0.
    pub fn fyl2x(x: F80, y: F80) -> F80 {
        let l = to_mp(x).log();
        if l.is_zero() || y.is_zero() { return F80::ZERO; }
        from_mp(&to_mp(y).mul(&l.div(&ln2())))
    }
    /// `fyl2xp1`: y log2(1 + x).
    pub fn fyl2xp1(x: F80, y: F80) -> F80 {
        if x.is_zero() || y.is_zero() { return F80::ZERO; }
        from_mp(&to_mp(y).mul(&ln1p(x).div(&ln2())))
    }
    /// `f2xm1`: 2^f - 1, |f| < 1.
    pub fn f2xm1(f: F80) -> F80 {
        if f.is_zero() { return f; }
        let z = to_mp(f).mul(&ln2());
        let r = if z.exp < -40 {
            let z2 = z.mul(&z);
            let z3 = z2.mul(&z);
            let z4 = z3.mul(&z);
            z.add(&z2.div_f64(2.0)).add(&z3.div_f64(6.0)).add(&z4.div_f64(24.0))
        } else {
            z.exp().sub(&Mpfr::from_i64(1, 128))
        };
        from_mp(&r)
    }
    /// `fldln2`
    fn ln2_80() -> F80 { F80::from_x87(0xb172_17f7_d1cf_79ac, 0x3ffe) }

    /// The fields of `GET_LDOUBLE_WORDS`, and the value with the significand masked.
    fn masked(x: F80, keep: u64) -> F80 {
        let (man, se) = x.to_x87();
        F80::from_x87(man & keep, se)
    }
    /// The integer part (|x| < 2^63) and whether there was a fraction.
    fn trunc_parts(x: F80) -> (F80, bool) {
        let (man, se) = x.to_x87();
        if man == 0 { return (x, false); }
        let neg = se >> 15 == 1;
        let exp = (se & 0x7fff) as i32 - 16383;
        if exp >= 63 { return (x, false); }
        if exp < 0 { return (if neg { F80::ZERO.neg() } else { F80::ZERO }, true); }
        let drop = (63 - exp) as u32;
        let k = man >> drop;
        let r = F80::from_u64(k);
        (if neg { r.neg() } else { r }, man & ((1u64 << drop) - 1) != 0)
    }
    /// `frndint` in round-to-nearest.
    fn rint(x: F80) -> F80 {
        let (man, se) = x.to_x87();
        if man == 0 { return x; }
        let neg = se >> 15 == 1;
        let exp = (se & 0x7fff) as i32 - 16383;
        if exp >= 63 { return x; }
        if exp < -1 { return if neg { F80::ZERO.neg() } else { F80::ZERO }; }
        let drop = (63 - exp) as u32;
        let (kept, rem, half) = if drop == 64 { (0u64, man as u128, 1u128 << 63) } else { (man >> drop, (man & ((1u64 << drop) - 1)) as u128, 1u128 << (drop - 1)) };
        let mut k = kept;
        if rem > half || (rem == half && k & 1 == 1) { k += 1; }
        let r = F80::from_u64(k);
        if neg { r.neg() } else { r }
    }
    /// `roundl`: to nearest, halves away from zero.
    fn roundl(x: F80) -> F80 {
        let (man, se) = x.to_x87();
        if man == 0 { return x; }
        let neg = se >> 15 == 1;
        let exp = (se & 0x7fff) as i32 - 16383;
        if exp >= 63 { return x; }
        if exp < -1 { return if neg { F80::ZERO.neg() } else { F80::ZERO }; }
        let drop = (63 - exp) as u32;
        let (kept, rem, half) = if drop == 64 { (0u64, man as u128, 1u128 << 63) } else { (man >> drop, (man & ((1u64 << drop) - 1)) as u128, 1u128 << (drop - 1)) };
        let r = F80::from_u64(kept + (rem >= half) as u64);
        if neg { r.neg() } else { r }
    }
    fn scale(x: F80, n: i32) -> F80 { x.mul_x87(F80::from_parts(false, 1 << 63, n)) }
    fn abs(x: F80) -> F80 { if x.lt(F80::ZERO) { x.neg() } else { x } }

    /// `expl` (and `exp` of Boost on a `long double`).
    pub fn expl(x: F80) -> F80 { fast_rlib::nmath::r452::expl(x) }

    /// `expm1l`: e_expl.S built as `__expm1l`.
    pub fn expm1l(x: F80) -> F80 {
        if x.is_nan() { return x.add(x); }
        let (_, se) = x.to_x87();
        let neg = se >> 15 == 1;
        let e = se & 0x7fff;
        if !neg && e >= 0x4006 { return expl(x); }
        if neg && e >= 0x4006 { return one().neg(); }
        if x.is_zero() || e < 0x3fbf { return x; }
        let l2e = F80::from_x87(0xb8aa_3b29_5c17_f0bc, 0x3fff);
        let c0 = F80::from_x87(0xb8aa_0000_0000_0000, 0x3fff);
        let c1 = F80::from_x87(0xeca5_705f_c2ee_fa20, 0x3fed);
        let i = rint(l2e.mul(x));
        let xi = rint(x);
        let mut f = c0.mul(xi).sub(i);
        let xf = x.sub(xi);
        f = f.add(c0.mul(xf));
        f = f.add(c1.mul(x));
        let r = f2xm1(f);
        let n = i.to_f64() as i32;
        let a = scale(r, n);
        let b = scale(one(), n).sub(one());
        a.add(b)
    }

    /// `logl`, x > 0.
    pub fn logl(x: F80) -> F80 {
        let t = x.sub(one());
        if abs(t).gt(ld(0.29)) { fyl2x(x, ln2_80()) } else { abs_zero(fyl2xp1(t, ln2_80())) }
    }
    fn abs_zero(r: F80) -> F80 { if r.is_zero() { F80::ZERO } else { r } }

    /// `log1pl`, x > -1.
    pub fn log1pl(x: F80) -> F80 {
        let limit = F80::from_x87(0x947a_e147_ae14_7ae1, 0x3ffd); // .tfloat 0.29
        if limit.lt(abs(x)) { fyl2x(x.add(one()), ln2_80()) } else { fyl2xp1(x, ln2_80()) }
    }

    /// A hexadecimal `long double` literal that fits 64 bits.
    fn hx(s: &str) -> F80 {
        let (neg, s) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
        let s = s.strip_prefix("0x").expect("hex literal");
        let (m, p) = s.split_once('p').expect("hex literal");
        let p: i32 = p.parse().expect("hex literal");
        let (ip, fp) = m.split_once('.').unwrap_or((m, ""));
        let v = u128::from_str_radix(&format!("{ip}{fp}"), 16).expect("hex literal");
        if v == 0 { return if neg { F80::ZERO.neg() } else { F80::ZERO }; }
        let top = 127 - v.leading_zeros() as i32;
        let man = if top >= 63 {
            assert!(v & ((1u128 << (top - 63)) - 1) == 0, "hex literal of more than 64 bits");
            (v >> (top - 63)) as u64
        } else { (v << (63 - top)) as u64 };
        F80::from_parts(neg, man, p - 4 * fp.len() as i32 + top)
    }
    const POWL_LOG_TABLE: [&str; 26] = [
        "0x4.9a58844d36e49e1p-4", "-0x1.0522624fd558f574p-68",
        "0x3.527da7915b3c6de4p-4", "0x1.7d4ef4b901b99b9ep-68",
        "0x2.22f1d044fc8f7bc8p-4", "-0x1.8e97c071a42fc388p-68",
        "0x1.08598b59e3a0688ap-4", "0x3.fd9bf503372c12fcp-72",
        "-0x0p+0", "0x0p+0",
        "-0xf.85186008b15330cp-8", "0x1.9b47488a6687672cp-72",
        "-0x1.e27076e2af2e5e9ep-4", "-0xa.87ffe1fe9e155dcp-72",
        "-0x2.bfe60e14f27a791p-4", "0x1.83bebf1bdb88a032p-68",
        "-0x3.91fef8f353443584p-4", "-0xb.b03de5ff734495cp-72",
        "-0x4.59d72aeae98380e8p-4", "0xc.e0aa3be4747dc1p-72",
        "-0x5.1862f08717b09f4p-4", "-0x2.decdeccf1cd10578p-68",
        "-0x5.ce75fdaef401a738p-4", "-0x9.314feb4fbde5aaep-72",
        "-0x6.7cc8fb2fe612fcbp-4", "0x2.5ca2642feb779f98p-68",
    ];
    fn acc_split(hi: F80, lo: F80, x: F80) -> (F80, F80) {
        let thi = hi.add(x);
        let tlo = hi.sub(thi).add(x).add(lo);
        let rhi = thi.add(tlo);
        (rhi, thi.sub(rhi).add(tlo))
    }

    /// `__powl_helper` for x > 0 finite and 2^-79 <= |y| <= 2^78.
    fn powl_helper(x: F80, y: F80) -> F80 {
        static TABLE: OnceLock<Vec<F80>> = OnceLock::new();
        let table = TABLE.get_or_init(|| POWL_LOG_TABLE.iter().map(|s| hx(s)).collect());
        let (xm, xse) = x.to_x87();
        let mut x_int_exponent = (xse & 0x7fff) as i32 - 16382;
        let mut x_frac = F80::from_x87(xm, 0x3ffe);
        if x_frac.le(F80::from_x87(0xaaaa_aaaa_aaaa_aaaa, 0x3ffe)) {
            x_frac = x_frac.mul(ld(2.0));
            x_int_exponent -= 1;
        }
        let k = trunc_parts(ld(16.0).div(x_frac).add(ld(0.5))).0.to_f64() as i32;
        let (mut hi, mut lo) = (table[(2 * k - 24) as usize], table[(2 * k - 23) as usize]);
        let x_frac_low;
        if k == 16 {
            x_frac_low = F80::ZERO;
        } else {
            let full = x_frac;
            x_frac = masked(x_frac, 0xffff_ffff_ffff_ffe0);
            x_frac_low = full.sub(x_frac).div(x_frac);
            x_frac = x_frac.mul(F80::from_u64(k as u64).div(ld(16.0)));
        }
        let w = x_frac.sub(one());
        let w_hi = masked(w, 0xffff_0000_0000_0000);
        let w_lo = w.sub(w_hi);
        let mut wp = w_hi;
        (hi, lo) = acc_split(hi, lo, wp);
        wp = wp.mul(w_hi.neg());
        (hi, lo) = acc_split(hi, lo, wp.div(ld(2.0)));
        wp = wp.mul(w_hi.neg());
        (hi, lo) = acc_split(hi, lo, wp.mul(hx("0x0.5555p0")));
        (hi, lo) = acc_split(hi, lo, wp.mul(hx("0x0.5555555555555555p-16")));
        wp = wp.mul(w_hi.neg());
        (hi, lo) = acc_split(hi, lo, wp.div(ld(4.0)));
        for i in 5..=17u64 {
            wp = wp.mul(w_hi.neg());
            (hi, lo) = acc_split(hi, lo, wp.div(F80::from_u64(i)));
        }
        let log2e_hi = hx("0x1.71547652p+0");
        let log2e_lo = hx("0xb.82fe1777d0ffda1p-36");
        let hi32 = masked(hi, 0xffff_ffff_0000_0000);
        let lo64 = hi.sub(hi32).add(lo);
        let l2hi1 = hi32.mul(log2e_hi);
        let l2lo1 = lo64.mul(log2e_hi).add(hi.mul(log2e_lo));
        let mut l2hi = l2hi1.add(l2lo1);
        let mut l2lo = l2hi1.sub(l2hi).add(l2lo1);
        let log2_1p_w_lo = fyl2xp1(w_lo.div(one().add(w_hi)), one());
        (l2hi, l2lo) = acc_split(l2hi, l2lo, log2_1p_w_lo);
        (l2hi, l2lo) = acc_split(l2hi, l2lo, x_frac_low.mul(F80::from_x87(0xb8aa_3b29_5c17_f0bc, 0x3fff)));
        let xe = if x_int_exponent < 0 { F80::from_u64((-x_int_exponent) as u64).neg() } else { F80::from_u64(x_int_exponent as u64) };
        let log2_x_hi = xe.add(l2hi);
        let log2_x_lo = xe.sub(log2_x_hi).add(l2hi).add(l2lo);
        let log2_x_hi32 = masked(log2_x_hi, 0xffff_ffff_0000_0000);
        let log2_x_lo64 = log2_x_hi.sub(log2_x_hi32).add(log2_x_lo);
        let y_hi32 = masked(y, 0xffff_ffff_0000_0000);
        let y_lo32 = y.sub(y_hi32);
        let res_hi = log2_x_hi32.mul(y_hi32);
        let res_lo = log2_x_hi32.mul(y_lo32).add(log2_x_lo64.mul(y));
        let res_int = roundl(res_hi);
        let mut res_frac = res_hi.sub(res_int).add(res_lo);
        if abs(res_int).gt(ld(16500.0)) { res_frac = F80::ZERO; }
        let res = f2xm1(res_frac).add(one());
        scale(res, res_int.to_f64() as i32)
    }

    /// `powl(x, y)` for x > 0 finite and y finite.
    pub fn powl(x: F80, y: F80) -> F80 {
        assert!(x.gt(F80::ZERO), "powl: x > 0 is expected");
        if y.is_zero() { return one(); }
        let ay = abs(y);
        let p63 = ld(9223372036854775808.0);
        let y = if !ay.lt(p63) {
            let p78 = ld(2f64.powi(78));
            if ay.lt(p78) { y } else if y.gt(F80::ZERO) { p78 } else { p78.neg() }
        } else {
            let (int, frac) = trunc_parts(y);
            let _ = int;
            if !frac {
                if ay.lt(ld(4.0)) {
                    // the exact algorithm for small integers
                    let mut n = ay.to_f64() as u32;
                    let mut base = if y.lt(F80::ZERO) { one().div(x) } else { x };
                    let mut acc = one();
                    loop {
                        if n & 1 == 1 { acc = acc.mul(base); }
                        base = base.mul(base);
                        n >>= 1;
                        if n == 0 { break; }
                    }
                    return acc;
                }
                y
            } else {
                let m79 = ld(2f64.powi(-79));
                if !ay.lt(m79) { y } else if y.gt(F80::ZERO) { m79 } else { m79.neg() }
            }
        };
        powl_helper(x, y)
    }
}

/// The density of the beta distribution, `boost::math::pdf(beta_distribution<>(a, b), x)` of
/// Boost 1.90 (the headers of the R package BH, which SAIGE's package is compiled with): `ibeta_derivative` in `long
/// double` with the Lanczos approximation `lanczos17m64`, through `x87`. The densities of the
/// markers are kept, as a marker's frequency comes back for many markers.
pub struct BetaPdf {
    a: f64,
    b: f64,
    /// twice the shapes, for the ends of the range
    a2: u32,
    b2: u32,
    /// 1 / B(a, b) for shapes that are multiples of one half (used at x = 0 or 1 only)
    inv_beta: Option<Dd>,
    seen: std::sync::Mutex<std::collections::HashMap<u64, f64>>,
}

/// `lanczos17m64::lanczos_sum_expG_scaled(z)` in `long double`, with Boost's rational
/// evaluation for 17 terms (`rational_horner3_17.hpp`).
fn lanczos_sum_expg_scaled(z: fast_base::f80::F80) -> fast_base::f80::F80 {
    use fast_base::f80::F80;
    const NUM: [(u64, u16); 17] = [
        (0x9e15fbed45ede984, 0x4028), (0xd0f9d805747a5fee, 0x4028), (0x8173af4e8e742875, 0x4028), (0xc785a76ed6f4ccae, 0x4026),
        (0xd6191018d2ff0cfa, 0x4024), (0xa999240278bcdbe8, 0x4022), (0xcd2f865095249413, 0x401f), (0xc15e7a5090219a73, 0x401c),
        (0x8f758b7ee49fc936, 0x4019), (0xa820fad59e6b3bd9, 0x4015), (0x9b1d312dd281f2ae, 0x4011), (0xdef11e9db309e81c, 0x400c),
        (0xf4ae51d2b144eedd, 0x4007), (0xc63b0970dc76f59b, 0x4002), (0xdf9a7b59d430d26e, 0x3ffc), (0x9ce073e97c8bc123, 0x3ff6),
        (0xce4866c2602e2a3d, 0x3fee),
    ];
    const DENOM: [u64; 17] = [0, 1307674368000, 4339163001600, 6165817614720, 5056995703824, 2706813345600, 1009672107080, 272803210680,
        54631129553, 8207628000, 928095740, 78558480, 4899622, 218400, 6580, 120, 1];
    let a: Vec<F80> = NUM.iter().map(|&(m, e)| F80::from_x87(m, e)).collect();
    let b: Vec<F80> = DENOM.iter().map(|&d| F80::from_u64(d)).collect();
    let one = x87::one();
    if z.le(one) {
        let x2 = z.mul(z);
        let mut t = [a[16].mul(x2).add(a[14]), a[15].mul(x2).add(a[13]), b[16].mul(x2).add(b[14]), b[15].mul(x2).add(b[13])];
        for (ka, kb) in [(12usize, 11usize), (10, 9), (8, 7), (6, 5), (4, 3), (2, 1)] {
            for v in t.iter_mut() { *v = v.mul(x2); }
            t[0] = t[0].add(a[ka]); t[1] = t[1].add(a[kb]); t[2] = t[2].add(b[ka]); t[3] = t[3].add(b[kb]);
        }
        t[0] = t[0].mul(x2).add(a[0]);
        t[2] = t[2].mul(x2).add(b[0]);
        t[1] = t[1].mul(z);
        t[3] = t[3].mul(z);
        t[0].add(t[1]).div(t[2].add(t[3]))
    } else {
        let zi = one.div(z);
        let z2 = one.div(z.mul(z));
        let mut t = [a[0].mul(z2).add(a[2]), a[1].mul(z2).add(a[3]), b[0].mul(z2).add(b[2]), b[1].mul(z2).add(b[3])];
        for (ka, kb) in [(4usize, 5usize), (6, 7), (8, 9), (10, 11), (12, 13), (14, 15)] {
            for v in t.iter_mut() { *v = v.mul(z2); }
            t[0] = t[0].add(a[ka]); t[1] = t[1].add(a[kb]); t[2] = t[2].add(b[ka]); t[3] = t[3].add(b[kb]);
        }
        t[0] = t[0].mul(z2).add(a[16]);
        t[2] = t[2].mul(z2).add(b[16]);
        t[1] = t[1].mul(zi);
        t[3] = t[3].mul(zi);
        t[0].add(t[1]).div(t[2].add(t[3]))
    }
}

/// `ibeta_power_terms(a, b, x, y, lanczos17m64, normalised = true, pol, prefix)` of Boost 1.90.
fn ibeta_power_terms(a: fast_base::f80::F80, b: fast_base::f80::F80, x: fast_base::f80::F80, y: fast_base::f80::F80, prefix: fast_base::f80::F80) -> fast_base::f80::F80 {
    use fast_base::f80::F80;
    use x87::{expl, expm1l, ld, log1pl, logl, one, powl};
    let abs = |v: F80| if v.lt(F80::ZERO) { v.neg() } else { v };
    let min = |p: F80, q: F80| if q.lt(p) { q } else { p };
    let max = |p: F80, q: F80| if p.lt(q) { q } else { p };
    let (log_max, log_min) = (ld(11356.0), ld(-11355.0));
    // gh = g() - 0.5f, in double (exact)
    let gh = ld(12.2252227365970611572265625 - 0.5);
    let half = ld(0.5);
    let c = a.add(b);
    let agh = a.add(gh);
    let bgh = b.add(gh);
    let cgh = c.add(gh);
    let mut result = lanczos_sum_expg_scaled(c).div(lanczos_sum_expg_scaled(a).mul(lanczos_sum_expg_scaled(b)));
    result = result.mul(prefix);
    let e = F80::from_x87(0xadf8_5458_a2bb_4a9b, 0x4000);
    result = result.mul(bgh.div(e).sqrt());
    result = result.mul(agh.div(cgh).sqrt());
    let mut l1 = x.mul(b).sub(y.mul(a)).sub(y.mul(gh)).div(agh);
    let mut l2 = y.mul(a).sub(x.mul(b)).sub(x.mul(gh)).div(bgh);
    if min(abs(l1), abs(l2)).lt(ld(0.2)) {
        if l1.mul(l2).gt(F80::ZERO) || min(a, b).lt(one()) {
            if abs(l1).lt(ld(0.1)) { result = result.mul(expl(a.mul(log1pl(l1)))); }
            else { result = result.mul(powl(x.mul(cgh).div(agh), a)); }
            if abs(l2).lt(ld(0.1)) { result = result.mul(expl(b.mul(log1pl(l2)))); }
            else { result = result.mul(powl(y.mul(cgh).div(bgh), b)); }
        } else if max(abs(l1), abs(l2)).lt(half) {
            let small_a = a.lt(b);
            let ratio = b.div(a);
            if (small_a && ratio.mul(l2).lt(ld(0.1))) || (!small_a && l1.div(ratio).gt(ld(0.1))) {
                let mut l3 = expm1l(ratio.mul(log1pl(l2)));
                l3 = l1.add(l3).add(l3.mul(l1));
                l3 = a.mul(log1pl(l3));
                result = result.mul(expl(l3));
            } else {
                let mut l3 = expm1l(log1pl(l1).div(ratio));
                l3 = l2.add(l3).add(l3.mul(l2));
                l3 = b.mul(log1pl(l3));
                result = result.mul(expl(l3));
            }
        } else {
            let mut l = if abs(l1).lt(abs(l2)) {
                a.mul(log1pl(l1)).add(b.mul(logl(y.mul(cgh).div(bgh))))
            } else {
                b.mul(log1pl(l2)).add(a.mul(logl(x.mul(cgh).div(agh))))
            };
            if l.le(log_min) || l.ge(log_max) {
                l = l.add(logl(result));
                result = expl(l);
            } else {
                result = result.mul(expl(l));
            }
        }
    } else {
        let b1 = x.mul(cgh).div(agh);
        let b2 = y.mul(cgh).div(bgh);
        l1 = a.mul(logl(b1));
        l2 = b.mul(logl(b2));
        let out = |v: F80| v.ge(log_max) || v.le(log_min);
        if out(l1) || out(l2) {
            if a.lt(b) {
                let p1 = powl(b2, b.div(a));
                let l3 = if !b1.is_zero() && !p1.is_zero() { a.mul(logl(b1).add(logl(p1))) } else { ld(f64::MAX) };
                if l3.lt(log_max) && l3.gt(log_min) { result = result.mul(powl(p1.mul(b1), a)); }
                else { l2 = l2.add(l1).add(logl(result)); result = expl(l2); }
            } else {
                let p1 = powl(b1, a.div(b));
                let l3 = if !p1.is_zero() && !b2.is_zero() { logl(p1).add(logl(b2)).mul(b) } else { ld(f64::MAX) };
                if l3.lt(log_max) && l3.gt(log_min) { result = result.mul(powl(p1.mul(b2), b)); }
                else if !result.is_zero() { l2 = l2.add(l1).add(logl(result)); result = expl(l2); }
            }
        } else {
            result = result.mul(powl(b1, a).mul(powl(b2, b)));
        }
    }
    result
}

const PI: Dd = Dd(3.141592653589793116e+00, 1.224646799147353207e-16);

impl BetaPdf {
    /// The distribution, as `boost::math::beta_distribution<>(a, b)` checks its shapes.
    pub fn new(a: f64, b: f64) -> Result<BetaPdf, String> {
        if !(a > 0.0) || !a.is_finite() { return Err(format!("Error in function boost::math::beta_distribution<double>::beta_distribution: Alpha argument is {a}, but must be > 0 !")); }
        if !(b > 0.0) || !b.is_finite() { return Err(format!("Error in function boost::math::beta_distribution<double>::beta_distribution: Beta argument is {b}, but must be > 0 !")); }
        let (a2, b2) = (2.0 * a, 2.0 * b);
        let half = a2.fract() == 0.0 && b2.fract() == 0.0 && a2 <= 2000.0 && b2 <= 2000.0;
        let (a2, b2) = if half { (a2 as u32, b2 as u32) } else { (0, 0) };
        let inv_beta = half.then(|| {
            // B(a, b) from B of the two shapes in {1/2, 1}: B(a + 1, b) = B(a, b) a / (a + b), and the same for b
            let (mut ca, mut cb) = (2 - (a2 & 1), 2 - (b2 & 1));
            let mut beta = match (ca, cb) { (1, 1) => PI, (2, 2) => Dd::ONE, _ => Dd::from(2.0) };
            while ca < a2 { beta = beta.mul_f(ca as f64).div(Dd::from((ca + cb) as f64)); ca += 2; }
            while cb < b2 { beta = beta.mul_f(cb as f64).div(Dd::from((ca + cb) as f64)); cb += 2; }
            Dd::ONE.div(beta)
        });
        Ok(BetaPdf { a, b, a2, b2, inv_beta, seen: Default::default() })
    }

    /// The density at `x`.
    pub fn pdf(&self, x: f64) -> f64 {
        if x.is_nan() { return f64::NAN; }
        if x <= 0.0 || x >= 1.0 {
            // the ends of the range (a frequency of 0 or 1 does not reach the weights): Boost's
            // values, with 1 / B(a, b) in double-double; for other shapes not ported
            let Some(inv) = self.inv_beta else { return f64::NAN };
            let at = if x <= 0.0 { self.a2 } else { self.b2 };
            return if at > 2 { 0.0 } else if at == 2 { inv.to_f64() } else { f64::INFINITY };
        }
        if let Some(&v) = self.seen.lock().unwrap().get(&x.to_bits()) { return v; }
        let v = self.boost(x);
        self.seen.lock().unwrap().insert(x.to_bits(), v);
        v
    }

    /// `ibeta_derivative_imp(a, b, x)` for 0 < x < 1, rounded to double.
    fn boost(&self, x: f64) -> f64 {
        use x87::{ld, one};
        let xl = ld(x);
        let y = one().sub(xl).mul(xl);
        let prefix = one().div(y);
        ibeta_power_terms(ld(self.a), ld(self.b), xl, one().sub(xl), prefix).to_f64()
    }
}

/// `boost::math::cdf(complement(boost::math::cauchy(0, 1), x))`: `atan2(1, x) / pi`.
pub fn cauchy_upper(x: f64) -> f64 {
    if x == f64::INFINITY { return 0.0; }
    if x == f64::NEG_INFINITY { return 1.0; }
    fast_libm::v231::atan2(1.0, x) / std::f64::consts::PI
}

/// 2^(e - 1023) as a number in [1, 10) and a power of ten (`expsig` and `exppow` of
/// data.table's fwriteLookups.h): the decimal digits of the power of two are exact, and the
/// number of them that is read back is rounded once.
fn expsig(e: u32) -> (f64, i32) {
    let v = f64::from_bits((e.max(1) as u64) << 52);
    let text = format!("{:.1100e}", v);
    let (mant, exp) = text.split_once('e').expect("an exponent");
    (mant.parse::<f64>().expect("a number"), exp.parse::<i32>().expect("a whole number"))
}

/// A double as `fwrite` writes it with its defaults (15 significant digits, `scipen = 0`);
/// `na` for NA and NaN.
pub fn fwrite_double(x: f64, na: &str) -> String {
    if x.is_nan() { return na.to_string(); }
    if x.is_infinite() { return if x > 0.0 { "Inf".to_string() } else { "-Inf".to_string() }; }
    if x == 0.0 { return "0".to_string(); }
    let mut out = String::new();
    let neg = x < 0.0;
    let bits = x.abs().to_bits();
    let fraction = bits & 0xF_FFFF_FFFF_FFFF;
    let exp = ((bits >> 52) & 0x7FF) as u32;
    // 1 + the sum of the bits of the fraction: exact
    let acc = fraction as f64 / (1u64 << 52) as f64;
    let (sig, pow) = expsig(exp);
    let mut y = (1.0 + acc) * sig;
    let mut sf = pow;
    if y >= 9.99999999999999 { y /= 10.0; sf += 1; }
    let mut l = (y * 1e15) as u64;
    if l % 10 >= 5 { l += 10; }
    l /= 10;
    if l == 0 { return "0".to_string(); }
    if neg { out.push('-'); }
    let mut trail = 0;
    while l % 10 == 0 { l /= 10; trail += 1; }
    let mut sig_n = 15 - trail;
    let digits: Vec<u8> = l.to_string().into_bytes();
    debug_assert_eq!(digits.len() as i32, sig_n);
    let mut dr = sig_n - sf - 1;
    let (mut dl0, width);
    if dr <= 0 { dl0 = -dr; dr = 0; width = sig_n + dl0; }
    else if sf >= 0 { dl0 = 0; width = sig_n + 1; }
    else { dl0 = 1; width = dr + 1 + dl0; }
    if width <= sig_n + (sig_n > 1) as i32 + 2 + if sf.abs() > 99 { 3 } else { 2 } {
        // decimal: the digits from the right, as the original fills its buffer
        let mut buf: Vec<u8> = Vec::with_capacity(width as usize);
        let mut k = digits.len();
        if dr > 0 {
            while dr > 0 && sig_n > 0 { k -= 1; buf.push(digits[k]); dr -= 1; sig_n -= 1; }
            while dr > 0 { buf.push(b'0'); dr -= 1; }
            buf.push(b'.');
        }
        while dl0 > 0 { buf.push(b'0'); dl0 -= 1; }
        while sig_n > 0 { k -= 1; buf.push(digits[k]); sig_n -= 1; }
        buf.reverse();
        out.push_str(std::str::from_utf8(&buf).expect("digits"));
    } else {
        out.push(digits[0] as char);
        if digits.len() > 1 { out.push('.'); out.push_str(std::str::from_utf8(&digits[1..]).expect("digits")); }
        out.push('e');
        out.push(if sf < 0 { '-' } else { '+' });
        let a = sf.abs();
        if a < 100 { out.push_str(&format!("{:02}", a)); } else { out.push_str(&format!("{:03}", a)); }
    }
    out
}

/// `as.numeric()` of a plain decimal number (`R_strtod` of src/main/arithmetic.c, R 4.5): the
/// digits as a whole number, divided by the power of ten in `long double` (64 bits of
/// mantissa) and then rounded to a double; the two roundings are both made here. `None` for
/// anything but an optional sign, digits and at most one point (and for more digits than are
/// exact here).
pub fn r_decimal(text: &str) -> Option<f64> {
    let t = text.trim();
    let (neg, body) = match t.as_bytes().first()? { b'-' => (true, &t[1..]), b'+' => (false, &t[1..]), _ => (false, t) };
    let (whole, frac) = body.split_once('.').unwrap_or((body, ""));
    if whole.is_empty() && frac.is_empty() { return None; }
    if !whole.bytes().chain(frac.bytes()).all(|c| c.is_ascii_digit()) { return None; }
    let digits = format!("{whole}{frac}");
    let digits = digits.trim_start_matches('0');
    if digits.len() > 15 || frac.len() > 15 { return None; }
    let num: u128 = if digits.is_empty() { 0 } else { digits.parse().ok()? };
    let sign = if neg { -1.0 } else { 1.0 };
    if num == 0 { return Some(sign * 0.0); }
    if frac.is_empty() { return Some(sign * num as f64); }
    let den: u128 = 10u128.pow(frac.len() as u32);
    // the quotient to 64 bits, to nearest even
    let mut s: i32 = 63 - (127 - num.leading_zeros() as i32) + (127 - den.leading_zeros() as i32);
    let mut q;
    let mut r;
    loop {
        q = (num << s) / den;
        r = (num << s) % den;
        if q >= 1u128 << 64 { s -= 1; } else if q < 1u128 << 63 { s += 1; } else { break; }
    }
    if 2 * r > den || (2 * r == den && q & 1 == 1) { q += 1; }
    if q == 1u128 << 64 { q >>= 1; s -= 1; }
    // to 53 bits, to nearest even, and the power of two
    let v = (q as u64) as f64;
    let scale = f64::from_bits(((1023 - s as i64) as u64) << 52);
    Some(sign * v * scale)
}

#[cfg(test)]
mod tests {
    /// A table for a comparison with R (run by hand): SAIGE_FAST_TABLE=<file> cargo test dbeta_table
    #[test]
    fn dbeta_table() {
        let Ok(path) = std::env::var("SAIGE_FAST_TABLE") else { return };
        let mut t = String::new();
        for k in 1..=1000 { t.push_str(&format!("{:016x}\n", dbeta(k as f64 / 2000.0, 1.0, 25.0).to_bits())); }
        for x in [0.297f64, 0.3355] {
            let (l, lb) = (fast_libm::log1p(-x), lbeta(1.0, 25.0));
            let lval = 0.0 * fast_libm::log(x) + 24.0 * l - lb;
            t.push_str(&format!("{:016x} {:016x} {:016x} {:016x}\n", l.to_bits(), lb.to_bits(), lval.to_bits(), fast_libm::exp(lval).to_bits()));
        }
        std::fs::write(path, t).unwrap();
    }

    /// The beta densities of the weights for a comparison with Boost (run by hand):
    /// SAIGE_FAST_BETA=<file> cargo test beta_table; lines "a b x pdf" in hex
    #[test]
    fn beta_table() {
        let Ok(path) = std::env::var("SAIGE_FAST_BETA") else { return };
        let mut t = String::new();
        for (a, b) in [(1.0, 25.0), (0.5, 0.5), (1.0, 1.0), (2.0, 30.0), (1.5, 7.25)] {
            let d = BetaPdf::new(a, b).unwrap();
            for n in [240u32, 1000, 5000, 20000] {
                for k in (1..=n).filter(|&k| k <= 2000 || k % 7 == 0) {
                    let x = k as f64 / (2 * n) as f64;
                    t.push_str(&format!("{a} {b} {:016x} {:016x}\n", x.to_bits(), d.pdf(x).to_bits()));
                }
            }
        }
        std::fs::write(path, t).unwrap();
    }

    /// The x87 functions against the image's libm (probe_tmp/x87.cpp; run by hand):
    /// SAIGE_FAST_X87=<file> cargo test x87_table -- --nocapture
    #[test]
    fn x87_table() {
        use fast_base::f80::F80;
        let Ok(path) = std::env::var("SAIGE_FAST_X87") else { return };
        let text = std::fs::read_to_string(path).unwrap();
        let f = |m: &str, e: &str| F80::from_x87(u64::from_str_radix(m, 16).unwrap(), u16::from_str_radix(e, 16).unwrap());
        let mut count: std::collections::BTreeMap<&str, (usize, usize, usize)> = Default::default();
        for line in text.lines() {
            let w: Vec<&str> = line.split(' ').collect();
            if w.len() != 7 { continue; }
            let (x, y, r) = (f(w[1], w[2]), f(w[3], w[4]), f(w[5], w[6]));
            let got = match w[0] { "logl" => x87::logl(x), "log1pl" => x87::log1pl(x), "expl" => x87::expl(x), "expm1l" => x87::expm1l(x), "powl" => x87::powl(x, y), _ => continue };
            let c = count.entry(w[0]).or_default();
            c.0 += 1;
            if got.to_x87() != r.to_x87() {
                c.1 += 1;
                if got.to_f64() != r.to_f64() { c.2 += 1; }
                if c.1 <= 3 { println!("{line} got {:016x} {:04x}", got.to_x87().0, got.to_x87().1); }
            }
        }
        for (k, (n, d, dd)) in count { println!("{k}: {n} values, {d} differ in the 64-bit result, {dd} after rounding to double"); }
    }

    #[test]
    fn decimals() {
        for t in ["4.887444", "1.000000", "0.5", "9.999999", "-01", "+00", "-320", "3.2", "0.0072"] {
            let (a, b) = (r_decimal(t).unwrap(), t.parse::<f64>().unwrap());
            assert!((a - b).abs() <= b.abs() * 2.3e-16, "{t}");
        }
        assert!(r_decimal("NAN").is_none());
    }

    use super::*;

    #[test]
    fn fwrite_numbers() {
        for (x, want) in [(0.01, "0.01"), (1e-4, "1e-04"), (1.0, "1"), (19.0, "19"), (0.501983204151282, "0.501983204151282"), (-0.0274292108081275, "-0.0274292108081275"),
                          (123456.0, "123456"), (1e15, "1e+15"), (0.5, "0.5"), (100.0, "100"), (1.5e-10, "1.5e-10"), (3.1416, "3.1416"), (30460.0, "30460"), (0.0072, "0.0072")] {
            assert_eq!(fwrite_double(x, "NA"), want);
        }
    }

    #[test]
    fn beta_density() {
        // 25 (1 - x)^24, and 1 / (pi sqrt(x (1 - x)))
        let d = BetaPdf::new(1.0, 25.0).unwrap();
        assert!((d.pdf(0.01) - 25.0 * 0.99f64.powi(24)).abs() < 1e-13);
        assert!((d.pdf(0.01) - dbeta(0.01, 1.0, 25.0)).abs() < 1e-12);
        let h = BetaPdf::new(0.5, 0.5).unwrap();
        assert!((h.pdf(0.2) - 1.0 / (std::f64::consts::PI * 0.4)).abs() < 1e-14);
        let t = BetaPdf::new(2.0, 30.0).unwrap();
        assert!((t.pdf(0.05) - dbeta(0.05, 2.0, 30.0)).abs() < 1e-11);
        assert!(BetaPdf::new(0.0, 25.0).is_err());
    }
}
