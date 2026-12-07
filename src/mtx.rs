// SPDX-License-Identifier: GPL-3.0-or-later
//! A symmetric sparse matrix as the file that `Matrix::writeMM` of R (Matrix 1.7-4) writes
//! for the `dsCMatrix` that `sparseMatrix(i, j, x, symmetric = TRUE)` makes: CHOLMOD's
//! `cholmod_write_sparse` (SuiteSparse, CHOLMOD/Check/cholmod_write.c).
use std::io::Write;

/// C's `%.{prec}g` of a finite double.
pub fn fmt_g(x: f64, prec: usize) -> String {
    if x == 0.0 { return if x.is_sign_negative() { "-0".into() } else { "0".into() }; }
    let e = format!("{:.*e}", prec - 1, x);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String { if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() } };
    if exp < -4 || exp >= prec as i32 {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        strip(&format!("{:.*}", (prec as i32 - 1 - exp).max(0) as usize, x))
    }
}

/// CHOLMOD's `print_value` of a real number: the shortest of `%.6g` to `%.19g` that reads back
/// as the same double, with "e+0", "e+" and "e-0" shortened and a leading zero dropped.
pub fn print_value(x: f64) -> String {
    const HUGE: f64 = 1e308;
    let x = if x.is_nan() || x >= HUGE { HUGE } else if x <= -HUGE { -HUGE } else { x };
    let mut s = String::new();
    // no decimal number with fewer digits than the shortest one that reads back can read back,
    // so the search may start there
    let shortest = format!("{:e}", x).split('e').next().unwrap().bytes().filter(|b| b.is_ascii_digit()).count();
    for width in shortest.clamp(6, 19)..20 {
        s = fmt_g(x, width);
        if s.parse::<f64>().ok() == Some(x) { break; }
    }
    if let Some(i) = s.find('e') {
        let b = s.as_bytes();
        if b[i + 1] == b'+' {
            let src = if b.get(i + 2) == Some(&b'0') { i + 3 } else { i + 2 };
            s = format!("{}{}", &s[..i + 1], &s[src..]);
        } else if b[i + 1] == b'-' && b.get(i + 2) == Some(&b'0') {
            s = format!("{}{}", &s[..i + 2], &s[i + 3..]);
        }
    }
    if s.len() > 2 && s.starts_with("0.") { s.remove(0); }
    else if s.len() > 3 && s.starts_with("-0.") { s.remove(1); }
    s
}

/// The file of a symmetric matrix given by its upper triangle: `cols[j]` holds the entries
/// (row i <= j, value) of column j with rows ascending. Indexes from 0.
pub fn write_symmetric<W: Write>(mut w: W, n: usize, cols: &[Vec<(u32, f64)>]) -> std::io::Result<()> {
    let nz: usize = cols.iter().map(|c| c.len()).sum();
    let all = || cols.iter().flat_map(|c| c.iter().map(|e| e.1));
    let is_binary = all().all(|x| x == 1.0);
    let is_integer = all().all(|x| (x as i64) as f64 == x);
    let kind = if is_binary { "pattern" } else if is_integer { "integer" } else { "real" };
    writeln!(w, "%%MatrixMarket matrix coordinate {kind} symmetric")?;
    writeln!(w, "{n} {n} {nz}")?;
    for (j, col) in cols.iter().enumerate() {
        for &(i, x) in col {
            if is_binary { writeln!(w, "{} {}", j + 1, i + 1)?; }
            else if is_integer { writeln!(w, "{} {} {}", j + 1, i + 1, x as i64)?; }
            else { writeln!(w, "{} {} {}", j + 1, i + 1, print_value(x))?; }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn values_as_cholmod_prints_them() {
        // from a file written by Matrix 1.7-4 for floats widened to doubles
        assert_eq!(print_value(1.0011426210403442), "1.0011426210403442");
        assert_eq!(print_value(0.4984501600265503), ".4984501600265503");
        assert_eq!(print_value(0.5), ".5");
        assert_eq!(print_value(1.5), "1.5");
        assert_eq!(print_value(-0.25), "-.25");
        assert_eq!(print_value(1e-5), "1e-5");
        assert_eq!(print_value(1.25e10), "1.25e10");
        assert_eq!(print_value(1e20), "1e20");
        assert_eq!(print_value(123456789.0), "123456789");
    }
}
