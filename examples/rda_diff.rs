// SPDX-License-Identifier: GPL-3.0-or-later
//! The differences between the objects of two files of R's `save()`: rda_diff <ours> <theirs>
use fast_rstats::serialize::{gunzip, read_rda, Robj, Value};

/// The differences between two R objects, with the path to each (at most `left` are printed).
fn diff(path: &str, a: &Robj, b: &Robj, left: &mut usize, n: &mut usize) {
    let mut say = |msg: String| { *n += 1; if *left > 0 { *left -= 1; eprintln!("    {path}: {msg}"); } };
    let (an, bn): (Vec<&str>, Vec<&str>) = (a.attrs.iter().map(|x| x.0.as_str()).collect(), b.attrs.iter().map(|x| x.0.as_str()).collect());
    if an != bn { say(format!("attributes {an:?}, SAIGE has {bn:?}")); return; }
    if a.altrep.is_some() != b.altrep.is_some() { say(format!("stored as {:?}, SAIGE has {:?}", a.altrep.is_some(), b.altrep.is_some())); }
    match (&a.value, &b.value) {
        (Value::Real(x), Value::Real(y)) => {
            if x.len() != y.len() { say(format!("{} numbers, SAIGE has {}", x.len(), y.len())); }
            else if let Some(i) = (0..x.len()).find(|&i| x[i].to_bits() != y[i].to_bits()) {
                let nd = (0..x.len()).filter(|&i| x[i].to_bits() != y[i].to_bits()).count();
                say(format!("{nd} of {} numbers differ; element {i}: {:e} for {:e}", x.len(), x[i], y[i]));
            }
        }
        (Value::List(x), Value::List(y)) => {
            if x.len() != y.len() { say(format!("{} elements, SAIGE has {}", x.len(), y.len())); return; }
            let names = b.names();
            for i in 0..x.len() { diff(&format!("{path}${}", names.get(i).cloned().unwrap_or_else(|| format!("[[{}]]", i + 1))), &x[i], &y[i], left, n); }
        }
        (x, y) => if x != y { say(format!("{} for {}", format!("{x:?}").chars().take(70).collect::<String>(), format!("{y:?}").chars().take(70).collect::<String>())); }
    }
    for i in 0..a.attrs.len() { diff(&format!("{path}@{}", a.attrs[i].0), &a.attrs[i].1, &b.attrs[i].1, left, n); }
}


fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (x, y) = (std::fs::read(&a[0]).unwrap(), std::fs::read(&a[1]).unwrap());
    let (ox, oy) = (read_rda(&x).unwrap().1, read_rda(&y).unwrap().1);
    let (mut left, mut n) = (25usize, 0usize);
    diff(&ox[0].0, &ox[0].1, &oy[0].1, &mut left, &mut n);
    let (sx, sy) = (gunzip(&x).unwrap(), gunzip(&y).unwrap());
    println!("{n} parts differ; streams of {} and {} bytes", sx.len(), sy.len());
    if let Some(i) = sx.iter().zip(&sy).position(|(p, q)| p != q) {
        let ctx = |v: &[u8]| v[i.saturating_sub(24)..(i + 40).min(v.len())].iter().map(|b| format!("{b:02x}")).collect::<Vec<_>>().join(" ");
        println!("first difference at byte {i}:\n  ours   {}\n  theirs {}", ctx(&sx), ctx(&sy));
    }
}
