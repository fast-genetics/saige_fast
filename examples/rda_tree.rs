// SPDX-License-Identifier: GPL-3.0-or-later
//! Print the structure of a file of R's save() or saveRDS(): types, lengths, attributes and
//! how R had stored each vector. `cargo run --release --example rda_tree -- <file> [depth]`
use fast_rstats::serialize::{read_rda, read_rds, Robj, Value};

fn show(o: &Robj, pre: &str, depth: usize, max: usize) {
    let kind = match &o.value {
        Value::Null => "NULL".to_string(),
        Value::Lgl(v) => format!("logical {}", v.len()),
        Value::Int(v) => format!("integer {}", v.len()),
        Value::Real(v) => format!("double {}", v.len()),
        Value::Str(v) => format!("character {} (levels {:?})", v.len(), v.iter().map(|s| s.levels).collect::<std::collections::BTreeSet<_>>()),
        Value::List(v) => format!("list {}", v.len()),
        Value::Pairlist(v) => format!("pairlist {}", v.len()),
        Value::Sym(s) => format!("symbol {s}"),
    };
    let alt = match &o.altrep { None => String::new(), Some(a) => format!("  ALTREP {}", format!("{a:?}").chars().take(60).collect::<String>()) };
    println!("{pre}{kind}{}{alt}  attrs {:?}", if o.levels != 0 { format!(" gp {}", o.levels) } else { String::new() }, o.attrs.iter().map(|a| a.0.as_str()).collect::<Vec<_>>());
    if depth >= max { return; }
    for (n, a) in &o.attrs { if n != "names" { println!("{pre}  @{n}"); show(a, &format!("{pre}    "), depth + 1, max); } else if a.altrep.is_some() || !matches!(a.value, Value::Str(_)) { println!("{pre}  @names"); show(a, &format!("{pre}    "), depth + 1, max); } }
    if let Value::List(v) = &o.value {
        let names = o.names();
        for (i, x) in v.iter().enumerate() { println!("{pre}  ${}", names.get(i).cloned().unwrap_or_default()); show(x, &format!("{pre}    "), depth + 1, max); }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&a[1]).expect("read");
    let max = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(4);
    match read_rda(&bytes) {
        Ok((h, objs)) => { println!("save(), written by R {:?}, encoding {}", h.writer, h.encoding); for (n, o) in &objs { println!("{n}:"); show(o, "  ", 0, max); } }
        Err(_) => { let (h, o) = read_rds(&bytes).expect("neither save() nor saveRDS()"); println!("saveRDS(), written by R {:?}", h.writer); show(&o, "", 0, max); }
    }
}
