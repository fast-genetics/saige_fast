// SPDX-License-Identifier: GPL-3.0-or-later
//! A phenotype table for a simulated cohort, with a polygenic part made from the genotypes:
//!   sim_pheno <fileset prefix> <out file> [h2 = 0.5] [causal markers = 2000] [prevalence = 0.1] [seed = 7]
//! Columns: IID, x1 (normal), x2 (0/1), y_quantitative, y_binary. The genetic value is the sum
//! of the standardised genotypes of the causal markers times normal effects, scaled to
//! variance h2; the binary trait is a liability (h2 on that scale) cut at the prevalence.
use fast_rlib::rng::Rng;
use saige_fast::geno::{dosages, marker_qc, std_values, Fileset};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() < 2 { eprintln!("sim_pheno <fileset prefix> <out file> [h2] [causal markers] [prevalence] [seed]"); std::process::exit(2); }
    let num = |k: usize, d: f64| a.get(k).map(|s| s.parse::<f64>().expect("a number")).unwrap_or(d);
    let (h2, causal, prev, seed) = (num(2, 0.5), num(3, 2000.0) as usize, num(4, 0.1), num(5, 7.0) as i32);
    let p = &a[0];
    let mut fs = Fileset::open(&format!("{p}.bed"), &format!("{p}.bim"), &format!("{p}.fam")).expect("the fileset");
    let (n, m) = (fs.n, fs.m);
    let mut rng = Rng::set_seed(seed);
    let step = (m / causal.max(1)).max(1);
    let mut g = vec![0.0f64; n];
    let (mut raw, mut d) = (Vec::new(), vec![0u8; n]);
    let mut used = 0;
    let mut j = 0;
    while j < m {
        fs.read_raw(j, 1, &mut raw).expect("a marker");
        let mk = marker_qc(&raw, n, 0.01, 0.15);
        if mk.pass {
            let t = std_values(&mk);
            let beta = rng.norm_rand();
            dosages(&raw, n, mk.fill, &mut d);
            for i in 0..n { g[i] += beta * t[d[i] as usize] as f64; }
            used += 1;
        }
        j += step;
    }
    let mean = g.iter().sum::<f64>() / n as f64;
    let sd = (g.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n as f64 - 1.0)).sqrt();
    for v in g.iter_mut() { *v = (*v - mean) / sd; }
    let x1: Vec<f64> = (0..n).map(|_| rng.norm_rand()).collect();
    let x2: Vec<f64> = (0..n).map(|_| if rng.unif_rand() < 0.5 { 1.0 } else { 0.0 }).collect();
    let yq: Vec<f64> = (0..n).map(|i| 0.4 * x1[i] + 0.3 * x2[i] + h2.sqrt() * g[i] + (1.0 - h2).sqrt() * rng.norm_rand()).collect();
    let liab: Vec<f64> = (0..n).map(|i| 0.4 * x1[i] + 0.3 * x2[i] + h2.sqrt() * g[i] + (1.0 - h2).sqrt() * rng.norm_rand()).collect();
    let mut sorted = liab.clone();
    sorted.sort_by(|p, q| p.partial_cmp(q).unwrap());
    let cut = sorted[(((1.0 - prev) * n as f64) as usize).min(n - 1)];
    let mut out = String::from("IID\tx1\tx2\ty_quantitative\ty_binary\n");
    let mut cases = 0;
    for i in 0..n {
        let b = (liab[i] > cut) as u8;
        cases += b as usize;
        out.push_str(&format!("{}\t{:.6}\t{}\t{:.6}\t{}\n", fs.ids[i], x1[i], x2[i], yq[i], b));
    }
    std::fs::write(&a[1], out).expect("the output file");
    eprintln!("{n} samples, {used} causal markers, h2 {h2}, {cases} cases");
}
