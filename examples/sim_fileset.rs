// SPDX-License-Identifier: GPL-3.0-or-later
//! A small simulated PLINK binary fileset with relatives, for the bundled answer key of steps
//! 1 and 2:  sim_fileset <out prefix> [families = 60] [markers per chromosome = 120] [seed = 11]
//! Families of two parents and two children; 22 chromosomes; common markers, one in five
//! rare, and a few missing genotypes. Everything comes from R's generator with the seed, so
//! the fileset is the same on every machine.
use fast_rlib::rng::Rng;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.is_empty() { eprintln!("sim_fileset <out prefix> [families] [markers per chromosome] [seed]"); std::process::exit(2); }
    let num = |k: usize, d: usize| a.get(k).map(|s| s.parse::<usize>().expect("a whole number")).unwrap_or(d);
    let (fams, per_chr, seed) = (num(1, 60), num(2, 120), num(3, 11) as i32);
    let n = fams * 4;
    let mut rng = Rng::set_seed(seed);
    let fam_text: String = (0..n).map(|i| { let (f, j) = (i / 4 + 1, i % 4 + 1); format!("f{f} f{f}_{j} 0 0 {} -9\n", 1 + (j % 2)) }).collect();
    std::fs::write(format!("{}.fam", a[0]), fam_text).expect("the sample table");
    let mut bim = String::new();
    let mut bed: Vec<u8> = vec![0x6c, 0x1b, 0x01];
    let bpm = n.div_ceil(4);
    let mut dose = vec![0u8; n];
    for chr in 1..=22 {
        for k in 0..per_chr {
            let rare = rng.unif_rand() < 0.2;
            let f = if rare { (1.0 + (rng.unif_rand() * 8.0).floor()) / (2 * n) as f64 } else { 0.02 + 0.48 * rng.unif_rand() };
            let draw = |rng: &mut Rng| -> u8 { (rng.unif_rand() < f) as u8 };
            for fam in 0..fams {
                // the two alleles of each parent, then one of each to every child
                let p: [[u8; 2]; 2] = [[draw(&mut rng), draw(&mut rng)], [draw(&mut rng), draw(&mut rng)]];
                dose[fam * 4] = p[0][0] + p[0][1];
                dose[fam * 4 + 1] = p[1][0] + p[1][1];
                for c in 2..4 {
                    let x = p[0][(rng.unif_rand() < 0.5) as usize] + p[1][(rng.unif_rand() < 0.5) as usize];
                    dose[fam * 4 + c] = x;
                }
            }
            let with_missing = rng.unif_rand() < 0.15;
            let mut row = vec![0u8; bpm];
            for i in 0..n {
                // the dosage counts the first allele of the marker table: 2 -> 00, 1 -> 10, 0 -> 11, missing -> 01
                let mut code = match dose[i] { 2 => 0b00u8, 1 => 0b10, _ => 0b11 };
                if with_missing && rng.unif_rand() < 0.02 { code = 0b01; }
                row[i / 4] |= code << (2 * (i % 4));
            }
            bed.extend_from_slice(&row);
            bim.push_str(&format!("{chr}\trs{chr}_{}\t0\t{}\tA\tG\n", k + 1, 1000 * (k + 1)));
        }
    }
    std::fs::write(format!("{}.bim", a[0]), bim).expect("the marker table");
    std::fs::File::create(format!("{}.bed", a[0])).and_then(|mut f| f.write_all(&bed)).expect("the genotype file");
    eprintln!("{n} samples in {fams} families, {} markers", 22 * per_chr);
}
