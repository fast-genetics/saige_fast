// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 1 against recorded runs of SAIGE 1.5.3 (validation/step1/record.R): every inner
//! result of SAIGE, in its order, with every bit. The records are large and are not bundled:
//! the test runs when `STEP1_RECORDS` names their directory and `SAIGE_INPUT` the directory
//! of SAIGE's `extdata/input`, and passes without doing anything otherwise.
//!
//!   STEP1_RECORDS=<dir> SAIGE_INPUT=<dir> [STEP1_ONLY=<name>] cargo test --release --test step1_record -- --nocapture
use fast_rstats::serialize::{read_rds, Robj, Value};
use saige_fast::step1::fit::Hook;
use saige_fast::step1::{fit_full, Opts};

struct Call { f: String, res: Vec<(String, Vec<f64>)> }

fn numbers(o: &Robj) -> Option<Vec<f64>> { o.to_f64() }

fn load(path: &str) -> Vec<Call> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let (_, top) = read_rds(&bytes).unwrap_or_else(|e| panic!("{path}: {e}"));
    let calls = top.get("calls").expect("calls").as_list().expect("list");
    calls.iter().map(|c| {
        let f = c.get("f").and_then(|f| f.as_strs()).and_then(|s| s[0].as_str().map(|s| s.to_string())).unwrap_or_default();
        let mut res = Vec::new();
        if let Some(r) = c.get("res") {
            if let Value::List(items) = &r.value {
                let names = r.names();
                for (i, it) in items.iter().enumerate() {
                    if let Some(v) = numbers(it) { res.push((names.get(i).cloned().unwrap_or_default(), v)); }
                }
            } else if let Some(v) = numbers(r) {
                res.push((String::new(), v));
            }
        }
        Call { f, res }
    }).collect()
}

struct RecordHook { calls: Vec<Call>, at: usize, checked: usize, bad: usize, name: String }

impl Hook for RecordHook {
    fn at(&mut self, name: &str, values: &[(&str, &[f64])]) {
        let Some(k) = (self.at..self.calls.len()).find(|&k| self.calls[k].f == name) else {
            self.bad += 1;
            eprintln!("[{}] {name}: SAIGE made no further call of it", self.name);
            return;
        };
        let call = &self.calls[k];
        self.at = k + 1;
        self.checked += 1;
        for (field, got) in values {
            let Some((_, want)) = call.res.iter().find(|(n, _)| n == field) else { eprintln!("[{}] {name} (call {k}): the record has no {field}", self.name); self.bad += 1; continue };
            let same = want.len() == got.len() && want.iter().zip(got.iter()).all(|(a, b)| a.to_bits() == b.to_bits());
            if !same {
                self.bad += 1;
                if self.bad <= 12 {
                    let i = want.iter().zip(got.iter()).position(|(a, b)| a.to_bits() != b.to_bits()).unwrap_or(0);
                    let nd = want.iter().zip(got.iter()).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
                    eprintln!("[{}] {name} (call {k}) {field}: {nd} of {} differ (lengths {} and {}); element {i}: {:e} for {:e}", self.name, want.len(), got.len(), want.len(),
                              got.get(i).copied().unwrap_or(f64::NAN), want.get(i).copied().unwrap_or(f64::NAN));
                }
            }
        }
    }
}

#[test]
fn full_route_matches_the_records() {
    let (Ok(rec), Ok(input)) = (std::env::var("STEP1_RECORDS"), std::env::var("SAIGE_INPUT")) else { eprintln!("STEP1_RECORDS and SAIGE_INPUT are not set: nothing compared"); return };
    let only = std::env::var("STEP1_ONLY").ok();
    let mut failed = Vec::new();
    for trait_type in ["binary", "quantitative"] {
        for off in [true, false] {
            let name = format!("{trait_type}_full_off{}", if off { "TRUE" } else { "FALSE" });
            if let Some(o) = &only { if !name.contains(o.as_str()) { continue; } }
            let prefix = format!("{input}/nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr");
            let mut o = Opts::default();
            o.bed = format!("{prefix}.bed");
            o.bim = format!("{prefix}.bim");
            o.fam = format!("{prefix}.fam");
            o.pheno_file = format!("{input}/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt");
            o.pheno_col = if trait_type == "binary" { "y_binary".into() } else { "y_quantitative".into() };
            o.trait_type = trait_type.into();
            o.inv_normalize = trait_type == "quantitative";
            o.covars = ["x1", "x2", "a9", "a10"].iter().map(|s| s.to_string()).collect();
            o.qcovars = ["a9", "a10"].iter().map(|s| s.to_string()).collect();
            o.covariate_offset = off;
            let mut hook = RecordHook { calls: load(&format!("{rec}/rec_{name}.rds")), at: 0, checked: 0, bad: 0, name: name.clone() };
            let t = std::time::Instant::now();
            match fit_full(&o, &mut hook) {
                Ok(run) => eprintln!("[{name}] tau {:?}, converged {}, {} inner results compared, {} differ, {:.1} s", run.fitted.tau, run.fitted.converged, hook.checked, hook.bad, t.elapsed().as_secs_f64()),
                Err(e) => { eprintln!("[{name}] stopped: {e} ({} inner results compared, {} differ)", hook.checked, hook.bad); hook.bad += 1; }
            }
            if hook.bad > 0 { failed.push(name); }
        }
    }
    assert!(failed.is_empty(), "differences in {failed:?}");
}
