// SPDX-License-Identifier: GPL-3.0-or-later
//! Steps 1 and 2 against SAIGE 1.5.3 on the small simulated data set of tests/key/step12
//! (examples/sim_fileset.rs and examples/sim_pheno.rs made it; SAIGE's files came from
//! validation/step1/run_cases.sh and validation/step2/run_cases.sh in the image of
//! container/original/saige_1.5.3.def). The cases are those of the two cases_small.txt files.
//! Step 1: the stream inside the model file and the variance ratio file, byte for byte.
//! Step 2: the result file, byte for byte, with SAIGE's model and with the model of this build.
use std::collections::HashMap;

const KEY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/key/step12");

fn cases(file: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(format!("{}/validation/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap();
    text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).map(|l| l.split_whitespace().map(|s| s.to_string()).collect()).collect()
}

fn options(words: &[String]) -> HashMap<String, String> {
    // @SPARSE: the sparse matrix SAIGE made of the bundled fileset
    let g = format!("{KEY}/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx");
    let sparse = [format!("--useSparseGRMtoFitNULL=TRUE"), format!("--sparseGRMFile={g}"), format!("--sparseGRMSampleIDFile={g}.sampleIDs.txt")];
    // @SPVR: that matrix for a second set of variance ratios only
    let spvr = [format!("--useSparseGRMforVarRatio=TRUE"), sparse[1].clone(), sparse[2].clone()];
    // $SP: the damaged files of validation/step2/make_sparse_inputs.sh made from it; $G: the matrix
    let words: Vec<String> = words.iter().flat_map(|w| if w == "@SPARSE" { sparse.to_vec() } else if w == "@SPVR" { spvr.to_vec() } else { vec![w.replace("$SP", &format!("{KEY}/sp")).replace("$G", &g)] }).collect();
    words.iter().map(|w| { let (k, v) = w.trim_start_matches("--").split_once('=').unwrap_or_else(|| panic!("an option without a value: {w}")); (k.to_string(), v.to_string()) }).collect()
}

fn scratch(name: &str) -> String {
    let d = std::env::temp_dir().join(format!("saige_fast_step12_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d.to_string_lossy().to_string()
}

fn bytes_of(path: &str) -> Vec<u8> { std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}")) }

/// SAIGE's `<result file>.index` (the chunks of markers it finished): the same bytes as the one
/// beside the result file of the key, or absent in both.
fn same_index(key: &str, out: &str) -> bool { std::fs::read(format!("{key}.index")).ok() == std::fs::read(format!("{out}.index")).ok() }

/// The rows of a list of known differences (validation/): file, line, column, SAIGE's text, saige_fast's text.
fn known_differences(file: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(format!("{}/validation/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let rows: Vec<Vec<String>> = text.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect();
    for r in &rows { assert_eq!(r.len(), 5, "{file}: a row of five fields: {r:?}"); }
    rows
}

/// SAIGE's file and saige_fast's, compared line by line and, on a line that differs, field by field
/// (tabs; the columns named by the first line): every field that differs must be a listed
/// difference with SAIGE's text and saige_fast's, and every listed difference must be there.
fn same_but_known(want: &[u8], got: &[u8], listed: &[&Vec<String>]) -> Result<(), String> {
    if want == got && listed.is_empty() { return Ok(()); }
    let (w, g) = (String::from_utf8_lossy(want), String::from_utf8_lossy(got));
    let (wl, gl): (Vec<&str>, Vec<&str>) = (w.split('\n').collect(), g.split('\n').collect());
    if wl.len() != gl.len() { return Err(format!("{} lines, SAIGE {}", gl.len(), wl.len())); }
    let head: Vec<&str> = wl[0].split('\t').collect();
    let mut seen = Vec::new();
    for (i, (a, b)) in wl.iter().zip(&gl).enumerate() {
        if a == b { continue; }
        let (fa, fb): (Vec<&str>, Vec<&str>) = (a.split('\t').collect(), b.split('\t').collect());
        if fa.len() != fb.len() { return Err(format!("line {}: {} fields, SAIGE {}", i + 1, fb.len(), fa.len())); }
        for (j, (x, y)) in fa.iter().zip(&fb).enumerate() {
            if x == y { continue; }
            let col = head.get(j).copied().unwrap_or("?");
            let hit = listed.iter().position(|k| k[1] == (i + 1).to_string() && k[2] == col && k[3] == *x && k[4] == *y);
            match hit {
                Some(p) => seen.push(p),
                None => return Err(format!("line {}, {col}: {y}, SAIGE {x} (not a listed difference)", i + 1)),
            }
        }
    }
    seen.sort();
    if seen.len() != listed.len() { return Err(format!("{} of the {} listed differences are there", seen.len(), listed.len())); }
    Ok(())
}

/// Step 1 of one case: (the stream of the model file, the text of the variance ratio file).
fn step1(words: &[String], prefix: &str) -> (Vec<u8>, String) {
    let mut a = options(words);
    a.insert("plinkFile".into(), format!("{KEY}/small"));
    a.insert("phenoFile".into(), format!("{KEY}/pheno.txt"));
    a.insert("sampleIDColinphenoFile".into(), "IID".into());
    a.insert("outputPrefix".into(), prefix.to_string());
    let o = saige_fast::step1::cli::parse(a).unwrap();
    let run = saige_fast::step1::fit_full(&o, &mut saige_fast::step1::fit::NoHook).unwrap();
    let obj = saige_fast::step1::model::model_object(&run, &o).unwrap();
    std::fs::write(format!("{prefix}.rda"), saige_fast::step1::model::model_file(&obj)).unwrap();
    let vr = saige_fast::step1::varratio::file_text(run.var_ratio.as_ref().unwrap());
    std::fs::write(format!("{prefix}.varianceRatio.txt"), &vr).unwrap();
    (saige_fast::step1::model::model_stream(&obj), vr)
}

#[test]
fn step1_gives_the_files_of_saige() {
    let dir = scratch("s1");
    let mut bad = Vec::new();
    for c in cases("step1/cases_small.txt") {
        let name = &c[0];
        let (stream, vr) = step1(&c[1..], &format!("{dir}/{name}"));
        // SAIGE's model file of svb is, byte for byte, the one of sb_default: the sparse matrix changes the variance ratios only
        let rda = if name == "svb" { "sb_default" } else { name.as_str() };
        let want = fast_rstats::serialize::gunzip(&bytes_of(&format!("{KEY}/s1/{rda}.rda"))).unwrap();
        let want_vr = String::from_utf8(bytes_of(&format!("{KEY}/s1/{name}.varianceRatio.txt"))).unwrap();
        if stream != want { bad.push(format!("{name}: the model")); }
        if vr != want_vr { bad.push(format!("{name}: the variance ratios")); }
        // the same on several threads (the sparse route runs on one)
        if c.iter().any(|w| w == "@SPARSE") { continue; }
        let mut threaded = c[1..].to_vec();
        threaded.push("--nThreads=3".to_string());
        let (stream3, vr3) = step1(&threaded, &format!("{dir}/{name}_t3"));
        if stream3 != want { bad.push(format!("{name}: the model on three threads")); }
        if vr3 != want_vr { bad.push(format!("{name}: the variance ratios on three threads")); }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// The pass over the markers with and without the vector forms of its inner loops, on one
/// thread and on several: the same bits (the solver behind every number of step 1).
#[test]
fn the_vector_forms_give_the_bits_of_the_plain_path() {
    use saige_fast::step1::solver::{FullGrm, Sigma};
    let c = &cases("step1/cases_small.txt")[0];
    let mut a = options(&c[1..]);
    a.insert("plinkFile".into(), format!("{KEY}/small"));
    a.insert("phenoFile".into(), format!("{KEY}/pheno.txt"));
    a.insert("sampleIDColinphenoFile".into(), "IID".into());
    a.insert("outputPrefix".into(), "unused".into());
    let o = saige_fast::step1::cli::parse(a).unwrap();
    let run = saige_fast::step1::fit_full(&o, &mut saige_fast::step1::fit::NoHook).unwrap();
    let g = run.geno.as_ref().unwrap();
    let n = g.n;
    let b: Vec<f32> = (0..n).map(|i| ((i * 7919 % 1009) as f32 - 504.0) / 311.0).collect();
    let w = vec![0.21f32; n];
    let mut results = Vec::new();
    for (simd, threads) in [(false, 1), (true, 1), (false, 3), (true, 3)] {
        let mut s = FullGrm::new(g, false, 500, 1e-5);
        s.simd = simd && s.simd;
        s.threads = threads;
        let k = s.kin(&b);
        s.loco = Some((100, 219));
        let kl = s.kin(&b);
        s.loco = None;
        let x = s.solve(&w, [0.5, 0.4], &b);
        results.push((k, kl, x));
    }
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    for r in &results[1..] {
        assert_eq!(bits(&r.0), bits(&results[0].0), "K b");
        assert_eq!(bits(&r.1), bits(&results[0].1), "K b without a chromosome");
        assert_eq!(bits(&r.2), bits(&results[0].2), "the solution");
    }
}

#[test]
fn step2_gives_the_file_of_saige() {
    let dir = scratch("s2");
    // the models of this build, for the second round
    for c in cases("step1/cases_small.txt") { step1(&c[1..], &format!("{dir}/{}", c[0])); }
    let mut bad = Vec::new();
    for c in cases("step2/cases_small.txt") {
        let (name, model) = (&c[0], &c[1]);
        assert_eq!(c[2], "@BIG");
        let want = bytes_of(&format!("{KEY}/s2/{name}.txt"));
        for (round, models) in [("the model of SAIGE", format!("{KEY}/s1")), ("the model of this build", dir.clone())] {
            for threads in [1, 3] {
                let mut a = options(&c[3..]);
                a.insert("bedFile".into(), format!("{KEY}/small.bed"));
                a.entry("AlleleOrder".into()).or_insert("alt-first".into());
                a.entry("LOCO".into()).or_insert("TRUE".into());
                a.insert("GMMATmodelFile".into(), format!("{models}/{model}.rda"));
                a.insert("varianceRatioFile".into(), format!("{models}/{model}.varianceRatio.txt"));
                a.insert("nThreads".into(), threads.to_string());
                let out = format!("{dir}/{name}.txt");
                let _ = std::fs::remove_file(format!("{out}.index"));
                a.insert("SAIGEOutputFile".into(), out.clone());
                saige_fast::step2::run(a).unwrap();
                if bytes_of(&out) != want { bad.push(format!("{name} with {round}, {threads} thread(s)")); }
                if !same_index(&format!("{KEY}/s2/{name}.txt"), &out) { bad.push(format!("{name} with {round}, {threads} thread(s): the index file")); }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// Step 2 on the other genotype formats: the small fileset as PLINK 2, BGEN, VCF and SAV
/// files, hard calls and made-up dosages (tests/key/step12/fmt, made by
/// validation/step2/make_small_formats.sh and make_small_sav.sh), with SAIGE's models.
#[test]
fn step2_on_the_other_formats_gives_the_file_of_saige() {
    let dir = scratch("s2f");
    let mut bad = Vec::new();
    for c in cases("step2/cases_small_formats.txt") {
        let (name, model) = (&c[0], &c[1]);
        let want = bytes_of(&format!("{KEY}/s2f/{name}.txt"));
        let words: Vec<String> = c[2..].iter().map(|w| w.replace("$PG", &format!("{KEY}/fmt"))).collect();
        for threads in [1, 3] {
            let mut a = options(&words);
            a.entry("LOCO".into()).or_insert("TRUE".into());
            a.insert("GMMATmodelFile".into(), format!("{KEY}/s1/{model}.rda"));
            a.insert("varianceRatioFile".into(), format!("{KEY}/s1/{model}.varianceRatio.txt"));
            a.insert("nThreads".into(), threads.to_string());
            let out = format!("{dir}/{name}.txt");
            let _ = std::fs::remove_file(format!("{out}.index"));
            a.insert("SAIGEOutputFile".into(), out.clone());
            match saige_fast::step2::run(a) {
                Ok(()) => if bytes_of(&out) != want { bad.push(format!("{name}, {threads} thread(s)")); },
                Err(e) => bad.push(format!("{name}, {threads} thread(s): {e}")),
            }
            if !same_index(&format!("{KEY}/s2f/{name}.txt"), &out) { bad.push(format!("{name}, {threads} thread(s): the index file")); }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// Step 2 with a sparse relationship matrix and the fast test (validation/step2/cases_small_sparse.txt):
/// SAIGE's models of validation/step2/models_small_sparse.txt (fitted with the full matrix and
/// variance ratios for the sparse one, or with the sparse matrix and without variance ratios),
/// on the PLINK fileset and on the other formats, on one and on three threads.
#[test]
fn step2_with_a_sparse_matrix_gives_the_file_of_saige() {
    let dir = scratch("s2s");
    let g = format!("{KEY}/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx");
    let mut bad = Vec::new();
    for c in cases("step2/cases_small_sparse.txt") {
        let (name, model) = (&c[0], &c[1]);
        let no_ratios = c.iter().any(|w| w == "@NOVR");
        let words: Vec<String> = c[2..].iter().filter(|w| *w != "@NOVR").flat_map(|w| match w.as_str() {
            "@BIG" => vec![format!("--bedFile={KEY}/small.bed")],
            "@SPGRM" => vec![format!("--sparseGRMFile={g}"), format!("--sparseGRMSampleIDFile={g}.sampleIDs.txt")],
            _ => vec![w.replace("$PG", &format!("{KEY}/fmt"))],
        }).collect();
        // where SAIGE stops (<name>.exit), the result file it leaves, if any
        let stops = std::fs::read_to_string(format!("{KEY}/s2s/{name}.exit")).map(|t| t.trim() != "0").unwrap_or(false);
        let want = if std::path::Path::new(&format!("{KEY}/s2s/{name}.txt")).exists() { Some(bytes_of(&format!("{KEY}/s2s/{name}.txt"))) } else { None };
        for threads in [1, 3] {
            let mut a = options(&words);
            a.entry("AlleleOrder".into()).or_insert("alt-first".into());
            a.entry("LOCO".into()).or_insert("TRUE".into());
            // the model file of svb is, byte for byte, the one of sb_default: only the variance ratios differ
            let rda = if model == "svb" { "sb_default" } else { model.as_str() };
            a.insert("GMMATmodelFile".into(), format!("{KEY}/s1/{rda}.rda"));
            if !no_ratios { a.insert("varianceRatioFile".into(), format!("{KEY}/s1/{model}.varianceRatio.txt")); }
            a.insert("nThreads".into(), threads.to_string());
            let out = format!("{dir}/{name}.txt");
            let _ = std::fs::remove_file(&out);
            let _ = std::fs::remove_file(format!("{out}.index"));
            a.insert("SAIGEOutputFile".into(), out.clone());
            let r = saige_fast::step2::run(a);
            if r.is_err() != stops { bad.push(format!("{name}, {threads} thread(s): {r:?}, SAIGE {}", if stops { "stops" } else { "does not stop" })); }
            if std::fs::read(&out).ok() != want { bad.push(format!("{name}, {threads} thread(s): the result file")); }
            if !same_index(&format!("{KEY}/s2s/{name}.txt"), &out) { bad.push(format!("{name}, {threads} thread(s): the index file")); }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

#[test]
fn the_set_tests_give_the_files_of_saige() {
    // every file SAIGE left beside the result file (<name>.txt*), the same bytes, and no other
    let dir = scratch("s2g");
    let g = format!("{KEY}/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx");
    // on x86-64 the beta weights are the processor's (fast_boost::v190::native), as SAIGE's are, and
    // every byte is compared; elsewhere they are correctly rounded, and the values of the list differ
    let known = if cfg!(target_arch = "x86_64") { Vec::new() } else { known_differences("step2/known_differences_small_sets.tsv") };
    let mut bad = Vec::new();
    for c in cases("step2/cases_small_sets.txt") {
        let (name, model) = (&c[0], &c[1]);
        let prefix = format!("{name}.txt");
        let listed = |d: &str| -> Vec<String> {
            let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).filter(|f| f.starts_with(&prefix)).collect();
            v.sort();
            v
        };
        let want = listed(&format!("{KEY}/s2g"));
        assert!(!want.is_empty(), "{name}: no files of SAIGE in the key");
        let words: Vec<String> = c[2..].iter().flat_map(|w| match w.as_str() {
            "@BIG" => vec![format!("--bedFile={KEY}/small.bed")],
            "@SPGRM" => vec![format!("--sparseGRMFile={g}"), format!("--sparseGRMSampleIDFile={g}.sampleIDs.txt")],
            _ => vec![w.replace("$PG", &format!("{KEY}/fmt")).replace("$SETS", &format!("{KEY}/s2g/groups"))],
        }).collect();
        for threads in [1, 3] {
            for f in listed(&dir) { std::fs::remove_file(format!("{dir}/{f}")).unwrap(); }
            let mut a = options(&words);
            a.entry("AlleleOrder".into()).or_insert("alt-first".into());
            a.entry("LOCO".into()).or_insert("TRUE".into());
            // the model file of svb is, byte for byte, the one of sb_default: only the variance ratios differ
            let rda = if model == "svb" { "sb_default" } else { model.as_str() };
            a.insert("GMMATmodelFile".into(), format!("{KEY}/s1/{rda}.rda"));
            a.insert("varianceRatioFile".into(), format!("{KEY}/s1/{model}.varianceRatio.txt"));
            a.insert("nThreads".into(), threads.to_string());
            a.insert("SAIGEOutputFile".into(), format!("{dir}/{prefix}"));
            if let Err(e) = saige_fast::step2::run(a) { bad.push(format!("{name}, {threads} thread(s): {e}")); continue; }
            let got = listed(&dir);
            if got != want { bad.push(format!("{name}, {threads} thread(s): files {got:?}, SAIGE {want:?}")); continue; }
            for f in &want {
                let listed: Vec<&Vec<String>> = known.iter().filter(|k| &k[0] == f).collect();
                if let Err(e) = same_but_known(&bytes_of(&format!("{KEY}/s2g/{f}")), &bytes_of(&format!("{dir}/{f}")), &listed) {
                    bad.push(format!("{name}, {threads} thread(s): {f}: {e}"));
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// What a file of the state of a run says: each of the two files absent, empty or written.
fn left(prefix: &str) -> String {
    ["rda", "varianceRatio.txt"].iter().map(|f| {
        let p = format!("{prefix}.{f}");
        let s = match std::fs::metadata(&p) { Err(_) => "absent", Ok(m) if m.len() == 0 => "empty", Ok(_) => "written" };
        format!("{f}={s} ")
    }).collect()
}

/// Step 1 with damaged or missing files of the sparse matrix (validation/step1/cases_small_odd.txt),
/// the whole command: where SAIGE stops, the files it leaves behind (created empty before its
/// checks, the model written before the variance ratios), and the files it writes otherwise.
#[test]
fn step1_with_damaged_files_does_what_saige_does() {
    let dir = scratch("s1odd");
    let models = std::fs::read_to_string(format!("{KEY}/s1odd/models.tsv")).unwrap();
    let same: HashMap<&str, &str> = models.lines().filter_map(|l| l.split_once('\t')).collect();
    let mut bad = Vec::new();
    for c in cases("step1/cases_small_odd.txt") {
        let name = &c[0];
        let prefix = format!("{dir}/{name}");
        let mut a = options(&c[1..]);
        a.insert("plinkFile".into(), format!("{KEY}/small"));
        a.insert("phenoFile".into(), format!("{KEY}/pheno.txt"));
        a.insert("sampleIDColinphenoFile".into(), "IID".into());
        a.insert("outputPrefix".into(), prefix.clone());
        let r = saige_fast::step1::cli::run(a);
        let stops = std::fs::read_to_string(format!("{KEY}/s1odd/{name}.exit")).unwrap().trim() != "0";
        if r.is_err() != stops { bad.push(format!("{name}: {r:?}, SAIGE {}", if stops { "stops" } else { "does not stop" })); }
        let want = std::fs::read_to_string(format!("{KEY}/s1odd/{name}.files")).unwrap();
        if left(&prefix).trim() != want.trim() { bad.push(format!("{name}: left {}, SAIGE {}", left(&prefix), want.trim())); }
        if want.contains("rda=written") {
            let k = same.get(name.as_str()).map(|m| format!("{KEY}/s1/{m}.rda")).unwrap_or(format!("{KEY}/s1odd/{name}.rda"));
            let gz = |p: &str| std::fs::read(p).ok().and_then(|b| fast_rstats::serialize::gunzip(&b).ok());
            if gz(&format!("{prefix}.rda")) != gz(&k) || gz(&k).is_none() { bad.push(format!("{name}: the model")); }
        }
        if want.contains("varianceRatio.txt=written") && std::fs::read(format!("{prefix}.varianceRatio.txt")).ok() != std::fs::read(format!("{KEY}/s1odd/{name}.varianceRatio.txt")).ok() {
            bad.push(format!("{name}: the variance ratios"));
        }
    }
    // a variance ratio file that is there, without --IsOverwriteVarianceRatioFile=TRUE: SAIGE has
    // emptied the model file by then and leaves the ratio file as it was
    let prefix = format!("{dir}/vr_there");
    std::fs::write(format!("{prefix}.rda"), b"a model").unwrap();
    std::fs::write(format!("{prefix}.varianceRatio.txt"), b"old\n").unwrap();
    let mut a = options(&["--phenoCol=y_binary".into(), "--traitType=binary".into(), "--covarColList=x1,x2".into()]);
    a.insert("plinkFile".into(), format!("{KEY}/small"));
    a.insert("phenoFile".into(), format!("{KEY}/pheno.txt"));
    a.insert("outputPrefix".into(), prefix.clone());
    let r = saige_fast::step1::cli::run(a);
    if r.is_ok() || std::fs::read(format!("{prefix}.rda")).unwrap().len() != 0 || std::fs::read(format!("{prefix}.varianceRatio.txt")).unwrap() != b"old\n" {
        bad.push(format!("a ratio file that is there: {r:?}, {}", left(&prefix)));
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// The Firth fit by itself (validation/step2/make_firth_fits.R): SAIGE's `fast_logistf_fit()`
/// with unit weights on draws of 3 to 1,000 people (tests/key/step12/firth/fits), both
/// coefficients, every bit. That function does what step 2's `fast_logistf_fit_simple()` does,
/// and returns the coefficients where `inv_sympd` fails instead of stopping.
#[test]
fn the_firth_fit_gives_the_bits_of_saige() {
    let dir = format!("{KEY}/firth/fits");
    let mut names: Vec<String> = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).filter(|f| f.ends_with(".bin")).collect();
    names.sort();
    assert!(names.len() >= 10, "the draws of make_firth_fits.R: {names:?}");
    let mut bad = Vec::new();
    for f in &names {
        let b = bytes_of(&format!("{dir}/{f}"));
        let v: Vec<f64> = b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
        let n = v[0] as usize;
        assert_eq!(v.len(), 1 + 3 * n + 2, "{f}");
        let (g, y, off) = (&v[1..1 + n], &v[1 + n..1 + 2 * n], &v[1 + 2 * n..1 + 3 * n]);
        let r = saige_fast::step2::firth::fit_raw(g, y, off);
        let want = [v[1 + 3 * n], v[2 + 3 * n]];
        if r.beta[0].to_bits() != want[0].to_bits() || r.beta[1].to_bits() != want[1].to_bits() {
            bad.push(format!("{f}: {:?}, SAIGE {want:?}", r.beta));
        }
    }
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// Step 2 with the Firth estimate (validation/step2/cases_small_firth.txt): the fileset of
/// make_small_firth.py and the bundled one, the models of SAIGE and copies without offset, the
/// single-variant and the set tests, on one and on three threads. Every file SAIGE left beside
/// the result file, the same bytes, and the exit status where SAIGE stops.
#[test]
fn the_firth_estimate_gives_the_files_of_saige() {
    let dir = scratch("s2fi");
    let fi = format!("{KEY}/firth");
    let mut bad = Vec::new();
    for c in cases("step2/cases_small_firth.txt") {
        let (name, model) = (&c[0], &c[1]);
        let prefix = format!("{name}.txt");
        let listed = |d: &str| -> Vec<String> {
            let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).filter(|f| f.starts_with(&prefix)).collect();
            v.sort();
            v
        };
        let want = listed(&format!("{KEY}/s2fi"));
        let stops = std::fs::read_to_string(format!("{KEY}/s2fi/{name}.exit")).unwrap().trim() != "0";
        let words: Vec<String> = c[2..].iter().flat_map(|w| match w.as_str() {
            "@BIG" => vec![format!("--bedFile={KEY}/small.bed")],
            "@FIRTH" => ["bed", "bim", "fam"].iter().map(|e| format!("--{e}File={fi}/firth.{e}")).collect(),
            _ => vec![w.replace("$PG", &format!("{KEY}/fmt")).replace("$SETS", &format!("{KEY}/s2g/groups")).replace("$FI", &fi)],
        }).collect();
        let models = if std::path::Path::new(&format!("{fi}/{model}.rda")).exists() { fi.clone() } else { format!("{KEY}/s1") };
        for threads in [1, 3] {
            for f in listed(&dir) { std::fs::remove_file(format!("{dir}/{f}")).unwrap(); }
            let mut a = options(&words);
            a.entry("AlleleOrder".into()).or_insert("alt-first".into());
            a.entry("LOCO".into()).or_insert("TRUE".into());
            a.insert("GMMATmodelFile".into(), format!("{models}/{model}.rda"));
            a.insert("varianceRatioFile".into(), format!("{models}/{model}.varianceRatio.txt"));
            a.insert("nThreads".into(), threads.to_string());
            a.insert("SAIGEOutputFile".into(), format!("{dir}/{prefix}"));
            let r = saige_fast::step2::run(a);
            if r.is_err() != stops { bad.push(format!("{name}, {threads} thread(s): {r:?}, SAIGE {}", if stops { "stops" } else { "does not stop" })); }
            let got = listed(&dir);
            if got != want { bad.push(format!("{name}, {threads} thread(s): files {got:?}, SAIGE {want:?}")); continue; }
            for f in &want {
                if bytes_of(&format!("{KEY}/s2fi/{f}")) != bytes_of(&format!("{dir}/{f}")) { bad.push(format!("{name}, {threads} thread(s): {f}")); }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// Step 2 conditioned on markers (validation/step2/cases_small_cond.txt; SAIGE's files in
/// tests/key/step12/s2c), on one and on three threads, in both modes. The rows whose conditional
/// saddlepoint approximation SAIGE computes from values it never set are listed in
/// validation/step2/corrected_rows_small_cond.tsv (found from SAIGE's files by
/// validation/step2/corrected_rows.py). The default mode corrects exactly these rows: every other
/// line, the `.index` and the exit status are SAIGE's. `--exact` stops at the first of them and
/// leaves SAIGE's lines of the chunks finished before; where a case has none, it is the default.
#[test]
fn conditioning_gives_the_files_of_saige_except_the_corrected_rows() {
    let dir = scratch("s2c");
    let g = format!("{KEY}/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx");
    let listed = std::fs::read_to_string(format!("{}/validation/step2/corrected_rows_small_cond.tsv", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let mut corrected: HashMap<String, Vec<(usize, String)>> = HashMap::new();
    for l in listed.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        corrected.entry(f[0].to_string()).or_default().push((f[1].parse().unwrap(), f[2].to_string()));
    }
    let mut bad = Vec::new();
    let mut n_corrected = 0;
    for c in cases("step2/cases_small_cond.txt") {
        let (name, model) = (&c[0], &c[1]);
        let no_ratios = c.iter().any(|w| w == "@NOVR");
        let words: Vec<String> = c[2..].iter().filter(|w| *w != "@NOVR").flat_map(|w| match w.as_str() {
            "@BIG" => vec![format!("--bedFile={KEY}/small.bed")],
            "@SPGRM" => vec![format!("--sparseGRMFile={g}"), format!("--sparseGRMSampleIDFile={g}.sampleIDs.txt")],
            _ => vec![w.replace("$PG", &format!("{KEY}/fmt"))],
        }).collect();
        let key = format!("{KEY}/s2c/{name}.txt");
        let stops = std::fs::read_to_string(format!("{KEY}/s2c/{name}.exit")).unwrap().trim() != "0";
        let want = std::fs::read(&key).ok();
        let rows = corrected.get(name.as_str()).cloned().unwrap_or_default();
        n_corrected += rows.len();
        let ids: Vec<String> = rows.iter().map(|(_, id)| id.clone()).collect();
        for exact in [false, true] {
            for threads in [1, 3] {
                let mut a = options(&words);
                a.entry("AlleleOrder".into()).or_insert("alt-first".into());
                a.entry("LOCO".into()).or_insert("TRUE".into());
                // the model file of svb is, byte for byte, the one of sb_default: only the variance ratios differ
                let rda = if model == "svb" { "sb_default" } else { model.as_str() };
                a.insert("GMMATmodelFile".into(), format!("{KEY}/s1/{rda}.rda"));
                if !no_ratios { a.insert("varianceRatioFile".into(), format!("{KEY}/s1/{model}.varianceRatio.txt")); }
                a.insert("nThreads".into(), threads.to_string());
                if exact { a.insert("exact".into(), "TRUE".into()); }
                let out = format!("{dir}/{name}.txt");
                let _ = std::fs::remove_file(&out);
                let _ = std::fs::remove_file(format!("{out}.index"));
                a.insert("SAIGEOutputFile".into(), out.clone());
                let (r, got_ids) = saige_fast::step2::run_corrected(a);
                let what = format!("{name}, {threads} thread(s){}", if exact { ", --exact" } else { "" });
                let got = std::fs::read(&out).ok();
                if exact && !rows.is_empty() {
                    // a stop at the first corrected row, with SAIGE's lines before it (whole chunks)
                    let (line, id) = &rows[0];
                    let stopped = matches!(&r, Err(e) if e.starts_with(&format!("marker {id}: ")));
                    let (got, want) = (got.unwrap_or_default(), want.clone().unwrap_or_default());
                    let lines = got.iter().filter(|&&b| b == b'\n').count();
                    if !stopped || !got_ids.is_empty() || !want.starts_with(&got) || lines >= *line || got.is_empty() {
                        bad.push(format!("{what}: not the stop at {id} ({r:?}, {lines} lines)"));
                    }
                    continue;
                }
                if r.is_err() != stops { bad.push(format!("{what}: {r:?}, SAIGE {}", if stops { "stops" } else { "does not stop" })); }
                if got_ids != ids { bad.push(format!("{what}: corrected {got_ids:?}, listed {ids:?}")); }
                // every line SAIGE's, except the corrected rows
                let differ = match (&got, &want) {
                    (Some(a), Some(b)) => {
                        let (la, lb): (Vec<&[u8]>, Vec<&[u8]>) = (a.split(|&c| c == b'\n').collect(), b.split(|&c| c == b'\n').collect());
                        la.len() != lb.len() || la.iter().zip(&lb).enumerate().any(|(k, (x, y))| x != y && !rows.iter().any(|(l, _)| *l == k + 1))
                    }
                    (a, b) => a != b,
                };
                if differ { bad.push(format!("{what}: the result file outside the corrected rows")); }
                if !same_index(&key, &out) { bad.push(format!("{what}: the index file")); }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(n_corrected > 0, "no corrected rows listed");
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// The set tests conditioned on markers (validation/step2/cases_small_sets_cond.txt; SAIGE's files
/// in tests/key/step12/s2gc), on one and on three threads, in both modes. The tests the default
/// mode corrects (validation/step2/corrected_rows_small_sets_cond.tsv, made by
/// validation/step2/corrected_rows_sets.py: case, line, test, file) are exactly the ones it
/// announces, and every other line of every file SAIGE left is SAIGE's. `--exact` gives SAIGE's
/// values for the SKAT-O tests and stops at the first other corrected test, a marker or a BURDEN
/// test, with files that are the start of SAIGE's; without such a test it gives SAIGE's files.
#[test]
fn conditioning_in_the_set_tests_gives_the_files_of_saige_except_the_corrected_tests() {
    let dir = scratch("s2gc");
    let g = format!("{KEY}/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx");
    let tsv = std::fs::read_to_string(format!("{}/validation/step2/corrected_rows_small_sets_cond.tsv", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let mut corrected: HashMap<String, Vec<(usize, String, String)>> = HashMap::new();
    for l in tsv.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        corrected.entry(f[0].to_string()).or_default().push((f[1].parse().unwrap(), f[2].to_string(), f[3].to_string()));
    }
    let mut bad = Vec::new();
    let mut n_corrected = 0;
    for c in cases("step2/cases_small_sets_cond.txt") {
        let (name, model) = (&c[0], &c[1]);
        let prefix = format!("{name}.txt");
        let listed = |d: &str| -> Vec<String> {
            let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).filter(|f| f.starts_with(&prefix)).collect();
            v.sort();
            v
        };
        let want = listed(&format!("{KEY}/s2gc"));
        assert!(!want.is_empty(), "{name}: no files of SAIGE in the key");
        let words: Vec<String> = c[2..].iter().flat_map(|w| match w.as_str() {
            "@BIG" => vec![format!("--bedFile={KEY}/small.bed")],
            "@SPGRM" => vec![format!("--sparseGRMFile={g}"), format!("--sparseGRMSampleIDFile={g}.sampleIDs.txt")],
            _ => vec![w.replace("$PG", &format!("{KEY}/fmt")).replace("$SETS", &format!("{KEY}/s2g/groups"))],
        }).collect();
        let rows = corrected.get(name.as_str()).cloned().unwrap_or_default();
        let ids: Vec<String> = rows.iter().filter(|r| r.1 != "-").map(|r| r.1.clone()).collect();
        n_corrected += ids.len();
        // txt is the result file, singleAssoc the single-variant file
        let file_of = |k: &str| if k == "txt" { prefix.clone() } else { format!("{prefix}.{k}.txt") };
        let first_stop = rows.iter().find(|r| r.1 != "-" && !r.1.starts_with("skato"));
        for exact in [false, true] {
            for threads in [1, 3] {
                for f in listed(&dir) { std::fs::remove_file(format!("{dir}/{f}")).unwrap(); }
                let mut a = options(&words);
                a.entry("AlleleOrder".into()).or_insert("alt-first".into());
                a.entry("LOCO".into()).or_insert("TRUE".into());
                // the model file of svb is, byte for byte, the one of sb_default: only the variance ratios differ
                let rda = if model == "svb" { "sb_default" } else { model.as_str() };
                a.insert("GMMATmodelFile".into(), format!("{KEY}/s1/{rda}.rda"));
                a.insert("varianceRatioFile".into(), format!("{KEY}/s1/{model}.varianceRatio.txt"));
                a.insert("nThreads".into(), threads.to_string());
                a.insert("SAIGEOutputFile".into(), format!("{dir}/{prefix}"));
                if exact { a.insert("exact".into(), "TRUE".into()); }
                let (r, got_ids) = saige_fast::step2::run_corrected(a);
                let what = format!("{name}, {threads} thread(s){}", if exact { ", --exact" } else { "" });
                let got = listed(&dir);
                if exact && !got_ids.is_empty() { bad.push(format!("{what}: corrected {got_ids:?}")); }
                if let (true, Some((_, id, _))) = (exact, first_stop) {
                    // a stop at the first corrected marker or BURDEN test, with the start of SAIGE's files
                    let at = match id.strip_prefix("burden ") { Some(w) => format!("the BURDEN test of {w}: "), None => format!("marker {id}: ") };
                    if !matches!(&r, Err(e) if e.starts_with(&at)) { bad.push(format!("{what}: not the stop at {id} ({r:?})")); }
                    for f in &got {
                        let (b, w) = (bytes_of(&format!("{dir}/{f}")), std::fs::read(format!("{KEY}/s2gc/{f}")).unwrap_or_default());
                        if !w.starts_with(&b) { bad.push(format!("{what}: {f} is not the start of SAIGE's")); }
                    }
                    continue;
                }
                if let Err(e) = &r { bad.push(format!("{what}: {e}")); continue; }
                if !exact && got_ids != ids { bad.push(format!("{what}: corrected {got_ids:?}, listed {ids:?}")); }
                if got != want { bad.push(format!("{what}: files {got:?}, SAIGE {want:?}")); continue; }
                for f in &want {
                    // every line SAIGE's, except (in the default mode) the listed lines of this file
                    let lines: Vec<usize> = if exact { Vec::new() } else { rows.iter().filter(|r| file_of(&r.2) == *f).map(|r| r.0).collect() };
                    let (w, b) = (bytes_of(&format!("{KEY}/s2gc/{f}")), bytes_of(&format!("{dir}/{f}")));
                    let (lw, lb): (Vec<&[u8]>, Vec<&[u8]>) = (w.split(|&c| c == b'\n').collect(), b.split(|&c| c == b'\n').collect());
                    if lw.len() != lb.len() { bad.push(format!("{what}: {f}: {} lines, SAIGE {}", lb.len(), lw.len())); continue; }
                    if let Some(k) = (0..lw.len()).find(|&k| lw[k] != lb[k] && !lines.contains(&(k + 1))) { bad.push(format!("{what}: {f}, line {}", k + 1)); }
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(n_corrected > 0, "no corrected tests listed");
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}

/// The exact test of 13 to 20 carriers (validation/step2/cases_small_er.txt; docs/SAIGE_NOTES.md,
/// section 9). SAIGE 1.5.3 counts the configurations with factorials in `int`, which overflow
/// from 13 carriers on, and stops or crashes. The default mode gives the files of SAIGE 1.5.3
/// with only that count corrected (validation/step2/saige_er_count.diff), names every such test
/// in a `Note:` line and counts them; `--exact` leaves SAIGE 1.5.3's own files (the chunks it
/// finished) and stops at the marker it stops at. On one and three threads, and on the plain path.
#[test]
fn the_exact_test_of_more_than_12_carriers_gives_the_files_of_saige_with_the_count_corrected() {
    use std::process::Command;
    let dir = scratch("er");
    let mut bad = Vec::new();
    for c in cases("step2/cases_small_er.txt") {
        let (name, model, stop) = (&c[0], &c[1], &c[2]);
        let words: Vec<String> = c[3..].iter().map(|w| w.replace("$ER", &format!("{KEY}/er")).replace("$K", KEY)).collect();
        for exact in [false, true] {
            let key = format!("{KEY}/er/{name}{}.txt", if exact { "_exact" } else { "" });
            let want = bytes_of(&key);
            // the markers SAIGE's fixed count gives a p-value for, of more than 12 carriers
            let expected_notes: Vec<String> = if exact { vec![] } else {
                match name.as_str() {
                    "ds" => vec![("er13", 13), ("er16mix", 16), ("er19", 19)],
                    "pl" => vec![("rs9_12", 16), ("rs15_120", 13), ("rs17_87", 13)],
                    _ => panic!("no notes listed for {name}"),
                }.into_iter().map(|(m, k)| format!("Note: marker {m}: the exact test of {k} carriers")).collect()
            };
            for (threads, plain) in [(1, false), (3, false), (1, true)] {
                let out = format!("{dir}/{name}.txt");
                let _ = std::fs::remove_file(&out);
                let _ = std::fs::remove_file(format!("{out}.index"));
                let run = Command::new(env!("CARGO_BIN_EXE_saige_fast")).arg("SPAtests").args(&words)
                    .arg(format!("--GMMATmodelFile={KEY}/s1/{model}.rda"))
                    .arg(format!("--varianceRatioFile={KEY}/s1/{model}.varianceRatio.txt"))
                    .arg(format!("--nThreads={threads}")).arg(format!("--SAIGEOutputFile={out}"))
                    .args(exact.then_some("--exact=TRUE"))
                    .envs(plain.then_some(("SAIGE_FAST_PLAIN", "1"))).output().unwrap();
                let err = String::from_utf8_lossy(&run.stderr);
                let what = format!("{name}, {threads} thread(s){}{}", if plain { ", plain" } else { "" }, if exact { ", --exact" } else { "" });
                if std::fs::read(&out).ok().as_deref() != Some(&want[..]) { bad.push(format!("{what}: the result file")); }
                if !same_index(&key, &out) { bad.push(format!("{what}: the index file")); }
                let notes: Vec<String> = err.lines().filter(|l| l.starts_with("Note: marker ")).map(|l| l.split(" carriers").next().unwrap().to_string() + " carriers").collect();
                if notes != expected_notes { bad.push(format!("{what}: notes {notes:?}")); }
                if exact {
                    if run.status.code() != Some(1) || !err.contains(&format!("Error: marker {stop}: the exact test of this variant has more than 12 carriers")) {
                        bad.push(format!("{what}: not the stop at {stop}: {err}"));
                    }
                } else if !run.status.success() || !err.contains(&format!("Note: {} exact tests of more than 12 carriers computed", expected_notes.len())) {
                    bad.push(format!("{what}: {err}"));
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(bad.is_empty(), "different from SAIGE 1.5.3: {bad:?}");
}
