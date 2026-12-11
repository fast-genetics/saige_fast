// SPDX-License-Identifier: GPL-3.0-or-later
use saige_fast::export::Sparse;
use saige_fast::geno::Fileset;
use fast_rstats::matrixmarket as mtx;
use saige_fast::sparse::{self, Opts, Seed};
use std::collections::HashMap;

const HELP: &str = "saige_fast: three steps of SAIGE with SAIGE's files: the sparse relationship matrix (createSparseGRM.R, SAIGE 1.5.1),\nthe null model (step1_fitNULLGLMM.R) and the single-variant tests (step2_SPAtests.R, both SAIGE 1.5.3)

  saige_fast createSparseGRM --plinkFile=<prefix> --outputPrefix=<prefix> [options]
      --plinkFile=<prefix>                 the PLINK fileset <prefix>; or --bedFile, --bimFile, --famFile
      --outputPrefix=<prefix>              writes <prefix>_relatednessCutoff_<c>_<k>_randomMarkersUsed.sparseGRM.mtx
                                           and the same name with .sampleIDs.txt
      --nThreads=<n>                       threads (default: all)
      --numRandomMarkerforSparseKin=<k>    markers drawn to find the related pairs (2000)
      --relatednessCutoff=<c>              pairs below it are left out (0.125)
      --minMAFforGRM=<f>                   (0.01)
      --maxMissingRateforGRM=<f>           (0.15)
      --isDiagofKinSetAsOne=TRUE|FALSE     (FALSE)
      --memoryChunk=<GB>                   accepted and not used
      --seed=<n>                           R's seed before the markers are drawn (1, as createSparseGRM.R sets it)
      --exact                              SAIGE 1.5.1 exactly, with its one pair that is never compared
      --export=gcta,grab                   also write the matrix for other programs (see exportSparseGRM)

  saige_fast exportSparseGRM --sparseGRMFile=<.mtx> --sparseGRMSampleIDFile=<.txt> --format=<f> --outputPrefix=<prefix>
      Writes a sparse matrix of SAIGE (from SAIGE or from saige_fast) for another program:
      --format=gcta     <prefix>.grm.sp and <prefix>.grm.id, for GCTA fastGWA (--grm-sparse <prefix>)
      --format=grab     <prefix>.SparseGRM.txt, for GRAB (SparseGRMFile)
      --famFile=<file>  the family IDs for --format=gcta (without it the sample ID is used twice)
      For R (STAAR, GMMAT, GENESIS): read_sparse_grm() of r/saige_fast.R.

  saige_fast selftest      bundled cases against the stored results of SAIGE
  saige_fast --version

Options may be written --name=value or --name value.";

fn options(argv: &[String]) -> Result<HashMap<String, String>, String> {
    let mut m = HashMap::new();
    let mut i = 0;
    while i < argv.len() {
        let a = &argv[i];
        let Some(body) = a.strip_prefix("--") else { return Err(format!("unknown argument: {a}")) };
        if let Some((k, v)) = body.split_once('=') { m.insert(k.to_string(), v.to_string()); }
        else if body == "exact" { m.insert(body.to_string(), "TRUE".to_string()); }
        else { i += 1; let v = argv.get(i).ok_or(format!("--{body} needs a value"))?; m.insert(body.to_string(), v.clone()); }
        i += 1;
    }
    Ok(m)
}

fn logical(v: &str, name: &str) -> Result<bool, String> {
    match v { "TRUE" | "T" | "true" | "True" => Ok(true), "FALSE" | "F" | "false" | "False" => Ok(false), _ => Err(format!("--{name}={v}: TRUE or FALSE is needed")) }
}

/// The name SAIGE gives the matrix after the output prefix.
fn file_tail(o: &Opts) -> String {
    format!("_relatednessCutoff_{}_{}_randomMarkersUsed.sparseGRM.mtx", fast_rstats::text::as_character(o.cutoff), o.num_random)
}

fn mtx_bytes(grm: &sparse::Grm) -> Vec<u8> {
    let mut out = Vec::new();
    mtx::write_symmetric(&mut out, grm.n, &grm.columns()).expect("writing to memory");
    out
}

fn create(argv: &[String]) -> Result<(), String> {
    let mut a = options(argv)?;
    let mut take = |k: &str| a.remove(k);
    let (bed, bim, fam) = match take("plinkFile") {
        Some(p) if !p.is_empty() => (format!("{p}.bed"), format!("{p}.bim"), format!("{p}.fam")),
        _ => (take("bedFile").ok_or("--plinkFile or --bedFile, --bimFile and --famFile are required")?, take("bimFile").ok_or("--bimFile is required")?, take("famFile").ok_or("--famFile is required")?),
    };
    let out = take("outputPrefix").unwrap_or_else(|| "~/".to_string());
    let mut o = Opts { threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), ..Opts::default() };
    let num = |v: Option<String>, name: &str, d: f64| -> Result<f64, String> { match v { Some(s) => s.parse::<f64>().map_err(|_| format!("--{name}={s}: a number is needed")), None => Ok(d) } };
    o.threads = num(take("nThreads"), "nThreads", o.threads as f64)?.max(1.0) as usize;
    let k_text = take("numRandomMarkerforSparseKin").unwrap_or_else(|| "2000".into());
    o.num_random = k_text.parse::<usize>().map_err(|_| format!("--numRandomMarkerforSparseKin={k_text}: a whole number is needed"))?;
    o.cutoff = num(take("relatednessCutoff"), "relatednessCutoff", 0.125)?;
    o.min_maf = num(take("minMAFforGRM"), "minMAFforGRM", 0.01)?;
    o.max_missing = num(take("maxMissingRateforGRM"), "maxMissingRateforGRM", 0.15)?;
    if let Some(v) = take("isDiagofKinSetAsOne") { o.diag_one = logical(&v, "isDiagofKinSetAsOne")?; }
    o.seed = Seed::Set(num(take("seed"), "seed", 1.0)? as i32);
    // `.Random.seed` of an R session, one number per line: what r/saige_fast.R passes
    if let Some(f) = take("randomSeedFile") {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("cannot read {f}: {e}"))?;
        let v: Vec<i32> = text.split_whitespace().map(|t| t.parse::<i32>().map_err(|_| format!("{f}: not a whole number: {t}"))).collect::<Result<_, _>>()?;
        o.seed = Seed::State(v);
    }
    o.exact = take("exact").is_some();
    o.plain = std::env::var_os("SAIGE_FAST_PLAIN").is_some();
    o.verbose = true;
    let exports: Vec<String> = take("export").map(|v| v.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()).unwrap_or_default();
    for f in &exports { if !matches!(f.as_str(), "gcta" | "fastgwa" | "fastGWA" | "grab" | "GRAB") { return Err(format!("--export: unknown format '{f}': gcta or grab")); } }
    let info = take("info");
    // the name after the prefix as R pastes it (r/saige_fast.R passes it)
    let tail = take("fileTail");
    let _ = take("memoryChunk");
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    let mut fs = Fileset::open(&bed, &bim, &fam)?;
    // the sample IDs first, as SAIGE writes them before it looks at the markers
    let stem = format!("{out}{}", tail.unwrap_or_else(|| file_tail(&o)));
    let ids = format!("{stem}.sampleIDs.txt");
    std::fs::write(&ids, fs.ids.iter().map(|s| format!("{s}\n")).collect::<String>()).map_err(|e| format!("cannot write {ids}: {e}"))?;
    let grm = sparse::create(&mut fs, &o)?;
    let f = std::fs::File::create(&stem).map_err(|e| format!("cannot write {stem}: {e}"))?;
    mtx::write_symmetric(std::io::BufWriter::with_capacity(1 << 20, f), grm.n, &grm.columns()).map_err(|e| format!("cannot write {stem}: {e}"))?;
    eprintln!("saige_fast {}: {} samples, {} markers ({} pass the filters, {} of them can be drawn); {} candidate pairs, {} related pairs kept; {} thread{}",
        env!("CARGO_PKG_VERSION"), grm.n, grm.markers_total, grm.markers_pass, grm.markers_for_draw, grm.candidates, grm.pairs.len(), o.threads, if o.threads == 1 { "" } else { "s" });
    if let Some((i, j, v)) = grm.restored_pair {
        eprintln!("Note: SAIGE 1.5.1 never compares samples {} and {} (the pair its loop over all pairs leaves out); they are related ({}) and are in the matrix here (--exact leaves them out as SAIGE does)", i + 1, j + 1, v);
    }
    eprintln!("Wrote {stem} and {ids}");
    if !exports.is_empty() {
        let sp = Sparse::from_grm(&grm, &fs.ids, &fs.fam);
        let base = stem.strip_suffix(".mtx").unwrap_or(&stem);
        for f in &exports { eprintln!("Wrote {}", sp.write(f, base)?.join(" and ")); }
    }
    if let Some(p) = info {
        let text = format!("samples\t{}\nmarkers\t{}\nmarkers_pass\t{}\nmarkers_for_draw\t{}\ndraw_n\t{}\ncandidates\t{}\npairs\t{}\nmatrix\t{}\nsample_ids\t{}\n",
            grm.n, grm.markers_total, grm.markers_pass, grm.markers_for_draw, grm.draw_n, grm.candidates, grm.pairs.len(), stem, ids);
        std::fs::write(&p, text).map_err(|e| format!("cannot write {p}: {e}"))?;
    }
    Ok(())
}

fn export(argv: &[String]) -> Result<(), String> {
    let mut a = options(argv)?;
    let mut take = |k: &str| a.remove(k);
    let m = take("sparseGRMFile").ok_or("--sparseGRMFile is required")?;
    let ids = take("sparseGRMSampleIDFile").unwrap_or_else(|| format!("{m}.sampleIDs.txt"));
    let format = take("format").ok_or("--format is required: gcta or grab")?;
    let out = take("outputPrefix").unwrap_or_else(|| m.strip_suffix(".mtx").unwrap_or(&m).to_string());
    let fam = take("famFile");
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    let mut sp = Sparse::read_mtx(&m, &ids)?;
    if let Some(f) = fam { sp.family_ids_from(&f)?; }
    eprintln!("Wrote {}", sp.write(&format, &out)?.join(" and "));
    Ok(())
}

/// A bundled fileset of 101 people through both paths of the program, against what SAIGE
/// 1.5.1 wrote for it (tests/key), and one case of step 2 against SAIGE 1.5.3.
fn selftest() -> Result<(), String> {
    const BED: &[u8] = include_bytes!("../tests/key/sets/n101.bed");
    const BIM: &[u8] = include_bytes!("../tests/key/sets/n101.bim");
    const FAM: &[u8] = include_bytes!("../tests/key/sets/n101.fam");
    const DEFAULT: &[u8] = include_bytes!("../tests/key/cases/n101_default/expected.mtx");
    const ALL: &[u8] = include_bytes!("../tests/key/cases/n101_allpairs/expected.mtx");
    let dir = std::env::temp_dir().join(format!("saige_fast_selftest_{}", std::process::id()));
    std::fs::create_dir_all(&dir).map_err(|e| format!("cannot write to {}: {e}", dir.display()))?;
    let p = |e: &str| dir.join(format!("n101.{e}")).to_string_lossy().to_string();
    for (e, b) in [("bed", BED), ("bim", BIM), ("fam", FAM)] { std::fs::write(p(e), b).map_err(|e| e.to_string())?; }
    let mut bad = 0;
    for (name, cutoff, want) in [("the defaults", 0.125, DEFAULT), ("every pair", -10.0, ALL)] {
        for (path, plain) in [("vector instructions", false), ("plain", true)] {
            let mut fs = Fileset::open(&p("bed"), &p("bim"), &p("fam"))?;
            let o = Opts { num_random: 1000, cutoff, threads: 3, exact: true, plain, ..Opts::default() };
            let got = mtx_bytes(&sparse::create(&mut fs, &o)?);
            let ok = got == want;
            if !ok { bad += 1; }
            println!("selftest: {name}, {path}: {}", if ok { "the bytes of SAIGE 1.5.1" } else { "DIFFERENT from SAIGE 1.5.1" });
        }
    }
    let ok = match selftest_step2(&dir) {
        Ok(same) => same,
        Err(e) => { eprintln!("selftest: step 2 stopped: {e}"); false }
    };
    if !ok { bad += 1; }
    println!("selftest: step 2 on a PLINK 2 fileset with dosages, 3 threads: {}", if ok { "the bytes of SAIGE 1.5.3" } else { "DIFFERENT from SAIGE 1.5.3" });
    let _ = std::fs::remove_dir_all(&dir);
    if bad > 0 { return Err(format!("selftest failed: {bad} of 5 results differ from the stored results of SAIGE")); }
    println!("selftest passed");
    Ok(())
}

/// Step 2 on one of the other genotype formats: the bundled fileset of 240 simulated people
/// as a PLINK 2 fileset with made-up dosages, with a model of SAIGE 1.5.3, against the result
/// file SAIGE wrote for it (the case sf_pgen_noloco of validation/step2/cases_small_formats.txt).
fn selftest_step2(dir: &std::path::Path) -> Result<bool, String> {
    const PGEN: &[u8] = include_bytes!("../tests/key/step12/fmt/d.pgen");
    const PVAR: &[u8] = include_bytes!("../tests/key/step12/fmt/d.pvar");
    const PSAM: &[u8] = include_bytes!("../tests/key/step12/fmt/d.psam");
    const MODEL: &[u8] = include_bytes!("../tests/key/step12/s1/sb_noloco_nocov.rda");
    const RATIO: &[u8] = include_bytes!("../tests/key/step12/s1/sb_noloco_nocov.varianceRatio.txt");
    const WANT: &[u8] = include_bytes!("../tests/key/step12/s2f/sf_pgen_noloco.txt");
    let p = |f: &str| dir.join(f).to_string_lossy().to_string();
    for (f, b) in [("d.pgen", PGEN), ("d.pvar", PVAR), ("d.psam", PSAM), ("model.rda", MODEL), ("model.varianceRatio.txt", RATIO)] {
        std::fs::write(p(f), b).map_err(|e| e.to_string())?;
    }
    let a: HashMap<String, String> = [
        ("pgenPrefix", p("d")), ("AlleleOrder", "ref-first".to_string()), ("LOCO", "FALSE".to_string()),
        ("minMAF", "0".to_string()), ("minMAC", "0.5".to_string()), ("nThreads", "3".to_string()),
        ("GMMATmodelFile", p("model.rda")), ("varianceRatioFile", p("model.varianceRatio.txt")), ("SAIGEOutputFile", p("out.txt")),
    ].into_iter().map(|(k, v)| (k.to_string(), v)).collect();
    saige_fast::step2::run(a)?;
    Ok(std::fs::read(p("out.txt")).map_err(|e| e.to_string())? == WANT)
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.is_empty() || argv.iter().any(|a| a == "-h" || a == "--help") { println!("{HELP}\n\n{}\n\n{}", saige_fast::step1::cli::HELP, saige_fast::step2::HELP); return; }
    if argv[0] == "--version" || argv[0] == "-V" { println!("saige_fast {}", env!("CARGO_PKG_VERSION")); return; }
    let r = match argv[0].as_str() {
        "createSparseGRM" => create(&argv[1..]),
        "exportSparseGRM" => export(&argv[1..]),
        "fitNULLGLMM" | "step1" => options(&argv[1..]).and_then(saige_fast::step1::cli::run),
        "SPAtests" | "step2" => options(&argv[1..]).and_then(saige_fast::step2::run),
        "selftest" => selftest(),
        c => Err(format!("unknown command: {c} (see saige_fast --help)")),
    };
    if let Err(e) = r { eprintln!("Error: {e}"); std::process::exit(1); }
}
