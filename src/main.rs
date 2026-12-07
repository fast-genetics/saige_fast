// SPDX-License-Identifier: GPL-3.0-or-later
use saige_fast::geno::Fileset;
use saige_fast::mtx;
use saige_fast::sparse::{self, Opts};

const HELP: &str = "saige_fast: the sparse genetic relationship matrix of SAIGE 1.5.1 (createSparseGRM.R), with SAIGE's numbers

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
  saige_fast --version

Options may be written --name=value or --name value.";

fn options(argv: &[String]) -> Result<std::collections::HashMap<String, String>, String> {
    let mut m = std::collections::HashMap::new();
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
    o.seed = num(take("seed"), "seed", 1.0)? as i32;
    o.exact = take("exact").is_some();
    let _ = take("memoryChunk");
    if let Some(k) = a.keys().next() { return Err(format!("unknown option: --{k}")); }
    let mut fs = Fileset::open(&bed, &bim, &fam)?;
    let grm = sparse::create(&mut fs, &o)?;
    let stem = format!("{out}_relatednessCutoff_{}_{}_randomMarkersUsed.sparseGRM.mtx", fast_rstats::text::as_character(o.cutoff), o.num_random);
    let ids = format!("{stem}.sampleIDs.txt");
    std::fs::write(&ids, fs.ids.iter().map(|s| format!("{s}\n")).collect::<String>()).map_err(|e| format!("cannot write {ids}: {e}"))?;
    let f = std::fs::File::create(&stem).map_err(|e| format!("cannot write {stem}: {e}"))?;
    mtx::write_symmetric(std::io::BufWriter::with_capacity(1 << 20, f), grm.n, &grm.columns()).map_err(|e| format!("cannot write {stem}: {e}"))?;
    eprintln!("saige_fast {}: {} samples, {} markers ({} pass the filters, {} of them can be drawn); {} candidate pairs, {} related pairs kept; {} thread{}",
        env!("CARGO_PKG_VERSION"), grm.n, grm.markers_total, grm.markers_pass, grm.markers_for_draw, grm.candidates, grm.pairs.len(), o.threads, if o.threads == 1 { "" } else { "s" });
    if let Some((i, j, v)) = grm.restored_pair {
        eprintln!("Note: SAIGE 1.5.1 never compares samples {} and {} (the pair its loop over all pairs leaves out); they are related ({}) and are in the matrix here (--exact leaves them out as SAIGE does)", i + 1, j + 1, v);
    }
    eprintln!("Wrote {stem} and {ids}");
    Ok(())
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.is_empty() || argv.iter().any(|a| a == "-h" || a == "--help") { println!("{HELP}"); return; }
    if argv[0] == "--version" || argv[0] == "-V" { println!("saige_fast {}", env!("CARGO_PKG_VERSION")); return; }
    let r = match argv[0].as_str() { "createSparseGRM" => create(&argv[1..]), c => Err(format!("unknown command: {c} (see saige_fast --help)")) };
    if let Err(e) = r { eprintln!("Error: {e}"); std::process::exit(1); }
}
