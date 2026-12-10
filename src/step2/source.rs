// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 2 on genotype files that hold dosages (PGEN, BGEN, VCF, SAV): a reader hands over one
//! marker after the other, as SAIGE's `Unified_getOneMarker` does, and the tests are those of
//! the PLINK path (`Ctx::marker_dosage`).
use super::{header, Ctx, Line, Model, Opts, Ratios, Variant, Work};
use std::io::Write;

/// A genotype file opened as SAIGE's `setGenoInput()` opens it.
pub trait Source: Send {
    /// What `SAIGE.Marker()` does before its first chunk, after the result file has its
    /// header: an error here leaves a result file with the header only, as in SAIGE.
    fn begin(&mut self) -> Result<(), String> { Ok(()) }
    /// The next markers in SAIGE's order, at most `max`; none at the end. Markers that SAIGE
    /// reads and then drops by a filter are handed over too (the filters are applied later).
    fn next(&mut self, max: usize) -> Result<Vec<Variant>, String>;
    /// The same markers as work still to do: a reader whose markers cost time to decode hands
    /// over the bytes it took from the file, and the threads of the tests decode them.
    fn next_jobs(&mut self, max: usize) -> Result<Vec<Job>, String> {
        Ok(self.next(max)?.into_iter().map(|v| Box::new(move || Ok(v)) as Job).collect())
    }
}

/// A marker still to be decoded.
pub type Job = Box<dyn FnOnce() -> Result<Variant, String> + Send>;

/// `setGenoInput()` for the formats other than PLINK: which reader, with SAIGE's checks.
pub fn open(o: &Opts, m: &Model) -> Result<Box<dyn Source>, String> {
    if !o.pgen.is_empty() { return super::pgen::open(o, &m.sample_ids); }
    if !o.bgen.is_empty() { return super::bgen::open(o, &m.sample_ids); }
    if !o.vcf.is_empty() || !o.sav.is_empty() { return super::vcf::open(o, &m.sample_ids); }
    Err("a genotype file is required: --bedFile, --bgenFile, --vcfFile or --savFile".to_string())
}

/// The tests over a source of dosages, written as SAIGE writes its result file.
pub fn run(o: &Opts, m: &Model, ratios: &Ratios, cate_max: Vec<f64>, t0: std::time::Instant) -> Result<(), String> {
    let mut src = open(o, m)?;
    let none: [usize; 0] = [];
    let group: Vec<u8> = Vec::new();
    let ctx = Ctx { m, o, ratios, cate_max, pos_in_fam: &none, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25) };
    let file = std::fs::File::create(&o.out).map_err(|_| format!("Output file {} can't be opened\n", o.out))?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    out.write_all(header(m.binary, o.imputed, o.more).as_bytes()).map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())?;
    src.begin()?;
    let (mut read, mut written) = (0usize, 0usize);
    loop {
        let batch = src.next_jobs(512.max(64 * o.threads))?;
        if batch.is_empty() { break; }
        let one = |job: Job, w: &mut Work| -> Result<Option<Line>, String> { let v = job()?; ctx.marker_dosage(&v, w) };
        let lines: Vec<Result<Option<Line>, String>> = if o.threads > 1 && batch.len() >= 2 * o.threads {
            let per = batch.len().div_ceil(o.threads);
            let mut pieces: Vec<Vec<Job>> = Vec::new();
            let mut it = batch.into_iter().peekable();
            while it.peek().is_some() { pieces.push(it.by_ref().take(per).collect()); }
            let mut parts: Vec<Vec<Result<Option<Line>, String>>> = Vec::new();
            std::thread::scope(|sc| {
                let handles: Vec<_> = pieces.into_iter().map(|part| {
                    let one = &one;
                    sc.spawn(move || { let mut w = Work::default(); part.into_iter().map(|job| one(job, &mut w)).collect::<Vec<_>>() })
                }).collect();
                for h in handles { parts.push(h.join().expect("a worker thread")); }
            });
            parts.into_iter().flatten().collect()
        } else {
            let mut w = Work::default();
            batch.into_iter().map(|job| one(job, &mut w)).collect()
        };
        for l in lines {
            read += 1;
            if let Some(l) = l? { out.write_all(l.text.as_bytes()).map_err(|e| e.to_string())?; written += 1; }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    eprintln!("saige_fast {}: {} samples, {} markers read, {} pass the filters and are written, {} thread{}, {:.1} s", env!("CARGO_PKG_VERSION"), m.n, read, written, o.threads, if o.threads == 1 { "" } else { "s" }, t0.elapsed().as_secs_f64());
    eprintln!("Wrote {}", o.out);
    Ok(())
}
