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
    /// The ends of SAIGE's chunks of markers found since the last call: for each, how many
    /// markers were handed over before it, counted from the first, and whether it ends the last
    /// chunk. `None`: the chunks are those of `--markers_per_chunk` counted from the first
    /// marker, and the last is the one after which no marker is left (`at_end`), as for VCF.
    fn chunk_ends(&mut self) -> Option<Vec<(usize, bool)>> { None }
    /// `check_Vcf_end()`: no marker is left to be handed over.
    fn at_end(&self) -> bool { false }
    /// nEachChunk of SAIGE's index file, after `begin`.
    fn each_chunk(&self, given: usize) -> usize { given }
    /// `extract_genoIndex_condition()`: the conditioning markers looked up in R's table of
    /// markers (the run stops where one is not found); how many there are.
    fn cond_lookup(&mut self, _o: &Opts) -> Result<usize, String> { Err("--condition is not ported for this genotype format".to_string()) }
    /// The reads of `assign_conditionMarkers_factors()`: the `q` conditioning markers in their
    /// order, fewer where the reader ends before.
    fn cond_read(&mut self, _o: &Opts, _q: usize) -> Result<Vec<Variant>, String> { Err("--condition is not ported for this genotype format".to_string()) }
}

/// A marker still to be decoded.
pub type Job = Box<dyn FnOnce() -> Result<Variant, String> + Send>;

thread_local! {
    /// the values of the marker this thread tested last
    static SPARE: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// A vector for the values of a marker (`Variant::g`), with any content: the one of the
/// marker this thread tested last when there was one, so that a job that decodes marker after
/// marker on a thread does not ask for new memory for each.
pub fn spare_values() -> Vec<f64> { SPARE.with(|s| std::mem::take(&mut *s.borrow_mut())) }

fn keep_values(g: Vec<f64>) { SPARE.with(|s| *s.borrow_mut() = g); }

/// `setGenoInput()` for the formats other than PLINK: which reader, with SAIGE's checks.
pub fn open(o: &Opts, m: &Model) -> Result<Box<dyn Source>, String> {
    if !o.pgen.is_empty() { return super::pgen::open(o, &m.sample_ids); }
    if !o.bgen.is_empty() { return super::bgen::open(o, &m.sample_ids); }
    if !o.vcf.is_empty() || !o.sav.is_empty() { return super::vcf::open(o, &m.sample_ids); }
    Err("a genotype file is required: --bedFile, --pgenPrefix, --bgenFile, --vcfFile or --savFile".to_string())
}

/// The tests over a source of dosages, written as SAIGE writes its result file.
/// `fast_off`: the fast test was asked for and is switched off by the conditioning.
#[allow(clippy::too_many_arguments)]
pub fn run(o: &Opts, m: &Model, ratios: &Ratios, cate_max: Vec<f64>, sigma: Option<&super::sigma::Sigma>, fast: bool, fast_off: bool, t0: std::time::Instant) -> Result<(), String> {
    let mut src = open(o, m)?;
    let none: [usize; 0] = [];
    let group: Vec<u8> = Vec::new();
    // the conditioning markers, before the result file is opened
    let cond = if o.condition.is_empty() { None } else {
        super::cond::announce(fast_off);
        if !o.bgen.is_empty() { return Err(super::cond::BGEN_FAILS.to_string()); }
        let q = src.cond_lookup(o)?;
        super::cond::check_weights(o, q)?;
        let vars = src.cond_read(o, q)?;
        let ctx0 = Ctx { m, o, ratios, cate_max: cate_max.clone(), pos_in_fam: &none, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25), sigma, fast, cond: None };
        Some(super::cond::build(&ctx0, vars, q)?)
    };
    let ctx = Ctx { m, o, ratios, cate_max, pos_in_fam: &none, group: &group, tol1: fast_libm::pow(f64::EPSILON, 0.25), sigma, fast, cond: cond.as_ref() };
    let file = std::fs::File::create(&o.out).map_err(|_| format!("Output file {} can't be opened\n", o.out))?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    out.write_all(header(m.binary, o.imputed, o.more, cond.is_some()).as_bytes()).map_err(|e| e.to_string())?;
    out.flush().map_err(|e| e.to_string())?;
    src.begin()?;
    let (mut read, mut written, mut n_corrected, mut n_er) = (0usize, 0usize, 0usize, 0usize);
    let one = |job: Job, w: &mut Work| -> Result<Option<Line>, String> {
        let mut v = job()?;
        let line = ctx.marker_dosage(&mut v, w);
        keep_values(std::mem::take(&mut v.g));
        line
    };
    type Lines = Vec<Result<Option<Line>, String>>;
    std::thread::scope(|sc| -> Result<(), String> {
        // The threads of the tests live as long as the run, and each gets its part of every
        // batch: what a thread keeps between markers (the vectors of the tests, of a reader's
        // decoding) is asked for once, not anew for every batch.
        let mut to: Vec<std::sync::mpsc::Sender<Vec<Job>>> = Vec::new();
        let mut from: Vec<std::sync::mpsc::Receiver<Lines>> = Vec::new();
        if o.threads > 1 {
            for _ in 0..o.threads {
                let (send_part, parts) = std::sync::mpsc::channel::<Vec<Job>>();
                let (send_lines, lines) = std::sync::mpsc::channel::<Lines>();
                let one = &one;
                sc.spawn(move || {
                    let mut w = Work::default();
                    for part in parts {
                        if send_lines.send(part.into_iter().map(|job| one(job, &mut w)).collect()).is_err() { break; }
                    }
                });
                to.push(send_part);
                from.push(lines);
            }
        }
        let gone = || "a worker thread ended early".to_string();
        let mut w = Work::default();
        // SAIGE writes its result file a chunk of markers at a time (--markers_per_chunk): the
        // lines of a chunk in which a marker stops the run are never written.
        let mut pending = String::new();
        let firth_log = o.firth && m.binary;
        let (mut applied, mut conv) = (0usize, 0usize);
        let mut index = super::MarkerIndex::new(&o.out, src.each_chunk(o.chunk));
        // the end of a chunk: its lines, SAIGE's line of the Firth counts, the line of the index
        let mut finish = |pending: &mut String, applied: &mut usize, conv: &mut usize, last: bool| -> Result<(), String> {
            out.write_all(pending.as_bytes()).map_err(|e| e.to_string())?;
            pending.clear();
            if firth_log { super::firth_note(*applied, *conv); (*applied, *conv) = (0, 0); }
            index.chunk_done(last)
        };
        let mut ends: std::collections::VecDeque<(usize, bool)> = std::collections::VecDeque::new();
        let (mut implicit, mut handed, mut ended) = (false, 0usize, false);
        loop {
            let batch = src.next_jobs(512.max(64 * o.threads))?;
            handed += batch.len();
            match src.chunk_ends() { Some(e) => ends.extend(e), None => implicit = true }
            // chunks that end before the first marker of this batch: empty ones, or an end the
            // reader found only now
            while let Some(&(at, last)) = ends.front() {
                if at > read { break; }
                ends.pop_front();
                finish(&mut pending, &mut applied, &mut conv, last)?;
                ended |= last;
            }
            if batch.is_empty() { break; }
            let lines: Lines = if o.threads > 1 && batch.len() >= 2 * o.threads {
                let per = batch.len().div_ceil(o.threads);
                let mut it = batch.into_iter().peekable();
                let mut used = 0;
                while it.peek().is_some() {
                    to[used].send(it.by_ref().take(per).collect()).map_err(|_| gone())?;
                    used += 1;
                }
                let mut lines: Lines = Vec::new();
                for r in &from[..used] { lines.extend(r.recv().map_err(|_| gone())?); }
                lines
            } else {
                batch.into_iter().map(|job| one(job, &mut w)).collect()
            };
            for l in lines {
                read += 1;
                if let Some(l) = l? {
                    if let Some(c) = l.firth { applied += 1; conv += c as usize; }
                    if let Some(id) = &l.corrected { super::corrected_note(id); n_corrected += 1; }
                    if let Some((w, k)) = &l.er { super::er_note(w, *k); n_er += 1; }
                    pending.push_str(&l.text);
                    written += 1;
                }
                if implicit {
                    if read % o.chunk == 0 {
                        let last = read == handed && src.at_end();
                        finish(&mut pending, &mut applied, &mut conv, last)?;
                        ended |= last;
                    }
                } else {
                    while let Some(&(at, last)) = ends.front() {
                        if at > read { break; }
                        ends.pop_front();
                        finish(&mut pending, &mut applied, &mut conv, last)?;
                        ended |= last;
                    }
                }
            }
        }
        // VCF: the chunk the end of the file cut short
        if implicit && !ended { finish(&mut pending, &mut applied, &mut conv, true)?; }
        drop(finish);
        out.write_all(pending.as_bytes()).map_err(|e| e.to_string())?;
        Ok(())
    })?;
    out.flush().map_err(|e| e.to_string())?;
    super::corrected_count(n_corrected);
    super::er_count(n_er);
    eprintln!("saige_fast {}: {} samples, {} markers read, {} pass the filters and are written, {} thread{}, {:.1} s", env!("CARGO_PKG_VERSION"), m.n, read, written, o.threads, if o.threads == 1 { "" } else { "s" }, t0.elapsed().as_secs_f64());
    eprintln!("Wrote {}", o.out);
    Ok(())
}
