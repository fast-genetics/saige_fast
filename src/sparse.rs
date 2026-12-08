// SPDX-License-Identifier: GPL-3.0-or-later
//! SAIGE's sparse genetic relationship matrix (`createSparseGRM` of SAIGE 1.5.1).
//!
//! 1. Every marker is read once; the ones that pass the filters get their frequency and
//!    their standardisation (geno.rs).
//! 2. R draws `numRandomMarkerforSparseKin` of the markers whose frequency also passes R's
//!    own test in double precision (`sample()` after `set.seed(1)`).
//! 3. For every pair of samples the standardised genotypes at the drawn markers are
//!    multiplied and summed in `float` (`arma::dot`, that is `sdot` of OpenBLAS with the
//!    kernel of the processor); the pair is a candidate when the sum divided by the number
//!    of drawn markers reaches the cut-off. SAIGE's loop over the pairs leaves one pair out
//!    (`missed_pair`).
//! 4. For the candidates the products of all passing markers are summed in `float`, marker
//!    after marker, from a table of the nine products of each marker; a candidate is kept
//!    when the sum divided by the number of markers reaches the cut-off. The diagonal is the
//!    same sum of each sample with itself.
use crate::geno::{self, Fileset, Marker};
use fast_openblas::v0330::{arma_dot_f32_haswell_block, arma_dot_f32_haswell_block_plain, AlignedRows};
use fast_rlib::rng::Rng;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The state of R's random number generator when the markers are drawn.
#[derive(Clone, Debug)]
pub enum Seed {
    /// after `set.seed(n)`: createSparseGRM.R calls `set.seed(1)`
    Set(i32),
    /// `.Random.seed` of an R session: what `SAIGE::createSparseGRM()` called from R draws from
    State(Vec<i32>),
}

#[derive(Clone, Debug)]
pub struct Opts {
    pub num_random: usize,
    pub cutoff: f64,
    pub min_maf: f64,
    pub max_missing: f64,
    pub diag_one: bool,
    pub threads: usize,
    /// R's generator before the markers are drawn
    pub seed: Seed,
    /// SAIGE 1.5.1 exactly: the pair its loop never visits stays out
    pub exact: bool,
    /// without vector instructions (what other processors run; for tests)
    pub plain: bool,
    /// a line on standard error after each step, with its time
    pub verbose: bool,
}
impl Default for Opts {
    fn default() -> Opts { Opts { num_random: 2000, cutoff: 0.125, min_maf: 0.01, max_missing: 0.15, diag_one: false, threads: 1, seed: Seed::Set(1), exact: false, plain: false, verbose: false } }
}

pub struct Grm {
    pub n: usize,
    /// (i, j, value) with i < j, from 0
    pub pairs: Vec<(u32, u32, f32)>,
    pub diag: Vec<f32>,
    pub markers_total: usize,
    pub markers_pass: usize,
    /// the passing markers that also pass R's test of the frequency
    pub markers_for_draw: usize,
    /// the n of R's `sample.int(n, size)` behind the draw: the number of such markers, or, as
    /// R's `sample()` has it, the one marker's index when there is only one
    pub draw_n: usize,
    pub candidates: usize,
    /// the default mode: the pair SAIGE's loop leaves out was related and is kept here
    pub restored_pair: Option<(u32, u32, f32)>,
}

/// The pair of samples that SAIGE's loop over all pairs never reaches. It runs k from 0 to
/// N(N-1)/2 - 2, one short of the number of pairs, and maps k to a pair; the pair of the last
/// k is (N/2 - 1, N/2) for an even N and ((N-3)/2, N-1) for an odd one.
pub fn missed_pair(n: usize) -> Option<(u32, u32)> {
    if n < 2 { return None; }
    let k = n * (n - 1) / 2 - 1;
    let (mut i, mut j) = (k / n, k % n);
    if j <= i { i = n - i - 2; j = n - j - 1; }
    Some((i as u32, j as u32))
}

fn r_number(x: f64) -> String { fast_rstats::text::as_character(x) }

pub fn create(fs: &mut Fileset, o: &Opts) -> Result<Grm, String> {
    let n = fs.n;
    let timing = o.verbose;
    let mut clock = std::time::Instant::now();
    let mut lap = |what: &str| { if timing { eprintln!("  {what}: {:.1} s", clock.elapsed().as_secs_f64()); } clock = std::time::Instant::now(); };
    let (min_maf_f, max_miss_f, cutoff_f) = (o.min_maf as f32, o.max_missing as f32, o.cutoff as f32);
    // ---- 1: every marker
    let mut markers: Vec<Marker> = Vec::new();       // the passing ones, in order
    let mut pass_at: Vec<u32> = Vec::new();          // their place in the file
    let mut raw = Vec::new();
    let block = ((32usize << 20) / fs.bpl).clamp(16, 4096);
    let mut first = 0;
    while first < fs.m {
        let cnt = block.min(fs.m - first);
        fs.read_raw(first, cnt, &mut raw)?;
        for l in 0..cnt {
            let mk = geno::marker_qc(&raw[l * fs.bpl..(l + 1) * fs.bpl], n, min_maf_f, max_miss_f);
            if mk.pass { markers.push(mk); pass_at.push((first + l) as u32); }
        }
        first += cnt;
    }
    let m_pass = markers.len();
    lap("reading and filtering the markers");
    // ---- 2: the markers R draws
    let for_draw: Vec<f64> = markers.iter().enumerate().filter(|(_, mk)| {
        let f = mk.freq as f64;
        if o.min_maf > 0.0 { f >= o.min_maf && f <= 1.0 - o.min_maf } else { f > 0.0 && f < 1.0 }
    }).map(|(i, _)| (i + 1) as f64).collect();
    if for_draw.len() < o.num_random {
        let cmp = if o.min_maf > 0.0 { ">=" } else { ">" };
        return Err(format!("ERROR! not enough genetic markers with MAF {cmp} {maf} to detect which samples are related\nTry include at least {k} genetic markers with MAF {cmp} {maf} in the plink file\n", maf = r_number(o.min_maf), k = o.num_random));
    }
    let mut rng = match &o.seed { Seed::Set(n) => Rng::set_seed(*n), Seed::State(v) => Rng::from_random_seed(v)? };
    let drawn: Vec<usize> = rng.sample(&for_draw, Some(o.num_random), false)?.iter().map(|&v| v as usize - 1).collect();
    let msub = drawn.len();
    // ---- 3: the standardised genotypes at the drawn markers, a row of floats per sample
    let mut std = AlignedRows::zeros(n, msub);
    let stride = std.stride;
    let mut dos = vec![0u8; n];
    {
        let all = std.all_mut();
        for (k, &mi) in drawn.iter().enumerate() {
            fs.read_raw(pass_at[mi] as usize, 1, &mut raw)?;
            geno::dosages(&raw, n, markers[mi].fill, &mut dos);
            let v = geno::std_values(&markers[mi]);
            for i in 0..n { all[i * stride + k] = v[dos[i] as usize]; }
        }
    }
    lap("the drawn markers as floats");
    if o.verbose { eprintln!("  comparing {} pairs of samples on {} markers ...", n as u64 * (n as u64 - 1) / 2, msub); }
    let missed = missed_pair(n);
    let msub_f = msub as f32;
    // Blocks of 256 samples are the work of a thread. A block stays in the outer caches
    // while the samples after it pass by, 24 at a time; inside, eight samples meet eight.
    let plain_first = o.plain;
    const BLOCK: usize = 256;
    const PASS: usize = 24;
    const SMALL_I: usize = 8;
    const SMALL_J: usize = 6;
    let nb = n.div_ceil(BLOCK);
    let next = AtomicUsize::new(0);
    let found = std::sync::Mutex::new(Vec::<(u32, u32)>::new());
    let work = || {
        let mut mine = Vec::new();
        let mut out = vec![0f32; SMALL_I * SMALL_J];
        let mut scratch = Vec::new();
        loop {
            let ib = next.fetch_add(1, Ordering::Relaxed);
            if ib >= nb { break; }
            let (i0, i1) = (ib * BLOCK, ((ib + 1) * BLOCK).min(n));
            let mut j0 = i0 / PASS * PASS;
            while j0 < n {
                let j1 = (j0 + PASS).min(n);
                let mut ia = i0;
                while ia < i1 && ia + 1 < j1 {
                    let ie = (ia + SMALL_I).min(i1);
                    let mut ja = j0;
                    while ja < j1 {
                        let je = (ja + SMALL_J).min(j1);
                        if je - 1 > ia {
                            let (ni, nj) = (ie - ia, je - ja);
                            let o = &mut out[..ni * nj];
                            if plain_first { arma_dot_f32_haswell_block_plain(std.rows(ia, ie), ni, std.rows(ja, je), nj, msub, stride, o); } else { arma_dot_f32_haswell_block(std.rows(ia, ie), ni, std.rows(ja, je), nj, msub, stride, &mut scratch, o); }
                            for i in ia..ie {
                                for j in ja.max(i + 1)..je {
                                    if o[(i - ia) * nj + (j - ja)] / msub_f >= cutoff_f { mine.push((i as u32, j as u32)); }
                                }
                            }
                        }
                        ja = je;
                    }
                    ia = ie;
                }
                j0 = j1;
            }
        }
        found.lock().unwrap().append(&mut mine);
    };
    let threads = o.threads.clamp(1, n);
    if threads == 1 { work(); } else { std::thread::scope(|s| { for _ in 0..threads { s.spawn(work); } }); }
    let mut cand = found.into_inner().unwrap();
    cand.sort_unstable();
    lap("all pairs on the drawn markers");
    drop(std);
    let candidates_all = cand.len();
    // the pair the loop of SAIGE never reaches: out of the candidates in the exact mode
    let missed_is_candidate = missed.is_some_and(|p| cand.binary_search(&p).is_ok());
    if o.exact { if let Some(p) = missed { if let Ok(at) = cand.binary_search(&p) { cand.remove(at); } } }
    // ---- 4: all passing markers for the candidates and for the diagonal
    let plain = o.plain;
    let crate::refine::Refined { acc, diag } = crate::refine::refine(fs, &markers, &pass_at, &cand, threads, !o.diag_one, plain)?;
    lap("the candidates and the diagonal on all markers");
    let m_f = m_pass as f32;
    let mut pairs = Vec::new();
    let mut restored_pair = None;
    for (&(i, j), &v) in cand.iter().zip(&acc) {
        let kin = v / m_f;
        if kin >= cutoff_f {
            pairs.push((i, j, kin));
            if !o.exact && missed == Some((i, j)) && missed_is_candidate { restored_pair = Some((i, j, kin)); }
        }
    }
    let diag = if o.diag_one { vec![1.0f32; n] } else { diag.iter().map(|&d| d / m_f).collect() };
    Ok(Grm { n, pairs, diag, markers_total: fs.m, markers_pass: m_pass, markers_for_draw: for_draw.len(), draw_n: if for_draw.len() == 1 { for_draw[0] as usize } else { for_draw.len() }, candidates: candidates_all, restored_pair })
}

impl Grm {
    /// The upper triangle by columns, as `sparseMatrix(..., symmetric = TRUE)` stores it.
    pub fn columns(&self) -> Vec<Vec<(u32, f64)>> {
        let mut cols: Vec<Vec<(u32, f64)>> = vec![Vec::new(); self.n];
        for &(i, j, v) in &self.pairs { cols[j as usize].push((i, v as f64)); }
        for (i, &d) in self.diag.iter().enumerate() { cols[i].push((i as u32, d as f64)); }
        for c in cols.iter_mut() { c.sort_by_key(|e| e.0); }
        cols
    }
}
