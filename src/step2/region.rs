// SPDX-License-Identifier: GPL-3.0-or-later
//! The set tests of step 2 (`--groupFile`, SAIGE-GENE+): `SAIGE.Region()` of
//! R/SAIGE_SPATest_Region.R with `mainRegionInCPP()` of src/Main.cpp. BURDEN (`--r.corr=1`)
//! and SKAT-O (`--r.corr=0`), binary and quantitative traits, without conditioning.
//!
//! The order of SAIGE is kept throughout: the regions of the group file a chunk at a time,
//! the markers of a region one after the other from the genotype file, the sums in SAIGE's
//! order, the files written where SAIGE writes them (also the places where it writes
//! something else than one would expect; docs/SAIGE_NOTES.md, section 12).
use super::num::{accu, dot, fmt_g, gemv_into, mean};
use super::{header, read_bim, spa, BimLine, Ctx, Model, Opts, Ratios, Variant, Work};
use fast_r_openblas::Matrix;
use fast_rlib::nmath::r452::{pcauchy, pchisq, qnchisq_log};
use fast_rlib::nmath::qnorm;
use fast_rstats::stats::summary::sum as rsum;
use std::collections::HashMap;
use std::io::Write;
use std::sync::Arc;

// ---------------------------------------------------------------- options

/// The options of the set tests as step2_SPAtests.R converts them.
pub struct GroupRaw {
    pub(crate) groups_per_chunk: f64,
    max_maf: Vec<f64>,
    max_mac: Vec<f64>,
    annos: Vec<String>,
    mac_cutoff: f64,
    weights_beta: Vec<f64>,
    r_corr: f64,
    markers_per_chunk: f64,
    min_group_mac: f64,
    single: bool,
    no_weight: bool,
    marker_list: bool,
}

/// The options of the set tests after SAIGE's checks.
#[derive(Clone)]
pub struct GroupOpts {
    pub file: String,
    /// `--maxMAF_in_groupTest`, sorted
    pub max_maf: Vec<f64>,
    pub max_mac: Vec<f64>,
    pub annos: Vec<String>,
    pub mac_cutoff: f64,
    pub weights_beta: [f64; 2],
    pub r_corr: f64,
    pub markers_per_chunk: usize,
    pub groups_per_chunk: usize,
    pub min_group_mac: f64,
    pub single: bool,
    pub no_weight: bool,
    pub marker_list: bool,
}

/// `strsplit(x, split)` of R for a split of single characters taken in runs (`[ \t]+`) or
/// one at a time: a piece before the first separator is kept when empty, one after the last is not.
pub(crate) fn rsplit(s: &str, seps: &[char], runs: bool) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        if seps.contains(&c) {
            out.push(std::mem::take(&mut cur));
            if runs { while chars.peek().is_some_and(|d| seps.contains(d)) { chars.next(); } }
        } else {
            cur.push(c);
        }
    }
    if !cur.is_empty() { out.push(cur); }
    out
}

impl GroupRaw {
    pub fn take(take: &mut impl FnMut(&str) -> Option<String>) -> Result<GroupRaw, String> {
        let mut num = |name: &str, d: f64| -> Result<f64, String> { match take(name) { Some(s) => s.trim().parse::<f64>().map_err(|_| format!("--{name}={s}: a number is needed")), None => Ok(d) } };
        let groups_per_chunk = num("groups_per_chunk", 100.0)?;
        let mac_cutoff = num("MACCutoff_to_CollapseUltraRare", 10.0)?;
        let r_corr = num("r.corr", 0.0)?;
        let markers_per_chunk = num("markers_per_chunk_in_groupTest", 100.0)?;
        let min_group_mac = num("minGroupMAC_in_BurdenTest", 5.0)?;
        let mut list = |name: &str, d: &str| -> Result<Vec<f64>, String> {
            let s = take(name).unwrap_or_else(|| d.to_string());
            rsplit(&s, &[','], false).iter().map(|t| t.trim().parse::<f64>().map_err(|_| format!("{name} is not numeric\n"))).collect()
        };
        let weights_beta = list("weights.beta", "1,25")?;
        let max_maf = list("maxMAF_in_groupTest", "0.0001,0.001,0.01")?;
        let max_mac = list("maxMAC_in_groupTest", "0")?;
        let annos = take("annotation_in_groupTest").unwrap_or_else(|| "lof,missense;lof,missense;lof;synonymous".to_string()).replace(':', ";");
        let mut flag = |name: &str| -> Result<bool, String> { match take(name) { Some(s) => super::logical(&s, name), None => Ok(false) } };
        Ok(GroupRaw {
            groups_per_chunk, max_maf, max_mac, annos: rsplit(&annos, &[','], false), mac_cutoff, weights_beta, r_corr, markers_per_chunk, min_group_mac,
            single: flag("is_single_in_groupTest")?, no_weight: flag("is_no_weight_in_groupTest")?, marker_list: flag("is_output_markerList_in_groupTest")?,
        })
    }

    /// `--weights.beta` as converted (`setAssocTest_GlobalVarsInCPP()` takes it for every run).
    pub(crate) fn weights_beta(&self) -> &[f64] { &self.weights_beta }

    /// What `SPAGMMATtest()` checks for a group file before it reads the model.
    pub fn check(self, file: String) -> Result<GroupOpts, String> {
        if self.weights_beta.len() < 2 { return Err("weights.beta needs two values\n".to_string()); }
        if !std::path::Path::new(&file).exists() { return Err(format!("groupFile {file} does not exsit\n")); }
        let (mut max_maf, mut max_mac) = (self.max_maf, self.max_mac);
        max_maf.sort_by(|a, b| a.total_cmp(b));
        max_mac.sort_by(|a, b| a.total_cmp(b));
        if !(self.mac_cutoff >= 0.0) { return Err("MACCutoff_to_CollapseUltraRare must be >= 0\n".to_string()); }
        if max_maf.is_empty() { return Err("maxMAF_in_groupTest should contain at least one numeric value between 0 and 0.5\n".to_string()); }
        for &v in &max_maf {
            if !(v > 0.0) { return Err("maxMAF_in_groupTest[i] should be a numeric value greater than0\n".to_string()); }
            if v > 0.5 { return Err("maxMAF_in_groupTest[i] should be a numeric value less than or equal to 0.5\n".to_string()); }
        }
        if max_mac.is_empty() { return Err("maxMAC_in_groupTest should contain at least one numeric value >= 0\n".to_string()); }
        for &v in &max_mac { if !(v >= 0.0) { return Err("maxMAC_in_groupTest[i] should be a numeric value greater than or equal to 0\n".to_string()); } }
        if !(self.markers_per_chunk >= 1.0) { return Err("markers_per_chunk_in_groupTest should be a numeric value greater than or equal to 1\n".to_string()); }
        if self.markers_per_chunk > 10000.0 { return Err("markers_per_chunk_in_groupTest should be a numeric value less than or equal to 10000\n".to_string()); }
        if self.markers_per_chunk.fract() != 0.0 || self.groups_per_chunk.fract() != 0.0 { return Err("markers_per_chunk_in_groupTest and groups_per_chunk must be whole numbers".to_string()); }
        Ok(GroupOpts {
            file, max_maf, max_mac, annos: self.annos, mac_cutoff: self.mac_cutoff, weights_beta: [self.weights_beta[0], self.weights_beta[1]], r_corr: self.r_corr,
            markers_per_chunk: self.markers_per_chunk as usize, groups_per_chunk: self.groups_per_chunk as usize, min_group_mac: self.min_group_mac,
            single: self.single, no_weight: self.no_weight, marker_list: self.marker_list,
        })
    }
}

// ---------------------------------------------------------------- the genotype file, a marker at a time

/// A row of the table of markers R keeps for the set tests (`markerInfo`).
pub struct InfoRow {
    pub id: String,
    /// BGEN: the ID with the alleles the other way round
    pub id2: Option<String>,
    pub chrom: String,
    pub pos: i64,
    /// `genoIndex`, and for BGEN `genoIndex_prev` (the place behind the marker)
    pub gi: u64,
    pub gi_prev: u64,
}

/// `markerInfo`, in the order of its key.
pub struct MarkerInfo {
    pub rows: Vec<InfoRow>,
    /// whether the column CHROM is a number in R
    pub numeric_chrom: bool,
}

/// A PLINK 1 fileset read as `PlinkClass::getOneMarker()` reads one marker: C's `fseek` and
/// `fread` on the place SAIGE's file is at, into a buffer that keeps what was there before
/// when the file gives fewer bytes. The places are followed here, marker after marker
/// (`fetch`); what the buffer then holds is read and decoded by the workers (`Fetched::Plink`).
struct PlinkR { shared: Arc<PlinkShared>, size: u64, at: u64, held: Held }

/// What SAIGE's buffer holds after a read: nothing read yet (zeros), the bytes of one marker
/// at a place of the file, or fewer bytes read over what was there before (a read at the end of
/// the file; with the size of the file checked, that does not happen).
#[derive(Clone)]
enum Held { Zero, At(u64), Over(u64, usize, Arc<Held>) }

/// The part of a PLINK 1 fileset the workers read from.
struct PlinkShared { file: std::fs::File, bpm: usize, bim: Vec<BimLine>, alt_first: bool, samples: PlinkSamples }

/// The samples of the model in a PLINK 1 fileset.
struct PlinkSamples {
    n_fam: usize,
    /// for every sample of the model its place in the fileset
    pos_in_fam: Vec<usize>,
    /// for every sample of the fileset its place in the model (`u32::MAX`: not in it), when no
    /// two samples of the model have one place in the fileset
    to_model: Option<Vec<u32>>,
    /// the samples of the fileset outside the model (with `to_model`)
    outside: Vec<usize>,
    /// whether the places in the model rise with the places in the fileset
    rising: bool,
}

/// For every byte of a PLINK 1 marker: how many of its four samples have each code, in four
/// lanes of 16 bits.
static CODE_COUNTS: [u64; 256] = {
    let mut t = [0u64; 256];
    let mut b = 0;
    while b < 256 {
        let mut s = 0;
        while s < 4 { t[b] += 1u64 << (16 * ((b >> (2 * s)) & 3)); s += 1; }
        b += 1;
    }
    t
};

/// The code of the sample at place `f` of the fileset.
#[inline(always)]
fn code_at(raw: &[u8], f: usize) -> u8 { (raw[f / 4] >> (2 * (f % 4))) & 3 }

impl PlinkSamples {
    fn new(pos_in_fam: Vec<usize>, n_fam: usize) -> PlinkSamples {
        let rising = pos_in_fam.windows(2).all(|w| w[0] < w[1]);
        let mut to_model = vec![u32::MAX; n_fam];
        let mut one_each = pos_in_fam.len() < u32::MAX as usize;
        for (i, &f) in pos_in_fam.iter().enumerate() {
            if !one_each { break; }
            if to_model[f] != u32::MAX { one_each = false; }
            to_model[f] = i as u32;
        }
        let (to_model, outside) = if one_each {
            let outside = (0..n_fam).filter(|&f| to_model[f] == u32::MAX).collect();
            (Some(to_model), outside)
        } else {
            (None, Vec::new())
        };
        PlinkSamples { n_fam, pos_in_fam, to_model, outside, rising }
    }

    /// How many samples of the model have each code.
    fn counts(&self, raw: &[u8]) -> [usize; 4] {
        let mut c = [0usize; 4];
        if self.to_model.is_some() {
            // the whole bytes through the table, the samples of the last byte one by one, less the samples outside the model
            let full = self.n_fam / 4;
            for part in raw[..full].chunks(16383) {
                let mut acc = 0u64;
                for &b in part { acc += CODE_COUNTS[b as usize]; }
                for (k, ck) in c.iter_mut().enumerate() { *ck += ((acc >> (16 * k)) & 0xFFFF) as usize; }
            }
            for f in 4 * full..self.n_fam { c[code_at(raw, f) as usize] += 1; }
            for &f in &self.outside { c[code_at(raw, f) as usize] -= 1; }
        } else {
            let mut acc = 0u64;
            for (k, &f) in self.pos_in_fam.iter().enumerate() {
                acc += 1u64 << (16 * code_at(raw, f));
                if k % 16383 == 16382 { for (j, cj) in c.iter_mut().enumerate() { *cj += ((acc >> (16 * j)) & 0xFFFF) as usize; } acc = 0; }
            }
            for (j, cj) in c.iter_mut().enumerate() { *cj += ((acc >> (16 * j)) & 0xFFFF) as usize; }
        }
        c
    }

    /// The samples of the model whose code is one of `keep`, with their codes, in the order of
    /// the model; `most` is a code left out, the one most samples have.
    fn with_codes(&self, raw: &[u8], keep: [bool; 4], most: u8, hits: &mut Vec<(usize, u8)>) {
        hits.clear();
        let Some(to_model) = &self.to_model else {
            for (i, &f) in self.pos_in_fam.iter().enumerate() { let c = code_at(raw, f); if keep[c as usize] { hits.push((i, c)); } }
            return;
        };
        let nb = self.n_fam.div_ceil(4);
        let byte = |k: usize, b: u8, hits: &mut Vec<(usize, u8)>| {
            for s in 0..4 {
                let f = 4 * k + s;
                if f >= self.n_fam { break; }
                let c = (b >> (2 * s)) & 3;
                if keep[c as usize] { let m = to_model[f]; if m != u32::MAX { hits.push((m as usize, c)); } }
            }
        };
        // bytes whose four samples all have the code most samples have are passed over, eight at a time
        let mut k = 0;
        if !keep[most as usize] {
            let zb = most * 0x55;
            let zw = u64::from_ne_bytes([zb; 8]);
            while k + 8 <= nb {
                let w = u64::from_ne_bytes(raw[k..k + 8].try_into().expect("eight bytes"));
                if w != zw { for (j, &b) in raw.iter().enumerate().take(k + 8).skip(k) { if b != zb { byte(j, b, hits); } } }
                k += 8;
            }
        }
        while k < nb { byte(k, raw[k], hits); k += 1; }
        if !self.rising { hits.sort_unstable_by_key(|h| h.0); }
    }
}

impl PlinkShared {
    /// The bytes SAIGE's buffer holds.
    fn fill(&self, held: &Held, buf: &mut [u8]) -> Result<(), String> {
        match held {
            Held::Zero => buf.fill(0),
            Held::At(at) => read_at(&self.file, buf, *at).map_err(|e| e.to_string())?,
            Held::Over(at, k, under) => { self.fill(under, buf)?; read_at(&self.file, &mut buf[..*k], *at).map_err(|e| e.to_string())?; }
        }
        Ok(())
    }

    /// The marker as `getOneMarker()` hands it over, with the values of every sample.
    fn dense(&self, raw: &[u8], b: &BimLine) -> Variant {
        let n = self.samples.pos_in_fam.len();
        let map: [f64; 4] = if self.alt_first { [2.0, -1.0, 1.0, 0.0] } else { [0.0, -1.0, 1.0, 2.0] };
        let mut g = vec![0.0f64; n];
        let mut missing = Vec::new();
        let mut counts = [0usize; 4];
        for i in 0..n {
            let code = code_at(raw, self.samples.pos_in_fam[i]) as usize;
            counts[code] += 1;
            if code == 1 { missing.push(i); }
            g[i] = map[code];
        }
        let (alt_freq, missing_rate) = self.freq(&counts);
        let (a1, a2) = if self.alt_first { (&b.a6, &b.a5) } else { (&b.a5, &b.a6) };
        Variant { chr: b.chr.clone(), pos: b.pos.to_string(), id: b.id.clone(), allele1: a1.clone(), allele2: a2.clone(), alt_freq, alt_counts: 0.0, missing_rate, info: 1.0, g, missing }
    }

    /// The frequency `getOneMarker()` gives (of the allele counted; with ref-first the other
    /// allele's), and the rate of missing genotypes.
    fn freq(&self, counts: &[usize; 4]) -> (f64, f64) {
        let n = self.samples.pos_in_fam.len();
        let count = n - counts[1];
        let mut alt_freq = if count > 0 { (counts[2] + 2 * counts[0]) as f64 / count as f64 / 2.0 } else { 0.0 };
        if !self.alt_first { alt_freq = 1.0 - alt_freq; }
        (alt_freq, counts[1] as f64 / n as f64)
    }
}

/// `pread`: the bytes at a place of the file, from any thread.
fn read_at(file: &std::fs::File, buf: &mut [u8], at: u64) -> std::io::Result<()> {
    #[cfg(unix)]
    { use std::os::unix::fs::FileExt; file.read_exact_at(buf, at) }
    #[cfg(windows)]
    {
        use std::os::windows::fs::FileExt;
        let mut done = 0;
        while done < buf.len() {
            let k = file.seek_read(&mut buf[done..], at + done as u64)?;
            if k == 0 { return Err(std::io::ErrorKind::UnexpectedEof.into()); }
            done += k;
        }
        Ok(())
    }
}

impl PlinkR {
    /// The move of SAIGE's place in the file for marker `gi` after `prev`, and what its buffer
    /// then holds.
    fn fetch(&mut self, gi: u64, prev: u64) -> Fetched {
        let bpm = self.shared.bpm as u64;
        if gi > 0 {
            if prev == 0 {
                let p = 3u64.wrapping_add(bpm.wrapping_mul(gi));
                if (p as i64) >= 0 { self.at = p; }
            } else {
                let step = bpm.wrapping_mul(gi.wrapping_sub(prev).wrapping_sub(1));
                if step > 0 {
                    let to = (self.at as i64).wrapping_add(step as i64);
                    if to >= 0 { self.at = to as u64; }
                }
            }
        }
        if self.at < self.size {
            let k = bpm.min(self.size - self.at);
            self.held = if k == bpm { Held::At(self.at) } else { Held::Over(self.at, k as usize, Arc::new(std::mem::replace(&mut self.held, Held::Zero))) };
            self.at += k;
        }
        Fetched::Plink { p: self.shared.clone(), gi, held: self.held.clone() }
    }
}

/// A marker taken from the genotype file in SAIGE's order, still to be read or decoded: the
/// bytes of a PLINK 1 marker, or a reader's job.
enum Fetched { Plink { p: Arc<PlinkShared>, gi: u64, held: Held }, Job(super::source::Job) }

enum Geno { Plink(PlinkR), Pgen(super::pgen::RegionPgen), Bgen(super::bgen::Bgen), Vcf(super::vcf::VcfSource) }

impl Geno {
    fn is_vcf(&self) -> bool { matches!(self, Geno::Vcf(_)) }
    fn is_bgen(&self) -> bool { matches!(self, Geno::Bgen(_)) }
    /// `Unified_getOneMarker()` up to what moves in the file; `None` when no marker was read.
    fn fetch(&mut self, gi: u64, prev: u64) -> Result<Option<Fetched>, String> {
        match self {
            Geno::Plink(p) => Ok(Some(p.fetch(gi, prev))),
            Geno::Pgen(p) => p.region_fetch(gi).map(|j| Some(Fetched::Job(j))),
            Geno::Bgen(b) => b.region_fetch(gi, prev).map(|j| j.map(Fetched::Job)),
            Geno::Vcf(v) => v.region_fetch().map(|j| j.map(Fetched::Job)),
        }
    }
}

/// `setGenoInput()` and the table of markers of `SAIGE.Region()` (none for VCF and SAV).
fn open_geno(o: &Opts, m: &Model) -> Result<(Geno, Option<MarkerInfo>), String> {
    if !o.pgen.is_empty() {
        let (p, info) = super::pgen::open_region(o, &m.sample_ids)?;
        return Ok((Geno::Pgen(p), Some(info)));
    }
    if !o.bgen.is_empty() {
        let b = super::bgen::open_bgen(o, &m.sample_ids)?;
        let info = b.region_info()?;
        return Ok((Geno::Bgen(b), Some(info)));
    }
    if !o.vcf.is_empty() || !o.sav.is_empty() { return Ok((Geno::Vcf(super::vcf::open_vcf(o, &m.sample_ids)?), None)); }
    let bim = read_bim(&o.bim)?;
    let fam_text = std::fs::read_to_string(&o.fam).map_err(|e| format!("cannot read {}: {e}", o.fam))?;
    let fam_ids: Vec<&str> = fam_text.lines().filter(|l| !l.is_empty()).map(|l| l.split(['\t', ' ']).nth(1).unwrap_or("")).collect();
    let mut first: HashMap<&str, usize> = HashMap::with_capacity(fam_ids.len());
    for (i, id) in fam_ids.iter().enumerate() { first.entry(id).or_insert(i); }
    let pos_in_fam: Vec<usize> = m.sample_ids.iter().map(|s| first.get(s.as_str()).copied().ok_or_else(|| "At least one subject requested is not in Plink file.".to_string())).collect::<Result<_, _>>()?;
    let bpm = fam_ids.len().div_ceil(4) as u64;
    let file = std::fs::File::open(&o.bed).map_err(|e| format!("cannot read {}: {e}", o.bed))?;
    let size = file.metadata().map_err(|e| e.to_string())?.len();
    if size != 3 + bpm * bim.len() as u64 { return Err(format!("{}: its size does not fit {} samples and {} markers", o.bed, fam_ids.len(), bim.len())); }
    // markerInfo: fread of the columns 1, 2 and 4, the markers of --chrom, the key on the ID, the list of markers
    let numeric = bim.iter().all(|b| !b.chr.is_empty() && b.chr.len() <= 9 && b.chr.bytes().all(|c| c.is_ascii_digit()));
    let mut rows = Vec::new();
    if o.ranges_file.is_empty() {
        let want: Option<std::collections::HashSet<String>> = if o.ids_file.is_empty() { None } else {
            let text = std::fs::read_to_string(&o.ids_file).map_err(|e| format!("cannot read {}: {e}", o.ids_file))?;
            Some(text.lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty()).collect())
        };
        for (i, b) in bim.iter().enumerate() {
            let chr = if numeric { b.chr.parse::<u64>().unwrap().to_string() } else { b.chr.clone() };
            if !o.chrom.is_empty() && chr != o.chrom { continue; }
            if let Some(w) = &want { if !w.contains(&b.id) { continue; } }
            rows.push(InfoRow { id: b.id.clone(), id2: None, chrom: chr, pos: b.pos, gi: i as u64, gi_prev: 0 });
        }
        rows.sort_by(|a, b| a.id.as_bytes().cmp(b.id.as_bytes()));
    }
    let shared = PlinkShared { file, bpm: bpm as usize, bim, alt_first: o.alt_first, samples: PlinkSamples::new(pos_in_fam, fam_ids.len()) };
    Ok((Geno::Plink(PlinkR { shared: Arc::new(shared), size, at: 3, held: Held::Zero }), Some(MarkerInfo { rows, numeric_chrom: numeric })))
}

// ---------------------------------------------------------------- the group file

/// `checkGroupFile()`: the lines of the file, how many lines a region has, the number of regions.
fn check_group_file(path: &str) -> Result<(Vec<String>, usize, usize), String> {
    let text = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let text = String::from_utf8_lossy(&text);
    let mut lines: Vec<String> = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l).to_string()).collect();
    if lines.last().is_some_and(|l| l.is_empty()) { lines.pop(); }
    let split = |l: &str| rsplit(l, &[' ', '\t'], true);
    let mut a = 2;
    if let Some(third) = lines.get(2) {
        let t = split(third);
        if t.len() < 3 { return Err("Error, group file line:Each line should have a region name and a catergory (var, anno or weight) \n".to_string()); }
        if t[1] == "weight" { a = 3; }
    }
    let (mut line, mut nregion) = (0usize, 0usize);
    let mut at = 0;
    while at < lines.len() {
        let block = &lines[at..lines.len().min(at + a)];
        at += a;
        if block.len() < a {
            let t = split(&block[0]);
            if t.len() < 3 { return Err(format!("Error, group file line:{} is incomplete.\n", line as i64 - 2)); }
            return Err(format!("Group file is incomplete for {}.\n", t[0]));
        }
        let t = split(&block[0]);
        line += 1;
        if t.len() < 3 { return Err(format!("Error, group file line:{line} is incomplete.\n")); }
        if t[1] != "var" { return Err(format!("Error! No var is specified for {}\n", t[0])); }
        let (gene0, n_markers) = (t[0].clone(), t.len() - 2);
        let t = split(&block[1]);
        line += 1;
        if t.len() < 3 { return Err(format!("Error, group file line:{line} is incomplete.\n")); }
        if t[1] != "anno" { return Err(format!("Error! No anno is specified for {}\n", t[0])); }
        if t[0] != gene0 { return Err(format!("anno for {gene0} is missing.\n")); }
        if t.len() - 2 != n_markers { return Err(format!("The length of annotations for markers in region {} is not equal to the length of marker IDs\n", t[0])); }
        if a == 3 {
            let t = split(&block[2]);
            line += 1;
            if t.len() < 3 { return Err(format!("Error, group file line:{line} is incomplete.\n")); }
            if t[1] != "weight" { return Err(format!("Error! No weight is specified for {}\n", t[0])); }
            if t[0] != gene0 { return Err(format!("weight for {gene0} is missing.\n")); }
            if t.len() - 2 != n_markers { return Err(format!("The length of weights for markers in region {} is not equal to the length of marker IDs\n", t[0])); }
        }
        nregion += 1;
    }
    Ok((lines, a, nregion))
}

/// A region of `RegionList`.
#[derive(Clone)]
struct Region {
    name: String,
    /// `None`: no marker of the region is in the genotype file (`SNP = NULL`)
    snp: Option<Vec<String>>,
    /// the weights as text; one "0" without weights in the group file
    weight: Vec<String>,
    /// per marker, per annotation kept
    ind: Vec<Vec<bool>>,
    annos: Vec<String>,
    gi: Vec<u64>,
    gi_prev: Vec<u64>,
}

struct RRow { region: usize, snp: String, anno: String, weight: Option<String>, chrom: String, pos: i64, gi: u64, gi_prev: u64 }

/// `as.numeric()` of a text (R 4.5.2), with R's NA (a NaN) where R gives NA. Text with a byte
/// outside ASCII is NA too, which R gives unless the text is a number followed by white space
/// of the locale outside ASCII (not ported).
fn as_numeric(t: &str) -> f64 { fast_rstats::text::as_numeric(t.as_bytes()).map_or(f64::NAN, |(v, _)| v) }

/// `SAIGE.getRegionList_new()`; `None` for `RegionList = NULL`.
fn region_list(lines: &[String], per: usize, annos: &[String], info: Option<&MarkerInfo>, chrom: &str) -> Result<Option<Vec<Region>>, String> {
    let split = |l: &str| rsplit(l, &[' ', '\t'], true);
    let mut genes: Vec<String> = Vec::new();
    let mut rows: Vec<RRow> = Vec::new();
    for grp in lines.chunks(per) {
        if grp.len() < per { break; }
        let (v, a) = (split(&grp[0]), split(&grp[1]));
        let w = if per == 3 { Some(split(&grp[2])) } else { None };
        let gene = v[0].clone();
        for k in 2..v.len() {
            rows.push(RRow { region: genes.len(), snp: v[k].clone(), anno: a.get(k).cloned().unwrap_or_default(), weight: w.as_ref().map(|w| w.get(k).cloned().unwrap_or_default()),
                             chrom: String::new(), pos: 0, gi: 0, gi_prev: 0 });
        }
        if genes.contains(&gene) { return Err(format!("{gene} is duplicated in the group File\n")); }
        genes.push(gene);
    }
    if !chrom.is_empty() && info.is_none() {
        // the markers whose name starts with the chromosome, with or without "chr"
        let lower = chrom.to_ascii_lowercase();
        let mut nochr = String::new();
        let mut rest = chrom;
        let mut low = lower.as_str();
        while let Some(p) = low.find("chr") { nochr.push_str(&rest[..p]); rest = &rest[p + 3..]; low = &low[p + 3..]; }
        nochr.push_str(rest);
        let prefix = |s: &str| s.split(':').next().unwrap_or("").to_string();
        rows.sort_by(|a, b| prefix(&a.snp).as_bytes().cmp(prefix(&b.snp).as_bytes()));
        rows.retain(|r| { let p = prefix(&r.snp); p == chrom || p == nochr });
    }
    if !rows.is_empty() {
        if let Some(info) = info {
            rows.sort_by(|a, b| a.snp.as_bytes().cmp(b.snp.as_bytes()));
            let mut by_id: HashMap<&str, Vec<usize>> = HashMap::new();
            let mut by_id2: HashMap<&str, Vec<usize>> = HashMap::new();
            let has_id2 = info.rows.iter().any(|r| r.id2.is_some());
            for (k, r) in info.rows.iter().enumerate() {
                by_id.entry(r.id.as_str()).or_default().push(k);
                if let Some(i2) = &r.id2 { by_id2.entry(i2.as_str()).or_default().push(k); }
            }
            let mut merged: Vec<RRow> = Vec::with_capacity(rows.len());
            for r in rows {
                let first: Vec<Option<usize>> = match by_id.get(r.snp.as_str()) { Some(v) => v.iter().map(|&k| Some(k)).collect(), None => vec![None] };
                for f in first {
                    let second: Vec<Option<usize>> = if has_id2 { match by_id2.get(r.snp.as_str()) { Some(v) => v.iter().map(|&k| Some(k)).collect(), None => vec![None] } } else { vec![None] };
                    for s in second {
                        let Some(k) = f.or(s) else { continue };
                        let y = &info.rows[k];
                        merged.push(RRow { region: r.region, snp: r.snp.clone(), anno: r.anno.clone(), weight: r.weight.clone(), chrom: y.chrom.clone(), pos: y.pos, gi: y.gi, gi_prev: y.gi_prev });
                    }
                }
            }
            if info.numeric_chrom {
                merged.sort_by(|a, b| (a.chrom.parse::<u64>().unwrap_or(0), a.pos).cmp(&(b.chrom.parse::<u64>().unwrap_or(0), b.pos)));
            } else {
                merged.sort_by(|a, b| (a.chrom.as_bytes(), a.pos).cmp(&(b.chrom.as_bytes(), b.pos)));
            }
            rows = merged;
        }
    }
    if rows.is_empty() { return Ok(None); }
    if annos.is_empty() { return Err("At least one annotation is required\n".to_string()); }
    let anno_sets: Vec<Vec<String>> = annos.iter().map(|a| rsplit(a, &[';'], false)).collect();
    let mut out = Vec::with_capacity(genes.len());
    for (ri, name) in genes.iter().enumerate() {
        let mine: Vec<&RRow> = rows.iter().filter(|r| r.region == ri).collect();
        if mine.is_empty() {
            out.push(Region { name: name.clone(), snp: None, weight: Vec::new(), ind: Vec::new(), annos: Vec::new(), gi: Vec::new(), gi_prev: Vec::new() });
            continue;
        }
        let mut seen = std::collections::HashSet::new();
        if !mine.iter().all(|r| seen.insert(r.snp.as_str())) { return Err(format!("Please check RegionFile: in region {name}: duplicated SNPs exist.")); }
        let kept: Vec<usize> = (0..annos.len()).filter(|&q| mine.iter().any(|r| anno_sets[q].contains(&r.anno))).collect();
        let mut order: Vec<usize> = (0..mine.len()).filter(|&k| kept.iter().any(|&q| anno_sets[q].contains(&mine[k].anno))).collect();
        if info.is_none() {
            // order(as.numeric(<second field of the name>)): NA last, ties in the order they had
            let key = |k: usize| -> f64 { mine[k].snp.split(':').nth(1).map(as_numeric).unwrap_or(f64::NAN) };
            order.sort_by(|&a, &b| {
                let (x, y) = (key(a), key(b));
                match (x.is_nan(), y.is_nan()) { (true, true) => std::cmp::Ordering::Equal, (true, false) => std::cmp::Ordering::Greater, (false, true) => std::cmp::Ordering::Less, _ => x.partial_cmp(&y).unwrap() }
            });
        }
        out.push(Region {
            name: name.clone(),
            snp: Some(order.iter().map(|&k| mine[k].snp.clone()).collect()),
            weight: if per == 3 { order.iter().map(|&k| mine[k].weight.clone().unwrap_or_default()).collect() } else { vec!["0".to_string()] },
            ind: order.iter().map(|&k| kept.iter().map(|&q| anno_sets[q].contains(&mine[k].anno)).collect()).collect(),
            annos: kept.iter().map(|&q| annos[q].clone()).collect(),
            gi: order.iter().map(|&k| mine[k].gi).collect(),
            gi_prev: order.iter().map(|&k| mine[k].gi_prev).collect(),
        });
    }
    Ok(Some(out))
}

// ---------------------------------------------------------------- mainRegionInCPP

/// `imputeGenoAndFlip()`: whether the values were flipped to the other allele.
pub(crate) fn impute_flip(o: &Opts, g: &mut [f64], alt_freq: &mut f64, alt_counts: &mut f64, missing: &[usize], mut mac: f64) -> bool {
    let two_n = (2 * g.len()) as f64;
    let mut flip = false;
    if *alt_freq > 0.5 {
        flip = true;
        for x in g.iter_mut() { *x = 2.0 - *x; }
        *alt_freq = 1.0 - *alt_freq;
    }
    if !missing.is_empty() {
        let impute_g = match o.impute.as_str() { "best_guess" => (2.0 * *alt_freq).round(), "mean" => 2.0 * *alt_freq, _ => 0.0 };
        for &j in missing { g[j] = impute_g; }
        mac += impute_g * missing.len() as f64;
    }
    if o.zerod_cutoff > 0.0 && mac <= o.zerod_mac_cutoff {
        for x in g.iter_mut() { if x.abs() <= o.zerod_cutoff { *x = 0.0; } }
    }
    *alt_counts = accu(g);
    *alt_freq = *alt_counts / two_n;
    if flip {
        *alt_freq = 1.0 - *alt_freq;
        *alt_counts = two_n - *alt_counts;
    }
    flip
}

/// `std::to_string(x)` with the zeros at its end taken off.
fn to_string_stripped(x: f64) -> String { format!("{:.6}", x).trim_end_matches('0').to_string() }

/// `std::ostream << x`, also for a value that is not a number.
fn put_g(x: f64) -> String { if x.is_nan() { if x.is_sign_negative() { "-nan".to_string() } else { "nan".to_string() } } else { fmt_g(x) } }

/// `A * B` of Armadillo for `A` of `r` rows given as its rows and `B` of `c` columns given as its columns, by columns.
/// For two rows and columns or more this is OpenBLAS's `dgemm` (`ob::dgemm`), computed here
/// with the same sums: every element on its own, the inner dimension in the chunks of the
/// driver, each chunk one chain of fused multiply-adds (four accumulators for the rows in
/// whole fours of the last of an odd number of columns), added to the element in turn. The
/// rows are read where they lie, several elements are summed side by side, and the columns
/// are shared among the threads; no sum changes its order.
pub(crate) fn product(a_rows: &[Vec<f64>], b_cols: &[Vec<f64>], n: usize, threads: usize) -> Vec<f64> {
    let (r, c) = (a_rows.len(), b_cols.len());
    let mut out = vec![0.0f64; r * c];
    if r == 0 || c == 0 { return out; }
    if r == 1 {
        let b: Vec<f64> = b_cols.iter().flat_map(|v| v.iter().copied()).collect();
        gemv_into(true, n, c, &b, &a_rows[0], &mut out);
        return out;
    }
    if c == 1 {
        let mut a = vec![0.0f64; r * n];
        for (i, row) in a_rows.iter().enumerate() { for k in 0..n { a[i + k * r] = row[k]; } }
        gemv_into(false, r, n, &a, &b_cols[0], &mut out);
        return out;
    }
    let chunks = gemm_chunks(n);
    let fast = gemm_fma();
    let per = c.div_ceil(threads.clamp(1, c));
    let run = |j0: usize, cols: &mut [f64]| {
        #[cfg(target_arch = "x86_64")]
        {
            if fast {
                // SAFETY: the processor has AVX2 and FMA (gemm_fma())
                unsafe { gemm_cols_fma(a_rows, b_cols, &chunks, j0, cols) };
                return;
            }
        }
        let _ = fast;
        gemm_cols(a_rows, b_cols, &chunks, j0, cols);
    };
    if per >= c {
        run(0, &mut out);
    } else {
        std::thread::scope(|sc| {
            for (t, cols) in out.chunks_mut(per * r).enumerate() { let run = &run; sc.spawn(move || run(t * per, cols)); }
        });
    }
    out
}

/// The chunks of the inner dimension of OpenBLAS's level-3 driver for `dgemm` (256 at a
/// time while at least 512 remain; a remainder between 256 and 512 halved, in fours).
fn gemm_chunks(k: usize) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    let mut ls = 0;
    while ls < k {
        let mut min_l = k - ls;
        if min_l >= 512 { min_l = 256; } else if min_l > 256 { min_l = (min_l / 2).div_ceil(4) * 4; }
        v.push((ls, min_l));
        ls += min_l;
    }
    v
}

fn gemm_fma() -> bool {
    #[cfg(target_arch = "x86_64")]
    { is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") && std::env::var_os("SAIGE_FAST_PLAIN").is_none() }
    #[cfg(not(target_arch = "x86_64"))]
    { false }
}

/// The columns `j0 ..` of the product that `cols` holds (`r` values each); see [`product`].
#[inline(always)]
fn gemm_cols_body(a_rows: &[Vec<f64>], b_cols: &[Vec<f64>], chunks: &[(usize, usize)], j0: usize, cols: &mut [f64]) {
    let (r, c) = (a_rows.len(), b_cols.len());
    let m4 = r & !3;
    for (jj, col) in cols.chunks_mut(r).enumerate() {
        let j = j0 + jj;
        let last_odd = c & 1 == 1 && j == c - 1;
        for &(ls, ml) in chunks {
            let bb = &b_cols[j][ls..ls + ml];
            let mut i = 0;
            if last_odd {
                let l8 = ml & !7;
                while i < m4 {
                    let ai = &a_rows[i][ls..ls + ml];
                    let mut acc = [0.0f64; 4];
                    for l in 0..l8 { acc[l & 3] = ai[l].mul_add(bb[l], acc[l & 3]); }
                    for l in l8..ml { acc[0] = ai[l].mul_add(bb[l], acc[0]); }
                    col[i] += (acc[0] + acc[1]) + (acc[2] + acc[3]);
                    i += 1;
                }
            }
            while i + 4 <= r {
                let (a0, a1, a2, a3) = (&a_rows[i][ls..ls + ml], &a_rows[i + 1][ls..ls + ml], &a_rows[i + 2][ls..ls + ml], &a_rows[i + 3][ls..ls + ml]);
                let (mut s0, mut s1, mut s2, mut s3) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for l in 0..ml {
                    let x = bb[l];
                    s0 = a0[l].mul_add(x, s0); s1 = a1[l].mul_add(x, s1); s2 = a2[l].mul_add(x, s2); s3 = a3[l].mul_add(x, s3);
                }
                col[i] += s0; col[i + 1] += s1; col[i + 2] += s2; col[i + 3] += s3;
                i += 4;
            }
            while i < r {
                let ai = &a_rows[i][ls..ls + ml];
                let mut s = 0.0f64;
                for l in 0..ml { s = ai[l].mul_add(bb[l], s); }
                col[i] += s;
                i += 1;
            }
        }
    }
}

fn gemm_cols(a_rows: &[Vec<f64>], b_cols: &[Vec<f64>], chunks: &[(usize, usize)], j0: usize, cols: &mut [f64]) { gemm_cols_body(a_rows, b_cols, chunks, j0, cols) }

/// # Safety
/// The processor must have AVX2 and FMA.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn gemm_cols_fma(a_rows: &[Vec<f64>], b_cols: &[Vec<f64>], chunks: &[(usize, usize)], j0: usize, cols: &mut [f64]) { gemm_cols_body(a_rows, b_cols, chunks, j0, cols) }

/// The beta weights of `mainRegionInCPP()`: `boost::math::pdf(beta_dist, MAF)` with
/// `beta_dist(weights.beta)` made at the start of each region (`fast_boost::v190::native`, Boost
/// 1.90 in `long double` through glibc 2.31's x87 functions, on this processor's own x87
/// instructions on x86-64, as SAIGE's are: docs/SAIGE_NOTES.md, section 12). The densities are
/// kept, as a frequency comes back for many markers.
struct BetaWeights { dist: fast_boost::v190::native::BetaDistribution, seen: std::sync::Mutex<HashMap<u64, f64>> }

impl BetaWeights {
    /// The distribution, or the message of Boost's constructor.
    fn new(a: f64, b: f64) -> Result<BetaWeights, String> {
        Ok(BetaWeights { dist: fast_boost::v190::native::BetaDistribution::new(a, b)?, seen: Default::default() })
    }

    /// The density at `x`, or the message of Boost's exception.
    fn pdf(&self, x: f64) -> Result<f64, String> {
        if let Some(&v) = self.seen.lock().unwrap().get(&x.to_bits()) { return Ok(v); }
        let v = self.dist.pdf(x)?;
        self.seen.lock().unwrap().insert(x.to_bits(), v);
        Ok(v)
    }
}

/// The error of `--exact` at a conditional test SAIGE computes from values it never set, with
/// the test it stops at.
fn exact_err(e: String, what: &str) -> String { if e == super::COND_SPA_UNSET { format!("{what}: {e}") } else { e } }

/// The weight of a pseudo-marker of ultra-rare markers in its row of the conditioning
/// (`G1tilde_P_G2tilde_Weighted_Mat`) when the group file gives the weights: SAIGE 1.5.3 never
/// sets it (`double w0;`, set only for weights from the frequency), and its build reads 0. Here
/// it is 1, the weight R gives that pseudo-marker in the test itself (`AnnoWeights`); the SKAT-O
/// tests of the cells that hold it are announced. With `--exact` it is 0, as SAIGE's build reads
/// it, which gives SAIGE's bytes in every case of the validation.
fn ur_w0_custom(exact: bool) -> f64 { if exact { 0.0 } else { 1.0 } }

/// A corrected test of a region (`notes` of `RegionOut`): a marker or pseudo-marker of
/// ultra-rare markers by its name, the BURDEN test of a cell (region, annotation, cut-off as the
/// region file prints it; also a cell that repeats a corrected test), or the region's Cauchy line
/// of the BURDEN tests, which combines a corrected test (by the region's name).
enum Note { Marker(String), Burden(String), BurdenCauchy(String), Er(String, usize) }

/// With `--exact`, the largest identity matrix `diag(Phi)` of a SKAT-O test of one marker
/// (section 14 of docs/SAIGE_NOTES.md) that is built as SAIGE builds it: 64 GiB.
pub(crate) const DIAG_LIMIT_BYTES: f64 = 68719476736.0;

/// A corrected SKAT-O test: the weight of the ultra-rare markers' pseudo-marker in the
/// conditioning, the BURDEN effect of a conditional test of one marker (quantitative trait),
/// the Cauchy line of a region that combines corrected tests, or `Phi_cond` of a conditional
/// test of more than one marker (binary trait). The order gives the index of the counts.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum SkFix { UrWeight, Beta1, Cauchy, PhiCond }

/// `CCT_cpp()`.
fn cct_cpp(p: &[f64]) -> Result<f64, String> {
    let np = p.len();
    if p.iter().any(|&v| !(v <= 1.0 && v >= 0.0)) { return Err("a p-value outside 0 to 1 in the Cauchy combination (SAIGE ends here as well)".to_string()); }
    if p.iter().any(|&v| v == 1.0) {
        let minp = p.iter().copied().fold(f64::INFINITY, f64::min);
        return Ok(1.0f64.min(minp * np as f64));
    }
    let weight = 1.0 / np as f64;
    let pi = std::f64::consts::PI;
    let small: Vec<f64> = p.iter().filter(|&&v| v < 1e-16).map(|&v| (weight / v) / pi).collect();
    let rest: Vec<f64> = p.iter().filter(|&&v| !(v < 1e-16)).map(|&v| fast_libm::v231::tan((0.5 - v) * pi) * weight).collect();
    let stat = if small.is_empty() { accu(&rest) } else { accu(&small) + accu(&rest) };
    Ok(if stat > 1e15 { (1.0 / stat) / pi } else { fast_boost::v190::cauchy_cdf(stat, 0.0, 1.0, true)? })
}

/// `CCT()` of R through `get_CCT_pvalue()`: the values that are NA are left out; NA without any.
fn cct_r(p: &[Option<f64>]) -> Result<Option<f64>, String> {
    let p: Vec<f64> = p.iter().flatten().copied().collect();
    if p.is_empty() { return Ok(None); }
    if p.iter().any(|v| v.is_nan()) { return Err("Cannot have NAs in the p-values!".to_string()); }
    if p.iter().any(|&v| !(0.0..=1.0).contains(&v)) { return Err("All p-values must be between 0 and 1!".to_string()); }
    if p.iter().any(|&v| v == 0.0) { return Ok(Some(0.0)); }
    let len = p.len() as f64;
    if p.iter().any(|&v| v == 1.0) { return Ok(Some(1.0f64.min(p.iter().copied().fold(f64::INFINITY, f64::min) * len))); }
    let w = 1.0 / len;
    let pi = std::f64::consts::PI;
    let tan_of = |v: f64| w * fast_libm::v231::tan((0.5 - v) * pi);
    let small: Vec<f64> = p.iter().filter(|&&v| v < 1e-16).map(|&v| (w / v) / pi).collect();
    let stat = if small.is_empty() {
        rsum(&p.iter().map(|&v| tan_of(v)).collect::<Vec<f64>>(), false)
    } else {
        rsum(&small, false) + rsum(&p.iter().filter(|&&v| !(v < 1e-16)).map(|&v| tan_of(v)).collect::<Vec<f64>>(), false)
    };
    Ok(Some(if stat > 1e15 { (1.0 / stat) / pi } else { 1.0 - pcauchy(stat, 0.0, 1.0, true, false) }))
}

/// `g - XXVX_inv * (XV * g)` in place (`getadjG()`, and the burden of a cell in
/// `mainRegionInCPP()`): with the intercept alone XV is one row, and Armadillo then takes the
/// column as the matrix, BLAS's dgemv of it transposed, another order of the sum.
pub(crate) fn adj_dense(m: &Model, col: &mut [f64]) {
    let (p, n) = (m.p, m.n);
    let mut t = vec![0.0f64; p];
    if p == 1 { gemv_into(true, n, 1, col, &m.xv, &mut t) } else { gemv_into(false, p, n, &m.xv, col, &mut t) }
    let mut u = vec![0.0f64; n];
    gemv_into(false, n, p, &m.xxvx_inv, &t, &mut u);
    for k in 0..n { col[k] -= u[k]; }
}

/// What `mainRegionInCPP()` hands back and writes.
struct RegionOut {
    q0: usize,
    qam: usize,
    /// the p-value of every marker and pseudo-marker, "NA" when it was not tested
    pval: Vec<String>,
    tstat_flip: Vec<f64>,
    gy: Vec<f64>,
    maf: Vec<f64>,
    /// 1 a marker tested by itself, 2 one collapsed with the other ultra-rare ones
    indicator: Vec<u8>,
    /// (q0 + qam) rows of qam values
    anno_maf: Vec<Vec<u8>>,
    mac_group: Vec<f64>,
    mac_case: Vec<f64>,
    mac_ctrl: Vec<f64>,
    num_rare: Vec<f64>,
    num_ur: Vec<f64>,
    /// per cell (annotation and cut-off) the burden of every sample
    geno_sum: Vec<Vec<f64>>,
    var_mat: Vec<f64>,
    i1: usize,
    /// per annotation: the place of the first cut-off that is at least the largest frequency
    q_maf_for_anno: Vec<usize>,
    iswrite: bool,
    /// the lines of the single-variant file
    single: String,
    /// the lines of the BURDEN file
    burden: String,
    /// with conditioning markers: `G1tilde_P_G2tilde_Weighted_Mat` of SKAT-O, q x qc by columns
    g1w: Vec<f64>,
    /// the tests whose conditional saddlepoint approximation was corrected
    /// the corrected tests, announced when the region's lines are written (`emit` in `run()`)
    notes: Vec<Note>,
}

struct Tested { beta: f64, se: f64, tstat: f64, var: f64, pval: String, pval_na: String, conv: bool, gy: f64, p1: Vec<f64>, p2: Vec<f64>, cond: Option<super::cond::CondOut>, er: Option<usize> }

// ---------------------------------------------------------------- the worker threads

/// What a thread keeps between jobs: the vectors of the tests, the bytes of a marker, its carriers.
#[derive(Default)]
struct Scratch { work: Work, raw: Vec<u8>, hits: Vec<(usize, u8)> }

type Task<'s> = Box<dyn FnOnce(&mut Scratch) + Send + 's>;

/// A job for the workers, and what it hands back.
type PoolJob<'s, R> = Box<dyn FnOnce(&mut Scratch) -> R + Send + 's>;

/// The worker threads of the set tests. They live as long as the run, each with what it keeps
/// between jobs; a job goes to the first that is free, and its result comes back to the thread
/// that gave it out, which takes the results in the order of the jobs. With one thread there are
/// no workers and the jobs run where they are given out.
struct Pool<'s> {
    send: Option<std::sync::mpsc::Sender<Task<'s>>>,
    /// how many jobs may be out before their results are taken
    ahead: usize,
    here: std::cell::RefCell<Scratch>,
}

impl<'s> Pool<'s> {
    fn new<'scope>(sc: &'scope std::thread::Scope<'scope, 's>, threads: usize) -> Pool<'s> {
        let mut send = None;
        if threads > 1 {
            let (tx, rx) = std::sync::mpsc::channel::<Task<'s>>();
            let rx = Arc::new(std::sync::Mutex::new(rx));
            for _ in 0..threads {
                let rx = rx.clone();
                sc.spawn(move || {
                    let mut s = Scratch::default();
                    loop {
                        let task = rx.lock().expect("the queue of the workers").recv();
                        let Ok(task) = task else { break };
                        task(&mut s);
                    }
                });
            }
            send = Some(tx);
        }
        Pool { send, ahead: 2 * threads.max(1), here: Default::default() }
    }

    /// The jobs `next` gives, until it gives none, run on the workers; their results handed to
    /// `take` in the order of the jobs, until it returns false or an error.
    fn in_order<R: Send + 's>(&self, mut next: impl FnMut() -> Option<PoolJob<'s, R>>, mut take: impl FnMut(R) -> Result<bool, String>) -> Result<(), String> {
        let Some(send) = &self.send else {
            let mut s = self.here.borrow_mut();
            while let Some(job) = next() { if !take(job(&mut s))? { break; } }
            return Ok(());
        };
        let gone = || "a worker thread ended early".to_string();
        let (back, results) = std::sync::mpsc::channel::<(usize, std::thread::Result<R>)>();
        let mut held: std::collections::VecDeque<Option<std::thread::Result<R>>> = std::collections::VecDeque::new();
        let (mut given, mut taken, mut more) = (0usize, 0usize, true);
        loop {
            while more && given - taken < self.ahead {
                let Some(job) = next() else { more = false; break };
                let (back, k) = (back.clone(), given);
                let task: Task<'s> = Box::new(move |s: &mut Scratch| {
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| job(s)));
                    let _ = back.send((k, r));
                });
                send.send(task).map_err(|_| gone())?;
                held.push_back(None);
                given += 1;
            }
            if taken == given { return Ok(()); }
            if let Some(r) = held.front_mut().and_then(Option::take) {
                held.pop_front();
                taken += 1;
                let r = r.unwrap_or_else(|p| std::panic::resume_unwind(p));
                if !take(r)? { return Ok(()); }
                continue;
            }
            let (k, r) = results.recv().map_err(|_| gone())?;
            held[k - taken] = Some(r);
        }
    }
}

// ---------------------------------------------------------------- a marker of a region

/// What `mainRegionInCPP()` keeps from one region to the next.
struct State {
    /// `m_flagSparseGRM_cur`
    flag_cur: bool,
    /// `N_case` and `N_ctrl` as the last marker tested by itself left them
    n_case_last: f64,
    n_ctrl_last: f64,
}

/// A marker of a region as a worker leaves it: read, filled in and flipped, filtered, weighted
/// and tested, as `mainRegionInCPP()` handles it before it adds it to the sets of the region.
struct Marker { chr: String, pos: String, id: String, allele1: String, allele2: String, alt_freq: f64, alt_counts: f64, missing_rate: f64, maf: f64, info: f64, kept: Option<Kept> }

/// A marker that passes the filters.
struct Kept {
    flip: bool,
    mac: f64,
    /// its weight in the burden of a set
    w0: f64,
    /// the samples whose value is not 0, in the order of the model, and their values
    nonzero: Vec<usize>,
    g1: Vec<f64>,
    /// for a marker above `MACCutoff_to_CollapseUltraRare`: its own test
    own: Option<Own>,
}

struct Own {
    /// the switch of the sparse matrix for its test
    flag: bool,
    /// `None` where the markers are not tested by themselves (BURDEN without `is_single_in_groupTest`)
    tested: Option<Tested>,
    grp: Grp,
}

/// A marker among the cases and among the controls (binary traits), as SAIGE takes it from the
/// vector of each group: the sums, the means, the samples with two copies and with one.
#[derive(Default)]
struct Grp { sum_case: f64, sum_ctrl: f64, mean_case: f64, mean_ctrl: f64, n_case: f64, n_ctrl: f64, case_hom: f64, case_het: f64, ctrl_hom: f64, ctrl_het: f64 }

/// The values of a marker after `imputeGenoAndFlip()`: those of every sample, or for a PLINK 1
/// marker whose values are whole numbers the value of each code, the codes read from its bytes.
enum Vals<'r> { All(&'r [f64]), Codes(&'r [u8], &'r PlinkSamples, [f64; 4]) }

/// The samples whose value is not 0, and their values.
pub(crate) fn carriers(g: &[f64]) -> (Vec<usize>, Vec<f64>) {
    let nonzero: Vec<usize> = (0..g.len()).filter(|&i| g[i] != 0.0).collect();
    let g1 = nonzero.iter().map(|&i| g[i]).collect();
    (nonzero, g1)
}

/// `imputeGenoAndFlip()` for a PLINK 1 marker, on the value of each of its four codes (the
/// three genotypes, flipped where the frequency is above 0.5, and the value that replaces a
/// missing one): the values and whether they were flipped, with the count and frequency SAIGE
/// sums over all samples. Sums of whole numbers are exact in any order; `None` when a value is
/// not a whole number (`mean` imputation of missing genotypes), and the values of all samples are
/// then summed in SAIGE's order.
fn impute_flip_codes(o: &Opts, alt_first: bool, counts: &[usize; 4], alt_freq: &mut f64, alt_counts: &mut f64, mut mac: f64) -> Option<([f64; 4], bool)> {
    let two_n = (2 * counts.iter().sum::<usize>()) as f64;
    let mut val: [f64; 4] = if alt_first { [2.0, -1.0, 1.0, 0.0] } else { [0.0, -1.0, 1.0, 2.0] };
    let mut af = *alt_freq;
    let mut flip = false;
    if af > 0.5 {
        flip = true;
        for x in val.iter_mut() { *x = 2.0 - *x; }
        af = 1.0 - af;
    }
    if counts[1] > 0 {
        let impute_g = match o.impute.as_str() { "best_guess" => (2.0 * af).round(), "mean" => 2.0 * af, _ => 0.0 };
        val[1] = impute_g;
        mac += impute_g * counts[1] as f64;
    }
    if o.zerod_cutoff > 0.0 && mac <= o.zerod_mac_cutoff {
        for x in val.iter_mut() { if x.abs() <= o.zerod_cutoff { *x = 0.0; } }
    }
    if (0..4).any(|c| counts[c] > 0 && val[c].fract() != 0.0) { return None; }
    let mut ac = 0.0f64;
    for c in 0..4 { if counts[c] > 0 { ac += counts[c] as f64 * val[c]; } }
    af = ac / two_n;
    if flip {
        af = 1.0 - af;
        ac = two_n - ac;
    }
    (*alt_freq, *alt_counts) = (af, ac);
    Some((val, flip))
}

/// The cells (annotation and cut-off) of a region whose ultra-rare markers are collapsed into
/// one pseudo-marker: what its job hands back.
struct UrCell {
    /// the burden of the cell, with the pseudo-marker added
    col: Vec<f64>,
    count: f64,
    /// `None`: no sample carries one of the markers
    found: Option<UrFound>,
}

/// `w0` is the weight of the pseudo-marker (NaN with the weights of a group file, which SAIGE never sets).
struct UrFound { alt_freq: f64, alt_counts: f64, maf: f64, mac: f64, flip: bool, w0: f64, grp: Grp, tested: Option<(bool, Tested)> }

struct Tester<'a> {
    ctx: Ctx<'a>,
    g: &'a GroupOpts,
    /// the cut-offs of the frequency, with those of `--maxMAC_in_groupTest`
    max_maf: Vec<f64>,
    max_maf_limit: f64,
    burden: bool,
    single: bool,
    /// the conditioning markers (`--condition`)
    cond: Option<SetCond>,
}

/// The conditioning markers as the set tests use them, beside what the single-variant tests use
/// (`Ctx::cond`).
struct SetCond {
    qc: usize,
    /// `w0G2Vec_cond` of `mainRegionInCPP()`: `--weights_for_condition`, or the beta density of
    /// each marker's frequency (25 for a marker not read, with the default weights)
    w: Vec<f64>,
    /// `m_VarInvMat_cond / w0G2Mat_cond`: qc x qc by columns
    adj: Vec<f64>,
    /// `m_Tstat_cond % w0G2Vec_cond`
    tw: Vec<f64>,
    /// a binary trait: what `SAIGE.Region()` scales the conditioning of SKAT-O with
    bin: Option<BinCond>,
}

/// `scalefactor_G2_cond`, `VarInvMat_G2_cond_scaled` and `Tstat_G2_cond * G2_Weight_cond`, set
/// once before the regions (`get_newPhi_scaleFactor()`, `assignConditionFactors_scalefactor()`).
struct BinCond { sf_sqrt: Vec<f64>, var_inv: Matrix, tw: Matrix }

/// `A * B` of Armadillo for dense matrices by columns, `A` r x k and `B` k x c, or with `tb`
/// `A * B.t()` for `B` c x k (`glue_times::apply`): for a row vector `A` and for a column `B`
/// `gemv` (`gemv_into`: Armadillo's own loops for a square matrix up to 4 x 4, else BLAS), for
/// square matrices of one order up to 4 Armadillo's own loops (`gemm_emul_tinysq`: each element
/// summed from the first product to the last), else BLAS's `dgemm`.
fn arma_mul(a: &[f64], r: usize, k: usize, b: &[f64], c: usize, tb: bool) -> Vec<f64> {
    let mut out = vec![0.0f64; r * c];
    if r == 0 || c == 0 { return out; }
    if !tb {
        if r == 1 { gemv_into(true, k, c, b, a, &mut out); }
        else if c == 1 { gemv_into(false, r, k, a, b, &mut out); }
        else if r == k && k == c && r <= 4 {
            for j in 0..c { gemv_into(false, r, r, a, &b[j * k..(j + 1) * k], &mut out[j * r..(j + 1) * r]); }
        } else {
            fast_openblas::v0334::dgemm(b'N', b'N', r, c, k, 1.0, a, r, b, k, 0.0, &mut out, r);
        }
    } else if r == 1 { gemv_into(false, c, k, b, a, &mut out); }
    else if c == 1 { gemv_into(false, r, k, a, b, &mut out); }
    else if r == k && k == c && r <= 4 {
        for j in 0..c {
            let bj: Vec<f64> = (0..k).map(|l| b[j + l * c]).collect();
            gemv_into(false, r, r, a, &bj, &mut out[j * r..(j + 1) * r]);
        }
    } else {
        fast_openblas::v0334::dgemm(b'N', b'T', r, c, k, 1.0, a, r, b, c, 0.0, &mut out, r);
    }
    out
}

/// What the set tests take from the conditioning markers (`mainRegionInCPP()`), and for a binary
/// trait what `SPAGMMATtest()` sets up before the regions: `get_newPhi_scaleFactor()` on the
/// conditioning markers weighted as `RegionSetUpConditional_binary_InCPP()` weights them, then
/// `pinv(((D * VarMat) * D) % (G2_Weight * G2_Weight'))` with `D` the diagonal matrix of the
/// square roots of the scale factors.
fn set_cond(m: &Model, o: &Opts, c: &super::cond::Cond, beta: &BetaWeights, tol: f64) -> Result<SetCond, String> {
    let qc = c.q;
    let custom = o.weights_cond.as_ref().filter(|w| !w.iter().all(|&x| x == 0.0));
    let w: Vec<f64> = match custom { Some(wc) => wc.clone(), None => c.maf.iter().map(|&f| beta.pdf(f)).collect::<Result<_, _>>()? };
    // w0G2Mat_cond = w * w' (one product each)
    let ww = |a: &[f64]| -> Vec<f64> { let mut x = vec![0.0f64; qc * qc]; for j in 0..qc { for i in 0..qc { x[i + j * qc] = a[i] * a[j]; } } x };
    let w_mat = ww(&w);
    let adj: Vec<f64> = (0..qc * qc).map(|k| c.var_inv[k] / w_mat[k]).collect();
    let tw: Vec<f64> = (0..qc).map(|k| c.tstat[k] * w[k]).collect();
    let bin = if !m.binary { None } else {
        let mut phi: Vec<f64> = (0..qc * qc).map(|k| w_mat[k] * c.var_mat[k]).collect();
        let p_new: Vec<f64> = c.pvals.iter().map(|p| str_to_log(p).unwrap_or(f64::NAN)).collect();
        let sf = new_phi(m, tol, c.qsum, &c.gsum, &p_new, &c.tstat, &mut phi)?;
        let mut d = vec![0.0f64; qc * qc];
        for i in 0..qc { d[i + i * qc] = sf[i].sqrt(); }
        let dv = arma_mul(&d, qc, qc, &c.var_mat, qc, false);
        let dvd = arma_mul(&dv, qc, qc, &d, qc, false);
        let g2 = ww(&c.w);
        let scaled: Vec<f64> = (0..qc * qc).map(|k| dvd[k] * g2[k]).collect();
        let var_inv = fast_openblas::v0334::arma156::pinv(qc, &scaled).map_err(|e| e.to_string())?;
        let tw_r: Vec<f64> = (0..qc).map(|k| c.tstat[k] * c.w[k]).collect();
        Some(BinCond { sf_sqrt: sf.iter().map(|&x| x.sqrt()).collect(), var_inv: Matrix::new(qc, qc, var_inv), tw: Matrix::new(qc, 1, tw_r) })
    };
    Ok(SetCond { qc, w, adj, tw, bin })
}

impl Tester<'_> {
    /// The variance ratio of a marker, and the switch of the sparse matrix SAIGE sets before it.
    fn ratio(&self, mac: f64) -> Result<(f64, bool), String> {
        let flag = if mac > self.ctx.o.cate_min.last().copied().unwrap_or(f64::NAN) { false } else { self.ctx.sigma.is_some() };
        Ok((self.ctx.var_ratio(mac, flag, false)?, flag))
    }

    /// `Unified_getMarkerPval()` as the set tests call it, for a marker given by the samples whose
    /// value is not 0 and their values: the test, and with `vectors` the two vectors of the
    /// covariance. It runs on any thread; a further step of a test, after its p-value, has its
    /// place here.
    #[allow(clippy::too_many_arguments)]
    fn test(&self, nonzero: &[usize], g1: &[f64], sparse: bool, ratio: f64, er: bool, vectors: bool, work: &mut Work) -> Result<Tested, String> {
        let (m, n) = (self.ctx.m, self.ctx.m.n);
        let zero = || -> Vec<usize> {
            let mut z = Vec::with_capacity(n - nonzero.len());
            let mut j = 0;
            for i in 0..n { if j < nonzero.len() && nonzero[j] == i { j += 1; } else { z.push(i); } }
            z
        };
        let pvl = self.ctx.marker_pval(g1, nonzero, &zero, er, false, sparse, ratio, work)?;
        // the inputs of a corrected conditional approximation, named by its statistic (any thread)
        #[cfg(feature = "cond_dump")]
        if let Some(c) = &pvl.cond { if c.corrected { super::cond::dump(&format!("set_{:016x}", c.tstat.to_bits()), &work.adj, &m.mu, c, pvl.sc.var2, nonzero); } }
        let (mut gy, mut p1, mut p2) = (0.0, Vec::new(), Vec::new());
        if vectors {
            if !sparse {
                let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
                self.ctx.adj_g(g1, nonzero, &mut prod, &mut gt);
                (work.prod, work.adj) = (prod, gt);
            }
            let gt = &work.adj;
            if m.binary { gy = dot(gt, &m.y); }
            let s = ratio.sqrt();
            p1 = gt.iter().map(|&v| s * v).collect();
            p2 = if sparse { work.pcg.solution().iter().map(|&v| s * v).collect() } else { (0..n).map(|i| s * (gt[i] * m.mu2[i] * m.tau[0])).collect() };
        }
        Ok(Tested { beta: pvl.sc.beta, se: pvl.sc.se, tstat: pvl.sc.tstat, var: pvl.sc.var1, pval: pvl.text, pval_na: pvl.nospa, conv: pvl.converged, gy, p1, p2, cond: pvl.cond, er: pvl.er })
    }

    /// A marker among the cases and the controls, from the values of all samples (in SAIGE's order).
    fn groups_all(&self, g: &[f64]) -> Grp {
        let m = self.ctx.m;
        let (d_case, d_ctrl): (Vec<f64>, Vec<f64>) = (m.case_idx.iter().map(|&i| g[i]).collect(), m.ctrl_idx.iter().map(|&i| g[i]).collect());
        let hom = |d: &[f64]| d.iter().filter(|&&x| x <= 2.0 && x >= 1.5).count() as f64;
        let het = |d: &[f64]| d.iter().filter(|&&x| x < 1.5 && x >= 0.5).count() as f64;
        let more = self.ctx.o.more;
        Grp {
            sum_case: accu(&d_case), sum_ctrl: accu(&d_ctrl), mean_case: mean(&d_case), mean_ctrl: mean(&d_ctrl), n_case: d_case.len() as f64, n_ctrl: d_ctrl.len() as f64,
            case_hom: if more { hom(&d_case) } else { 0.0 }, case_het: if more { het(&d_case) } else { 0.0 },
            ctrl_hom: if more { hom(&d_ctrl) } else { 0.0 }, ctrl_het: if more { het(&d_ctrl) } else { 0.0 },
        }
    }

    /// The same from the samples whose value is not 0, for values that are whole numbers: their
    /// sums are exact in any order, and `arma::mean` is the sum over the number of samples (0 for none).
    fn groups_whole(&self, nonzero: &[usize], g1: &[f64]) -> Grp {
        let m = self.ctx.m;
        let (mut sum, mut hom, mut het) = ([0.0f64; 3], [0.0f64; 3], [0.0f64; 3]);
        for (&i, &x) in nonzero.iter().zip(g1) {
            let k = self.ctx.group[i] as usize;
            sum[k] += x;
            if x <= 2.0 && x >= 1.5 { hom[k] += 1.0; }
            if x < 1.5 && x >= 0.5 { het[k] += 1.0; }
        }
        let mean_of = |s: f64, len: usize| if len == 0 { 0.0 } else { s / len as f64 };
        let (nc, nt) = (m.case_idx.len(), m.ctrl_idx.len());
        Grp { sum_case: sum[1], sum_ctrl: sum[0], mean_case: mean_of(sum[1], nc), mean_ctrl: mean_of(sum[0], nt), n_case: nc as f64, n_ctrl: nt as f64, case_hom: hom[1], case_het: het[1], ctrl_hom: hom[0], ctrl_het: het[0] }
    }

    /// One marker of a region, on any thread: the reading or decoding, `imputeGenoAndFlip()`, the
    /// filters, the weight and the test. `None` at the end of the genotype file.
    fn marker(&self, f: Fetched, wi: Option<f64>, beta: &BetaWeights, s: &mut Scratch) -> Result<Option<Marker>, String> {
        let (o, n) = (self.ctx.o, self.ctx.m.n);
        let two_n = (2 * n) as f64;
        let Scratch { work, raw, hits } = s;
        let (mut v, plink) = match f {
            Fetched::Job(job) => (job()?, None),
            Fetched::Plink { p, gi, held } => {
                raw.resize(p.bpm, 0);
                p.fill(&held, raw)?;
                let b = p.bim.get(gi as usize).ok_or("a marker outside the fileset")?;
                let counts = p.samples.counts(raw);
                let (alt_freq, missing_rate) = p.freq(&counts);
                let (a1, a2) = if p.alt_first { (&b.a6, &b.a5) } else { (&b.a5, &b.a6) };
                let v = Variant { chr: b.chr.clone(), pos: b.pos.to_string(), id: b.id.clone(), allele1: a1.clone(), allele2: a2.clone(), alt_freq, alt_counts: 0.0, missing_rate, info: 1.0, g: Vec::new(), missing: Vec::new() };
                (v, Some((p, counts, gi as usize)))
            }
        };
        let (mut alt_freq, mut alt_counts) = (v.alt_freq, v.alt_counts);
        let maf0 = alt_freq.min(1.0 - alt_freq);
        let mac0 = maf0 * 2.0 * n as f64 * (1.0 - v.missing_rate);
        // imputeGenoAndFlip(): by the value of each code where the values are whole numbers
        let mut codes = None;
        if let Some((p, counts, gi)) = &plink {
            match impute_flip_codes(o, p.alt_first, counts, &mut alt_freq, &mut alt_counts, mac0) {
                Some((val, flip)) => codes = Some((val, flip)),
                None => { let d = p.dense(raw, &p.bim[*gi]); (v.g, v.missing) = (d.g, d.missing); }
            }
        }
        let flip = match codes { Some((_, flip)) => flip, None => impute_flip(o, &mut v.g, &mut alt_freq, &mut alt_counts, &v.missing, mac0) };
        let maf = alt_freq.min(1.0 - alt_freq);
        let mac = alt_counts.min(two_n - alt_counts);
        let pass = !(v.missing_rate > o.max_missing || maf > self.max_maf_limit || maf < o.min_maf || mac < o.min_mac || v.info < o.min_info);
        let kept = if !pass { None } else {
            let vals = match (&plink, codes) { (Some((p, _, _)), Some((val, _))) => Vals::Codes(raw.as_slice(), &p.samples, val), _ => Vals::All(&v.g) };
            Some(self.kept(vals, hits, flip, maf, mac, wi, beta, work).map_err(|e| exact_err(e, &format!("marker {}", v.id)))?)
        };
        Ok(Some(Marker { chr: v.chr, pos: v.pos, id: v.id, allele1: v.allele1, allele2: v.allele2, alt_freq, alt_counts, missing_rate: v.missing_rate, maf, info: v.info, kept }))
    }

    /// A marker that passes the filters: its weight, its carriers, and, above the cut-off of the
    /// ultra-rare markers, its test.
    #[allow(clippy::too_many_arguments)]
    fn kept(&self, vals: Vals, hits: &mut Vec<(usize, u8)>, flip: bool, maf: f64, mac: f64, wi: Option<f64>, beta: &BetaWeights, work: &mut Work) -> Result<Kept, String> {
        let (m, o) = (self.ctx.m, self.ctx.o);
        let w0 = match wi { Some(w) => w, None => beta.pdf(maf)? };
        let (nonzero, g1) = match &vals {
            Vals::All(g) => carriers(g),
            Vals::Codes(raw, samples, val) => {
                let keep: [bool; 4] = std::array::from_fn(|c| val[c] != 0.0);
                let most = if val[0] == 0.0 { 0 } else { 3 };
                samples.with_codes(raw, keep, most, hits);
                (hits.iter().map(|h| h.0).collect(), hits.iter().map(|h| val[h.1 as usize]).collect())
            }
        };
        let own = if mac > self.g.mac_cutoff {
            let (ratio, flag) = self.ratio(mac)?;
            let tested = if !self.burden || self.single { Some(self.test(&nonzero, &g1, flag, ratio, mac <= o.max_mac_er && m.binary, !self.burden, work)?) } else { None };
            let grp = if !m.binary { Grp::default() } else { match &vals { Vals::All(g) => self.groups_all(g), Vals::Codes(..) => self.groups_whole(&nonzero, &g1) } };
            Some(Own { flag, tested, grp })
        } else { None };
        Ok(Kept { flip, mac, w0, nonzero, g1, own })
    }

    /// The ultra-rare markers of a cell (annotation and cut-off) as one pseudo-marker, on any
    /// thread: added to the burden of the cell (`col`, and `count`), and tested.
    #[allow(clippy::too_many_arguments)]
    fn ur_cell(&self, mut ur: Vec<f64>, mut col: Vec<f64>, now: Vec<f64>, mut count: f64, custom: bool, equal: bool, beta: &BetaWeights, work: &mut Work) -> Result<UrCell, String> {
        let (m, o, n) = (self.ctx.m, self.ctx.o, self.ctx.m.n);
        let nz0: Vec<usize> = (0..n).filter(|&k| ur[k] != 0.0).collect();
        if nz0.is_empty() { return Ok(UrCell { col, count, found: None }); }
        let mut alt_freq = mean(&ur) / 2.0;
        let mut alt_counts = accu(&ur);
        let maf = alt_freq.min(1.0 - alt_freq);
        let mac = maf * 2.0 * n as f64 * (1.0 - 0.0);
        let flip = impute_flip(o, &mut ur, &mut alt_freq, &mut alt_counts, &[], mac);
        let mut w0 = f64::NAN;
        if custom {
            for &k in &nz0 { col[k] += ur[k]; count += now[k]; }
        } else {
            w0 = beta.pdf(maf)?;
            for &k in &nz0 { col[k] += ur[k] * w0; count += ur[k]; }
        }
        if !self.burden { adj_dense(m, &mut col); }
        let grp = if m.binary { self.groups_all(&ur) } else { Grp::default() };
        let tested = if !self.burden || self.single {
            let (ratio, flag) = self.ratio(mac)?;
            let er = mac <= o.max_mac_er && m.binary && (!custom || equal);
            let (nonzero, g1) = carriers(&ur);
            Some((flag, self.test(&nonzero, &g1, flag, ratio, er, !self.burden, work)?))
        } else { None };
        Ok(UrCell { col, count, found: Some(UrFound { alt_freq, alt_counts, maf, mac, flip, w0, grp, tested }) })
    }

    /// The BURDEN test of a cell, on any thread: `None` for a cell without a carrier or below
    /// `minGroupMAC_in_BurdenTest`.
    fn burden_cell(&self, gs: &[f64], alt_counts: f64, custom: bool, equal: bool, work: &mut Work) -> Result<Option<(bool, Tested)>, String> {
        let (m, o, n) = (self.ctx.m, self.ctx.o, self.ctx.m.n);
        let alt_freq = alt_counts / (2 * n) as f64;
        let mac = if alt_freq > 1.0 { n as f64 } else { alt_freq.min(1.0 - alt_freq) * 2.0 * n as f64 };
        if !(gs.iter().any(|&x| x != 0.0) && mac >= self.g.min_group_mac) { return Ok(None); }
        let (ratio, flag) = self.ratio(mac)?;
        let er = mac <= o.max_mac_er && m.binary && (!custom || equal);
        let (nonzero, g1) = carriers(gs);
        Ok(Some((flag, self.test(&nonzero, &g1, flag, ratio, er, false, work)?)))
    }

    /// `mainRegionInCPP()` for one region. The markers are taken from the genotype file here, in
    /// SAIGE's order, and handled by the workers (`marker`); their results come back in the order
    /// of the markers and are added to the sets here, so that every sum keeps SAIGE's order. The
    /// pseudo-markers of the ultra-rare markers and the BURDEN tests of the cells run on the
    /// workers in the same way.
    #[allow(clippy::too_many_lines)]
    fn main_region<'s>(&'s self, st: &mut State, pool: &Pool<'s>, geno: &mut Geno, reg: &Region, weight: &[f64], beta: &'s BetaWeights) -> Result<RegionOut, String> {
        let (m, o, n) = (self.ctx.m, self.ctx.o, self.ctx.m.n);
        let snp = reg.snp.as_ref().expect("markers");
        let (q0, q_anno, q_maf) = (snp.len(), reg.annos.len(), self.max_maf.len());
        let qam = q_anno * q_maf;
        let q = q0 + qam;
        let tested = !self.burden || self.single;
        let custom = !weight.iter().all(|&w| w == 0.0) && weight.len() == q0;
        let equal = weight.iter().all(|&w| w == 1.0);
        let m1 = self.g.markers_per_chunk;
        let text = |k: usize| vec![String::new(); k];
        let (mut chr, mut pos, mut refa, mut alta, mut marker) = (text(q), text(q), text(q), text(q), text(q));
        let nan = |k: usize| vec![f64::NAN; k];
        let (mut alt_freq_v, mut alt_counts_v, mut missing_v, mut info_v, mut maf_v) = (nan(q), nan(q), nan(q), nan(q), nan(q));
        let (mut beta_v, mut se_v, mut tstat_v, mut tstat_flip, mut var_v, mut gy_v) = (nan(q), nan(q), nan(q), nan(q), nan(q), nan(q));
        let mut pval = vec!["NA".to_string(); q];
        let mut pval_na = text(q);
        let mut conv = vec![false; q];
        // the conditional tests (`--condition`)
        let qc = self.cond.as_ref().map_or(0, |c| c.qc);
        let (mut beta_c, mut se_c, mut tstat_c, mut var_c) = (nan(q), nan(q), nan(q), nan(q));
        let (mut pval_c, mut pval_na_c) = (vec!["NA".to_string(); q], vec!["NA".to_string(); q]);
        let mut g1w = vec![0.0f64; if self.burden { 0 } else { q * qc }];
        let mut notes: Vec<Note> = Vec::new();
        macro_rules! cond_row { ($i:expr, $c:expr, $sgn:expr, $w0:expr) => {{
            let (i, c): (usize, &super::cond::CondOut) = ($i, $c);
            beta_c[i] = c.beta * $sgn; se_c[i] = c.se; tstat_c[i] = c.tstat * $sgn; var_c[i] = c.var;
            pval_c[i] = c.pval.clone(); pval_na_c[i] = c.pval_na.clone();
            if !g1w.is_empty() {
                let w = &self.cond.as_ref().expect("the conditioning markers").w;
                for ci in 0..qc { g1w[i + ci * q] = (c.g[ci] * w[ci]) * $w0; }
            }
            if c.corrected { notes.push(Note::Marker(marker[i].clone())); }
        }} }
        let zeros = |k: usize| vec![0.0f64; k];
        let (mut af_case, mut af_ctrl, mut n_case_v, mut n_ctrl_v) = (zeros(q), zeros(q), zeros(q), zeros(q));
        let (mut case_hom, mut case_het, mut ctrl_hom, mut ctrl_het) = (zeros(q), zeros(q), zeros(q), zeros(q));
        let mut indicator = vec![0u8; q0];
        let mut anno_maf: Vec<Vec<u8>> = vec![vec![0u8; qam]; q];
        let (mut mac_group, mut mac_case, mut mac_ctrl, mut num_rare, mut num_ur, mut count_now) = (zeros(qam), zeros(qam), zeros(qam), zeros(qam), zeros(qam), zeros(qam));
        // the columns of the cells over all people, made and zeroed on the workers: on the main
        // thread that took nearly half of the wall time of BURDEN on 32 threads
        let mut cols = Vec::with_capacity(3 * qam);
        let mut left = if custom { 3 * qam } else { 2 * qam };
        let zeroed = || -> Option<PoolJob<'s, Vec<f64>>> {
            if left == 0 { return None; }
            left -= 1;
            Some(Box::new(move |_: &mut Scratch| vec![0.0f64; n]))
        };
        pool.in_order(zeroed, |c| { cols.push(c); Ok(true) })?;
        let mut cols = cols.into_iter();
        let mut geno_sum: Vec<Vec<f64>> = cols.by_ref().take(qam).collect();
        let mut geno_ur: Vec<Vec<f64>> = cols.by_ref().take(qam).collect();
        let mut geno_ur_now: Vec<Vec<f64>> = (0..qam).map(|_| cols.next().unwrap_or_default()).collect();
        let mut max_maf_per_anno = zeros(q_anno);
        let (mut p1, mut p2): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        let mut chunks: Vec<usize> = Vec::new();
        let (mut i1, mut i1_in_chunk, mut i2) = (0usize, 0usize, 0usize);

        // the markers: taken from the file here, handled by the workers, added to the sets in order
        let (vcf, bgen) = (geno.is_vcf(), geno.is_bgen());
        let (mut at, mut ended) = (0usize, false);
        let next = || -> Option<PoolJob<'s, Result<Option<Marker>, String>>> {
            if ended || at >= q0 { return None; }
            let i = at;
            at += 1;
            let gi = if vcf { 0 } else { reg.gi[i] };
            let prev = if i == 0 || vcf { 0 } else if bgen { reg.gi_prev[i - 1] } else { reg.gi[i - 1] };
            let wi = if custom { Some(weight[i]) } else { None };
            match geno.fetch(gi, prev) {
                Ok(Some(f)) => Some(Box::new(move |s: &mut Scratch| self.marker(f, wi, beta, s))),
                // no marker read: the loop ends here; an error: the run stops at this marker
                Ok(None) => { ended = true; Some(Box::new(|_: &mut Scratch| Ok(None))) }
                Err(e) => { ended = true; Some(Box::new(move |_: &mut Scratch| Err(e))) }
            }
        };
        let mut i = 0usize;
        let take = |r: Result<Option<Marker>, String>| -> Result<bool, String> {
            let Some(mk) = r? else { return Ok(false) };
            let Marker { chr: c, pos: p, id, allele1, allele2, alt_freq, alt_counts, missing_rate, maf, info, kept } = mk;
            (chr[i], pos[i], refa[i], alta[i], marker[i]) = (c, p, allele1, allele2, id);
            alt_freq_v[i] = alt_freq; missing_v[i] = missing_rate; alt_counts_v[i] = alt_counts; maf_v[i] = maf; info_v[i] = info;
            if let Some(Kept { flip, mac, w0, nonzero, g1, own }) = kept {
                let in_maf: Vec<bool> = self.max_maf.iter().map(|&c| c >= maf).collect();
                if let Some(Own { flag, tested: t, grp }) = own {
                    indicator[i] = 1;
                    st.flag_cur = flag;
                    if let Some(t) = t {
                        let sgn = if flip { -1.0 } else { 1.0 };
                        beta_v[i] = t.beta * sgn; se_v[i] = t.se; pval[i] = t.pval; pval_na[i] = t.pval_na; tstat_v[i] = t.tstat * sgn; tstat_flip[i] = t.tstat;
                        gy_v[i] = t.gy; var_v[i] = t.var; conv[i] = t.conv;
                        if let Some(c) = &t.cond { cond_row!(i, c, sgn, w0); }
                        if let Some(k) = t.er { notes.push(Note::Er(format!("marker {}", marker[i]), k)); }
                        if !self.burden { p1.push(t.p1); p2.push(t.p2); }
                    }
                    i1 += 1;
                    i1_in_chunk += 1;
                    for j in 0..q_anno {
                        if !reg.ind[i][j] { continue; }
                        max_maf_per_anno[j] = f64::max(max_maf_per_anno[j], maf);
                        for mm in 0..q_maf {
                            if !in_maf[mm] { continue; }
                            let jm = j * q_maf + mm;
                            anno_maf[i][jm] = 1;
                            mac_group[jm] += mac;
                            if m.binary { mac_case[jm] += grp.sum_case; mac_ctrl[jm] += grp.sum_ctrl; }
                            let col = &mut geno_sum[jm];
                            for (&k, &x) in nonzero.iter().zip(&g1) { col[k] += w0 * x; count_now[jm] += x; }
                            num_rare[jm] += 1.0;
                        }
                    }
                    if tested && m.binary {
                        let (mut a, mut b) = (grp.mean_case / 2.0, grp.mean_ctrl / 2.0);
                        if flip { a = 1.0 - a; b = 1.0 - b; }
                        af_case[i] = a; af_ctrl[i] = b;
                        (st.n_case_last, st.n_ctrl_last) = (grp.n_case, grp.n_ctrl);
                        n_case_v[i] = st.n_case_last; n_ctrl_v[i] = st.n_ctrl_last;
                        if o.more {
                            case_hom[i] = grp.case_hom; case_het[i] = grp.case_het; ctrl_hom[i] = grp.ctrl_hom; ctrl_het[i] = grp.ctrl_het;
                            if flip { case_hom[i] = st.n_case_last - case_het[i] - case_hom[i]; ctrl_hom[i] = st.n_ctrl_last - ctrl_het[i] - ctrl_hom[i]; }
                        }
                    }
                } else {
                    indicator[i] = 2;
                    for j in 0..q_anno {
                        if !reg.ind[i][j] { continue; }
                        max_maf_per_anno[j] = f64::max(max_maf_per_anno[j], maf);
                        for mm in 0..q_maf {
                            if !in_maf[mm] { continue; }
                            let jm = j * q_maf + mm;
                            anno_maf[i][jm] = 2;
                            let col = &mut geno_ur[jm];
                            if !custom {
                                for (&k, &x) in nonzero.iter().zip(&g1) { col[k] = f64::max(col[k], x); }
                            } else {
                                let now = &mut geno_ur_now[jm];
                                for (&k, &x) in nonzero.iter().zip(&g1) { col[k] = f64::max(col[k], weight[i] * x); now[k] = f64::max(now[k], x); }
                            }
                            num_ur[jm] += 1.0;
                        }
                    }
                    i2 += 1;
                }
                if i1_in_chunk == m1 { chunks.push(m1); i1_in_chunk = 0; }
            }
            i += 1;
            Ok(true)
        };
        pool.in_order(next, take)?;
        if i1_in_chunk != 0 { chunks.push(i1_in_chunk); i1_in_chunk = 0; }

        if i2 > 0 {
            // the pseudo-markers of the cells, on the workers, added to the sets in the order of the cells
            let mut cells = (0..qam).map(|jm| (std::mem::take(&mut geno_ur[jm]), std::mem::take(&mut geno_sum[jm]), std::mem::take(&mut geno_ur_now[jm]), count_now[jm])).collect::<Vec<_>>().into_iter();
            let next = || -> Option<PoolJob<'s, Result<UrCell, String>>> {
                let (ur, col, now, count) = cells.next()?;
                Some(Box::new(move |s: &mut Scratch| self.ur_cell(ur, col, now, count, custom, equal, beta, &mut s.work)))
            };
            let mut jm = 0usize;
            let take = |r: Result<UrCell, String>| -> Result<bool, String> {
                let (j, mm) = (jm / q_maf, jm % q_maf);
                let UrCell { col, count, found } = r.map_err(|e| exact_err(e, &format!("marker {}:{}:{}", reg.name, reg.annos[j], to_string_stripped(self.max_maf[mm]))))?;
                let i = q0 + jm;
                (geno_sum[jm], count_now[jm]) = (col, count);
                marker[i] = "UR".to_string();
                if let Some(UrFound { alt_freq, alt_counts, maf, mac, flip, w0, grp, tested: t }) = found {
                    if let Some((flag, t)) = t {
                        st.flag_cur = flag;
                        anno_maf[i][jm] = 1;
                        alt_freq_v[i] = alt_freq; alt_counts_v[i] = alt_counts; missing_v[i] = 0.0; maf_v[i] = maf;
                        let sgn = if flip { -1.0 } else { 1.0 };
                        beta_v[i] = t.beta * sgn; se_v[i] = t.se; pval[i] = t.pval; pval_na[i] = t.pval_na; tstat_v[i] = t.tstat * sgn; tstat_flip[i] = t.tstat;
                        gy_v[i] = t.gy; var_v[i] = t.var; conv[i] = t.conv;
                        for v in [&mut chr[i], &mut pos[i], &mut refa[i], &mut alta[i]] { *v = "UR".to_string(); }
                        marker[i] = format!("{}:{}:{}", reg.name, reg.annos[j], to_string_stripped(self.max_maf[mm]));
                        if let Some(c) = &t.cond { cond_row!(i, c, sgn, if custom { ur_w0_custom(self.ctx.o.exact) } else { w0 }); }
                        if let Some(k) = t.er { notes.push(Note::Er(format!("marker {}", marker[i]), k)); }
                        mac_group[jm] += mac;
                        if m.binary {
                            mac_case[jm] += grp.sum_case; mac_ctrl[jm] += grp.sum_ctrl;
                            let (mut a, mut b) = (grp.mean_case / 2.0, grp.mean_ctrl / 2.0);
                            if flip { a = 1.0 - a; b = 1.0 - b; }
                            af_case[i] = a; af_ctrl[i] = b;
                            n_case_v[i] = grp.n_case; n_ctrl_v[i] = grp.n_ctrl;
                            if o.more {
                                case_hom[i] = grp.case_hom; case_het[i] = grp.case_het; ctrl_hom[i] = grp.ctrl_hom; ctrl_het[i] = grp.ctrl_het;
                                if flip { case_hom[i] = st.n_case_last - case_het[i] - case_hom[i]; ctrl_hom[i] = st.n_ctrl_last - ctrl_het[i] - ctrl_hom[i]; }
                            }
                        }
                        if !self.burden { p1.push(t.p1); p2.push(t.p2); }
                    } else {
                        mac_group[jm] += mac;
                        if m.binary { mac_case[jm] += grp.sum_case; mac_ctrl[jm] += grp.sum_ctrl; }
                    }
                    i1_in_chunk += 1;
                    i1 += 1;
                }
                jm += 1;
                Ok(true)
            };
            pool.in_order(next, take)?;
            if i1_in_chunk != 0 { chunks.push(i1_in_chunk); }
        }

        // VarMat = P1Mat * P2Mat, in the blocks of the chunks
        let mut var_mat = Vec::new();
        if !self.burden {
            var_mat = vec![0.0f64; i1 * i1];
            if chunks.len() == 1 {
                var_mat = product(&p1, &p2, n, o.threads);
            } else {
                let mut starts = vec![0usize];
                for &c in &chunks { starts.push(starts.last().unwrap() + c); }
                for a in 0..chunks.len() {
                    let (ra, rb) = (starts[a], starts[a + 1]);
                    for b in 0..=a {
                        let (ca, cb) = (starts[b], starts[b + 1]);
                        let block = product(&p1[ra..rb], &p2[ca..cb], n, o.threads);
                        let rows = rb - ra;
                        for (cc, col) in (ca..cb).enumerate() {
                            for (rr, row) in (ra..rb).enumerate() {
                                let v = block[rr + cc * rows];
                                var_mat[row + col * i1] = v;
                                if b < a { var_mat[col + row * i1] = v; }
                            }
                        }
                    }
                }
            }
        }
        drop((p1, p2));
        let q_maf_for_anno: Vec<usize> = (0..q_anno).map(|j| self.max_maf.iter().position(|&c| c >= max_maf_per_anno[j]).unwrap_or(0)).collect();

        let mut iswrite = false;
        let mut burden_text = String::new();
        if self.burden {
            // the tests of the cells on the workers, in the order of the cells
            let qmf = &q_maf_for_anno;
            let cells: Vec<usize> = (0..q_anno).flat_map(|j| (0..q_maf).filter(move |&mm| mm <= qmf[j]).map(move |mm| j * q_maf + mm)).collect();
            let mut out = cells.iter().map(|&jm| (jm, std::mem::take(&mut geno_sum[jm]), count_now[jm])).collect::<Vec<_>>().into_iter();
            let next = || -> Option<PoolJob<'s, (usize, Vec<f64>, Result<Option<(bool, Tested)>, String>)>> {
                let (jm, gs, count) = out.next()?;
                Some(Box::new(move |s: &mut Scratch| { let r = self.burden_cell(&gs, count, custom, equal, &mut s.work); (jm, gs, r) }))
            };
            let mut results: Vec<Option<(bool, Tested)>> = Vec::with_capacity(cells.len());
            let take = |(jm, gs, r): (usize, Vec<f64>, Result<Option<(bool, Tested)>, String>)| -> Result<bool, String> {
                geno_sum[jm] = gs;
                results.push(r.map_err(|e| exact_err(e, &format!("the BURDEN test of {} {} {}", reg.name, reg.annos[jm / q_maf], to_string_stripped(self.max_maf[jm % q_maf]))))?);
                Ok(true)
            };
            pool.in_order(next, take)?;
            let mut results = results.into_iter();
            let mut b_pval = vec!["NA".to_string(); qam];
            let (mut b_name, mut b_beta, mut b_se) = (text(qam), zeros(qam), zeros(qam));
            // the conditional tests: BURDEN_pval_cVec ("NA" where none was made), Beta and se
            let (mut c_pval, mut c_beta, mut c_se) = (vec!["NA".to_string(); qam], zeros(qam), zeros(qam));
            // the result of the test made last: what a cut-off above the largest frequency of its annotation repeats
            let (mut last_pval, mut last_beta, mut last_se) = (String::new(), 0.0f64, 0.0f64);
            let (mut last_cp, mut last_cb, mut last_cs) = (String::new(), 0.0f64, 0.0f64);
            // whether that test was corrected: a cell that repeats it is named too
            let mut last_corr = false;
            for j in 0..q_anno {
                let mut poly = true;
                for mm in 0..q_maf {
                    let jm = j * q_maf + mm;
                    if mm <= q_maf_for_anno[j] {
                        if let Some((flag, t)) = results.next().expect("a result for every cell") {
                            poly = true;
                            st.flag_cur = flag;
                            (last_pval, last_beta, last_se) = (t.pval, t.beta, t.se);
                            b_name[jm] = to_string_stripped(self.max_maf[mm]);
                            b_pval[jm] = last_pval.clone(); b_beta[jm] = last_beta; b_se[jm] = last_se;
                            if let Some(k) = t.er { notes.push(Note::Er(format!("the BURDEN test of {} {} {}", reg.name, reg.annos[j], b_name[jm]), k)); }
                            last_corr = false;
                            if let Some(c) = &t.cond {
                                last_corr = c.corrected;
                                (last_cp, last_cb, last_cs) = (c.pval.clone(), c.beta, c.se);
                                (c_pval[jm], c_beta[jm], c_se[jm]) = (last_cp.clone(), last_cb, last_cs);
                                if c.corrected { notes.push(Note::Burden(format!("{} {} {}", reg.name, reg.annos[j], b_name[jm]))); }
                            }
                        } else {
                            poly = false;
                        }
                    } else if poly {
                        b_name[jm] = format!("{:.6}", self.max_maf[mm]);
                        b_pval[jm] = last_pval.clone(); b_beta[jm] = last_beta; b_se[jm] = last_se;
                        if qc > 0 { (c_pval[jm], c_beta[jm], c_se[jm]) = (last_cp.clone(), last_cb, last_cs); }
                        if qc > 0 && last_corr { notes.push(Note::Burden(format!("{} {} {}", reg.name, reg.annos[j], b_name[jm]))); }
                    }
                }
            }
            let ps: Vec<f64> = b_pval.iter().filter(|p| p.as_str() != "NA").map(|p| super::stod(p)).collect();
            let cct = cct_cpp(&ps)?;
            let cct_c = if qc > 0 {
                let ps: Vec<f64> = (0..qam).filter(|&k| b_pval[k] != "NA").map(|k| super::stod(&c_pval[k])).collect();
                cct_cpp(&ps)?
            } else { f64::NAN };
            iswrite = !self.ctx.fast || st.flag_cur || cct >= 0.1;
            if iswrite {
                let t = &mut burden_text;
                for j in 0..q_anno {
                    for mm in 0..q_maf {
                        let jm = j * q_maf + mm;
                        if b_pval[jm] == "NA" { continue; }
                        t.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t", reg.name, reg.annos[j], b_name[jm], b_pval[jm], put_g(b_beta[jm]), put_g(b_se[jm])));
                        if qc > 0 { t.push_str(&format!("{}\t{}\t{}\t", c_pval[jm], put_g(c_beta[jm]), put_g(c_se[jm]))); }
                        t.push_str(&format!("{}\t", put_g(mac_group[jm])));
                        if m.binary { t.push_str(&format!("{}\t{}\t", put_g(mac_case[jm]), put_g(mac_ctrl[jm]))); }
                        t.push_str(&format!("{}\t{}\n", put_g(num_rare[jm]), put_g(num_ur[jm])));
                    }
                }
                let cond_part = if qc > 0 { format!("{}\tNA\tNA\t", put_g(cct_c)) } else { String::new() };
                t.push_str(&format!("{}\tCauchy\tNA\t{}\tNA\tNA\t{}NA\t{}NA\tNA\n", reg.name, put_g(cct), cond_part, if m.binary { "NA\tNA\t" } else { "" }));
                if notes.iter().any(|n| matches!(n, Note::Burden(_))) { notes.push(Note::BurdenCauchy(reg.name.clone())); }
            }
        } else if !self.ctx.fast || st.flag_cur {
            iswrite = true;
        }

        let mut single = String::new();
        if self.single {
            for k in 0..q {
                if pval[k] == "NA" { continue; }
                let t = &mut single;
                for s in [&chr[k], &pos[k], &marker[k], &refa[k], &alta[k]] { t.push_str(s); t.push('\t'); }
                for x in [alt_counts_v[k], alt_freq_v[k], if o.imputed { info_v[k] } else { missing_v[k] }, beta_v[k], se_v[k], tstat_v[k], var_v[k]] { t.push_str(&put_g(x)); t.push('\t'); }
                t.push_str(&pval[k]);
                t.push('\t');
                if m.binary {
                    t.push_str(&pval_na[k]);
                    t.push('\t');
                    t.push_str(if conv[k] { "true\t" } else { "false\t" });
                }
                if qc > 0 {
                    for x in [beta_c[k], se_c[k], tstat_c[k], var_c[k]] { t.push_str(&put_g(x)); t.push('\t'); }
                    t.push_str(&pval_c[k]);
                    t.push('\t');
                    if m.binary { t.push_str(&pval_na_c[k]); t.push('\t'); }
                }
                if m.binary {
                    t.push_str(&format!("{}\t{}\t{}\t{}", put_g(af_case[k]), put_g(af_ctrl[k]), put_g(n_case_v[k]), put_g(n_ctrl_v[k])));
                    if o.more { t.push_str(&format!("\t{}\t{}\t{}\t{}", put_g(case_hom[k]), put_g(case_het[k]), put_g(ctrl_hom[k]), put_g(ctrl_het[k]))); }
                    t.push('\n');
                } else {
                    t.push_str(&format!("{n}\n"));
                }
            }
        }
        Ok(RegionOut { q0, qam, pval, tstat_flip, gy: gy_v, maf: maf_v, indicator, anno_maf, mac_group, mac_case, mac_ctrl, num_rare, num_ur, geno_sum, var_mat, i1, q_maf_for_anno, iswrite, single, burden: burden_text, g1w, notes })
    }
}

// ---------------------------------------------------------------- the part of SAIGE.Region() in R

/// `convert_str_to_log()`: the natural logarithm of a p-value as SAIGE printed it; `None` for NA.
fn str_to_log(a: &str) -> Option<f64> {
    if a == "NA" { return None; }
    let parts = rsplit(a, &['E'], false);
    let b1 = as_numeric(parts.first()?);
    let b2 = as_numeric(parts.get(1)?);
    let d = (b2 + fast_libm::log10(b1)) * fast_libm::log(10.0);
    if d.is_nan() { None } else { Some(d) }
}

/// A row of the result file of SKAT-O.
/// `cond`: the conditional test (`--condition`), as `p`, `beta` and `se`.
enum SkRow {
    Cell { group: String, max_maf: f64, p: [Option<f64>; 3], beta: Option<f64>, se: Option<f64>, cond: Option<SkP>, mac: f64, mac_case: f64, mac_ctrl: f64, n_rare: f64, n_ur: f64 },
    Cauchy { p: [Option<f64>; 3], cond: Option<[Option<f64>; 3]> },
}

/// What `get_SKAT_pvalue()` gives: the p-values of SKAT-O, Burden and SKAT, BETA_Burden, SE_Burden.
type SkP = ([Option<f64>; 3], Option<f64>, Option<f64>);

/// The rows of a region, and whether R holds its columns as text (it does with a Cauchy row).
/// `corrected`: the cells whose conditioning holds the pseudo-marker of the ultra-rare markers
/// with the weights of the group file (`ur_w0_custom`), for the lines `Note:` in SAIGE's order.
struct SkRegion { name: String, text: bool, rows: Vec<SkRow>, corrected: Vec<(SkFix, usize)> }

const NA_CONDITION: &str = "missing value where TRUE/FALSE needed";

/// `get_newPhi_scaleFactor_traitType()` with `SPA_ER_kernel_related_Phiadj_fast_new()`: Phi
/// rescaled, and the scale factors (`scaleFactor / sqrt(r)`).
#[allow(clippy::too_many_arguments)]
fn new_phi(m: &Model, tol: f64, q_sum: f64, g_sum: &[f64], p_new: &[f64], score: &[f64], phi: &mut [f64]) -> Result<Vec<f64>, String> {
    let k = score.len();
    let m1 = rsum(&(0..m.n).map(|i| m.mu[i] * g_sum[i]).collect::<Vec<f64>>(), false);
    let var1 = rsum(&(0..m.n).map(|i| m.mu[i] * (1.0 - m.mu[i]) * (g_sum[i] * g_sum[i])).collect::<Vec<f64>>(), false);
    let d = q_sum - m1;
    let sign = if d > 0.0 { 1.0 } else if d < 0.0 { -1.0 } else { d };
    let qinv = -sign * d.abs() + m1;
    let pval_noadj = pchisq(d * d / var1, 1.0, false, true);
    let z = d.abs() / var1.sqrt();
    if z.is_nan() { return Err(NA_CONDITION.to_string()); }
    let p_burden = if z < 2.0 {
        pval_noadj
    } else {
        let c = spa::Cgf { mu: &m.mu, g: g_sum, na_mu: 0.0, na_sigma: 0.0, fast: false };
        spa::spa(&c, g_sum, q_sum, qinv, pval_noadj, tol, true).0
    };
    let var_org: Vec<f64> = (0..k).map(|i| phi[i + i * k]).collect();
    let mut var_s: Vec<f64> = (0..k).map(|i| if p_new[i].is_nan() { score[i] * score[i] / 500.0 } else { score[i] * score[i] / qnchisq_log(p_new[i], 1.0, 0.0, false) }).collect();
    for i in 0..k {
        if var_s[i] == f64::INFINITY {
            var_s[i] = 0.0;
            for j in 0..k { phi[i + j * k] = 0.0; phi[j + i * k] = 0.0; }
        }
    }
    let s: Vec<f64> = (0..k).map(|i| (var_s[i] / var_org[i]).sqrt()).collect();
    for j in 0..k { for i in 0..k { phi[i + j * k] = (phi[i + j * k] * s[i]) * s[j]; } }
    let var_q = rsum(phi, false);
    let sb = rsum(score, false);
    let q_b = sb * sb;
    let var_q2 = q_b / qnchisq_log(p_burden, 1.0, 0.0, false);
    if var_q2.is_nan() { return Err(NA_CONDITION.to_string()); }
    let mut r = if var_q2 == 0.0 { 1.0 } else { var_q / var_q2 };
    if !r.is_nan() && r > 1.0 { r = 1.0; }
    for v in phi.iter_mut() { *v = (*v * 1.0) / r; }
    let sr = r.sqrt();
    Ok(s.iter().map(|&x| x / sr).collect())
}

/// `get_SKAT_pvalue()`: (SKAT-O, Burden, SKAT), BETA_Burden, SE_Burden. `diag_sum`, when given,
/// stands for `sum(diag(Phi))` (the conditional test of a quantitative trait on one marker,
/// `diag_one()`).
fn skat_pvalue(score: &[f64], phi: &[f64], diag_sum: Option<f64>) -> Result<SkP, String> {
    let k = score.len();
    let res = fast_skat::v225::met_skat_get_pvalue(score, &Matrix::new(k, k, phi.to_vec()), &fast_skat::v225::optimal_grid(), fast_skat::v225::Method::OptimalAdj);
    let diag_sum = match diag_sum { Some(d) => d, None => rsum(&(0..k).map(|i| phi[i + i * k]).collect::<Vec<f64>>(), false) };
    let beta = rsum(score, false) / diag_sum;
    Ok(match res {
        Err(_) => ([None, None, None], None, None),
        Ok(r) => match &r.optimal {
            Some(par) if par.rho.iter().any(|&x| x == 0.0 || x == 1.0) => {
                let at = |v: f64| par.rho.iter().position(|&x| x == v).map(|i| par.p_val_each[i]);
                let (p_skat, p_burden) = (at(0.0), at(1.0));
                let se = p_burden.map(|p| (beta / qnorm(p / 2.0, 0.0, 1.0, true, false)).abs());
                ([Some(r.p_value), p_burden, p_skat], Some(beta), se)
            }
            _ => ([Some(r.p_value); 3], Some(beta), Some((beta / qnorm(r.p_value / 2.0, 0.0, 1.0, true, false)).abs())),
        },
    })
}

/// `sum(diag(Phi))` of the conditional test of a quantitative trait on a set of one marker, where
/// R's `Phi` is a number, not a 1 x 1 matrix: `diag(Phi)` is then the identity matrix of order
/// `as.integer(Phi)`, whose sum is that order. Corrected (the default): `Phi` itself, the sum of
/// the diagonal of the 1 x 1 matrix, as the unconditional test of the same set has it. With
/// `--exact` SAIGE's order, with R's stops where the order is NA or below 0 or the matrix too
/// large for a vector, and a stop where the matrix would need more than `DIAG_LIMIT_BYTES`
/// (SAIGE's own limit is the memory of its machine).
fn diag_one(x: f64, exact: bool, what: &dyn Fn() -> String) -> Result<f64, String> {
    if !exact { return Ok(x); }
    // as.integer(): NA from 2^31 on and at -2^31 and below
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483648.0 { return Err("invalid 'nrow' value (too large or NA)".to_string()); }
    let order = (x as i64) as f64;
    if order < 0.0 { return Err("invalid 'nrow' value (< 0)".to_string()); }
    // allocVector(): no more elements than R_XLEN_T_MAX (2^52)
    if order * order > 4503599627370496.0 { return Err("vector is too large".to_string()); }
    let bytes = order * order * 8.0;
    if bytes > DIAG_LIMIT_BYTES {
        return Err(format!("cannot allocate vector of size {:.1} Gb (the SKAT-O test of {}: SAIGE 1.5.3 builds diag(Phi), an identity matrix of order {}, for this conditional test of one marker; with --exact saige_fast stops where that matrix needs more than 64 GiB, while SAIGE's own limit is the memory of its machine; without --exact the BURDEN effect is Score/Phi and no such matrix is needed)", bytes / 1073741824.0, what(), order as i64));
    }
    Ok(order)
}

/// The SKAT-O part of `SAIGE.Region()` for one region: its rows, and the combined p-value
/// the fast test looks at (1 without a Cauchy row).
fn skato(t: &Tester, reg: &Region, out: &RegionOut, weight: &[f64], threads: usize) -> Result<(SkRegion, f64), String> {
    let (m, q_maf, q_anno) = (t.ctx.m, t.max_maf.len(), reg.annos.len());
    let logp: Vec<Option<f64>> = out.pval.iter().map(|p| str_to_log(p)).collect();
    let idx: Vec<usize> = (0..logp.len()).filter(|&k| logp[k].is_some()).collect();
    let k = idx.len();
    if k != out.i1 { return Err("a marker without a p-value among the markers tested: what SAIGE does then is not ported".to_string()); }
    // mainRegionInCPP(): isWeightCustomized, under which the pseudo-markers' weight in the conditioning is never set
    let custom = !weight.iter().all(|&x| x == 0.0) && weight.len() == out.q0;
    let w: Vec<f64> = if rsum(weight, false) > 0.0 {
        idx.iter().map(|&i| if i < weight.len() { weight[i] } else if i < weight.len() + out.qam { 1.0 } else { f64::NAN }).collect()
    } else {
        idx.iter().map(|&i| fast_rlib::nmath::r452::dbeta(out.maf[i], 1.0, 25.0, false)).collect()
    };
    let stat: Vec<f64> = (0..k).map(|a| out.tstat_flip[idx[a]] * w[a]).collect();
    let mut wvar = vec![0.0f64; k * k];
    for b in 0..k { for a in 0..k { wvar[a + b * k] = out.var_mat[a + b * k] * (w[a] * w[b]); } }
    // the conditioning of a quantitative trait: AdjCondMat, VarMatAdjCond and TstatAdjCond of
    // mainRegionInCPP(), over all q rows of the region; then wStatVec_cond and wadjVarSMat_cond
    let q = out.q0 + out.qam;
    let quant: Option<(Vec<f64>, Vec<f64>)> = match &t.cond {
        Some(sc) if !m.binary => {
            let qc = sc.qc;
            let adj = arma_mul(&out.g1w, q, qc, &sc.adj, qc, false);
            let vmac = arma_mul(&adj, q, qc, &out.g1w, q, true);
            let tac = arma_mul(&adj, q, qc, &sc.tw, 1, false);
            let stat_c: Vec<f64> = (0..k).map(|a| stat[a] - tac[idx[a]]).collect();
            let wvar_c: Vec<f64> = (0..k * k).map(|x| wvar[x] - vmac[idx[x % k] + idx[x / k] * q]).collect();
            Some((stat_c, wvar_c))
        }
        _ => None,
    };
    // the cells in SAIGE's order: a test of its own (`Some(markers)`), or the result of the test made last
    let mut plan: Vec<(usize, usize, Option<Vec<usize>>)> = Vec::new();
    for j in 0..q_anno {
        let mut poly = true;
        for mm in 0..q_maf {
            let jm = j * q_maf + mm;
            if mm <= out.q_maf_for_anno[j] {
                let pos: Vec<usize> = (0..k).filter(|&a| out.anno_maf[idx[a]][jm] == 1).collect();
                if pos.is_empty() { poly = false; continue; }
                poly = true;
                plan.push((j, mm, Some(pos)));
            } else if poly {
                plan.push((j, mm, None));
            }
        }
    }
    type Res = (SkP, Option<SkP>, Vec<SkFix>, bool);
    let name_of = |jm: usize| format!("{} {} {}", reg.name, reg.annos[jm / q_maf], to_string_stripped(t.max_maf[jm % q_maf]));
    let cell = |jm: usize, pos: &[usize]| -> Result<Res, String> {
        let kk = pos.len();
        let exact = t.ctx.o.exact;
        let ur_unset = t.cond.is_some() && custom && !exact && pos.iter().any(|&a| idx[a] >= out.q0);
        let mut phi = vec![0.0f64; kk * kk];
        for (b, &pb) in pos.iter().enumerate() { for (a, &pa) in pos.iter().enumerate() { phi[a + b * kk] = wvar[pa + pb * k]; } }
        let score: Vec<f64> = pos.iter().map(|&a| stat[a]).collect();
        let mut sf = Vec::new();
        if m.binary {
            let p_new: Vec<f64> = pos.iter().map(|&a| logp[idx[a]].unwrap()).collect();
            let q_sum = rsum(&pos.iter().map(|&a| out.gy[idx[a]] * w[a]).collect::<Vec<f64>>(), false);
            sf = new_phi(m, t.ctx.tol1, q_sum, &out.geno_sum[jm], &p_new, &score, &mut phi)?;
        }
        let un = skat_pvalue(&score, &phi, None)?;
        let Some(sc) = &t.cond else { return Ok((un, None, Vec::new(), false)) };
        let mut beta1 = false;
        let mut phi_fix = false;
        let cond = if let Some(b) = &sc.bin {
            // G1tilde_P_G2tilde_Mat_scaled, adjCondTemp, VarMatAdjCond and TstatAdjCond of R. Phi_cond
            // is SAIGE 1.5.3's re_phi$val - diag(VarMatAdjCond), the vector recycled down the columns,
            // with --exact; else re_phi$val - VarMatAdjCond, as SAIGE 1.5.4 (saigegit/SAIGE#219,
            // docs/SAIGE_NOTES.md 14.3). The two differ only for a test of more than one marker.
            let qc = sc.qc;
            let mut scaled = vec![0.0f64; kk * qc];
            for c in 0..qc { for (a, &pa) in pos.iter().enumerate() { scaled[a + c * kk] = (out.g1w[idx[pa] + c * q] * sf[a].sqrt()) * b.sf_sqrt[c]; } }
            let sm = Matrix::new(kk, qc, scaled);
            let adj_t = fast_r_openblas::matprod(&sm, &b.var_inv)?;
            let vma = fast_r_openblas::matprod(&adj_t, &fast_r_openblas::t(&sm))?;
            let tac = fast_r_openblas::matprod(&adj_t, &b.tw)?;
            let phi_c: Vec<f64> = if exact { (0..kk * kk).map(|x| phi[x] - vma.data[(x % kk) * (kk + 1)]).collect() } else { phi_fix = kk > 1; (0..kk * kk).map(|x| phi[x] - vma.data[x]).collect() };
            let score_c: Vec<f64> = (0..kk).map(|a| score[a] - tac.data[a]).collect();
            skat_pvalue(&score_c, &phi_c, None)?
        } else {
            let (stat_c, wvar_c) = quant.as_ref().expect("the conditioning of a quantitative trait");
            let mut phi_c = vec![0.0f64; kk * kk];
            for (b, &pb) in pos.iter().enumerate() { for (a, &pa) in pos.iter().enumerate() { phi_c[a + b * kk] = wvar_c[pa + pb * k]; } }
            let score_c: Vec<f64> = pos.iter().map(|&a| stat_c[a]).collect();
            let d = if kk == 1 { beta1 = !exact; Some(diag_one(phi_c[0], exact, &|| name_of(jm))?) } else { None };
            skat_pvalue(&score_c, &phi_c, d)?
        };
        let mut fixes = Vec::new();
        if ur_unset { fixes.push(SkFix::UrWeight); }
        if phi_fix { fixes.push(SkFix::PhiCond); }
        Ok((un, Some(cond), fixes, beta1))
    };
    // the tests of the cells, each on its own, shared among the threads
    let jobs: Vec<usize> = (0..plan.len()).filter(|&c| plan[c].2.is_some()).collect();
    let mut done: Vec<Option<Result<Res, String>>> = (0..plan.len()).map(|_| None).collect();
    let threads = threads.clamp(1, jobs.len().max(1));
    let run = |c: usize| { let (j, mm, pos) = &plan[c]; (c, cell(j * q_maf + mm, pos.as_ref().unwrap())) };
    if threads > 1 {
        let next = std::sync::atomic::AtomicUsize::new(0);
        let got: Vec<Vec<(usize, Result<Res, String>)>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| {
                let mut v = Vec::new();
                loop {
                    let q = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if q >= jobs.len() { break; }
                    v.push(run(jobs[q]));
                }
                v
            })).collect();
            hs.into_iter().map(|h| h.join().expect("a thread of the SKAT-O tests")).collect()
        });
        for v in got { for (c, r) in v { done[c] = Some(r); } }
    } else {
        for &c in &jobs { let (c, r) = run(c); done[c] = Some(r); }
    }
    let mut rows: Vec<SkRow> = Vec::new();
    let mut last: Option<Res> = None;
    let mut cells: Vec<usize> = Vec::new();
    let mut corrected = Vec::new();
    for (c, (j, mm, _)) in plan.iter().enumerate() {
        let res = match done[c].take() {
            Some(r) => { let r = r?; last = Some(r.clone()); r }
            None => { let Some(r) = last.clone() else { return Err("object 'resultDF' not found".to_string()) }; r }
        };
        // the cell's own test, or the test before it that R repeats in it: named either way
        for &f in &res.2 { corrected.push((f, rows.len())); }
        if res.3 { corrected.push((SkFix::Beta1, rows.len())); }
        cells.push(j * q_maf + mm);
        let ((p, beta, se), cond, _, _) = res;
        rows.push(SkRow::Cell { group: reg.annos[*j].clone(), max_maf: t.max_maf[*mm], p, beta, se, cond, mac: 0.0, mac_case: 0.0, mac_ctrl: 0.0, n_rare: 0.0, n_ur: 0.0 });
    }
    if cells.is_empty() { return Err("a region without a set that can be tested, with markers that pass the filters: what SAIGE does then is not ported".to_string()); }
    for (row, &jm) in rows.iter_mut().zip(&cells) {
        if let SkRow::Cell { mac, mac_case, mac_ctrl, n_rare, n_ur, .. } = row {
            (*mac, *mac_case, *mac_ctrl, *n_rare, *n_ur) = (out.mac_group[jm], out.mac_case[jm], out.mac_ctrl[jm], out.num_rare[jm], out.num_ur[jm]);
        }
    }
    let mut cct = Some(1.0);
    let mut text = false;
    if q_anno > 1 || q_maf > 1 {
        let col = |c: usize| -> Vec<Option<f64>> { rows.iter().map(|r| match r { SkRow::Cell { p, .. } => p[c], SkRow::Cauchy { .. } => None }).collect() };
        let p_burden = cct_r(&col(1))?;
        cct = cct_r(&col(0))?;
        let p_skat = cct_r(&col(2))?;
        let mut cond = None;
        if t.cond.is_some() {
            let col = |c: usize| -> Vec<Option<f64>> { rows.iter().map(|r| match r { SkRow::Cell { cond: Some(x), .. } => x.0[c], _ => None }).collect() };
            let p_burden = cct_r(&col(1))?;
            let p_skato = cct_r(&col(0))?;
            let p_skat = cct_r(&col(2))?;
            cond = Some([p_skato, p_burden, p_skat]);
        }
        // the Cauchy line combines the conditional p-values a corrected weight changed
        if corrected.iter().any(|c: &(SkFix, usize)| matches!(c.0, SkFix::UrWeight | SkFix::PhiCond)) { corrected.push((SkFix::Cauchy, rows.len())); }
        rows.push(SkRow::Cauchy { p: [cct, p_burden, p_skat], cond });
        text = true;
    }
    Ok((SkRegion { name: reg.name.clone(), text, rows, corrected }, cct.unwrap_or(f64::NAN)))
}

/// `as.character()` of a double.
fn as_char(x: f64) -> String {
    if x.is_nan() { "NaN".to_string() } else if x.is_infinite() { if x > 0.0 { "Inf".to_string() } else { "-Inf".to_string() } } else { fast_rstats::text::as_character(x) }
}

/// A number of the region file of SKAT-O as `fwrite()` writes it (`text`: R holds the columns
/// as text, which it does when a region of the chunk has a Cauchy line).
fn sk_num(x: f64, text: bool) -> String {
    if text { as_char(x) } else { fast_base::fwrite::write_double(x, &fast_base::fwrite::WriteOptions { na: "NA".to_string(), ..Default::default() }) }
}

/// The corrected tests of a chunk of SKAT-O regions, announced as their lines are written: the
/// region, the group and the cut-off as the region file prints them ("Cauchy NA" for the
/// Cauchy line). Returns the counts by kind.
fn sk_notes(regions: &[SkRegion], counts: &mut [usize; 4]) {
    let text = regions.iter().any(|r| r.text);
    for r in regions {
        for &(f, k) in &r.corrected {
            let what = match &r.rows[k] {
                SkRow::Cell { group, max_maf, .. } => format!("{} {} {}", r.name, group, sk_num(*max_maf, text)),
                SkRow::Cauchy { .. } => format!("{} Cauchy NA", r.name),
            };
            super::corrected_note_skato(f, &what);
            counts[f as usize] += 1;
        }
    }
}

/// The rows of a chunk of regions as `fwrite()` writes the data frame R has built of them.
fn sk_text(regions: &[SkRegion], binary: bool, cond: bool, with_header: bool) -> String {
    let text = regions.iter().any(|r| r.text);
    let num = |x: f64| sk_num(x, text);
    let opt = |x: Option<f64>| match x { Some(v) => num(v), None => "NA".to_string() };
    let mut t = String::new();
    if with_header {
        t.push_str("Region\tGroup\tmax_MAF\tPvalue\tPvalue_Burden\tPvalue_SKAT\tBETA_Burden\tSE_Burden\t");
        if cond { t.push_str("Pvalue_cond\tPvalue_Burden_cond\tPvalue_SKAT_cond\tBETA_Burden_cond\tSE_Burden_cond\t"); }
        t.push_str("MAC\t");
        if binary { t.push_str("MAC_case\tMAC_control\t"); }
        t.push_str("Number_rare\tNumber_ultra_rare\n");
    }
    for r in regions {
        for row in &r.rows {
            match row {
                SkRow::Cell { group, max_maf, p, beta, se, cond, mac, mac_case, mac_ctrl, n_rare, n_ur } => {
                    t.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t", r.name, group, num(*max_maf), opt(p[0]), opt(p[1]), opt(p[2]), opt(*beta), opt(*se)));
                    if let Some((pc, bc, sc)) = cond { t.push_str(&format!("{}\t{}\t{}\t{}\t{}\t", opt(pc[0]), opt(pc[1]), opt(pc[2]), opt(*bc), opt(*sc))); }
                    t.push_str(&format!("{}\t", num(*mac)));
                    if binary { t.push_str(&format!("{}\t{}\t", num(*mac_case), num(*mac_ctrl))); }
                    t.push_str(&format!("{}\t{}\n", num(*n_rare), num(*n_ur)));
                }
                SkRow::Cauchy { p, cond } => {
                    let c = match cond { Some(pc) => format!("{}\t{}\t{}\tNA\tNA\t", opt(pc[0]), opt(pc[1]), opt(pc[2])), None => String::new() };
                    t.push_str(&format!("{}\tCauchy\tNA\t{}\t{}\t{}\tNA\tNA\t{}NA\t{}NA\tNA\n", r.name, opt(p[0]), opt(p[1]), opt(p[2]), c, if binary { "NA\tNA\t" } else { "" }));
                }
            }
        }
    }
    t
}

fn append(path: &str, text: &str, truncate: bool) -> Result<(), String> {
    let mut f = std::fs::OpenOptions::new().create(true).write(true).append(!truncate).truncate(truncate).open(path).map_err(|e| format!("cannot write {path}: {e}"))?;
    f.write_all(text.as_bytes()).map_err(|e| e.to_string())
}

/// A region whose SKAT-O part waits to be run beside others (see `run()`).
struct Deferred { reg: Region, out: RegionOut, weight: Vec<f64>, i: usize, cth: usize }

/// The SKAT-O part of the regions of a window, the regions shared among the threads; `None`
/// for a region without a marker to test (SAIGE does not call it then).
fn skato_window(t: &Tester, w: &[Deferred]) -> Vec<Option<Result<(SkRegion, f64), String>>> {
    let need: Vec<usize> = (0..w.len()).filter(|&k| rsum(&w[k].out.num_ur, false) + rsum(&w[k].out.num_rare, false) > 0.0).collect();
    let mut res: Vec<Option<Result<(SkRegion, f64), String>>> = (0..w.len()).map(|_| None).collect();
    let threads = t.ctx.o.threads.clamp(1, need.len().max(1));
    let next = std::sync::atomic::AtomicUsize::new(0);
    let got: Vec<Vec<(usize, Result<(SkRegion, f64), String>)>> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads).map(|_| sc.spawn(|| {
            let mut v = Vec::new();
            loop {
                let q = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if q >= need.len() { break; }
                let d = &w[need[q]];
                v.push((need[q], skato(t, &d.reg, &d.out, &d.weight, 1)));
            }
            v
        })).collect();
        hs.into_iter().map(|h| h.join().expect("a thread of the SKAT-O tests")).collect()
    });
    for v in got { for (k, r) in v { res[k] = Some(r); } }
    res
}

/// The rows of `.markerList.txt` of a region.
fn marker_rows(reg: &Region, out: &RegionOut, max_maf: &[f64]) -> Result<Vec<[String; 5]>, String> {
    let snp = reg.snp.as_ref().expect("markers");
    let mut rows = Vec::new();
    for j in 0..reg.annos.len() {
        for mm in 0..max_maf.len() {
            let jm = j * max_maf.len() + mm;
            if !out.anno_maf.iter().any(|r| r[jm] > 0) { continue; }
            let names = |kind: u8| -> String { (0..out.q0).filter(|&k| out.indicator[k] == kind && out.anno_maf[k][jm] > 0).map(|k| snp[k].as_str()).collect::<Vec<&str>>().join(",") };
            rows.push([reg.name.clone(), reg.annos[j].clone(), as_char(max_maf[mm]), names(1), names(2)]);
        }
    }
    if rows.is_empty() { return Err("attempt to set 'colnames' on an object with less than two dimensions".to_string()); }
    Ok(rows)
}

// ---------------------------------------------------------------- SAIGE.Region()

/// The set tests: `SAIGE.Region()`.
// unused_assignments: the macro `flush` sets what the end of a chunk writes, also where an error follows
#[allow(clippy::too_many_lines, unused_assignments)]
pub fn run(o: &Opts, m: &Model, ratios: &Ratios, cate_max: Vec<f64>, sigma: Option<&super::sigma::Sigma>, fast: bool, t0: std::time::Instant) -> Result<(), String> {
    let g = o.group.as_ref().expect("the options of the set tests");
    let (mut geno, info) = open_geno(o, m)?;
    // SPAGMMATtest(): conditioning switches the fast test off; the conditioning markers are then
    // looked up, read and tested, and for a binary trait their scale factors set, before SAIGE.Region()
    let fast_off = !o.condition.is_empty() && fast;
    let fast = fast && !fast_off;
    let none: [usize; 0] = [];
    // for every sample of the model: 1 a case, 0 a control, 2 neither (a quantitative trait: 0)
    let group: Vec<u8> = (0..m.n).map(|i| if !m.binary { 0 } else if m.y[i] == 1.0 { 1 } else if m.y[i] == 0.0 { 0 } else { 2 }).collect();
    let tol1 = fast_libm::pow(f64::EPSILON, 0.25);
    let cond = if o.condition.is_empty() { None } else {
        super::cond::announce(fast_off);
        let (vars, q) = match &mut geno {
            Geno::Bgen(_) => return Err(super::cond::BGEN_FAILS.to_string()),
            Geno::Plink(p) => {
                let gis = super::cond::lookup_plink(&p.shared.bim, o)?;
                super::cond::check_weights(o, gis.len())?;
                let mut raw = vec![0u8; p.shared.bpm];
                let mut vars = Vec::with_capacity(gis.len());
                for (k, &gi) in gis.iter().enumerate() {
                    if let Fetched::Plink { p: sh, held, .. } = p.fetch(gi, if k == 0 { 0 } else { gis[k - 1] }) {
                        sh.fill(&held, &mut raw)?;
                        vars.push(super::cond::plink_variant(&raw, &sh.samples.pos_in_fam, sh.alt_first));
                    }
                }
                (vars, gis.len())
            }
            Geno::Pgen(p) => { let v = p.cond_markers(o, info.as_ref().expect("the table of markers"))?; let q = v.len(); (v, q) }
            Geno::Vcf(v) => {
                let q = super::source::Source::cond_lookup(v, o)?;
                super::cond::check_weights(o, q)?;
                (super::source::Source::cond_read(v, o, q)?, q)
            }
        };
        let ctx0 = Ctx { m, o, ratios, cate_max: cate_max.clone(), pos_in_fam: &none, group: &group, tol1, sigma, fast, cond: None };
        Some(super::cond::build(&ctx0, vars, q)?)
    };
    let set = match &cond {
        Some(c) => Some(set_cond(m, o, c, &BetaWeights::new(g.weights_beta[0], g.weights_beta[1])?, tol1)?),
        None => None,
    };
    // SPAGMMATtest(): R's print() of two notes on standard output
    if g.r_corr == 0.0 && o.firth {
        println!("[1] \"WARNING: Note that the Firth correction has not been implemented for Burden test effect sizes when SKAT-O test is conducted. If the corrected Burden test effect sizes is needed, please use r.corr=1 to only conduct Burden test.\"");
        if g.single { println!("[1] \"Firth correction will be used for effect sizes of single variant tests\""); }
    }
    // the cut-offs of --maxMAC_in_groupTest as frequencies, with those of --maxMAF_in_groupTest
    let max_maf_limit = g.max_maf.iter().copied().fold(f64::NAN, f64::max);
    let mut max_maf = g.max_maf.clone();
    let from_mac: Vec<f64> = g.max_mac.iter().filter(|&&c| c > 0.0).map(|&c| c / (2 * m.n) as f64).collect();
    if !from_mac.is_empty() {
        for &f in &from_mac {
            if !(f > 0.0) { return Err("maxMAC_in_groupTest_to_MAF[i] should be a numeric value greater than0\n".to_string()); }
            if f > 0.5 { return Err("maxMAC_in_groupTest_to_MAF[i] should be a numeric value less than or equal to 0.5\n".to_string()); }
        }
        for f in from_mac { if !max_maf.contains(&f) { max_maf.push(f); } }
        let mut uniq: Vec<f64> = Vec::new();
        for f in max_maf { if !uniq.contains(&f) { uniq.push(f); } }
        uniq.sort_by(|a, b| a.total_cmp(b));
        max_maf = uniq;
    }
    // checkOutputFile(), the kind of test, the files of the C++ part
    let main_file = std::fs::File::create(&o.out).map_err(|_| format!("Output file {} can't be opened\n", o.out))?;
    let burden = if g.r_corr == 0.0 { false } else if g.r_corr == 1.0 { true } else { return Err("r.corr needs to be either 1 (BURDEN test) or 0 (SKAT-O test)\n".to_string()) };
    let single = g.single || !burden;
    let mut main_out = std::io::BufWriter::with_capacity(1 << 16, main_file);
    if burden {
        let h = format!("Region\tGroup\tmax_MAF\tPvalue_Burden\tBETA_Burden\tSE_Burden\t{}MAC\t{}Number_rare\tNumber_ultra_rare\n", if cond.is_some() { "Pvalue_Burden_c\tBeta_Burden_c\tseBeta_Burden_c\t" } else { "" }, if m.binary { "MAC_case\tMAC_control\t" } else { "" });
        main_out.write_all(h.as_bytes()).map_err(|e| e.to_string())?;
    }
    let single_path = format!("{}.singleAssoc.txt", o.out);
    let mut single_out = if single {
        let f = std::fs::File::create(&single_path).map_err(|_| format!("Output file {single_path} can't be opened\n"))?;
        let mut w = std::io::BufWriter::with_capacity(1 << 16, f);
        w.write_all(header(m.binary, o.imputed, o.more, cond.is_some()).as_bytes()).map_err(|e| e.to_string())?;
        Some(w)
    } else { None };
    let (lines, per, n_regions) = check_group_file(&g.file)?;
    if g.no_weight && per == 3 { return Err("is_no_weight_in_groupTest = TRUE but weights are found in the group file.\n".to_string()); }

    let ctx = Ctx { m, o, ratios, cate_max, pos_in_fam: &none, group: &group, tol1, sigma, fast, cond: cond.as_ref() };
    let t = Tester { ctx, g, max_maf, max_maf_limit, burden, single, cond: set };
    let mut st = State { flag_cur: sigma.is_some(), n_case_last: 0.0, n_ctrl_last: 0.0 };
    // made at the first region with markers (where Boost's constructor may stop the run), kept for the run
    let beta: std::sync::OnceLock<BetaWeights> = std::sync::OnceLock::new();
    let index_path = format!("{}.index", o.out);
    let list_path = format!("{}.markerList.txt", o.out);
    let write = |w: &mut std::io::BufWriter<std::fs::File>, s: &str| w.write_all(s.as_bytes()).map_err(|e| e.to_string());

    let (mut mth, mut in_chunk, mut cth, mut i) = (0usize, 0usize, 1usize, 1usize);
    let (mut start, mut end, mut index_chunk, mut wrote_list) = (true, false, 0usize, false);
    let mut pending: Vec<SkRegion> = Vec::new();
    let mut pending_list: Vec<[String; 5]> = Vec::new();
    let mut temp: Option<String> = None;
    let mut list: Option<Vec<Region>> = None;
    let mut line_at = 0usize;
    let (mut n_done, mut n_markers, mut n_corrected, mut n_corrected_sk) = (0usize, 0usize, 0usize, [0usize; 4]);
    let n_er = std::cell::Cell::new(0usize);
    // SKAT-O without the fast test, on several threads: the regions are read and their markers
    // tested one after the other, and the SKAT-O part of a few regions (`skato()`) runs side by
    // side; what follows it (the files, the counts, the errors) is then done region by region in
    // SAIGE's order, before anything else that could stop or write
    let defer = !burden && !fast && o.threads > 1;
    let mut window: Vec<Deferred> = Vec::new();
    let emit = |out: &RegionOut, temp: &mut Option<String>, main_out: &mut std::io::BufWriter<std::fs::File>, single_out: &mut Option<std::io::BufWriter<std::fs::File>>, n_corrected: &mut usize| -> Result<(), String> {
        for nt in &out.notes {
            match nt {
                Note::Marker(id) => { super::corrected_note(id); *n_corrected += 1; }
                Note::Burden(w) => { super::corrected_note_burden(w); *n_corrected += 1; }
                Note::BurdenCauchy(r) => super::corrected_note_burden_cauchy(r),
                Note::Er(w, k) => { super::er_note(w, *k); n_er.set(n_er.get() + 1); }
            }
        }
        if burden && out.iswrite { write(main_out, &out.burden)?; }
        if let Some(s) = single_out { if out.iswrite { write(s, &out.single)?; } else { *temp = Some(out.single.clone()); } }
        Ok(())
    };
    macro_rules! flush { () => {
        if !window.is_empty() {
            let w = std::mem::take(&mut window);
            let res = skato_window(&t, &w);
            for (d, r) in w.into_iter().zip(res) {
                emit(&d.out, &mut temp, &mut main_out, &mut single_out, &mut n_corrected)?;
                if single && rsum(&d.weight, false).is_nan() { return Err(NA_CONDITION.to_string()); }
                n_done += 1;
                n_markers += d.out.indicator.iter().filter(|&&x| x > 0).count();
                if let Some(r) = r {
                    let r = r?.0;
                    pending.push(r);
                    if g.marker_list { pending_list.extend(marker_rows(&d.reg, &d.out, &t.max_maf)?); }
                    index_chunk = d.i;
                    start = d.cth == 1;
                    end = d.i == n_regions;
                }
            }
        }
    } }
    macro_rules! chunk_end { () => {
            if !burden && !pending.is_empty() {
                main_out.flush().map_err(|e| e.to_string())?;
                append(&o.out, &sk_text(&pending, m.binary, t.cond.is_some(), start), start)?;
                sk_notes(&pending, &mut n_corrected_sk);
            }
            if g.marker_list && !pending_list.is_empty() {
                let body: String = pending_list.iter().map(|r| format!("{}\n", r.join("\t"))).collect();
                let fresh = start || !wrote_list;
                let text = if fresh { format!("Region\tGroup\tmax_MAF\tRare_Variants\tUltra_Rare_Variants\n{body}") } else { body };
                append(&list_path, &text, fresh)?;
                wrote_list = true;
            }
            if start {
                append(&index_path, "This is the output index file for SAIGE package to record the end point in case users want to restart the analysis. Please do not modify this file.\nThis is a Region level analysis.\nnEachChunk = 0\n", true)?;
            }
            append(&index_path, &format!("Have completed the analysis of chunk {index_chunk}\n"), false)?;
            if end { append(&index_path, "Have completed the analyses of all chunks.\n", false)?; }
            pending.clear();
            pending_list.clear();
            cth += 1;
    } }
    // the worker threads of the tests (`Pool`) live as long as the regions are read
    std::thread::scope(|sc| -> Result<(), String> {
        let pool = Pool::new(sc, o.threads);
        'regions: while i <= n_regions {
            if mth == in_chunk {
                let to_read = if i + g.groups_per_chunk > n_regions { n_regions - i + 1 } else { g.groups_per_chunk };
                let hi = lines.len().min(line_at + to_read * per);
                list = match region_list(&lines[line_at.min(hi)..hi], per, &g.annos, info.as_ref(), &o.chrom) { Ok(l) => l, Err(e) => { flush!(); return Err(e); } };
                line_at = hi;
                mth = 0;
                in_chunk = to_read;
            }
            mth += 1;
            let Some(regions) = &list else {
                mth = in_chunk;
                i += in_chunk;
                continue;
            };
            let Some(reg) = regions.get(mth - 1) else { flush!(); return Err("subscript out of bounds".to_string()) };
            i += 1;
            if let (Some(snp), false) = (&reg.snp, reg.annos.is_empty()) {
                // set_iterator_inVcf(): the markers of the region, and one that is not there when the region has one marker
                let vcf_ids = || -> Vec<String> {
                    let mut ids = snp.clone();
                    if snp.len() == 1 {
                        let f: Vec<&str> = snp[0].split(':').collect();
                        let p = f.get(1).map(|s| as_numeric(s)).unwrap_or(f64::NAN) + 2.0;
                        ids.push(format!("{}:{}:N:N", f[0], if p.is_nan() { "NA".to_string() } else { as_char(p) }));
                    }
                    ids
                };
                if let Geno::Vcf(v) = &mut geno {
                    match v.region_list(&vcf_ids()) { Ok(true) => continue 'regions, Ok(false) => {} Err(e) => { flush!(); return Err(e); } }
                }
                let weight: Vec<f64> = if g.no_weight { vec![1.0; snp.len()] } else { reg.weight.iter().map(|s| as_numeric(s)).collect() };
                if beta.get().is_none() {
                    match BetaWeights::new(g.weights_beta[0], g.weights_beta[1]) { Ok(b) => { let _ = beta.set(b); } Err(e) => { flush!(); return Err(e); } }
                }
                let beta_pdf = beta.get().expect("the beta weights");
                st.flag_cur = if !fast { sigma.is_some() } else { false };
                let mut out = match t.main_region(&mut st, &pool, &mut geno, reg, &weight, beta_pdf) { Ok(x) => x, Err(e) => { flush!(); return Err(e); } };
                if defer {
                    window.push(Deferred { reg: reg.clone(), out, weight, i, cth });
                    if window.len() >= 2 * o.threads { flush!(); }
                    if mth == in_chunk { flush!(); chunk_end!(); }
                    continue 'regions;
                }
                emit(&out, &mut temp, &mut main_out, &mut single_out, &mut n_corrected)?;
                if burden && fast && !out.iswrite {
                    st.flag_cur = true;
                    if let Geno::Vcf(v) = &mut geno { v.region_list(&vcf_ids())?; }
                    out = t.main_region(&mut st, &pool, &mut geno, reg, &weight, beta_pdf)?;
                    emit(&out, &mut temp, &mut main_out, &mut single_out, &mut n_corrected)?;
                }
                if single && rsum(&weight, false).is_nan() { return Err(NA_CONDITION.to_string()); }
                n_done += 1;
                n_markers += out.indicator.iter().filter(|&&x| x > 0).count();
                if rsum(&out.num_ur, false) + rsum(&out.num_rare, false) > 0.0 {
                    if !burden {
                        let (mut rows, cct) = skato(&t, reg, &out, &weight, o.threads)?;
                        if fast {
                            if cct.is_nan() { return Err(NA_CONDITION.to_string()); }
                            if cct < o.pval_cutoff {
                                st.flag_cur = true;
                                if let Geno::Vcf(v) = &mut geno { v.region_list(&vcf_ids())?; }
                                out = t.main_region(&mut st, &pool, &mut geno, reg, &weight, beta_pdf)?;
                                emit(&out, &mut temp, &mut main_out, &mut single_out, &mut n_corrected)?;
                                rows = skato(&t, reg, &out, &weight, o.threads)?.0;
                            } else if let (Some(s), Some(tmp)) = (&mut single_out, &temp) {
                                write(s, tmp)?;
                            }
                        }
                        pending.push(rows);
                    }
                    if g.marker_list { pending_list.extend(marker_rows(reg, &out, &t.max_maf)?); }
                    index_chunk = i;
                    start = cth == 1;
                    end = i == n_regions;
                }
            }
            if mth == in_chunk { flush!(); chunk_end!(); }
        }
        flush!();
        Ok(())
    })?;
    main_out.flush().map_err(|e| e.to_string())?;
    if let Some(s) = &mut single_out { s.flush().map_err(|e| e.to_string())?; }
    super::corrected_count_sets(n_corrected);
    super::corrected_count_skato(n_corrected_sk);
    super::er_count(n_er.get());
    eprintln!("saige_fast {}: {} samples, {} regions of {} tested, {} markers in them pass the filters, {} thread{}, {:.1} s", env!("CARGO_PKG_VERSION"), m.n, n_done, n_regions, n_markers, o.threads, if o.threads == 1 { "" } else { "s" }, t0.elapsed().as_secs_f64());
    eprintln!("Wrote {}", o.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fast_openblas::v0334 as ob;

    /// `product` gives the bits of OpenBLAS's `dgemm` (`ob::dgemm`), on one and several threads.
    #[test]
    fn product_is_dgemm() {
        let mut x = 12345u64;
        let mut next = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; (x >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
        for &(r, c, n) in &[(2usize, 2usize, 7usize), (5, 3, 600), (9, 9, 1000), (4, 7, 255), (13, 5, 513), (8, 11, 2000), (3, 2, 1)] {
            let a_rows: Vec<Vec<f64>> = (0..r).map(|_| (0..n).map(|_| next()).collect()).collect();
            let b_cols: Vec<Vec<f64>> = (0..c).map(|_| (0..n).map(|_| next() * 1e3).collect()).collect();
            let mut a = vec![0.0f64; r * n];
            for i in 0..r { for k in 0..n { a[i + k * r] = a_rows[i][k]; } }
            let b: Vec<f64> = b_cols.iter().flat_map(|v| v.iter().copied()).collect();
            let mut want = vec![0.0f64; r * c];
            ob::dgemm(b'N', b'N', r, c, n, 1.0, &a, r, &b, n, 0.0, &mut want, r);
            for threads in [1, 3] {
                let got = product(&a_rows, &b_cols, n, threads);
                assert!(got.iter().zip(&want).all(|(g, w)| g.to_bits() == w.to_bits()), "r {r} c {c} n {n} threads {threads}");
                let plain = { let chunks = gemm_chunks(n); let mut o = vec![0.0f64; r * c]; gemm_cols(&a_rows, &b_cols, &chunks, 0, &mut o); o };
                assert!(plain.iter().zip(&want).all(|(g, w)| g.to_bits() == w.to_bits()), "plain: r {r} c {c} n {n}");
            }
        }
    }
}
