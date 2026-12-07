// SPDX-License-Identifier: GPL-3.0-or-later
//! A PLINK fileset as SAIGE 1.5.1 loads it for the genetic relationship matrix
//! (`setGenoObj` and `Get_OneSNP_Geno_atBeginning` of src/SAIGE_fitGLMM_fast.cpp).
//!
//! Per marker SAIGE counts the alternate allele in single precision, fills missing genotypes
//! with the rounded doubled frequency, and keeps the marker when its minor allele frequency
//! and its missing rate pass. Everything here is `float` arithmetic in SAIGE's order.
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

pub struct Fileset {
    pub prefix: String,
    pub bed_path: String,
    /// samples: the lines of the .fam file
    pub n: usize,
    /// markers: the lines of the .bim file
    pub m: usize,
    pub bpl: usize,
    /// the second column of the .fam file
    pub ids: Vec<String>,
    /// the first column of the .fam file
    pub fam: Vec<String>,
    bed: File,
}

/// The number of lines as `std::getline` counts them: a last line without a newline counts.
fn count_lines(path: &str) -> Result<usize, String> {
    let mut f = File::open(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut buf = vec![0u8; 1 << 20];
    let (mut n, mut last) = (0usize, b'\n');
    loop {
        let got = f.read(&mut buf).map_err(|e| format!("cannot read {path}: {e}"))?;
        if got == 0 { break; }
        n += buf[..got].iter().filter(|&&c| c == b'\n').count();
        last = buf[got - 1];
    }
    if last != b'\n' { n += 1; }
    Ok(n)
}

impl Fileset {
    pub fn open(bed_path: &str, bim_path: &str, fam_path: &str) -> Result<Fileset, String> {
        let text = std::fs::read_to_string(fam_path).map_err(|e| format!("cannot read {fam_path}: {e}"))?;
        let (mut ids, mut fam) = (Vec::new(), Vec::new());
        for (i, line) in text.lines().enumerate() {
            if line.trim().is_empty() { continue; }
            let mut it = line.split_whitespace();
            let (Some(f), Some(d)) = (it.next(), it.next()) else { return Err(format!("{fam_path}: line {} has fewer than two columns", i + 1)); };
            fam.push(f.to_string()); ids.push(d.to_string());
        }
        let n = count_lines(fam_path)?;
        if n != ids.len() { return Err(format!("{fam_path}: {} lines but {} samples (an empty line?)", n, ids.len())); }
        if n == 0 { return Err(format!("{fam_path} has no samples")); }
        let m = count_lines(bim_path)?;
        let bpl = n.div_ceil(4);
        let mut bed = File::open(bed_path).map_err(|e| format!("cannot read {bed_path}: {e}"))?;
        let len = bed.metadata().map_err(|e| format!("{bed_path}: {e}"))?.len();
        let mut magic = [0u8; 3];
        if len < 3 || bed.read_exact(&mut magic).is_err() || magic != [0x6c, 0x1b, 0x01] {
            return Err(format!("{bed_path} is not a PLINK .bed file in variant-major mode"));
        }
        if len - 3 != (m as u64) * (bpl as u64) {
            return Err(format!("{bed_path}: its size does not fit {n} samples and {m} markers"));
        }
        let prefix = bed_path.strip_suffix(".bed").unwrap_or(bed_path).to_string();
        Ok(Fileset { prefix, bed_path: bed_path.to_string(), n, m, bpl, ids, fam, bed })
    }

    /// The bytes of `count` markers from marker `first`.
    pub fn read_raw(&mut self, first: usize, count: usize, raw: &mut Vec<u8>) -> Result<(), String> {
        raw.resize(count * self.bpl, 0);
        self.bed.seek(SeekFrom::Start(3 + (first as u64) * (self.bpl as u64))).map_err(|e| format!("{}: {e}", self.bed_path))?;
        self.bed.read_exact(raw).map_err(|e| format!("{}: {e}", self.bed_path))
    }
}

/// What SAIGE keeps of a marker.
#[derive(Clone, Copy, Debug, Default)]
pub struct Marker {
    /// passes the filters on minor allele frequency and missing rate
    pub pass: bool,
    /// the frequency of the first allele of the .bim file, after missing genotypes were filled
    pub freq: f32,
    /// 1 / sqrt(2 freq (1 - freq)), or 0
    pub inv_std: f32,
    /// the dosage that replaces a missing genotype: 0, 1 or 2
    pub fill: u8,
}

/// The four two-bit codes of a .bed byte counted over a marker: [code 0, 1, 2, 3], where the
/// dosage of the first allele is 2 for code 0, missing for 1, 1 for 2 and 0 for 3.
pub fn count_codes(raw: &[u8], n: usize) -> [u32; 4] {
    let mut c = [0u32; 4];
    let full = n / 4;
    // per byte: the number of codes 1, 2 and 3 from bit tricks; code 0 is the rest
    let (mut c1, mut c2, mut c3) = (0u32, 0u32, 0u32);
    const LO: u64 = 0x5555_5555_5555_5555;
    let mut words = raw[..full].chunks_exact(8);
    for w in &mut words {
        let b = u64::from_le_bytes(w.try_into().unwrap());
        let (lo, hi) = (b & LO, (b >> 1) & LO);
        c1 += (lo & !hi).count_ones(); c2 += (hi & !lo).count_ones(); c3 += (lo & hi).count_ones();
    }
    for &b in words.remainder() {
        let (lo, hi) = (b & 0x55, (b >> 1) & 0x55);
        c1 += (lo & !hi).count_ones(); c2 += (hi & !lo).count_ones(); c3 += (lo & hi).count_ones();
    }
    c[1] = c1; c[2] = c2; c[3] = c3; c[0] = (full * 4) as u32 - c1 - c2 - c3;
    for k in full * 4..n { c[((raw[k / 4] >> (2 * (k % 4))) & 3) as usize] += 1; }
    c
}

/// `Get_OneSNP_Geno_atBeginning` and the lines after its call: frequency, fill and filters.
pub fn marker_qc(raw: &[u8], n: usize, min_maf: f32, max_missing: f32) -> Marker {
    let c = count_codes(raw, n);
    let num_missing = c[1] as i32;
    let mut allele_count = 2 * c[0] as i32 + c[2] as i32;
    let n_i = n as i32;
    let alt_freq = allele_count as f32 / (((n_i - num_missing) * 2) as f32);
    let missing_rate = num_missing as f32 / n as f32;
    // int(round(2 * altFreq)); with no genotype at all the frequency is NaN and C++ leaves the
    // conversion undefined: x86-64 gives the smallest int, and so does this
    let r = (2.0f32 * alt_freq).round();
    let fill: i32 = if r.is_nan() { i32::MIN } else { r as i32 };
    if num_missing > 0 { allele_count = allele_count.wrapping_add(fill.wrapping_mul(num_missing)); }
    let freq = allele_count as f32 / ((n_i * 2) as f32);
    let one_minus = 1.0f32 - freq;
    let maf = if one_minus < freq { one_minus } else { freq };
    let pass = maf >= min_maf && missing_rate <= max_missing;
    let std = (2.0f32 * freq * (1.0f32 - freq)).sqrt();
    let inv_std = if std == 0.0 { 0.0 } else { 1.0f32 / std };
    Marker { pass, freq, inv_std, fill: fill.clamp(0, 3) as u8 }
}

/// The dosages of a marker with missing genotypes filled: one byte per sample, 0, 1 or 2.
pub fn dosages(raw: &[u8], n: usize, fill: u8, out: &mut [u8]) {
    let table = [2u8, fill, 1, 0];
    for (k, o) in out[..n].iter_mut().enumerate() { *o = table[((raw[k / 4] >> (2 * (k % 4))) & 3) as usize]; }
}

/// The three standardised values of a marker, `(g - 2 freq) * invStd` for g = 0, 1, 2, as
/// SAIGE computes them in `float`.
#[inline]
pub fn std_values(mk: &Marker) -> [f32; 3] {
    let f2 = 2.0f32 * mk.freq;
    [(0.0f32 - f2) * mk.inv_std, (1.0f32 - f2) * mk.inv_std, (2.0f32 - f2) * mk.inv_std]
}
