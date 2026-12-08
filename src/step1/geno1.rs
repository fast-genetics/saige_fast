// SPDX-License-Identifier: GPL-3.0-or-later
//! The genotypes of step 1 as `setgeno()` of SAIGE loads them (`setGenoObj` and
//! `Get_OneSNP_Geno_atBeginning` of src/SAIGE_fitGLMM_fast.cpp): for the analysed samples
//! only, every marker gets its allele count, frequency and missing rate in `float`, missing
//! genotypes are filled, and a marker is kept for the relationship matrix, set aside for the
//! variance ratios, or dropped.
//!
//! Before the markers are read SAIGE draws 1,000 marker numbers with `arma::randi`, which in
//! R takes them from R's generator: these are the candidates for the variance ratio among the
//! common markers, and they are taken out of the relationship matrix.
use crate::geno::{count_codes, Fileset};
use fast_rlib::rng::Rng;

/// The markers kept for one purpose: their genotypes (two bits per sample: the count of the
/// first allele, 0 to 2, missing ones filled) and what SAIGE keeps beside them.
#[derive(Default)]
pub struct Markers {
    /// bytes per marker
    pub bpm: usize,
    pub packed: Vec<u8>,
    pub freq: Vec<f32>,
    pub inv_std: Vec<f32>,
    pub mac: Vec<i32>,
    /// the marker's line in the fileset, from 0
    pub index: Vec<u32>,
}

impl Markers {
    pub fn len(&self) -> usize { self.freq.len() }
    pub fn is_empty(&self) -> bool { self.freq.is_empty() }
    pub fn raw(&self, m: usize) -> &[u8] { &self.packed[m * self.bpm..(m + 1) * self.bpm] }
    /// The allele counts of a marker, one per sample.
    pub fn counts(&self, m: usize, n: usize, out: &mut [i32]) {
        let r = self.raw(m);
        for (k, o) in out[..n].iter_mut().enumerate() { *o = ((r[k / 4] >> (2 * (k % 4))) & 3) as i32; }
    }
    /// The three standardised values of a marker, `(g - 2 freq) * invStd` for g = 0, 1, 2.
    #[inline]
    pub fn std_values(&self, m: usize) -> [f32; 3] {
        let f2 = 2.0f32 * self.freq[m];
        [(0.0f32 - f2) * self.inv_std[m], (1.0f32 - f2) * self.inv_std[m], (2.0f32 - f2) * self.inv_std[m]]
    }
    /// The standardised genotypes of a marker.
    #[inline]
    pub fn std_geno(&self, m: usize, n: usize, out: &mut [f32]) {
        let t = self.std_values(m);
        let t4 = [t[0], t[1], t[2], 0.0];
        let r = self.raw(m);
        let full = n / 4;
        for (b, o) in r[..full].iter().zip(out.chunks_exact_mut(4)) {
            let b = *b as usize;
            o[0] = t4[b & 3]; o[1] = t4[(b >> 2) & 3]; o[2] = t4[(b >> 4) & 3]; o[3] = t4[(b >> 6) & 3];
        }
        for k in full * 4..n { out[k] = t4[((r[k / 4] >> (2 * (k % 4))) & 3) as usize]; }
    }
}

pub struct Geno1 {
    /// samples analysed
    pub n: usize,
    /// markers of the fileset
    pub m_total: usize,
    /// the markers of the relationship matrix
    pub grm: Markers,
    /// the markers set aside for the variance ratios
    pub vr: Markers,
    /// for every marker of the fileset: is it in the relationship matrix
    pub in_grm: Vec<bool>,
}

pub struct GenoOpts {
    pub min_maf: f32,
    pub max_missing: f32,
    /// markers are set aside for the variance ratios (`isVarianceRatioinGeno`)
    pub var_ratio: bool,
    /// `g_minMACVarRatio` and `g_maxMACVarRatio` (-1 without categories)
    pub min_mac_vr: f32,
    pub max_mac_vr: f32,
}

/// `arma::randi(1000, distr_param(0, M - 1))` as RcppArmadillo draws it from R's generator, then
/// `arma::unique`: the sorted distinct marker numbers.
pub fn draw_vr_candidates(rng: &mut Rng, m: usize) -> Vec<i32> {
    const RAND_MAX: f64 = 2147483647.0;
    let b = m as i32 - 1;
    let scale = (m as f64) / RAND_MAX;
    let mut v: Vec<i32> = (0..1000).map(|_| {
        let u = rng.runif1(0.0, RAND_MAX);
        b.min((u * scale) as i32)
    }).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// Read the fileset for the samples `index_geno` (their places in the fileset, from 1, rising).
pub fn load(fs: &mut Fileset, index_geno: &[usize], o: &GenoOpts, rng: &mut Rng) -> Result<Geno1, String> {
    let n = index_geno.len();
    let bpm = n.div_ceil(4);
    let all = n == fs.n;
    let candidates: Vec<i32> = if o.var_ratio { draw_vr_candidates(rng, fs.m) } else { Vec::new() };
    let mut g = Geno1 { n, m_total: fs.m, grm: Markers { bpm, ..Default::default() }, vr: Markers { bpm, ..Default::default() }, in_grm: Vec::with_capacity(fs.m) };
    let chunk = ((64usize << 20) / fs.bpl.max(1)).clamp(1, 4096);
    let mut raw = Vec::new();
    let mut sub = vec![0u8; bpm];
    let mut packed = vec![0u8; bpm];
    let n_i = n as i32;
    let mut first = 0;
    while first < fs.m {
        let count = chunk.min(fs.m - first);
        fs.read_raw(first, count, &mut raw)?;
        for k in 0..count {
            let i = first + k;
            let line = &raw[k * fs.bpl..(k + 1) * fs.bpl];
            // the two-bit codes of the analysed samples, in the layout of the file
            let codes: &[u8] = if all { line } else {
                for b in sub.iter_mut() { *b = 0; }
                for (j, &ig) in index_geno.iter().enumerate() {
                    let s = ig - 1;
                    let c = (line[s / 4] >> (2 * (s % 4))) & 3;
                    sub[j / 4] |= c << (2 * (j % 4));
                }
                &sub
            };
            let c = count_codes(codes, n);
            let num_missing = c[1] as i32;
            let mut allele_count = 2 * c[0] as i32 + c[2] as i32;
            let alt_freq = allele_count as f32 / (((n_i - num_missing) * 2) as f32);
            let missing_rate = num_missing as f32 / n as f32;
            let r = (2.0f32 * alt_freq).round();
            let fill: i32 = if r.is_nan() { i32::MIN } else { r as i32 };
            if num_missing > 0 { allele_count = allele_count.wrapping_add(fill.wrapping_mul(num_missing)); }
            let freq = allele_count as f32 / ((n_i * 2) as f32);
            let one_minus = 1.0f32 - freq;
            let maf = if one_minus < freq { one_minus } else { freq };
            let mac = allele_count.min(n_i * 2 - allele_count);
            let mut pass_qc = maf >= o.min_maf && missing_rate <= o.max_missing;
            let mut pass_vr = false;
            if o.var_ratio {
                let macf = mac as f32;
                if o.max_mac_vr != -1.0 {
                    if macf >= o.min_mac_vr && macf < o.max_mac_vr { pass_vr = true; } else if macf >= o.max_mac_vr { pass_vr = candidates.binary_search(&(i as i32)).is_ok(); }
                } else if macf >= o.min_mac_vr {
                    pass_vr = candidates.binary_search(&(i as i32)).is_ok();
                }
                if pass_vr { pass_qc = false; }
            }
            g.in_grm.push(pass_qc);
            if !(pass_qc || pass_vr) { continue; }
            // the allele counts, two bits per sample, missing genotypes filled
            let table = [2u8, fill.clamp(0, 3) as u8, 1, 0];
            for b in packed.iter_mut() { *b = 0; }
            for j in 0..n {
                let code = (codes[j / 4] >> (2 * (j % 4))) & 3;
                packed[j / 4] |= table[code as usize] << (2 * (j % 4));
            }
            let std = (2.0f32 * freq * (1.0f32 - freq)).sqrt();
            let inv_std = if std == 0.0 { 0.0 } else { 1.0f32 / std };
            let dst = if pass_qc { &mut g.grm } else { &mut g.vr };
            dst.packed.extend_from_slice(&packed);
            dst.freq.push(freq);
            dst.inv_std.push(inv_std);
            dst.mac.push(mac);
            dst.index.push(i as u32);
        }
        first += count;
    }
    Ok(g)
}
