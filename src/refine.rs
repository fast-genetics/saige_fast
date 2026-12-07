// SPDX-License-Identifier: GPL-3.0-or-later
//! The second stage: for every candidate pair, and for every sample with itself, the sum over
//! all passing markers of the product of the two standardised genotypes, in `float`, marker
//! after marker (SAIGE's `refineKin` and `get_DiagofKin`).
//!
//! SAIGE looks the product up in a table of nine numbers per marker, and those numbers are
//! the `float` products of the three standardised values. So the sum is
//! `acc = acc + a[g_i] * a[g_j]` with a multiplication and an addition that are each rounded:
//! done here for eight pairs at a time, in the order of the markers, which gives SAIGE's bits.
//!
//! The genotypes are turned from the file's order (marker after marker) into the order the
//! pairs need (sample after sample), 256 markers at a time, and only for the samples that
//! are in a candidate pair. They stay in the two bits of the file; the table of a marker is
//! indexed by those two bits.
use crate::geno::{self, Fileset, Marker};

/// The standardised values of a marker by the two bits of the file: 2 copies, missing (the
/// fill), 1 copy, 0 copies; twice, to fill a register.
fn value_table(mk: &Marker) -> [f32; 8] {
    let a = geno::std_values(mk);
    let t = [a[2], a[(mk.fill as usize).min(2)], a[1], a[0]];
    [t[0], t[1], t[2], t[3], t[0], t[1], t[2], t[3]]
}

/// What one thread owns: a run of the candidate pairs, and the samples in them.
struct Part {
    /// the samples of the pairs, ascending
    samples: Vec<u32>,
    /// the two samples of every pair as places in `samples`; padded to a multiple of 16
    li: Vec<u32>,
    lj: Vec<u32>,
    /// the running sums, padded like the pairs
    acc: Vec<f32>,
    /// 16 words of 16 markers for every sample
    codes: Vec<u32>,
    pairs: usize,
}

const SUB: usize = 256;

/// The two bits of the samples of a part at `nk` markers (rows of `raw` at `rows`), as words
/// of 16 markers.
fn transpose(raw: &[u8], rows: &[usize], bpl: usize, samples: &[u32], codes: &mut [u32]) {
    let nk = rows.len();
    let nw = nk.div_ceil(16);
    for (tile_at, tile) in samples.chunks(64).enumerate() {
        for w in 0..nw {
            let r = &rows[16 * w..(16 * w + 16).min(nk)];
            for (si, &s) in tile.iter().enumerate() {
                let (byte, sh) = ((s >> 2) as usize, (s & 3) * 2);
                let mut word = 0u32;
                for (k, &row) in r.iter().enumerate() {
                    debug_assert!(row + byte < raw.len() && bpl > byte);
                    word |= (((raw[row + byte] >> sh) & 3) as u32) << (2 * k);
                }
                codes[(tile_at * 64 + si) * 16 + w] = word;
            }
        }
    }
}

fn pairs_plain(codes: &[u32], li: &[u32], lj: &[u32], acc: &mut [f32], vt: &[[f32; 8]], pairs: usize) {
    let nk = vt.len();
    for p in 0..pairs {
        let (ci, cj) = (&codes[li[p] as usize * 16..][..16], &codes[lj[p] as usize * 16..][..16]);
        let mut a = acc[p];
        for (w, t16) in vt.chunks(16).enumerate() {
            let (mut wi, mut wj) = (ci[w], cj[w]);
            for t in t16 {
                a += t[(wi & 3) as usize] * t[(wj & 3) as usize];
                wi >>= 2; wj >>= 2;
            }
        }
        acc[p] = a;
        let _ = nk;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pairs_avx2(codes: &[u32], li: &[u32], lj: &[u32], acc: &mut [f32], vt: &[[f32; 8]]) {
    use std::arch::x86_64::*;
    let nk = vt.len();
    let nw = nk.div_ceil(16);
    let c = codes.as_ptr();
    #[inline(always)]
    unsafe fn words(c: *const u32, l: &[u32], w: usize) -> std::arch::x86_64::__m256i {
        use std::arch::x86_64::_mm256_setr_epi32;
        _mm256_setr_epi32(
            *c.add(l[0] as usize * 16 + w) as i32, *c.add(l[1] as usize * 16 + w) as i32, *c.add(l[2] as usize * 16 + w) as i32, *c.add(l[3] as usize * 16 + w) as i32,
            *c.add(l[4] as usize * 16 + w) as i32, *c.add(l[5] as usize * 16 + w) as i32, *c.add(l[6] as usize * 16 + w) as i32, *c.add(l[7] as usize * 16 + w) as i32)
    }
    // sixteen pairs at a time: two sums that do not wait for each other
    let mut g = 0;
    while g < acc.len() {
        let mut a0 = _mm256_loadu_ps(acc.as_ptr().add(g));
        let mut a1 = _mm256_loadu_ps(acc.as_ptr().add(g + 8));
        for w in 0..nw {
            let mut i0 = words(c, &li[g..g + 8], w);
            let mut j0 = words(c, &lj[g..g + 8], w);
            let mut i1 = words(c, &li[g + 8..g + 16], w);
            let mut j1 = words(c, &lj[g + 8..g + 16], w);
            let m = (nk - 16 * w).min(16);
            for k in 0..m {
                let t = _mm256_loadu_ps(vt.get_unchecked(16 * w + k).as_ptr());
                // the table is the same in both halves of the register, and this lookup reads
                // only the two lowest bits of each index
                let x0 = _mm256_permutevar_ps(t, i0);
                let y0 = _mm256_permutevar_ps(t, j0);
                let x1 = _mm256_permutevar_ps(t, i1);
                let y1 = _mm256_permutevar_ps(t, j1);
                // a product rounded to float, then a sum rounded to float: not a fused one
                a0 = _mm256_add_ps(a0, _mm256_mul_ps(x0, y0));
                a1 = _mm256_add_ps(a1, _mm256_mul_ps(x1, y1));
                i0 = _mm256_srli_epi32(i0, 2); j0 = _mm256_srli_epi32(j0, 2);
                i1 = _mm256_srli_epi32(i1, 2); j1 = _mm256_srli_epi32(j1, 2);
            }
        }
        _mm256_storeu_ps(acc.as_mut_ptr().add(g), a0);
        _mm256_storeu_ps(acc.as_mut_ptr().add(g + 8), a1);
        g += 16;
    }
}

/// The diagonal for the samples `s0 ..` (s0 a multiple of 8) at one marker: `diag[s] += a[g_s]^2`.
fn diag_plain(row: &[u8], s0: usize, diag: &mut [f32], t: &[f32; 8]) {
    for (d, v) in diag.iter_mut().enumerate() {
        let s = s0 + d;
        let a = t[((row[s >> 2] >> ((s & 3) * 2)) & 3) as usize];
        *v += a * a;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn diag_avx2(row: &[u8], s0: usize, diag: &mut [f32], t: &[f32; 8]) {
    use std::arch::x86_64::*;
    let tv = _mm256_loadu_ps(t.as_ptr());
    let sq = _mm256_mul_ps(tv, tv);
    let shifts = _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14);
    let full = diag.len() / 8;
    let b = row.as_ptr().add(s0 / 4);
    for q in 0..full {
        let w = u16::from_le_bytes([*b.add(2 * q), *b.add(2 * q + 1)]) as i32;
        let idx = _mm256_srlv_epi32(_mm256_set1_epi32(w), shifts);
        let p = diag.as_mut_ptr().add(8 * q);
        _mm256_storeu_ps(p, _mm256_add_ps(_mm256_loadu_ps(p), _mm256_permutevar_ps(sq, idx)));
    }
    diag_plain(row, s0 + 8 * full, &mut diag[8 * full..], t);
}

pub struct Refined {
    /// the sum of every candidate pair, in the order of the pairs
    pub acc: Vec<f32>,
    /// the sum of every sample with itself
    pub diag: Vec<f32>,
}

/// `markers[k]` is the k-th passing marker and `pass_at[k]` its place in the file.
pub fn refine(fs: &mut Fileset, markers: &[Marker], pass_at: &[u32], cand: &[(u32, u32)], threads: usize, want_diag: bool, plain: bool) -> Result<Refined, String> {
    let (n, bpl) = (fs.n, fs.bpl);
    #[cfg(target_arch = "x86_64")]
    let simd = !plain && is_x86_feature_detected!("avx2");
    #[cfg(not(target_arch = "x86_64"))]
    let simd = { let _ = plain; false };
    let _ = simd;
    // the pairs in runs, one per thread
    let per = cand.len().div_ceil(threads.max(1)).max(1);
    let mut parts: Vec<Part> = cand.chunks(per).map(|run| {
        let mut samples: Vec<u32> = run.iter().flat_map(|&(i, j)| [i, j]).collect();
        samples.sort_unstable(); samples.dedup();
        let place = |s: u32| samples.binary_search(&s).unwrap() as u32;
        let padded = run.len().div_ceil(16) * 16;
        let mut li: Vec<u32> = run.iter().map(|p| place(p.0)).collect();
        let mut lj: Vec<u32> = run.iter().map(|p| place(p.1)).collect();
        li.resize(padded, 0); lj.resize(padded, 0);
        let codes = vec![0u32; samples.len() * 16];
        Part { samples, li, lj, acc: vec![0f32; padded], codes, pairs: run.len() }
    }).collect();
    let mut diag = vec![0f32; if want_diag { n } else { 0 }];
    let diag_per = (n.div_ceil(threads.max(1)).div_ceil(8) * 8).max(8);
    // the markers in blocks of about 64 MB of the file
    let budget = (64usize << 20) / bpl.max(1);
    let mut raw = Vec::new();
    let mut at = 0usize;
    let m = markers.len();
    while at < m {
        let first = pass_at[at] as usize;
        let mut end = at + 1;
        while end < m && (pass_at[end] as usize - first) < budget.max(SUB) && end - at < 1 << 16 { end += 1; }
        let span = pass_at[end - 1] as usize - first + 1;
        fs.read_raw(first, span, &mut raw)?;
        let rows: Vec<usize> = (at..end).map(|k| (pass_at[k] as usize - first) * bpl).collect();
        let vt: Vec<[f32; 8]> = markers[at..end].iter().map(value_table).collect();
        let (raw, rows, vt) = (&raw[..], &rows[..], &vt[..]);
        std::thread::scope(|sc| {
            for part in parts.iter_mut() {
                sc.spawn(move || {
                    for (r, t) in rows.chunks(SUB).zip(vt.chunks(SUB)) {
                        transpose(raw, r, bpl, &part.samples, &mut part.codes);
                        #[cfg(target_arch = "x86_64")]
                        if simd {
                            // SAFETY: AVX2 was detected; the pairs are padded to a multiple of 16
                            unsafe { pairs_avx2(&part.codes, &part.li, &part.lj, &mut part.acc, t) };
                            continue;
                        }
                        pairs_plain(&part.codes, &part.li, &part.lj, &mut part.acc, t, part.pairs);
                    }
                });
            }
            for (ci, d) in diag.chunks_mut(diag_per).enumerate() {
                sc.spawn(move || {
                    for (&r, t) in rows.iter().zip(vt) {
                        let row = &raw[r..r + bpl];
                        #[cfg(target_arch = "x86_64")]
                        if simd {
                            // SAFETY: AVX2 was detected; the row holds every sample of the slice
                            unsafe { diag_avx2(row, ci * diag_per, d, t) };
                            continue;
                        }
                        diag_plain(row, ci * diag_per, d, t);
                    }
                });
            }
        });
        at = end;
    }
    let mut acc = Vec::with_capacity(cand.len());
    for p in &parts { acc.extend_from_slice(&p.acc[..p.pairs]); }
    Ok(Refined { acc, diag })
}
