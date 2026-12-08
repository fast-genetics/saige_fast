// SPDX-License-Identifier: GPL-3.0-or-later
//! The two inner loops of the pass over the markers, read straight from the packed
//! genotypes with AVX2 and FMA: the dot product of a marker's standardised genotypes with a
//! vector, and the addition of a multiple of them to a vector. Both give the bits of the
//! plain path (`Markers::std_geno`, then `sdot` of OpenBLAS's Haswell kernel, then the
//! addition sample by sample): the standardised genotype of a sample is one of four numbers
//! per marker, picked by its two bits, the dot product keeps the kernel's four running sums
//! of eight lanes, and the markers of a group take the samples a stretch at a time so that
//! the vector stays in the first cache.
use super::geno1::Markers;

/// Can the vector forms run on this processor?
pub fn available() -> bool {
    #[cfg(target_arch = "x86_64")]
    { is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") && std::env::var_os("SAIGE_FAST_PLAIN").is_none() }
    #[cfg(not(target_arch = "x86_64"))]
    { false }
}

/// The dot products of `b` with the standardised genotypes of the markers `m0 .. m0 + vals.len()`
/// (`arma::dot` of more than 32 floats, that is `sdot` of the Haswell kernel).
///
/// # Safety
/// The processor must have AVX2 and FMA (`available()`), and `n == b.len() > 32`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
pub unsafe fn dots(grm: &Markers, m0: usize, n: usize, b: &[f32], vals: &mut [f32]) {
    use std::arch::x86_64::*;
    const GROUP: usize = 64;
    // samples per stretch: a multiple of 32
    const STRETCH: usize = 2048;
    let n1 = n & !31;
    let shifts = _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14);
    let three = _mm256_set1_epi32(3);
    let pb = b.as_ptr();
    let mut g0 = 0;
    while g0 < vals.len() {
        let k = GROUP.min(vals.len() - g0);
        let z = _mm256_setzero_ps();
        let mut acc = [[z; 4]; GROUP];
        let mut tables = [z; GROUP];
        for j in 0..k {
            let t = grm.std_values(m0 + g0 + j);
            tables[j] = _mm256_setr_ps(t[0], t[1], t[2], 0.0, 0.0, 0.0, 0.0, 0.0);
        }
        let mut i0 = 0;
        while i0 < n1 {
            let i1 = (i0 + STRETCH).min(n1);
            for j in 0..k {
                let raw = grm.raw(m0 + g0 + j).as_ptr();
                let table = tables[j];
                let [mut c0, mut c1, mut c2, mut c3] = acc[j];
                let mut i = i0;
                while i < i1 {
                    // 32 samples are 8 bytes; 8 samples are 16 bits
                    let w = std::ptr::read_unaligned(raw.add(i / 4) as *const u64);
                    macro_rules! y {
                        ($q:expr) => {
                            _mm256_permutevar8x32_ps(table, _mm256_and_si256(_mm256_srlv_epi32(_mm256_set1_epi32(((w >> (16 * $q)) & 0xffff) as i32), shifts), three))
                        };
                    }
                    c0 = _mm256_fmadd_ps(_mm256_loadu_ps(pb.add(i)), y!(0), c0);
                    c1 = _mm256_fmadd_ps(_mm256_loadu_ps(pb.add(i + 8)), y!(1), c1);
                    c2 = _mm256_fmadd_ps(_mm256_loadu_ps(pb.add(i + 16)), y!(2), c2);
                    c3 = _mm256_fmadd_ps(_mm256_loadu_ps(pb.add(i + 24)), y!(3), c3);
                    i += 32;
                }
                acc[j] = [c0, c1, c2, c3];
            }
            i0 = i1;
        }
        for j in 0..k {
            let m = m0 + g0 + j;
            let a = acc[j];
            // the upper four lanes onto the lower four, the four sums together, then across
            let q0 = _mm_add_ps(_mm256_castps256_ps128(a[0]), _mm256_extractf128_ps(a[0], 1));
            let q1 = _mm_add_ps(_mm256_castps256_ps128(a[1]), _mm256_extractf128_ps(a[1], 1));
            let q2 = _mm_add_ps(_mm256_castps256_ps128(a[2]), _mm256_extractf128_ps(a[2], 1));
            let q3 = _mm_add_ps(_mm256_castps256_ps128(a[3]), _mm256_extractf128_ps(a[3], 1));
            let s = _mm_add_ps(_mm_add_ps(q0, q1), _mm_add_ps(q2, q3));
            let h = _mm_hadd_ps(s, s);
            let mydot = _mm_cvtss_f32(_mm_hadd_ps(h, h));
            // the last samples, in double
            let t = grm.std_values(m);
            let t4 = [t[0], t[1], t[2], 0.0f32];
            let raw = grm.raw(m);
            let mut tail = 0.0f64;
            for i in n1..n { tail += (t4[((raw[i / 4] >> (2 * (i % 4))) & 3) as usize] * b[i]) as f64; }
            vals[g0 + j] = (tail + mydot as f64) as f32;
        }
        g0 += k;
    }
}

/// `out[i] += lut[code of sample i]` for the samples whose packed genotypes are `raw` (four
/// to a byte, the first sample of `out` in the low bits of the first byte).
///
/// # Safety
/// The processor must have AVX2, and `raw` must hold `out.len()` samples.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn add_terms(raw: &[u8], lut: [f32; 4], out: &mut [f32]) {
    use std::arch::x86_64::*;
    let n = out.len();
    let table = _mm256_setr_ps(lut[0], lut[1], lut[2], lut[3], 0.0, 0.0, 0.0, 0.0);
    let shifts = _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14);
    let three = _mm256_set1_epi32(3);
    let (pr, po) = (raw.as_ptr(), out.as_mut_ptr());
    let n8 = n & !7;
    let mut i = 0;
    while i < n8 {
        let w = std::ptr::read_unaligned(pr.add(i / 4) as *const u16);
        let idx = _mm256_and_si256(_mm256_srlv_epi32(_mm256_set1_epi32(w as i32), shifts), three);
        let p = po.add(i);
        _mm256_storeu_ps(p, _mm256_add_ps(_mm256_loadu_ps(p), _mm256_permutevar8x32_ps(table, idx)));
        i += 8;
    }
    for k in n8..n { out[k] += lut[((raw[k / 4] >> (2 * (k % 4))) & 3) as usize]; }
}
