// SPDX-License-Identifier: GPL-3.0-or-later
//! The covariance matrix of the mixed model, Sigma = tau0 diag(1/W) + tau1 K, as SAIGE's C++
//! code applies it: the product K b and the solution of Sigma x = b, in `float`.
//!
//! With the full relationship matrix K = G G' / M is never formed. K b is a pass over the
//! markers (`parallelCrossProd`: for each marker the dot product of its standardised
//! genotypes with b, then that multiple of the genotypes added to the result, in the order
//! of the markers), and Sigma x = b is solved by conjugate gradients with the diagonal of
//! Sigma as the preconditioner (`getPCG1ofSigmaAndVector`).
use super::arma::{dot, tdot};
use fast_openblas::v0330::arma_dot_f32_haswell_rows;
use super::geno1::Geno1;

pub trait Sigma {
    fn n(&self) -> usize;
    /// `getPCG1ofSigmaAndVector(wVec, tauVec, bVec, maxiterPCG, tolPCG)`
    fn solve(&mut self, w: &[f32], tau: [f32; 2], b: &[f32]) -> Vec<f32>;
    /// `getCrossprodMatAndKin(bVec)`: K b
    fn kin(&mut self, b: &[f32]) -> Vec<f32>;
    /// the iterations of the last `solve` (0 for a direct solver)
    fn last_iter(&self) -> usize { 0 }
    /// leave the markers `[lo, hi]` out of the matrix, or none (the full matrix only)
    fn set_loco(&mut self, _range: Option<(usize, usize)>) {}
}

/// The full relationship matrix, from the genotypes.
pub struct FullGrm<'a> {
    pub g: &'a Geno1,
    pub diag_one: bool,
    pub max_iter: usize,
    pub tol: f32,
    /// leave the markers `[lo, hi]` (places among the kept markers) out: one chromosome
    pub loco: Option<(usize, usize)>,
    diag_kin: Option<Vec<f32>>,
    /// for the chromosome left out: the diagonal without it
    diag_kin_loco: Option<((usize, usize), Vec<f32>)>,
    iters: usize,
    scratch: Vec<f32>,
    /// threads for the pass over the markers; the result does not depend on it
    pub threads: usize,
    /// for several threads: the packed genotypes again, cut into pieces of samples
    pieces: Vec<Vec<u8>>,
    /// the vector forms of the inner loops can run (AVX2 and FMA); the bits are the same without
    pub simd: bool,
}

impl<'a> FullGrm<'a> {
    pub fn new(g: &'a Geno1, diag_one: bool, max_iter: usize, tol: f32) -> FullGrm<'a> {
        FullGrm { g, diag_one, max_iter, tol, loco: None, diag_kin: None, diag_kin_loco: None, iters: 0, scratch: vec![0.0; g.n], threads: 1, pieces: Vec::new(), simd: super::kernel::available() }
    }

    /// The sum over the markers `lo..hi` of (g . b) g, marker after marker (`CorssProd`).
    /// The markers are taken a few at a time: their standardised genotypes are written out,
    /// the dot products with b computed (each as `arma::dot` computes it), and then every
    /// sample's sum takes the markers' terms in their order, as SAIGE's loop does.
    fn pass(&mut self, lo: usize, hi: usize, b: &[f32]) -> Vec<f32> {
        let n = self.g.n;
        if self.threads > 1 && hi - lo >= 4 * self.threads && n >= 64 { return self.pass_threads(lo, hi, b); }
        #[cfg(target_arch = "x86_64")]
        if self.simd && n > 32 {
            // the dot product of every marker, then the sums a piece of the samples at a time
            let grm = &self.g.grm;
            let mut vals = vec![0.0f32; hi - lo];
            // SAFETY: `simd` says that the processor has AVX2 and FMA; b has n > 32 elements
            unsafe { super::kernel::dots(grm, lo, n, b, &mut vals) };
            let mut out = vec![0.0f32; n];
            const PIECE: usize = 8192;
            let mut p0 = 0;
            while p0 < n {
                let p1 = (p0 + PIECE).min(n);
                for (j, &val) in vals.iter().enumerate() {
                    let sv = grm.std_values(lo + j);
                    let lut = [val * sv[0], val * sv[1], val * sv[2], val * 0.0f32];
                    // SAFETY: as above; the bytes from p0 / 4 on hold the samples p0..p1
                    unsafe { super::kernel::add_terms(&grm.raw(lo + j)[p0 / 4..], lut, &mut out[p0..p1]) };
                }
                p0 = p1;
            }
            return out;
        }
        let mut out = vec![0.0f32; n];
        // rows of at most 256 kB
        let k_max = ((1usize << 16) / n.max(1)).clamp(1, 64);
        if self.scratch.len() < k_max * n { self.scratch.resize(k_max * n, 0.0); }
        let mut vals = [0.0f32; 64];
        let mut m = lo;
        while m < hi {
            let k = k_max.min(hi - m);
            for j in 0..k { self.g.grm.std_geno(m + j, n, &mut self.scratch[j * n..(j + 1) * n]); }
            let rows = &self.scratch[..k * n];
            arma_dot_f32_haswell_rows(b, rows, &mut vals[..k]);
            const BLOCK: usize = 4096;
            let mut i0 = 0;
            while i0 < n {
                let i1 = (i0 + BLOCK).min(n);
                for j in 0..k {
                    let (val, row) = (vals[j], &rows[j * n + i0..j * n + i1]);
                    for (o, &v) in out[i0..i1].iter_mut().zip(row) { *o += val * v; }
                }
                i0 = i1;
            }
            m += k;
        }
        out
    }

    /// `pass` on several threads, with the same bits: first the dot product of every marker
    /// with b (the markers shared out among the threads), then the sums (the samples shared
    /// out), every sample's sum taking the markers' terms in the order of the markers. The
    /// term of a sample is one of four numbers per marker (the dot product times the
    /// standardised value of its genotype, or times zero when the genotype is missing), so
    /// the second step reads the packed genotypes directly.
    fn pass_threads(&mut self, lo: usize, hi: usize, b: &[f32]) -> Vec<f32> {
        let n = self.g.n;
        let t = self.threads;
        let grm = &self.g.grm;
        let mm = hi - lo;
        let simd = self.simd;
        let mut vals = vec![0.0f32; mm];
        let per = mm.div_ceil(t);
        std::thread::scope(|sc| {
            for (c, chunk) in vals.chunks_mut(per).enumerate() {
                sc.spawn(move || {
                    #[cfg(target_arch = "x86_64")]
                    if simd && n > 32 {
                        // SAFETY: `simd` says that the processor has AVX2 and FMA; b has n > 32 elements
                        unsafe { super::kernel::dots(grm, lo + c * per, n, b, chunk) };
                        return;
                    }
                    let k_max = ((1usize << 16) / n.max(1)).clamp(1, 64);
                    let mut rows = vec![0.0f32; k_max * n];
                    let (m0, len) = (lo + c * per, chunk.len());
                    let mut j = 0;
                    while j < len {
                        let k = k_max.min(len - j);
                        for q in 0..k { grm.std_geno(m0 + j + q, n, &mut rows[q * n..(q + 1) * n]); }
                        arma_dot_f32_haswell_rows(b, &rows[..k * n], &mut chunk[j..j + k]);
                        j += k;
                    }
                });
            }
        });
        // The second step reads the packed genotypes cut into pieces of samples, each piece
        // holding its bytes of every marker one after the other, so that a thread reads its
        // pieces from start to end (a second copy of the packed genotypes, made once).
        let piece = (n.div_ceil(t)).div_ceil(4).clamp(1, 2048) * 4;
        let npieces = n.div_ceil(piece);
        if self.pieces.len() != npieces {
            let mm_all = grm.len();
            let mut pieces: Vec<Vec<u8>> = (0..npieces).map(|c| { let w = (piece.min(n - c * piece)).div_ceil(4); Vec::with_capacity(w * mm_all) }).collect();
            for m in 0..mm_all {
                let r = grm.raw(m);
                for (c, p) in pieces.iter_mut().enumerate() {
                    let w = (piece.min(n - c * piece)).div_ceil(4);
                    p.extend_from_slice(&r[c * piece / 4..c * piece / 4 + w]);
                }
            }
            self.pieces = pieces;
        }
        let pieces = &self.pieces;
        let mut out = vec![0.0f32; n];
        let vals = &vals;
        let next = std::sync::atomic::AtomicUsize::new(0);
        let next = &next;
        // the pieces of the result, handed out one at a time
        let slots: Vec<std::sync::Mutex<&mut [f32]>> = out.chunks_mut(piece).map(std::sync::Mutex::new).collect();
        let slots = &slots;
        std::thread::scope(|sc| {
            for _ in 0..t.min(npieces) {
                sc.spawn(move || {
                    loop {
                        let c = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if c >= npieces { break; }
                        let mut guard = slots[c].lock().unwrap();
                        let o: &mut [f32] = &mut **guard;
                        let w = o.len().div_ceil(4);
                        let full = o.len() / 4;
                        let data = &pieces[c];
                        for (j, &val) in vals.iter().enumerate() {
                            let m = lo + j;
                            let sv = grm.std_values(m);
                            let lut = [val * sv[0], val * sv[1], val * sv[2], val * 0.0f32];
                            let r = &data[m * w..(m + 1) * w];
                            #[cfg(target_arch = "x86_64")]
                            if simd {
                                // SAFETY: the processor has AVX2; r holds the samples of this piece
                                unsafe { super::kernel::add_terms(r, lut, o) };
                                continue;
                            }
                            // the terms of two samples at a time, by the four bits that hold their genotypes
                            let mut pair = [[0.0f32; 2]; 16];
                            for (v, p) in pair.iter_mut().enumerate() { *p = [lut[v & 3], lut[v >> 2]]; }
                            for (byte, q) in r[..full].iter().zip(o.chunks_exact_mut(4)) {
                                let x = *byte as usize;
                                let (l, h) = (pair[x & 15], pair[x >> 4]);
                                q[0] += l[0]; q[1] += l[1]; q[2] += h[0]; q[3] += h[1];
                            }
                            for k in full * 4..o.len() { o[k] += lut[((r[k / 4] >> (2 * (k % 4))) & 3) as usize]; }
                        }
                    }
                });
            }
        });
        let _ = slots;
        out
    }

    /// `set_Diagof_StdGeno_LOCO()` for the chromosome left out: the whole diagonal minus the
    /// sum over the chromosome's markers.
    fn diag_loco(&mut self, lo: usize, hi: usize) -> Vec<f32> {
        if let Some((k, d)) = &self.diag_kin_loco { if *k == (lo, hi) { return d.clone(); } }
        let n = self.g.n;
        let mut c = vec![0.0f32; n];
        let mut v = vec![0.0f32; n];
        for m in lo..=hi {
            self.g.grm.std_geno(m, n, &mut v);
            for i in 0..n { c[i] += v[i] * v[i]; }
        }
        let full = self.diag().clone();
        let d: Vec<f32> = (0..n).map(|i| full[i] - c[i]).collect();
        self.diag_kin_loco = Some(((lo, hi), d.clone()));
        d
    }

    /// `Get_Diagof_StdGeno()`: for each sample the sum over the markers of its squared
    /// standardised genotype, added marker after marker.
    fn diag(&mut self) -> &Vec<f32> {
        if self.diag_kin.is_none() {
            let n = self.g.n;
            let mut d = vec![0.0f32; n];
            let mut v = vec![0.0f32; n];
            for m in 0..self.g.grm.len() {
                self.g.grm.std_geno(m, n, &mut v);
                for i in 0..n { d[i] += v[i] * v[i]; }
            }
            self.diag_kin = Some(d);
        }
        self.diag_kin.as_ref().unwrap()
    }

    /// `getDiagOfSigma(wVec, tauVec)`
    fn diag_sigma(&mut self, w: &[f32], tau: [f32; 2]) -> Vec<f32> {
        let n = self.g.n;
        let mut out = vec![0.0f32; n];
        if let Some((lo, hi)) = self.loco {
            // getDiagOfSigma_LOCO
            let d = self.diag_loco(lo, hi);
            let mm = (self.g.grm.len() as i32 - (hi - lo + 1) as i32) as f32;
            for i in 0..n { out[i] = (tau[1] * d[i]) / mm + tau[0] / w[i]; }
        } else if !self.diag_one {
            let mm = self.g.grm.len() as i32 as f32;
            let d = self.diag().clone();
            for i in 0..n { out[i] = tau[1] * d[i] / mm + tau[0] / w[i]; }
        } else {
            for i in 0..n { out[i] = tau[1] + tau[0] / w[i]; }
        }
        for v in out.iter_mut() { if (*v as f64) < 1e-4 { *v = 1e-4f64 as f32; } }
        out
    }

    /// `getCrossprod(bVec, wVec, tauVec)`: Sigma b
    fn sigma_times(&mut self, b: &[f32], w: &[f32], tau: [f32; 2]) -> Vec<f32> {
        let n = b.len();
        if tau[1] == 0.0 {
            return (0..n).map(|i| tau[0] * (b[i] * (1.0f32 / w[i]))).collect();
        }
        let c = self.kin(b);
        (0..n).map(|i| tau[0] * (b[i] * (1.0f32 / w[i])) + tau[1] * c[i]).collect()
    }
}

impl Sigma for FullGrm<'_> {
    fn n(&self) -> usize { self.g.n }
    fn last_iter(&self) -> usize { self.iters }
    fn set_loco(&mut self, range: Option<(usize, usize)>) { self.loco = range; }

    fn kin(&mut self, b: &[f32]) -> Vec<f32> {
        let mm = self.g.grm.len();
        let mut out = self.pass(0, mm, b);
        let d = match self.loco {
            None => mm as i32 as f32,
            Some((lo, hi)) => {
                // parallelCrossProd_LOCO: the sum over all markers minus the sum over the chromosome's
                let c = self.pass(lo, hi + 1, b);
                for i in 0..out.len() { out[i] -= c[i]; }
                (mm as i32 - (hi - lo + 1) as i32) as f32
            }
        };
        for o in out.iter_mut() { *o /= d; }
        out
    }

    fn solve(&mut self, w: &[f32], tau: [f32; 2], b: &[f32]) -> Vec<f32> {
        let n = self.g.n;
        let mut x = vec![0.0f32; n];
        let mut r = b.to_vec();
        let diag = self.diag_sigma(w, tau);
        let minv: Vec<f32> = diag.iter().map(|&d| 1.0f32 / d).collect();
        let mut z: Vec<f32> = (0..n).map(|i| minv[i] * r[i]).collect();
        let mut sumr2 = dot(&r, &r);
        let mut p = z.clone();
        let mut iter = 0;
        while sumr2 > self.tol && iter < self.max_iter {
            iter += 1;
            let ap = self.sigma_times(&p, w, tau);
            let a = tdot(&r, &z) / tdot(&p, &ap);
            for i in 0..n { x[i] += a * p[i]; }
            let r1: Vec<f32> = (0..n).map(|i| r[i] - a * ap[i]).collect();
            let z1: Vec<f32> = (0..n).map(|i| minv[i] * r1[i]).collect();
            let bet = tdot(&z1, &r1) / tdot(&z, &r);
            for i in 0..n { p[i] = z1[i] + bet * p[i]; }
            z = z1;
            r = r1;
            sumr2 = dot(&r, &r);
        }
        self.iters = iter;
        x
    }
}
