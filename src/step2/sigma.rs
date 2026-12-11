// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 2 with a sparse relationship matrix (`--sparseGRMFile`): the covariance matrix
//! Sigma = tau1 K + diag(1 / W) (binary) or tau1 K + tau0 I (quantitative) as
//! `setSparseSigma_new()` builds it in R for the samples of the model, and the solve of
//! Sigma x = g that `SAIGEClass::getPCG1ofSigmaAndGtilde()` makes for every marker: conjugate
//! gradients in double with the diagonal as preconditioner, stopped when the squared norm of
//! the residual is at most 0.02 (not relative to anything) or after 100 steps.
use super::num::dot;
use super::Model;

/// `arma::sp_mat` of Sigma. Armadillo multiplies it with a vector entry by entry in the order
/// of the columns, `out[row] += value * b[column]`; every element of the result is therefore
/// the sum over its row in ascending order of the column, which is how it is stored here.
pub struct Sigma {
    pub n: usize,
    row_ptr: Vec<usize>,
    cols: Vec<u32>,
    vals: Vec<f64>,
    /// one over the diagonal (`1.0 / m_diagSigma`; a sample without a diagonal entry has 1/0)
    minv: Vec<f64>,
    /// the diagonal (0 where there is no entry), and the rows that hold anything but their diagonal entry alone
    diag: Vec<f64>,
    rows: Vec<u32>,
}

/// The vectors of the solve, kept between markers.
#[derive(Default)]
pub struct Pcg { x: Vec<f64>, r: Vec<f64>, z: Vec<f64>, p: Vec<f64>, ap: Vec<f64> }

const MAX_ITER: usize = 100;
const TOL: f64 = 0.02;

impl Sigma {
    /// `setSparseSigma_new(sparseGRMFile, sparseGRMSampleIDFile, relatednessCutoff, sampleID, theta, mu2, traitType)`
    /// and the constructor of `arma::sp_mat` from its locations and values.
    pub fn load(mtx: &str, ids_file: &str, cutoff: f64, m: &Model) -> Result<Sigma, String> {
        let exists = |f: &str| std::path::Path::new(f).is_file();
        if !exists(mtx) { return Err(format!("ERROR! sparseGRMFile {mtx} does not exsit\n")); }
        if !exists(ids_file) { return Err(format!("ERROR! sparseGRMSampleIDFile {ids_file} does not exsit\n")); }
        let text = std::fs::read_to_string(mtx).map_err(|e| format!("cannot read {mtx}: {e}"))?;
        let mut lines = text.lines();
        let head = lines.next().unwrap_or("");
        let h: Vec<String> = head.split_whitespace().map(|t| t.to_ascii_lowercase()).collect();
        if h.len() < 5 || !h[0].starts_with("%%matrixmarket") || h[1] != "matrix" || h[2] != "coordinate" { return Err(format!("{mtx}: not a Matrix Market coordinate file")); }
        if h[3] != "real" && h[3] != "integer" { return Err(format!("{mtx}: a matrix of the kind '{}' has no values for the covariance matrix (SAIGE stops as well)", h[3])); }
        let symmetric = match h[4].as_str() { "symmetric" => true, "general" => false, k => return Err(format!("{mtx}: a matrix of the kind '{k}' is not read")) };
        let mut body = lines.filter(|l| !l.starts_with('%') && !l.trim().is_empty());
        let size: Vec<usize> = body.next().ok_or(format!("{mtx}: no size line"))?.split_whitespace().map(|t| t.parse().map_err(|_| format!("{mtx}: bad size line"))).collect::<Result<_, _>>()?;
        if size.len() < 3 { return Err(format!("{mtx}: bad size line")); }
        let (nr, nc) = (size[0], size[1]);
        let ids_text = std::fs::read_to_string(ids_file).map_err(|e| format!("cannot read {ids_file}: {e}"))?;
        let grm_ids: Vec<&str> = ids_text.lines().map(|l| l.trim_end_matches('\r')).filter(|l| !l.is_empty()).collect();
        // merge(model, matrix) by the ID, in the order of the model: the row of the matrix of every sample of the model
        let mut place: std::collections::HashMap<&str, usize> = std::collections::HashMap::with_capacity(grm_ids.len());
        for (k, id) in grm_ids.iter().enumerate() {
            if place.insert(id, k).is_some() { return Err(format!("{ids_file}: the sample ID {id} is there twice")); }
        }
        let n = m.n;
        let mut pos = vec![usize::MAX; grm_ids.len().max(nr).max(nc)];
        let mut found = 0usize;
        for (at, id) in m.sample_ids.iter().enumerate() {
            if let Some(&k) = place.get(id.as_str()) {
                // sparseGRM[indexIDofGRM, indexIDofGRM]
                if k >= nr || k >= nc { return Err("subscript out of bounds (the file of sample IDs has more lines than the sparse GRM has samples)".to_string()); }
                if pos[k] != usize::MAX { return Err(format!("the sample ID {id} is twice in the model")); }
                pos[k] = at;
                found += 1;
            }
        }
        if found < n { return Err(format!("{} samples were not found in the sparse GRM\n", n - found)); }
        // the entries among the samples of the model: (column, row, value), both triangles
        let mut entries: Vec<(u32, u32, f64)> = Vec::new();
        for l in body {
            let mut t = l.split_whitespace();
            let i: usize = t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))?;
            let j: usize = t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))?;
            let x: f64 = t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))?;
            if i == 0 || j == 0 || i > nr || j > nc { return Err(format!("{mtx}: an index out of range: {l}")); }
            if symmetric && i < j { return Err(format!("{mtx}: a symmetric matrix with an entry above the diagonal ({l}) is not read by R's Matrix either")); }
            let (a, b) = (pos[i - 1], pos[j - 1]);
            if a == usize::MAX || b == usize::MAX { continue; }
            entries.push((b as u32, a as u32, x));
            if symmetric && a != b { entries.push((a as u32, b as u32, x)); }
        }
        // the triplets as R holds them after the subset: by column
        entries.sort_by(|p, q| (p.0, p.1).cmp(&(q.0, q.1)));
        if entries.windows(2).any(|w| (w[0].0, w[0].1) == (w[1].0, w[1].1)) { return Err(format!("{mtx}: an entry is there twice")); }
        // which(x < relatednessCutoff) is removed
        entries.retain(|e| !(e.2 < cutoff));
        // x * tau[2]; then the diagonal entries, in their order, get 1 / W of the samples in
        // the order of the model (R pairs the two vectors by place, so a matrix that lost a
        // diagonal entry gets the weights of other samples from there on), or tau[1]
        let mut k = 0usize;
        for e in entries.iter_mut() {
            e.2 *= m.tau[1];
            if e.0 == e.1 {
                if m.binary { e.2 += 1.0 / m.mu2[k]; } else { e.2 = m.tau[0] + e.2; }
                k += 1;
            }
        }
        // Armadillo's sparse matrix keeps no zeros
        entries.retain(|e| e.2 != 0.0);
        let mut diag = vec![0.0f64; n];
        for e in &entries { if e.0 == e.1 { diag[e.0 as usize] = e.2; } }
        let minv: Vec<f64> = diag.iter().map(|&d| 1.0 / d).collect();
        entries.sort_by(|p, q| (p.1, p.0).cmp(&(q.1, q.0)));
        let mut row_ptr = vec![0usize; n + 1];
        for e in &entries { row_ptr[e.1 as usize + 1] += 1; }
        for i in 0..n { row_ptr[i + 1] += row_ptr[i]; }
        let cols: Vec<u32> = entries.iter().map(|e| e.0).collect();
        let rows: Vec<u32> = (0..n).filter(|&i| !(row_ptr[i + 1] - row_ptr[i] == 1 && cols[row_ptr[i]] as usize == i)).map(|i| i as u32).collect();
        Ok(Sigma { n, row_ptr, cols, vals: entries.iter().map(|e| e.2).collect(), minv, diag, rows })
    }

    pub fn nnz(&self) -> usize { self.vals.len() }

    /// `m_spSigmaMat * pVec`
    fn times(&self, p: &[f64], out: &mut [f64]) {
        // a sample without relatives has its diagonal entry only: 0 + d * p, as Armadillo's loop gives it
        let n = self.n;
        let (diag, p, out) = (&self.diag[..n], &p[..n], &mut out[..n]);
        for i in 0..n { out[i] = 0.0 + diag[i] * p[i]; }
        // every other row: its entries in ascending order of the column
        for &i in &self.rows {
            let i = i as usize;
            let mut acc = 0.0f64;
            for k in self.row_ptr[i]..self.row_ptr[i + 1] { acc += self.vals[k] * p[self.cols[k] as usize]; }
            out[i] = acc;
        }
    }

    /// `getPCG1ofSigmaAndGtilde(bVec, 100, 0.02)`: the solution is left in the vectors of `w`.
    /// Three of four seconds here are the dot products (OpenBLAS's `ddot`, from fast_core).
    pub fn solve<'a>(&self, b: &[f64], w: &'a mut Pcg) -> &'a [f64] {
        let n = self.n;
        assert_eq!(b.len(), n);
        let Pcg { x, r, z, p, ap } = w;
        let minv = &self.minv[..n];
        x.clear(); x.resize(n, 0.0);
        r.clear(); r.extend_from_slice(b);
        z.clear(); z.extend(minv.iter().zip(r.iter()).map(|(m, v)| m * v));
        p.clear(); p.extend_from_slice(z);
        ap.clear(); ap.resize(n, 0.0);
        // slices of one length, so that the loops below carry no bounds checks
        let (x, r, z, p, ap) = (&mut x[..n], &mut r[..n], &mut z[..n], &mut p[..n], &mut ap[..n]);
        let mut sumr2 = dot(r, r);
        // dot(rVec, zVec): the same sum as dot(z1Vec, r1Vec) of the step before
        let mut rz = if sumr2 > TOL { dot(r, z) } else { 0.0 };
        let mut iter = 0;
        while sumr2 > TOL && iter < MAX_ITER {
            iter += 1;
            self.times(p, ap);
            let alpha = rz / dot(p, ap);
            // xVec + alpha * pVec; r1Vec = rVec - alpha * ApVec; z1Vec = minvVec % r1Vec
            // (products and sums one by one, never fused: Armadillo's loops are not)
            for i in 0..n { x[i] += alpha * p[i]; }
            for i in 0..n { r[i] -= alpha * ap[i]; }
            for i in 0..n { z[i] = minv[i] * r[i]; }
            let rz1 = dot(z, r);
            let beta = rz1 / rz;
            for i in 0..n { p[i] = z[i] + beta * p[i]; }
            rz = rz1;
            sumr2 = dot(r, r);
        }
        &w.x
    }
}

impl Pcg {
    /// The solution of the last solve.
    pub fn solution(&self) -> &[f64] { &self.x }
}
