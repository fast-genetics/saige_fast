// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 1 with a sparse relationship matrix (`--useSparseGRMtoFitNULL=TRUE`): the matrix as
//! `getsubGRM()` cuts it to the samples of the model, the product K b as Armadillo multiplies
//! a sparse matrix with a vector, and the solve of Sigma x = b, for which SAIGE builds
//! Sigma = tau1 K + diag(tau0 / W) in double and calls `arma::spsolve` (SuperLU's `dgssv`)
//! anew every time.
use super::solver::Sigma;
use fast_superlu::v701::dgssv;

pub struct SparseGrm {
    pub n: usize,
    /// compressed columns of the whole symmetric matrix, rows ascending
    col_ptr: Vec<usize>,
    rows: Vec<usize>,
    vals: Vec<f64>,
}

impl SparseGrm {
    /// `getsubGRM(sparseGRMFile, sparseGRMSampleIDFile, relatednessCutoff, modelID)`.
    pub fn load(mtx: &str, ids_file: &str, cutoff: f64, model_ids: &[String], log: &mut Vec<String>) -> Result<SparseGrm, String> {
        let text = std::fs::read_to_string(mtx).map_err(|_| format!("sparseGRMFile {mtx} does not exist!"))?;
        let mut lines = text.lines();
        let head = lines.next().unwrap_or("");
        let h: Vec<&str> = head.split_whitespace().collect();
        if h.len() < 5 || !h[0].starts_with("%%MatrixMarket") || h[2] != "coordinate" { return Err(format!("{mtx}: not a Matrix Market coordinate file")); }
        let pattern = h[3] == "pattern";
        let symmetric = h[4] == "symmetric";
        let mut body = lines.filter(|l| !l.starts_with('%') && !l.trim().is_empty());
        let size: Vec<usize> = body.next().ok_or(format!("{mtx}: no size line"))?.split_whitespace().map(|t| t.parse().map_err(|_| format!("{mtx}: bad size line"))).collect::<Result<_, _>>()?;
        if size.len() < 3 { return Err(format!("{mtx}: bad size line")); }
        let (nr, nc) = (size[0], size[1]);
        let ids_text = std::fs::read_to_string(ids_file).map_err(|_| format!("ERROR! sparseSigmaSampleIDFile {ids_file} does not exist\n"))?;
        let grm_ids: Vec<&str> = ids_text.lines().map(|l| l.trim_end_matches('\r')).filter(|l| !l.is_empty()).collect();
        if grm_ids.len() != nr || grm_ids.len() != nc {
            return Err(format!("ERROR! number of samples in the sparse GRM is not the same to the number of sample IDs in the specified sparseGRMSampleIDFile {ids_file}\n"));
        }
        log.push(format!("{}  samples have been used to fit the glmm null model", model_ids.len()));
        // the place in the model of every sample of the matrix
        let mut place: std::collections::HashMap<&str, usize> = std::collections::HashMap::with_capacity(grm_ids.len());
        for (k, id) in grm_ids.iter().enumerate() { place.entry(id).or_insert(k); }
        let mut pos = vec![usize::MAX; grm_ids.len()];
        let mut missing = 0;
        for (m, id) in model_ids.iter().enumerate() {
            match place.get(id.as_str()) { Some(&k) => pos[k] = m, None => missing += 1 }
        }
        if missing > 0 { return Err(format!("ERROR: {missing}samples used for model fitting are not in the specified GRM\n")); }
        let n = model_ids.len();
        let mut entries: Vec<(usize, usize, f64)> = Vec::new();
        for l in body {
            let mut t = l.split_whitespace();
            let i: usize = t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))?;
            let j: usize = t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))?;
            let x: f64 = if pattern { 1.0 } else { t.next().and_then(|v| v.parse().ok()).ok_or(format!("{mtx}: bad line: {l}"))? };
            if i == 0 || j == 0 || i > nr || j > nc { return Err(format!("{mtx}: an index out of range: {l}")); }
            // drop0(tol = relatednessCutoff)
            if x.abs() <= cutoff { continue; }
            let (a, b) = (pos[i - 1], pos[j - 1]);
            if a == usize::MAX || b == usize::MAX { continue; }
            entries.push((b, a, x));
            if symmetric && a != b { entries.push((a, b, x)); }
        }
        // by column, then row
        entries.sort_by(|p, q| (p.0, p.1).cmp(&(q.0, q.1)));
        let mut col_ptr = vec![0usize; n + 1];
        for e in &entries { col_ptr[e.0 + 1] += 1; }
        for j in 0..n { col_ptr[j + 1] += col_ptr[j]; }
        Ok(SparseGrm { n, col_ptr, rows: entries.iter().map(|e| e.1).collect(), vals: entries.iter().map(|e| e.2).collect() })
    }

    pub fn nnz(&self) -> usize { self.vals.len() }
}

impl Sigma for SparseGrm {
    fn n(&self) -> usize { self.n }

    /// `getCrossprodMatAndKin`: `sp_mat * vec` in double, the entries in the order of the columns.
    fn kin(&mut self, b: &[f32]) -> Vec<f32> {
        let mut out = vec![0.0f64; self.n];
        for j in 0..self.n {
            let bj = b[j] as f64;
            for k in self.col_ptr[j]..self.col_ptr[j + 1] { out[self.rows[k]] += self.vals[k] * bj; }
        }
        out.iter().map(|&v| v as f32).collect()
    }

    /// `gen_spsolve_v4(wVec, tauVec, bVec)`
    fn solve(&mut self, w: &[f32], tau: [f32; 2], b: &[f32]) -> Vec<f32> {
        let n = self.n;
        let t1 = tau[1] as f64;
        let mut col_ptr = Vec::with_capacity(n + 1);
        let (mut rows, mut vals) = (Vec::with_capacity(self.vals.len()), Vec::with_capacity(self.vals.len()));
        col_ptr.push(0);
        for j in 0..n {
            for k in self.col_ptr[j]..self.col_ptr[j + 1] {
                let i = self.rows[k];
                let mut v = self.vals[k] * t1;
                if i == j {
                    let dt = (1.0f32 / w[i]) * tau[0];
                    v += dt as f64;
                    if v < 1e-4 { v = 1e-4; }
                }
                // Armadillo's sparse matrix keeps no zeros
                if v != 0.0 { rows.push(i); vals.push(v); }
            }
            col_ptr.push(rows.len());
        }
        let rhs: Vec<f64> = b.iter().map(|&v| v as f64).collect();
        let r = dgssv(n, &vals, &rows, &col_ptr, &rhs);
        if r.info != 0 { panic!("spsolve(): solution not found (the sparse covariance matrix is singular: info {})", r.info); }
        r.x.iter().map(|&v| v as f32).collect()
    }
}
