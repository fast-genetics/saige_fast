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
    /// `getsubGRM(sparseGRMFile, sparseGRMSampleIDFile, relatednessCutoff, modelID)`. The order
    /// of the result is the number of rows of the merge of the IDs: more than the samples of the
    /// model when an ID is there twice (then SAIGE stops where the fit first uses the matrix).
    pub fn load(mtx: &str, ids_file: &str, cutoff: f64, model_ids: &[String], log: &mut Vec<String>) -> Result<SparseGrm, String> {
        if !std::path::Path::new(mtx).is_file() { return Err(format!("sparseGRMFile {mtx} does not exist!")); }
        let mm = crate::rsparse::read_mm(mtx)?;
        for w in &mm.warnings { eprintln!("Warning: {w}"); }
        let (nr, nc) = (mm.nr, mm.nc);
        if !std::path::Path::new(ids_file).is_file() { return Err(format!("ERROR! sparseSigmaSampleIDFile {ids_file} does not exist\n")); }
        let grm_ids = crate::rsparse::read_ids(ids_file)?;
        if grm_ids.len() != nr || grm_ids.len() != nc {
            return Err(format!("ERROR! number of samples in the sparse GRM is not the same to the number of sample IDs in the specified sparseGRMSampleIDFile {ids_file}\n"));
        }
        log.push(format!("{}  samples have been used to fit the glmm null model", model_ids.len()));
        let (index, missing) = crate::rsparse::merge_rows(model_ids, &grm_ids);
        if missing > 0 { return Err(format!("ERROR: {missing}samples used for model fitting are not in the specified GRM\n")); }
        // sparseGRMLarge[indexIDofGRM, indexIDofGRM]: the place of every row of the matrix
        let n = index.len();
        let mut pos = vec![usize::MAX; nr];
        for (p, &k) in index.iter().enumerate() {
            if pos[k] != usize::MAX { return Err("a sample ID is there twice in the model".to_string()); }
            pos[k] = p;
        }
        // drop0(tol = relatednessCutoff) of the whole matrix: first the conversion to columns, in
        // which an entry that is there more than once is added up in the order of the file
        // (Matrix's tsort), then the cut-off (NA is kept)
        let (cp, ci, cx) = fast_cholmod::matrix176::tsort(nr, nc, &mm.i, &mm.j, &mm.x);
        let mut entries: Vec<(usize, usize, f64)> = Vec::new();
        for c in 0..nc {
            for k in cp[c]..cp[c + 1] {
                let x = cx[k];
                if x.abs() <= cutoff { continue; }
                let (a, b) = (pos[ci[k]], pos[c]);
                if a == usize::MAX || b == usize::MAX { continue; }
                entries.push((b, a, x));
                if mm.symmetric && a != b { entries.push((a, b, x)); }
            }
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
        // Armadillo throws, and SAIGE stops
        if r.info != 0 { std::panic::panic_any(super::SolveFailed("spsolve(): solution not found".to_string())); }
        r.x.iter().map(|&v| v as f32).collect()
    }
}
