// SPDX-License-Identifier: GPL-3.0-or-later
//! The sparse matrix in the file formats of other programs, and SAIGE's own file read back.
//!
//! The numbers are the ones of SAIGE's file: the `float` of SAIGE as a double, written with
//! the fewest digits that read back as that double.
use std::io::Write;

/// A sparse symmetric matrix by sample: the pairs (i < j) and the diagonal, with the samples.
pub struct Sparse {
    pub ids: Vec<String>,
    /// the family ID of every sample, when known (the first column of the PLINK sample file)
    pub fam: Option<Vec<String>>,
    /// (i, j, value), i <= j, from 0, sorted by j then i: the order of SAIGE's file
    pub entries: Vec<(u32, u32, f64)>,
}

impl Sparse {
    pub fn from_grm(g: &crate::sparse::Grm, ids: &[String], fam: &[String]) -> Sparse {
        let mut entries = Vec::with_capacity(g.pairs.len() + g.n);
        for (j, col) in g.columns().into_iter().enumerate() { for (i, v) in col { entries.push((i, j as u32, v)); } }
        Sparse { ids: ids.to_vec(), fam: Some(fam.to_vec()), entries }
    }

    /// SAIGE's two files: the Matrix Market file (symmetric; real, integer or pattern) and the
    /// sample IDs, one per line.
    pub fn read_mtx(mtx: &str, ids_path: &str) -> Result<Sparse, String> {
        let ids: Vec<String> = std::fs::read_to_string(ids_path).map_err(|e| format!("cannot read {ids_path}: {e}"))?.lines().map(|l| l.to_string()).collect();
        let text = std::fs::read_to_string(mtx).map_err(|e| format!("cannot read {mtx}: {e}"))?;
        let mut lines = text.lines();
        let head = lines.next().ok_or(format!("{mtx} is empty"))?;
        let h: Vec<&str> = head.split_whitespace().collect();
        if h.len() < 5 || h[0] != "%%MatrixMarket" || h[1] != "matrix" || h[2] != "coordinate" { return Err(format!("{mtx}: not a Matrix Market file of a sparse matrix")); }
        let kind = h[3];
        if !matches!(kind, "real" | "integer" | "pattern") { return Err(format!("{mtx}: values of kind '{kind}' are not read")); }
        if h[4] != "symmetric" { return Err(format!("{mtx}: the matrix is '{}', a symmetric one is needed (SAIGE writes a symmetric one)", h[4])); }
        let mut lines = lines.filter(|l| !l.starts_with('%') && !l.trim().is_empty());
        let size: Vec<usize> = lines.next().ok_or(format!("{mtx}: no size line"))?.split_whitespace().map(|v| v.parse().map_err(|_| format!("{mtx}: bad size line"))).collect::<Result<_, _>>()?;
        if size.len() != 3 || size[0] != size[1] { return Err(format!("{mtx}: bad size line")); }
        if size[0] != ids.len() { return Err(format!("{mtx} has {} samples and {ids_path} has {}", size[0], ids.len())); }
        let mut entries = Vec::with_capacity(size[2]);
        for l in lines {
            let mut it = l.split_whitespace();
            let bad = || format!("{mtx}: bad line: {l}");
            let r: usize = it.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
            let c: usize = it.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
            let v: f64 = if kind == "pattern" { 1.0 } else { it.next().ok_or_else(bad)?.parse().map_err(|_| bad())? };
            if r == 0 || c == 0 || r > size[0] || c > size[0] { return Err(bad()); }
            let (i, j) = if r <= c { (r - 1, c - 1) } else { (c - 1, r - 1) };
            entries.push((i as u32, j as u32, v));
        }
        if entries.len() != size[2] { return Err(format!("{mtx}: {} entries announced, {} found", size[2], entries.len())); }
        entries.sort_by_key(|e| (e.1, e.0));
        Ok(Sparse { ids, fam: None, entries })
    }

    /// The family IDs from a PLINK sample file, matched by sample ID.
    pub fn family_ids_from(&mut self, fam_path: &str) -> Result<(), String> {
        let text = std::fs::read_to_string(fam_path).map_err(|e| format!("cannot read {fam_path}: {e}"))?;
        let mut map = std::collections::HashMap::new();
        for l in text.lines() { let mut it = l.split_whitespace(); if let (Some(f), Some(i)) = (it.next(), it.next()) { map.insert(i.to_string(), f.to_string()); } }
        let fam: Vec<String> = self.ids.iter().map(|i| map.get(i).cloned().ok_or(format!("{fam_path} has no sample {i}"))).collect::<Result<_, _>>()?;
        self.fam = Some(fam);
        Ok(())
    }

    fn create(path: &str) -> Result<std::io::BufWriter<std::fs::File>, String> {
        Ok(std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(path).map_err(|e| format!("cannot write {path}: {e}"))?))
    }

    /// GCTA's sparse matrix for fastGWA (`--grm-sparse <prefix>`): `<prefix>.grm.sp` with
    /// `i j value` (places from 0, the lower triangle with the diagonal, tabs) and
    /// `<prefix>.grm.id` with the family and sample ID of every sample.
    pub fn write_gcta(&self, prefix: &str) -> Result<Vec<String>, String> {
        let (sp, id) = (format!("{prefix}.grm.sp"), format!("{prefix}.grm.id"));
        let io = |e: std::io::Error| format!("cannot write {prefix}.grm.sp: {e}");
        let mut w = Self::create(&sp)?;
        for &(i, j, v) in &self.entries { writeln!(w, "{j}\t{i}\t{v}").map_err(io)?; }
        w.flush().map_err(io)?;
        let mut w = Self::create(&id)?;
        for (k, s) in self.ids.iter().enumerate() {
            let f = self.fam.as_ref().map(|f| f[k].as_str()).unwrap_or(s);
            writeln!(w, "{f}\t{s}").map_err(io)?;
        }
        w.flush().map_err(io)?;
        Ok(vec![sp, id])
    }

    /// GRAB's sparse matrix (`SparseGRMFile`): a header `ID1 ID2 Value` and one line per pair
    /// and per sample with itself, tabs.
    pub fn write_grab(&self, prefix: &str) -> Result<Vec<String>, String> {
        let path = format!("{prefix}.SparseGRM.txt");
        let io = |e: std::io::Error| format!("cannot write {path}: {e}");
        let mut w = Self::create(&path)?;
        writeln!(w, "ID1\tID2\tValue").map_err(io)?;
        for &(i, j, v) in &self.entries { writeln!(w, "{}\t{}\t{v}", self.ids[j as usize], self.ids[i as usize]).map_err(io)?; }
        w.flush().map_err(io)?;
        Ok(vec![path])
    }

    pub fn write(&self, format: &str, prefix: &str) -> Result<Vec<String>, String> {
        match format {
            "gcta" | "fastgwa" | "fastGWA" => self.write_gcta(prefix),
            "grab" | "GRAB" => self.write_grab(prefix),
            f => Err(format!("unknown format '{f}': gcta or grab (for R, see r/saige_fast.R)")),
        }
    }
}
