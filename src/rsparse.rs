// SPDX-License-Identifier: GPL-3.0-or-later
//! The two files of a sparse relationship matrix as R reads them in SAIGE, also when they are
//! damaged: the matrix through `Matrix::readMM()` (Matrix 1.7), the sample IDs through
//! `data.table::fread(header = F, colClasses = "character")`, and the row of the matrix of every
//! sample of the model as `merge()` pairs the two lists (R 4.5).
//!
//! What R does with damaged files, and is done here:
//! * `readMM()` reads the entries with `scan()`: one number after the other, across lines, at
//!   most as many entries as the header counts. Entries after those are ignored. When the file
//!   ends early the entries read are kept, with a warning; an entry cut after its column has
//!   the value NA (the warnings say so); one cut before its column stops (`row/column indices
//!   ... are not in 1:nrow`). A line starting with `%` after the line of the sizes stops.
//! * `fread()` skips blank lines before the first ID; every later line is an ID, a blank one
//!   the empty ID, `NA` the missing ID. The IDs are numbered from 1 in that order.
//! * `merge()` gives a sample of the model one row for each line of its ID; for an ID that is
//!   there twice the two rows come in the order R's sort of the matches leaves them in.
//!
//! fast_cholmod's `read_mm` (fast_core) stops where a file ends within an entry; R reads on.
use fast_base::NA_REAL;

/// The entries of a coordinate Matrix Market file as `readMM()` returns them.
pub struct Mm {
    pub nr: usize,
    pub nc: usize,
    /// "real" or "integer" ("pattern": every value 1)
    pub pattern: bool,
    pub symmetric: bool,
    /// rows and columns from 0
    pub i: Vec<usize>,
    pub j: Vec<usize>,
    /// R's NA (`NA_REAL`) where R reads NA
    pub x: Vec<f64>,
    /// the warnings R gives, in its order
    pub warnings: Vec<String>,
}

/// Whitespace-separated words of the file, from a byte offset on.
struct Words<'a> { b: &'a [u8], at: usize }

impl<'a> Words<'a> {
    fn next(&mut self) -> Option<&'a str> {
        let b = self.b;
        while self.at < b.len() && b[self.at].is_ascii_whitespace() { self.at += 1; }
        if self.at >= b.len() { return None; }
        let s = self.at;
        while self.at < b.len() && !b[self.at].is_ascii_whitespace() { self.at += 1; }
        Some(std::str::from_utf8(&b[s..self.at]).unwrap_or("\u{fffd}"))
    }
    /// `scan(comment.char = "%")`: a `%` starts a comment that runs to the end of the line
    fn next_skipping_comments(&mut self) -> Option<&'a str> {
        loop {
            let b = self.b;
            while self.at < b.len() && b[self.at].is_ascii_whitespace() { self.at += 1; }
            if self.at < b.len() && b[self.at] == b'%' {
                while self.at < b.len() && b[self.at] != b'\n' { self.at += 1; }
                continue;
            }
            return self.next();
        }
    }
}

/// `scan(what = integer())` of one word: NA for "NA"
fn r_int(w: &str) -> Result<Option<i64>, String> {
    if w == "NA" { return Ok(None); }
    let digits = w.strip_prefix(['+', '-']).unwrap_or(w);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) { return Err(format!("scan() expected 'an integer', got '{w}'")); }
    match w.parse::<i64>() { Ok(v) if v.abs() <= i32::MAX as i64 => Ok(Some(v)), _ => Err(format!("scan() expected 'an integer', got '{w}'")) }
}

/// `scan(what = numeric())` of one word: R's NA for "NA"
fn r_real(w: &str) -> Result<f64, String> {
    if w == "NA" { return Ok(NA_REAL); }
    w.parse::<f64>().map_err(|_| format!("scan() expected 'a real', got '{w}'"))
}

/// `Matrix::readMM(path)` of a coordinate file (the kind SAIGE reads).
pub fn read_mm(path: &str) -> Result<Mm, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot open file '{path}': {e}"))?;
    let mut w = Words { b: &bytes, at: 0 };
    if w.next() != Some("%%MatrixMarket") { return Err("file is not a MatrixMarket file".to_string()); }
    let typ = w.next().unwrap_or("").to_ascii_lowercase();
    if typ != "matrix" { return Err(format!("type '{typ}' not recognized")); }
    let repr = w.next().unwrap_or("").to_ascii_lowercase();
    if repr != "coordinate" {
        return Err(if repr == "array" { "a Matrix Market file of the representation 'array' is not read here".to_string() } else { format!("representation '{repr}' not recognized") });
    }
    let elt = w.next().unwrap_or("").to_ascii_lowercase();
    let pattern = match elt.as_str() {
        "real" | "integer" => false,
        "pattern" => true,
        "complex" => return Err("a Matrix Market file of complex numbers is not read here".to_string()),
        _ => return Err(format!("element type '{elt}' not recognized")),
    };
    let sym = w.next().unwrap_or("").to_ascii_lowercase();
    let symmetric = match sym.as_str() {
        "general" => false,
        "symmetric" => true,
        "skew-symmetric" => return Err("symmetry form 'skew-symmetric' not yet implemented for reading".to_string()),
        "hermitian" => return Err("symmetry form 'hermitian' not yet implemented for reading".to_string()),
        _ => return Err(format!("symmetry form '{sym}' not recognized")),
    };
    let size = |v: Option<&str>| -> Result<usize, String> {
        match r_int(v.unwrap_or(""))? { Some(k) if k >= 0 => Ok(k as usize), _ => Err("the sizes of the matrix are not read (NA or negative)".to_string()) }
    };
    let nr = size(w.next_skipping_comments())?;
    let nc = size(w.next())?;
    let nz = size(w.next())?;
    // scan(nmax = nz, what = list(i = integer(), j = integer(), x = numeric()))
    let per = if pattern { 2 } else { 3 };
    let (mut i, mut j, mut x) = (Vec::new(), Vec::new(), Vec::new());
    let mut words = 0usize;
    while words < per * nz {
        let Some(t) = w.next() else { break };
        match words % per {
            0 => i.push(r_int(t)?),
            1 => j.push(r_int(t)?),
            _ => x.push(r_real(t)?),
        }
        words += 1;
    }
    let mut warnings = Vec::new();
    let k = i.len();
    if words % per != 0 {
        warnings.push("number of items read is not a multiple of the number of columns".to_string());
        j.resize(k, None);
        if !pattern { x.resize(k, NA_REAL); }
    }
    if k < nz { warnings.push(format!("readMM(): expected {nz} entries but found only {k}")); }
    if i.iter().any(|v| !matches!(v, Some(a) if *a >= 1 && *a as usize <= nr)) { return Err(format!("readMM(): row indices 'i' are not in 1:nrow[={nr}]")); }
    if j.iter().any(|v| !matches!(v, Some(a) if *a >= 1 && *a as usize <= nc)) { return Err(format!("readMM(): column indices 'j' are not in 1:ncol[={nc}]")); }
    let i: Vec<usize> = i.iter().map(|v| v.unwrap() as usize - 1).collect();
    let j: Vec<usize> = j.iter().map(|v| v.unwrap() as usize - 1).collect();
    // new("dsTMatrix", uplo = "L", ...) and its validity
    if symmetric {
        if nr != nc { return Err("invalid class \u{201c}dsTMatrix\u{201d} object: Dim[1] != Dim[2] (matrix is not square)".to_string()); }
        if (0..k).any(|e| i[e] < j[e]) { return Err("invalid class \u{201c}dsTMatrix\u{201d} object: uplo=\"L\" but there are entries above the diagonal".to_string()); }
    }
    if pattern { x = vec![1.0; k]; }
    Ok(Mm { nr, nc, pattern, symmetric, i, j, x, warnings })
}

/// `data.table::fread(path, header = F, colClasses = "character")[, 1]`: `None` for NA.
pub fn read_ids(path: &str) -> Result<Vec<Option<String>>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot open file '{path}': {e}"))?;
    let text = String::from_utf8_lossy(&bytes);
    let mut lines: Vec<&str> = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l)).collect();
    if text.ends_with('\n') { lines.pop(); }
    let blank = |l: &str| l.bytes().all(|c| c == b' ' || c == b'\t');
    let first = lines.iter().position(|l| !blank(l)).unwrap_or(lines.len());
    Ok(lines[first..].iter().map(|l| if blank(l) { Some(String::new()) } else if *l == "NA" { None } else { Some(l.to_string()) }).collect())
}

/// R's `isort_with_index()` (src/main/util.c): Shell's sort with the gaps 1, 4, 13, ...; it does
/// not keep the order of equal values.
fn isort_with_index(x: &mut [i64], indx: &mut [usize]) {
    let n = x.len();
    let mut h = 1usize;
    while h <= n / 9 { h = 3 * h + 1; }
    while h > 0 {
        for i in h..n {
            let (v, iv) = (x[i], indx[i]);
            let mut j = i;
            while j >= h && x[j - h] > v { x[j] = x[j - h]; indx[j] = indx[j - h]; j -= h; }
            x[j] = v;
            indx[j] = iv;
        }
        h /= 3;
    }
}

/// `merge(sampleInModel, sparseGRMSampleID, by.x = "IID", by.y = "sampleID")`, ordered by the
/// place in the model: the rows of the matrix (from 0) that the samples of the model get, and
/// how many samples of the model have none. A sample whose ID is there twice gets two rows.
pub fn merge_rows(model_ids: &[String], grm_ids: &[Option<String>]) -> (Vec<usize>, usize) {
    // bxy: the IDs of the model that the matrix has, in the order of the model
    let in_grm: std::collections::HashSet<&str> = grm_ids.iter().flatten().map(|s| s.as_str()).collect();
    let mut at: std::collections::HashMap<&str, i64> = std::collections::HashMap::new();
    let mut missing = 0usize;
    for id in model_ids {
        if in_grm.contains(id.as_str()) {
            let k = at.len() as i64 + 1;
            at.entry(id.as_str()).or_insert(k);
        } else { missing += 1; }
    }
    // yinds = match(by, bxy, 0L), sorted as do_merge() sorts it; the rows of the model's samples
    // follow in that order (do_merge pairs each sample with its run of equal values)
    let mut y: Vec<i64> = grm_ids.iter().map(|g| g.as_deref().and_then(|s| at.get(s).copied()).unwrap_or(0)).collect();
    let mut idx: Vec<usize> = (0..y.len()).collect();
    isort_with_index(&mut y, &mut idx);
    let rows = y.iter().zip(&idx).filter(|(v, _)| **v > 0).map(|(_, r)| *r).collect();
    (rows, missing)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// merge() of the model's IDs and the matrix's, then ordered by the place in the model: the
    /// rows of the matrix from 1, as R 4.5.2 in SAIGE's image gave them (where the same
    /// emulation in R also gave merge()'s rows on 300 random cases).
    #[test]
    fn merge_pairs_as_r_does() {
        let split = |t: &str| t.split(',').map(|v| v.to_string()).collect::<Vec<String>>();
        for (model, grm, want, missing) in [("s18,s11,s15", "s5,s15,s17,s15,s9,s11", "6,2,4", 1),
                                            ("s112,s54,s56,s6,s20,s82,s55,s71,s58,s108,s93,s37,s105,s104,s61,s59,s101,s90,s63,s8,s100,s40,s32,s66,s85,s3,s31,s83,s64,s111,s7,s13,s45,s77,s72,s34", "s71,s32,s84,s112,s6,s37,s72,s111,s104,s34,s93,s56,s82,s3,s55,s59,s101,s100,s66,s83,s40,s108,s85,s111,s58,s17,s77,s13,s63,s64,s45,s65,s8,s7,s7,s105,s54,s61,s90", "4,37,12,5,13,15,1,25,22,11,6,36,9,38,16,17,39,29,33,18,21,2,19,23,14,20,30,8,24,35,34,28,31,27,7,10", 2)] {
            let g: Vec<Option<String>> = split(grm).into_iter().map(Some).collect();
            let (rows, m) = merge_rows(&split(model), &g);
            assert_eq!(rows.iter().map(|r| (r + 1).to_string()).collect::<Vec<_>>().join(","), want);
            assert_eq!(m, missing);
        }
        // from 9 IDs on the sort is not stable: in the second case the rows of s111 come as
        // 8, 24 and those of s7 as 35, 34
    }

    #[test]
    fn ids_as_fread_reads_them() {
        let d = std::env::temp_dir().join(format!("saige_fast_rsparse_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        // what data.table::fread gave in SAIGE's image
        for (text, want) in [("a\nb\n\nc\n", vec!["a", "b", "", "c"]), ("\n\na\nb\n", vec!["a", "b"]), ("a\nb\n\n\n", vec!["a", "b", "", ""]),
                             ("a\n  \nb\n", vec!["a", "", "b"]), ("a\r\nb\r\n\r\nc\r\n", vec!["a", "b", "", "c"]), ("a\nb\n\nc", vec!["a", "b", "", "c"]),
                             ("a\n\n", vec!["a", ""]), ("#a\nb\n", vec!["#a", "b"])] {
            let f = d.join("ids.txt");
            std::fs::write(&f, text).unwrap();
            let got = read_ids(f.to_str().unwrap()).unwrap();
            assert_eq!(got, want.iter().map(|v| Some(v.to_string())).collect::<Vec<_>>(), "{text:?}");
        }
        let f = d.join("ids.txt");
        std::fs::write(&f, "a\nNA\nb\n").unwrap();
        assert_eq!(read_ids(f.to_str().unwrap()).unwrap(), vec![Some("a".to_string()), None, Some("b".to_string())]);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn cut_files_as_readmm_reads_them() {
        let d = std::env::temp_dir().join(format!("saige_fast_rsparse_mm_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let hdr = "%%MatrixMarket matrix coordinate real symmetric\n4 4 6\n";
        let body = "1 1 1.0\n2 1 0.25\n2 2 1.0\n3 3 1.0\n";
        let f = d.join("m.mtx");
        let p = f.to_str().unwrap();
        let read = |t: &str| { std::fs::write(&f, t).unwrap(); read_mm(p) };
        // what Matrix::readMM gave in SAIGE's image
        let m = read(&format!("{hdr}{body}")).unwrap();
        assert_eq!((m.i.len(), m.warnings.clone()), (4, vec!["readMM(): expected 6 entries but found only 4".to_string()]));
        for cut in ["4 3 ", "4 3", "4 1"] {
            let m = read(&format!("{hdr}{body}{cut}")).unwrap();
            assert_eq!(m.i.len(), 5);
            assert!(fast_base::is_na(m.x[4]));
            assert_eq!(m.warnings.len(), 2);
        }
        let m = read(&format!("{hdr}{body}4 3 0.")).unwrap();
        assert_eq!((m.x[4], m.warnings.len()), (0.0, 1));
        assert_eq!(read(&format!("{hdr}{body}4 ")).err().unwrap(), "readMM(): column indices 'j' are not in 1:ncol[=4]");
        let m = read(&format!("{hdr}{body}4 3 0.5\n4 4 1.0\n3 1 0.75\n2 2 9\n")).unwrap();
        assert_eq!((m.i.len(), m.warnings.len(), m.x[5]), (6, 0, 1.0));
        let _ = std::fs::remove_dir_all(&d);
    }
}
