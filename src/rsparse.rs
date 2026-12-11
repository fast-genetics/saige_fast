// SPDX-License-Identifier: GPL-3.0-or-later
//! The two files of a sparse relationship matrix as R reads them in SAIGE, also when they are
//! damaged, through fast_core (each routine with its own key against the image of SAIGE 1.5.3):
//! the matrix through `Matrix::readMM()` (Matrix 1.7-6, `fast_cholmod::matrix176::read_mm_scan`),
//! the sample IDs through `data.table::fread(header = F, colClasses = "character")` (data.table
//! 1.18.6.1, `fast_base::fread::one_character_column`), and the row of the matrix of every sample
//! of the model as `merge()` pairs the two lists (R 4.5.2,
//! `fast_rstats::text::merge_rows_with_repeats`).
//!
//! What R does with damaged files, and is done there:
//! * `readMM()` reads the entries with `scan()`: one number after the other, across lines, at
//!   most as many entries as the header counts. Entries after those are ignored. When the file
//!   ends early the entries read are kept, with a warning; an entry cut after its column has
//!   the value NA (the warnings say so); one cut before its column stops (`row/column indices
//!   ... are not in 1:nrow`). A line starting with `%` after the line of the sizes stops.
//! * `fread()` skips blank lines before the first ID; every later line is an ID, a blank one
//!   the empty ID, `NA` the missing ID. The IDs are numbered from 1 in that order. A file that
//!   fread would read by rules fast_core does not port (separators, quotes, tabs) stops here.
//! * `merge()` gives a sample of the model one row for each line of its ID; for an ID that is
//!   there twice the two rows come in the order R's sort of the matches leaves them in.
use fast_base::fread::{one_character_column, ColumnError, Version};
use fast_cholmod::matrix176::read_mm_scan;
use fast_rstats::text::merge_rows_with_repeats;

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

/// `Matrix::readMM(path)` of a coordinate file (the kind SAIGE reads).
pub fn read_mm(path: &str) -> Result<Mm, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot open file '{path}': {e}"))?;
    let r = read_mm_scan(&bytes);
    let t = r.result.map_err(|e| e.to_string())?;
    Ok(Mm { nr: t.nrow, nc: t.ncol, pattern: r.pattern, symmetric: t.symmetric, i: t.i, j: t.j, x: t.x, warnings: r.warnings })
}

/// `data.table::fread(path, header = F, colClasses = "character")[, 1]`: `None` for NA.
pub fn read_ids(path: &str) -> Result<Vec<Option<String>>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot open file '{path}': {e}"))?;
    one_character_column(&bytes, Version::V1_18_6_1).map_err(|e| match e {
        ColumnError::Stop(m) => m,
        ColumnError::NotPorted(m) => format!("{path}: {m}: how fread reads such a file is not ported"),
    })
}

/// `merge(sampleInModel, sparseGRMSampleID, by.x = "IID", by.y = "sampleID")`, ordered by the
/// place in the model: the rows of the matrix (from 0) that the samples of the model get, and
/// how many samples of the model have none. A sample whose ID is there twice gets two rows.
pub fn merge_rows(model_ids: &[String], grm_ids: &[Option<String>]) -> (Vec<usize>, usize) {
    let x: Vec<Option<&str>> = model_ids.iter().map(|s| Some(s.as_str())).collect();
    let y: Vec<Option<&str>> = grm_ids.iter().map(|s| s.as_deref()).collect();
    let (rx, ry) = merge_rows_with_repeats(&x, &y);
    // merge(sort = TRUE) then order(IndexInModel): the pairs sorted stably by the row of the model
    let mut o: Vec<usize> = (0..rx.len()).collect();
    o.sort_by_key(|&k| rx[k]);
    let rows = o.iter().map(|&k| ry[k]).collect();
    let in_grm: std::collections::HashSet<&str> = grm_ids.iter().flatten().map(|s| s.as_str()).collect();
    let missing = model_ids.iter().filter(|id| !in_grm.contains(id.as_str())).count();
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
        // spaces at the end of an ID are dropped (0.4.0 kept them); a file fread could read as
        // two columns is refused
        std::fs::write(&f, "a \nb \nc \n").unwrap();
        assert_eq!(read_ids(f.to_str().unwrap()).unwrap(), ["a", "b", "c"].iter().map(|v| Some(v.to_string())).collect::<Vec<_>>());
        std::fs::write(&f, "a,b\nc,d\n").unwrap();
        assert!(read_ids(f.to_str().unwrap()).unwrap_err().contains("not ported"));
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
