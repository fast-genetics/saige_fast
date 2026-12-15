// SPDX-License-Identifier: GPL-3.0-or-later
//! The phenotype file and the analysis frame of SAIGE's step 1, as `fitNULLGLMM()` of
//! R/SAIGE_fitGLMM_fast.R builds them with data.table's `fread`, `complete.cases`,
//! `model.matrix`, `merge` and `order`: which samples are analysed, in which order, under
//! which row names, and the columns of the design matrix.
use fast_base::fread::{parse_double_regular, Version};
use fast_base::NA_REAL;
use std::collections::{HashMap, HashSet};

/// A column of the phenotype file.
#[derive(Clone, Debug)]
pub enum Col {
    /// Numbers; NA is `NA_REAL`. `int` when every value is written as a whole number.
    Num { v: Vec<f64>, int: bool },
    /// Text; `None` is NA.
    Str(Vec<Option<String>>),
}

impl Col {
    pub fn len(&self) -> usize { match self { Col::Num { v, .. } => v.len(), Col::Str(v) => v.len() } }
    pub fn is_empty(&self) -> bool { self.len() == 0 }
    pub fn is_na(&self, i: usize) -> bool { match self { Col::Num { v, .. } => v[i].is_nan(), Col::Str(v) => v[i].is_none() } }
    fn take(&self, rows: &[usize]) -> Col {
        match self {
            Col::Num { v, int } => Col::Num { v: rows.iter().map(|&i| v[i]).collect(), int: *int },
            Col::Str(v) => Col::Str(rows.iter().map(|&i| v[i].clone()).collect()),
        }
    }
}

pub struct Table {
    pub names: Vec<String>,
    pub cols: Vec<Col>,
}

impl Table {
    pub fn nrow(&self) -> usize { self.cols.first().map(|c| c.len()).unwrap_or(0) }
    pub fn col(&self, name: &str) -> Option<&Col> { self.names.iter().position(|n| n == name).map(|i| &self.cols[i]) }
}

fn read_text(path: &str) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let bytes = if path.ends_with(".gz") || path.ends_with(".bgz") { fast_rstats::serialize::gunzip(&bytes)? } else { bytes };
    String::from_utf8(bytes).map_err(|_| format!("{path} is not text in UTF-8"))
}

fn unq(s: &str) -> &str { s.strip_prefix('"').and_then(|t| t.strip_suffix('"')).unwrap_or(s) }

/// One record, including the fields that will not be used. A separator or newline inside
/// quotes belongs to the field. As in fread, leave escaped quotes in the text and keep the
/// outer quotes until the unquoted NA marker has been distinguished from literal "NA".
fn record<'a>(input: &mut &'a str, sep: u8, line: &mut usize) -> Result<Vec<&'a str>, &'static str> {
    let text = *input;
    let b = text.as_bytes();
    let mut fields = Vec::new();
    let mut p = 0;
    loop {
        // Blanks as the separator collapse into one. A comma or tab can delimit an empty field.
        while p < b.len() && (b[p] == b' ' || b[p] == b'\r' || (sep != b'\t' && b[p] == b'\t')) { p += 1; }
        if sep == b' ' && (p == b.len() || b[p] == b'\n') { break; }
        let start = p;
        if b.get(p) == Some(&b'"') {
            p += 1;
            loop {
                match b.get(p) {
                    None => return Err("unterminated quoted field"),
                    Some(b'"' | b'\\') if b.get(p + 1) == Some(&b'"') => p += 2,
                    Some(b'"') => { p += 1; break; }
                    Some(b'\n') => { *line += 1; p += 1; }
                    _ => p += 1,
                }
            }
            fields.push(&text[start..p]);
            while p < b.len() && b[p] != sep && matches!(b[p], b' ' | b'\t' | b'\r') { p += 1; }
            if p < b.len() && b[p] != sep && b[p] != b'\n' { return Err("unexpected text after a quoted field"); }
        } else {
            while p < b.len() && b[p] != sep && b[p] != b'\n' { p += 1; }
            fields.push(text[start..p].trim_end());
        }
        if p == b.len() || b[p] == b'\n' { break; }
        p += 1;
    }
    *input = &text[(p + 1).min(b.len())..];
    *line += 1;
    Ok(fields)
}

/// The columns `wanted` of a delimited file with a header, read as `fread` reads them: the
/// separator is a tab, a comma or blanks (whichever the header line has); a column is
/// numeric when every non-missing field is a number, else text. Columns in `as_text` are
/// always text. An empty field is missing only in a numeric column.
pub fn read_table(path: &str, wanted: &[String], as_text: &[String]) -> Result<Table, String> {
    let text = read_text(path)?;
    let mut input = text.trim_start_matches('\u{feff}');
    let mut line = 1;
    while let Some((first, rest)) = input.split_once('\n') {
        if !first.trim().is_empty() { break; }
        input = rest;
        line += 1;
    }
    let header = input.lines().next().filter(|h| !h.trim().is_empty()).ok_or_else(|| format!("{path} is empty"))?;
    let outside = |c| header.split('"').step_by(2).any(|part| part.contains(c));
    let sep = if outside('\t') { b'\t' } else if outside(',') { b',' } else { b' ' };
    let names = record(&mut input, sep, &mut line).map_err(|e| format!("{path}: header: {e}"))?;
    let all_names: Vec<String> = names.into_iter().map(|s| unq(s).to_string()).collect();
    let mut seen = HashSet::new();
    let keep: Vec<usize> = (0..all_names.len()).filter(|&i| wanted.contains(&all_names[i]) && seen.insert(all_names[i].clone())).collect();
    let mut raw: Vec<Vec<Option<&str>>> = vec![Vec::new(); keep.len()];
    while !input.is_empty() {
        let ln = line;
        let f = record(&mut input, sep, &mut line).map_err(|e| format!("{path}: line {ln}: {e}"))?;
        if f.is_empty() || f == [""] { continue; }
        if f.len() != all_names.len() { return Err(format!("{path}: line {ln} has {} fields, the header has {}", f.len(), all_names.len())); }
        for (k, &i) in keep.iter().enumerate() {
            let s = f[i];
            raw[k].push((s != "NA").then(|| unq(s)));
        }
    }
    let mut cols = Vec::with_capacity(keep.len());
    for (k, &i) in keep.iter().enumerate() {
        let name = &all_names[i];
        if !as_text.contains(name) {
            let mut int = true;
            let numbers: Option<Vec<f64>> = raw[k].iter().map(|s| {
                let Some(t) = s.filter(|t| !t.is_empty()) else { return Some(NA_REAL); };
                let (v, used) = parse_double_regular(t.as_bytes(), b'.', Version::V1_18_6_1)?;
                let d = t.strip_prefix('-').unwrap_or(t);
                int &= d.len() <= 9 && d.bytes().all(|c| c.is_ascii_digit());
                (used == t.len()).then_some(v)
            }).collect();
            if let Some(v) = numbers {
                cols.push(Col::Num { v, int });
                continue;
            }
        }
        cols.push(Col::Str(raw[k].iter().map(|s| s.map(str::to_owned)).collect()));
    }
    Ok(Table { names: keep.iter().map(|&i| all_names[i].clone()).collect(), cols })
}

/// The first column of a file without a header, as text (`fread(file, header = F, colClasses = "character")`).
pub fn read_ids(path: &str) -> Result<Vec<String>, String> {
    let text = read_text(path)?;
    Ok(text.lines().map(|l| l.strip_suffix('\r').unwrap_or(l)).filter(|l| !l.trim().is_empty()).map(|l| l.split_whitespace().next().unwrap_or("").to_string()).collect())
}

/// R's `make.names()` of one name (without `unique`): invalid characters become dots, a name
/// that does not start with a letter or a dot followed by a non-digit gets an `X` in front.
pub fn make_name(s: &str) -> String {
    let mut out: String = s.chars().map(|c| if c.is_alphanumeric() || c == '.' || c == '_' { c } else { '.' }).collect();
    let mut it = out.chars();
    let (c0, c1) = (it.next(), it.next());
    let ok_start = match c0 { Some(c) if c.is_alphabetic() => true, Some('.') => !c1.map(|c| c.is_ascii_digit()).unwrap_or(false), _ => false };
    if !ok_start { out.insert(0, 'X'); }
    const RESERVED: [&str; 19] = ["if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "in", "..."];
    if RESERVED.contains(&out.as_str()) { out.push('.'); }
    out
}

/// A name R takes as it is in a formula.
pub fn is_syntactic(s: &str) -> bool { make_name(s) == s }

/// The levels of `as.factor(x)`: the sorted distinct values (numbers by value, text in
/// the order of `r_collate`), and each row's level.
pub fn factor(col: &Col) -> (Vec<String>, Vec<usize>) {
    match col {
        Col::Num { v, .. } => {
            let mut u: Vec<f64> = v.clone();
            u.sort_by(|a, b| a.partial_cmp(b).unwrap());
            u.dedup();
            let codes = v.iter().map(|x| u.iter().position(|y| y == x).unwrap()).collect();
            (u.iter().map(|&x| fast_rstats::text::as_character(x)).collect(), codes)
        }
        Col::Str(v) => {
            let mut u: Vec<&String> = v.iter().flatten().collect();
            u.sort_by(|a, b| r_collate(a, b).unwrap_or_else(|| a.as_bytes().cmp(b.as_bytes())));
            u.dedup();
            let codes = v.iter().map(|x| u.iter().position(|y| Some(*y) == x.as_ref()).unwrap()).collect();
            (u.into_iter().cloned().collect(), codes)
        }
    }
}

/// What step 1 analyses.
pub struct Frame {
    /// The sample IDs, in the order of the genotype fileset (or of the sparse matrix).
    pub ids: Vec<String>,
    /// The place of each sample in the genotype fileset, from 1.
    pub index_geno: Vec<usize>,
    /// The row names R carries along: the place of the ID among the sorted IDs, from 1.
    pub row_names: Vec<String>,
    pub y: Vec<f64>,
    /// The design matrix without the intercept: one column per covariate or factor level.
    pub covar: Vec<Vec<f64>>,
    /// The names of those columns, as R makes them.
    pub covar_names: Vec<String>,
    /// Samples of the genotype fileset (or the sparse matrix) in all.
    pub n_geno: usize,
}

pub struct FrameOpts<'a> {
    pub pheno_file: &'a str,
    pub pheno_col: &'a str,
    pub covars: &'a [String],
    pub qcovars: &'a [String],
    pub id_col: &'a str,
    pub include_file: &'a str,
    /// The IDs the analysis is merged with, in their order: the samples of the genotype
    /// fileset, or of the sparse matrix.
    pub geno_ids: &'a [String],
    /// When the sparse matrix is used, its IDs: the phenotypes are cut down to them first.
    pub grm_ids: Option<&'a [String]>,
}

/// The analysis frame (the lines of `fitNULLGLMM()` from reading the phenotype file to
/// `dataMerge_sort`). `log` receives what SAIGE prints on the way.
pub fn build(o: &FrameOpts, log: &mut Vec<String>) -> Result<Frame, String> {
    for q in o.qcovars { if !o.covars.contains(q) { return Err("ERROR! all covariates in qCovarCol must be in covarColList\n".to_string()); } }
    let mut wanted: Vec<String> = vec![o.pheno_col.to_string()];
    wanted.extend(o.covars.iter().cloned());
    wanted.push(o.id_col.to_string());
    let t = read_table(o.pheno_file, &wanted, &[o.id_col.to_string()])?;
    for w in &wanted {
        if t.col(w).is_none() { return Err(format!("ERROR! column for {w} does not exist in the phenoFile \n")); }
    }
    for c in o.covars.iter().chain(std::iter::once(&o.pheno_col.to_string())) {
        if !is_syntactic(c) { return Err(format!("the column name '{c}' is not a name R takes as it is in a formula (letters, digits, dots and underscores, not starting with a digit); rename the column")); }
    }
    // complete.cases
    let mut rows: Vec<usize> = (0..t.nrow()).filter(|&i| t.cols.iter().all(|c| !c.is_na(i))).collect();
    let id_all = match t.col(o.id_col).unwrap() { Col::Str(v) => v, _ => unreachable!() };
    if !o.include_file.is_empty() {
        let inc: Vec<String> = read_ids(o.include_file).map_err(|_| format!("ERROR! SampleIDIncludeFile {} does not exsit\n", o.include_file))?;
        let set: HashSet<&String> = inc.iter().collect();
        log.push(format!("{}  non-duplicated sample IDs were found in SampleIDIncludeFile", set.len()));
        rows.retain(|&i| id_all[i].as_ref().map(|s| set.contains(s)).unwrap_or(false));
        log.push(format!("{}  samples in sampleIDInclude have non-missing phenotypes and covariates", rows.len()));
    }
    if !o.qcovars.is_empty() { log.push(format!("{} are categorical covariates", o.qcovars.join(" "))); }
    // the phenotype and the columns of model.matrix
    let y_col = match t.col(o.pheno_col).unwrap() { Col::Num { v, .. } => v, Col::Str(_) => return Err(format!("the phenotype column {} is not numeric", o.pheno_col)) };
    let (mut covar, mut covar_names): (Vec<Vec<f64>>, Vec<String>) = (Vec::new(), Vec::new());
    for c in o.covars {
        let col = t.col(c).unwrap().take(&rows);
        if o.qcovars.contains(c) {
            let (levels, codes) = factor(&col);
            if levels.len() < 2 { return Err(format!("contrasts can be applied only to factors with 2 or more levels (the categorical covariate {c} has one value)")); }
            for (l, name) in levels.iter().enumerate().skip(1) {
                covar.push(codes.iter().map(|&k| (k == l) as u8 as f64).collect());
                covar_names.push(make_name(&format!("{c}{name}")));
            }
        } else {
            match col {
                Col::Num { v, .. } => { covar.push(v); covar_names.push(c.clone()); }
                Col::Str(_) => return Err(format!("the covariate {c} is not numeric; name it in qCovarColList if it is categorical")),
            }
        }
    }
    let mut ids: Vec<String> = rows.iter().map(|&i| id_all[i].clone().unwrap()).collect();
    let mut y: Vec<f64> = rows.iter().map(|&i| y_col[i]).collect();
    log.push(format!("{}  samples have non-missing phenotypes", ids.len()));
    if ids.is_empty() { return Err("No individuals left in the analysis. Exiting...\n".to_string()); }
    if let Some(g) = o.grm_ids {
        log.push(format!("{}  samples are in the sparse GRM", g.len()));
        let set: HashSet<&String> = g.iter().collect();
        let keep: Vec<usize> = (0..ids.len()).filter(|&i| set.contains(&ids[i])).collect();
        ids = keep.iter().map(|&i| ids[i].clone()).collect();
        y = keep.iter().map(|&i| y[i]).collect();
        for c in covar.iter_mut() { *c = keep.iter().map(|&i| c[i]).collect(); }
        log.push(format!("{}  samples who have non-missing phenotypes are also in the sparse GRM", ids.len()));
    }
    // merge with the samples of the genotype fileset, by the ID
    let mut place: HashMap<&String, usize> = HashMap::new();
    for (i, g) in o.geno_ids.iter().enumerate() {
        if place.insert(g, i).is_some() { return Err(format!("the sample ID {g} is there twice among the genotyped samples (or the IDs of the sparse matrix); SAIGE would analyse such a sample several times, which is not reproduced here")); }
    }
    let mut seen: HashSet<&String> = HashSet::new();
    let mut matched: Vec<(usize, usize)> = Vec::new();        // (row of the phenotypes, place among the genotyped samples)
    for (i, id) in ids.iter().enumerate() {
        if let Some(&g) = place.get(id) {
            if !seen.insert(id) { return Err(format!("the sample ID {id} is twice in the phenotype file; SAIGE would analyse such a sample several times, which is not reproduced here")); }
            matched.push((i, g));
        }
    }
    // Either the sparse GRM or the genotype fileset can leave no rows for the fit.
    if matched.is_empty() { return Err("0 (non-NA) cases".to_string()); }
    // merge() returns the rows sorted by the ID as text (in R's collation, see `r_collate`) and numbers them; order(IndexGeno) keeps these numbers as row names
    if let Some(bad) = matched.iter().map(|m| &ids[m.0]).find(|s| !fast_rstats::text::collatable(s)) {
        return Err(format!("the sample ID {bad} has characters outside printable ASCII: the order R gives such IDs is not reproduced"));
    }
    let mut by_id: Vec<usize> = (0..matched.len()).collect();
    by_id.sort_by(|&a, &b| r_collate(&ids[matched[a].0], &ids[matched[b].0]).unwrap());
    let mut rank_of = vec![0usize; matched.len()];
    for (r, &k) in by_id.iter().enumerate() { rank_of[k] = r + 1; }
    let mut order: Vec<usize> = (0..matched.len()).collect();
    order.sort_by_key(|&k| matched[k].1);
    let take = |v: &Vec<f64>| -> Vec<f64> { order.iter().map(|&k| v[matched[k].0]).collect() };
    let frame = Frame {
        ids: order.iter().map(|&k| ids[matched[k].0].clone()).collect(),
        index_geno: order.iter().map(|&k| matched[k].1 + 1).collect(),
        row_names: order.iter().map(|&k| rank_of[k].to_string()).collect(),
        y: take(&y),
        covar: covar.iter().map(take).collect(),
        covar_names,
        n_geno: o.geno_ids.len(),
    };
    if frame.ids.len() < o.geno_ids.len() { log.push(format!("{}  samples in geno file do not have phenotypes", o.geno_ids.len() - frame.ids.len())); }
    log.push(format!("{}  samples will be used for analysis", frame.ids.len()));
    Ok(frame)
}

/// How R orders text in the session SAIGE runs in (`sort()`, `merge()` and `as.factor()` of
/// character vectors): the root collation of ICU, which R uses when it was built with ICU and
/// the locale is not "C" (the pinned image runs in C.UTF-8). For text in ASCII: blank and
/// punctuation come before the digits, the digits before the letters, and upper and lower
/// case only break ties (lower first, at the first place that differs): `fast_rstats::text`.
/// `None` for text outside printable ASCII, whose order is not reproduced.
pub fn r_collate(a: &str, b: &str) -> Option<std::cmp::Ordering> {
    use fast_rstats::text::{collatable, collate};
    if collatable(a) && collatable(b) { Some(collate(a, b)) } else { None }
}

/// `rank(x)` with ties averaged.
pub fn rank_average(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let mut r = vec![0.0f64; n];
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && x[idx[j + 1]] == x[idx[i]] { j += 1; }
        let avg = (i + j) as f64 / 2.0 + 1.0;
        for k in i..=j { r[idx[k]] = avg; }
        i = j + 1;
    }
    r
}
