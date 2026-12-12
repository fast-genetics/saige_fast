// SPDX-License-Identifier: GPL-3.0-or-later
//! BGEN input of step 2, as SAIGE 1.5.3 reads it: `setGenoInput()` of `R/Geno.R` (the sample
//! file, the checks), `SAIGE.Marker()` of `R/SAIGE_SPATest_Marker.R` (which markers, in which
//! order, from the `.bgi` index of bgenix) and SAIGE's own parser of `src/BGEN.cpp`
//! (`setBgenObj`, `setPosSampleInBgen`, `getOneMarker`, `Parse2`).
//!
//! What SAIGE's parser reads: layout 2, zlib or zstd, two alleles, every sample diploid,
//! unphased, 8 bits per probability. Everything else stops, with SAIGE's text where SAIGE
//! has one.
use super::source::{Job, Source};
use super::{Opts, Variant};
use std::collections::{HashMap, HashSet};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::sync::Arc;

/// The file format of SQLite, read only: enough to walk the tables of a bgenix index.
mod sqlite {
    use std::borrow::Cow;

    pub enum Val<'a> { Null, Int(i64), Real, Text(&'a [u8]), Blob }

    pub struct Db { data: Vec<u8>, page_size: usize, usable: usize }

    fn cut(b: &[u8], from: usize, len: usize) -> Result<&[u8], String> {
        from.checked_add(len).and_then(|to| b.get(from..to)).ok_or_else(|| "the file is damaged (a record runs over its page)".to_string())
    }
    fn be16(b: &[u8], at: usize) -> Result<usize, String> { let s = cut(b, at, 2)?; Ok(((s[0] as usize) << 8) | s[1] as usize) }
    fn be32(b: &[u8], at: usize) -> Result<u32, String> { let s = cut(b, at, 4)?; Ok(u32::from_be_bytes([s[0], s[1], s[2], s[3]])) }

    /// SQLite's variable-length integer: seven bits a byte, all eight of a ninth byte.
    fn varint(b: &[u8], at: &mut usize) -> Result<u64, String> {
        let mut v: u64 = 0;
        for i in 0..9 {
            let x = *b.get(*at).ok_or("the file is damaged (a number runs over its page)")?;
            *at += 1;
            if i == 8 { return Ok((v << 8) | x as u64); }
            v = (v << 7) | (x & 0x7f) as u64;
            if x & 0x80 == 0 { break; }
        }
        Ok(v)
    }

    /// The columns of one record.
    pub fn record(p: &[u8]) -> Result<Vec<Val<'_>>, String> {
        let mut at = 0usize;
        let head = varint(p, &mut at)? as usize;
        if head > p.len() { return Err("the file is damaged (a record header runs over its record)".to_string()); }
        let mut body = head;
        let mut out = Vec::new();
        while at < head {
            let t = varint(p, &mut at)?;
            let (len, kind): (usize, u8) = match t {
                0 => (0, 0), 1 => (1, 1), 2 => (2, 1), 3 => (3, 1), 4 => (4, 1), 5 => (6, 1), 6 => (8, 1), 7 => (8, 2),
                8 => (0, 3), 9 => (0, 4), 10 | 11 => return Err("the file is damaged (a reserved column type)".to_string()),
                t if t % 2 == 0 => (((t - 12) / 2) as usize, 5),
                t => (((t - 13) / 2) as usize, 6),
            };
            let s = cut(p, body, len)?;
            body += len;
            out.push(match kind {
                0 => Val::Null,
                1 => { let mut v: i64 = if s[0] & 0x80 != 0 { -1 } else { 0 }; for &x in s { v = (v << 8) | x as i64; } Val::Int(v) }
                2 => Val::Real,
                3 => Val::Int(0),
                4 => Val::Int(1),
                5 => Val::Blob,
                _ => Val::Text(s),
            });
        }
        Ok(out)
    }

    impl Db {
        pub fn open(path: &str) -> Result<Db, String> {
            let data = std::fs::read(path).map_err(|e| format!("cannot be read ({e})"))?;
            if data.len() < 100 || &data[..16] != b"SQLite format 3\0" { return Err("is not an SQLite file (the index bgenix writes is one)".to_string()); }
            let page_size = match be16(&data, 16)? { 1 => 65536, s => s };
            if page_size < 512 || !page_size.is_power_of_two() { return Err("the file is damaged (page size)".to_string()); }
            let usable = page_size - data[20] as usize;
            if usable < 480 { return Err("the file is damaged (reserved bytes)".to_string()); }
            let enc = be32(&data, 56)?;
            if enc > 1 { return Err("has its text in UTF-16; only UTF-8 is read".to_string()); }
            Ok(Db { data, page_size, usable })
        }

        fn page(&self, n: u32) -> Result<&[u8], String> {
            if n == 0 { return Err("the file is damaged (page 0)".to_string()); }
            cut(&self.data, (n as usize - 1) * self.page_size, self.page_size).map_err(|_| "the file is damaged or cut short (a page is missing)".to_string())
        }

        /// The payload of a cell: `total` bytes, of which the first lie in the page at `at`
        /// and the rest on overflow pages.
        fn payload<'a>(&'a self, pg: &'a [u8], at: usize, total: usize, leaf_table: bool) -> Result<Cow<'a, [u8]>, String> {
            let u = self.usable;
            let x = if leaf_table { u - 35 } else { (u - 12) * 64 / 255 - 23 };
            if total <= x { return Ok(Cow::Borrowed(cut(pg, at, total)?)); }
            let m = (u - 12) * 32 / 255 - 23;
            let k = m + (total - m) % (u - 4);
            let local = if k <= x { k } else { m };
            let mut out = Vec::with_capacity(total);
            out.extend_from_slice(cut(pg, at, local)?);
            let mut next = be32(pg, at + local)?;
            let mut guard = 0usize;
            while out.len() < total {
                let p = self.page(next)?;
                let take = (total - out.len()).min(u - 4);
                out.extend_from_slice(cut(p, 4, take)?);
                next = be32(p, 0)?;
                guard += 1;
                if guard > self.data.len() / self.page_size + 1 { return Err("the file is damaged (overflow pages in a ring)".to_string()); }
            }
            Ok(Cow::Owned(out))
        }

        /// Every record of the b-tree with the root page `root`, in the order of the tree:
        /// the order of the rowid for a table, of the key for an index and for a table
        /// `WITHOUT ROWID`. That is the order in which SQLite returns the rows of a query
        /// without `ORDER BY` that walks this tree.
        pub fn walk(&self, root: u32, f: &mut dyn FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> { self.walk_page(root, 0, f) }

        fn walk_page(&self, n: u32, depth: usize, f: &mut dyn FnMut(&[u8]) -> Result<(), String>) -> Result<(), String> {
            if depth > 40 { return Err("the file is damaged (pages in a ring)".to_string()); }
            let pg = self.page(n)?;
            let h = if n == 1 { 100 } else { 0 };
            let kind = pg[h];
            let cells = be16(pg, h + 3)?;
            let interior = kind == 2 || kind == 5;
            let ptrs = h + if interior { 12 } else { 8 };
            for c in 0..cells {
                let mut at = be16(pg, ptrs + 2 * c)?;
                match kind {
                    13 => { let total = varint(pg, &mut at)? as usize; let _rowid = varint(pg, &mut at)?; f(&self.payload(pg, at, total, true)?)?; }
                    5 => { self.walk_page(be32(pg, at)?, depth + 1, f)?; }
                    10 => { let total = varint(pg, &mut at)? as usize; f(&self.payload(pg, at, total, false)?)?; }
                    2 => {
                        self.walk_page(be32(pg, at)?, depth + 1, f)?;
                        at += 4;
                        let total = varint(pg, &mut at)? as usize;
                        f(&self.payload(pg, at, total, false)?)?;
                    }
                    _ => return Err("the file is damaged (a page of an unknown kind in a table)".to_string()),
                }
            }
            if interior { self.walk_page(be32(pg, h + 8)?, depth + 1, f)?; }
            Ok(())
        }
    }
}

/// One row of the table `Variant` of the index, as far as SAIGE's queries use it.
struct Row<'a> { chr: &'a [u8], pos: i64, rsid: &'a [u8], a1: &'a [u8], a2: &'a [u8], start: i64, size: i64 }

/// The `CREATE TABLE` text with the white space taken out that SQL does not need.
fn squeeze(sql: &str) -> String {
    let mut out = String::new();
    let mut gap = false;
    for c in sql.chars() {
        if c.is_whitespace() { gap = true; continue; }
        let punct = matches!(c, '(' | ')' | ',');
        if gap && !out.is_empty() && !punct && !out.ends_with(['(', ')', ',']) { out.push(' '); }
        gap = false;
        out.push(c.to_ascii_lowercase());
    }
    out
}

const BGENIX_VARIANT: &str = "create table variant(chromosome text not null,position int not null,rsid text not null,number_of_alleles int not null,allele1 text not null,allele2 text null,file_start_position int not null,size_in_bytes int not null,primary key(chromosome,position,rsid,allele1,allele2,file_start_position))without rowid";

/// The rows of `Variant` in the order SQLite returns them without `ORDER BY`: the table of
/// bgenix is `WITHOUT ROWID`, so that is the order of its primary key (chromosome as text,
/// position, rsid, allele1, allele2, file_start_position), not the order of the BGEN file.
fn walk_variants(path: &str, f: &mut dyn FnMut(&Row) -> Result<(), String>) -> Result<(), String> {
    let db = sqlite::Db::open(path)?;
    let mut root: Option<u32> = None;
    let mut other_index = false;
    let mut schema = String::new();
    db.walk(1, &mut |p| {
        let r = sqlite::record(p)?;
        if r.len() < 5 { return Ok(()); }
        let text = |v: &sqlite::Val| -> String { match v { sqlite::Val::Text(t) => String::from_utf8_lossy(t).into_owned(), _ => String::new() } };
        let (kind, name, table) = (text(&r[0]), text(&r[1]), text(&r[2]));
        if kind == "table" && name.eq_ignore_ascii_case("Variant") {
            if let sqlite::Val::Int(n) = r[3] { root = Some(n as u32); }
            schema = text(&r[4]);
        } else if kind == "index" && table.eq_ignore_ascii_case("Variant") { other_index = true; }
        Ok(())
    })?;
    let root = root.ok_or("has no table Variant (Error: no such table: Variant)")?;
    if squeeze(&schema) != BGENIX_VARIANT {
        return Err(format!("its table Variant is not the one bgenix makes, and the order of its rows is not known here: {schema}"));
    }
    if other_index { return Err("its table Variant has a further index, with which the order of SQLite's rows is not known here".to_string()); }
    db.walk(root, &mut |p| {
        // WITHOUT ROWID: the columns of the primary key first, then the others
        let r = sqlite::record(p)?;
        if r.len() != 8 { return Err("the file is damaged (a row of Variant without its eight columns)".to_string()); }
        fn text<'a>(v: &sqlite::Val<'a>, what: &str) -> Result<&'a [u8], String> { match *v { sqlite::Val::Text(t) => Ok(t), _ => Err(format!("a row of Variant has no text as {what}")) } }
        let int = |v: &sqlite::Val, what: &str| -> Result<i64, String> { match *v { sqlite::Val::Int(i) => Ok(i), _ => Err(format!("a row of Variant has no whole number as {what}")) } };
        let a2: &[u8] = match r[4] { sqlite::Val::Null => b"", sqlite::Val::Text(t) => t, _ => return Err("a row of Variant has no text as allele2".to_string()) };
        f(&Row { chr: text(&r[0], "chromosome")?, pos: int(&r[1], "position")?, rsid: text(&r[2], "rsid")?, a1: text(&r[3], "allele1")?, a2,
                 start: int(&r[5], "file_start_position")?, size: int(&r[7], "size_in_bytes")? })
    })
}

/// What an include file selects.
enum Include { All, Ids(HashSet<Vec<u8>>), Range { chr: Vec<u8>, start: f64, end: f64 } }

/// `data.table::fread(file, header = F)` of a file of one column, for the simple files read
/// here; `None` when the lines have more than one column.
fn one_column(path: &str, what: &str) -> Result<Option<Vec<String>>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{what} {path} cannot be read ({e})"))?;
    let mut lines: Vec<&str> = text.lines().map(|l| l.trim_matches([' ', '\t', '\r'])).collect();
    while lines.last().is_some_and(|l| l.is_empty()) { lines.pop(); }
    while lines.first().is_some_and(|l| l.is_empty()) { lines.remove(0); }
    if lines.is_empty() { return Err(format!("{what} {path} is empty")); }
    if lines.iter().any(|l| l.is_empty()) { return Err(format!("{what} {path} has an empty line between its lines")); }
    if lines.iter().any(|l| l.contains([' ', '\t', ',', ';', '|'])) { return Ok(None); }
    if lines.iter().any(|l| l.contains('"')) { return Err(format!("{what} {path}: quotation marks are not read here")); }
    Ok(Some(lines.into_iter().map(|l| l.to_string()).collect()))
}

/// The IDs of `--idstoIncludeFile`.
fn read_ids(path: &str) -> Result<Vec<String>, String> {
    one_column(path, "idstoIncludeFile")?.ok_or_else(|| format!("'idstoIncludeFile' of {path} should only include one column."))
}

/// The first line of `--rangestoIncludeFile`: SAIGE uses no other for BGEN.
fn read_range(path: &str) -> Result<(String, f64, f64), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("rangestoIncludeFile {path} cannot be read ({e})"))?;
    let first = text.lines().map(|l| l.trim_matches([' ', '\t', '\r'])).find(|l| !l.is_empty()).ok_or_else(|| format!("rangestoIncludeFile {path} is empty"))?;
    let cols: Vec<&str> = first.split([' ', '\t', ',']).filter(|t| !t.is_empty()).collect();
    if cols.len() != 3 { return Err("rangestoIncludeFile should only include three columns.".to_string()); }
    let num = |t: &str| -> Result<f64, String> { t.parse::<f64>().ok().filter(|v| v.is_finite()).ok_or_else(|| format!("rangestoIncludeFile {path}: '{t}' in the first line is not a number")) };
    Ok((cols[0].to_string(), num(cols[1])?, num(cols[2])?))
}

/// The sample IDs of the BGEN file as `setGenoInput()` finds them.
fn samples_in_geno(o: &Opts, head: &Header) -> Result<Vec<String>, String> {
    if !o.sample_file.is_empty() || !head.has_sample_ids {
        // SAIGE calls Check_File_Exist(sampleFile) without its second argument, so a file that
        // is not there stops R with: argument "filetype" is missing, with no default
        if o.sample_file.is_empty() {
            return Err("the BGEN file holds no sample identifiers: --sampleFile is needed (SAIGE stops here with an error of R: argument \"filetype\" is missing, with no default)".to_string());
        }
        if !std::path::Path::new(&o.sample_file).exists() {
            return Err(format!("sampleFile {} does not exist (SAIGE stops here with an error of R: argument \"filetype\" is missing, with no default)", o.sample_file));
        }
        let text = std::fs::read_to_string(&o.sample_file).map_err(|e| format!("sampleFile {} cannot be read ({e})", o.sample_file))?;
        let first = text.lines().next().ok_or_else(|| format!("sampleFile {} is empty", o.sample_file))?;
        // strsplit(first, "[ \t]+"): an empty piece before a leading separator, none after a trailing one
        let mut pieces: Vec<&str> = Vec::new();
        let mut rest = first;
        while !rest.is_empty() {
            match rest.find([' ', '\t']) {
                Some(i) => { pieces.push(&rest[..i]); rest = rest[i..].trim_start_matches([' ', '\t']); }
                None => { pieces.push(rest); rest = ""; }
            }
        }
        if first == "ID_1 ID_2 missing sex" || first == "ID_1 ID_1 0 0" || pieces.len() == 4 {
            // fread(skip = 2) with four columns of text; the second is the ID
            let mut ids = Vec::new();
            for (i, l) in text.lines().enumerate().skip(2) {
                let cols: Vec<&str> = l.split([' ', '\t', '\r']).filter(|t| !t.is_empty()).collect();
                if cols.is_empty() { continue; }
                if cols.len() != 4 { return Err(format!("sampleFile {}: line {} has {} columns, not the four of the bgenix format", o.sample_file, i + 1, cols.len())); }
                ids.push(cols[1].to_string());
            }
            Ok(ids)
        } else if pieces.len() == 1 {
            one_column(&o.sample_file, "sampleFile")?.ok_or_else(|| format!("sampleFile {}: its first line has one column, other lines have more", o.sample_file))
        } else {
            Err("sample file should either has one column and no header or in the bgenix format with four columns\n".to_string())
        }
    } else {
        // getSampleIDsFromBGEN
        let bad = |_| format!("bgenFile {}: the block of sample identifiers is cut short", o.bgen);
        let mut f = BufReader::new(std::fs::File::open(&o.bgen).map_err(|e| format!("bgenFile {} cannot be read ({e})", o.bgen))?);
        f.seek(SeekFrom::Start(4 + head.header_len as u64 + 4)).map_err(bad)?;
        let mut b4 = [0u8; 4];
        f.read_exact(&mut b4).map_err(bad)?;
        let n = u32::from_le_bytes(b4);
        let mut ids = Vec::new();
        for _ in 0..n {
            let mut b2 = [0u8; 2];
            f.read_exact(&mut b2).map_err(bad)?;
            let mut s = vec![0u8; u16::from_le_bytes(b2) as usize];
            f.read_exact(&mut s).map_err(bad)?;
            ids.push(String::from_utf8_lossy(&s).into_owned());
        }
        Ok(ids)
    }
}

/// The header block of the BGEN file.
struct Header { offset: u32, header_len: u32, markers: u32, samples: u32, flags: u32, has_sample_ids: bool }

fn read_header(path: &str) -> Result<Header, String> {
    let bad = |_| format!("bgenFile {path}: the header is cut short");
    let mut f = std::fs::File::open(path).map_err(|e| format!("bgenFile {path} cannot be read ({e})"))?;
    let mut b = [0u8; 16];
    f.read_exact(&mut b).map_err(bad)?;
    let word = |i: usize| u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]);
    let (offset, header_len, markers, samples) = (word(0), word(4), word(8), word(12));
    if header_len < 20 { return Err(format!("bgenFile {path}: the header is damaged")); }
    // the flags are the last four bytes of the header block
    f.seek(SeekFrom::Start(header_len as u64)).map_err(bad)?;
    let mut b4 = [0u8; 4];
    f.read_exact(&mut b4).map_err(bad)?;
    let flags = u32::from_le_bytes(b4);
    Ok(Header { offset, header_len, markers, samples, flags, has_sample_ids: flags >> 31 == 1 })
}

/// What `Parse2` needs: shared by the threads that decompress and read the markers.
struct Decode {
    path: String,
    zstd: bool,
    /// samples in the BGEN file
    n0: usize,
    /// for every sample of the BGEN file its place in the model, or -1
    pos_in_model: Vec<i64>,
    /// samples of the model
    n: usize,
    lut: [f64; 256],
    imputed: bool,
}

/// A marker as it lies in the file: its texts and its compressed probabilities.
struct Raw { chr: String, position: u32, id: String, first_allele: String, second_allele: String, d: usize, z: Vec<u8> }

pub(crate) struct Bgen {
    file: BufReader<std::fs::File>,
    dec: Arc<Decode>,
    index: String,
    chrom: String,
    loco: bool,
    markers_per_chunk: usize,
    include: Include,
    /// the rows of the query of a chunk without its LIMIT and OFFSET: start and length in the file
    rows: Vec<(u64, u64)>,
    chunks: usize,
    /// whether the query of a chunk has LIMIT and OFFSET
    limited: bool,
    chunk: usize,
    /// the markers handed over so far, and the ends of chunks not yet reported (`Source::chunk_ends`)
    handed: usize,
    ends: Vec<(usize, bool)>,
    at: usize,
}

/// `setGenoInput()` for a BGEN file, up to and with `setBGENobjInCPP()`.
pub fn open(o: &Opts, model_ids: &[String]) -> Result<Box<dyn Source>, String> { Ok(Box::new(open_bgen(o, model_ids)?)) }

pub(crate) fn open_bgen(o: &Opts, model_ids: &[String]) -> Result<Bgen, String> {
    // checkGenoInput
    if !std::path::Path::new(&o.bgen).exists() { return Err(format!("ERROR! bgenFile {} does not exsit\n", o.bgen)); }
    if !std::path::Path::new(&o.bgen_index).exists() { return Err(format!("ERROR! bgenFileIndex {} does not exsit\n", o.bgen_index)); }
    if o.alt_first { return Err("genotype is in bgen, please set AlleleOrder=ref-first\n".to_string()); }
    let head = read_header(&o.bgen)?;
    let samples = samples_in_geno(o, &head)?;
    // setBgenObj
    if head.markers == 0 { return Err("No snpBlocks in BGEN file.".to_string()); }
    if head.samples as usize != samples.len() { return Err("ERROR: Number of samples in BGEN header does not match sample file".to_string()); }
    let compression = head.flags & 3;
    if compression != 1 && compression != 2 { return Err("Bgenreader only supports zlib or zstd compression.".to_string()); }
    let layout = (head.flags >> 2) & 0xf;
    if layout != 1 && layout != 2 { return Err("Bgenreader only supports Layout 1 or 2.".to_string()); }
    if layout == 1 { return Err("the BGEN file has layout 1 (BGEN v1.1): SAIGE accepts it but reads its markers as layout 2, which gives no result; make the file anew with layout 2 (BGEN v1.2)".to_string()); }
    // setPosSampleInBgen: Rcpp::match gives the first place of an ID
    let mut in_bgen: HashSet<&str> = HashSet::with_capacity(samples.len());
    for s in &samples { in_bgen.insert(s.as_str()); }
    if model_ids.iter().any(|s| !in_bgen.contains(s.as_str())) { return Err("At least one subject requested is not in BGEN file.".to_string()); }
    let mut in_model: HashMap<&str, i64> = HashMap::with_capacity(model_ids.len());
    for (i, s) in model_ids.iter().enumerate() { in_model.entry(s.as_str()).or_insert(i as i64); }
    let pos_in_model: Vec<i64> = samples.iter().map(|s| in_model.get(s.as_str()).copied().unwrap_or(-1)).collect();
    // the include files, which setGenoInput reads after the genotype file is set
    let ids = if o.ids_file.is_empty() { None } else { Some(read_ids(&o.ids_file)?) };
    let range = if o.ranges_file.is_empty() { None } else { Some(read_range(&o.ranges_file)?) };
    let include = match (ids, range) {
        (Some(ids), _) => Include::Ids(ids.into_iter().map(String::into_bytes).collect()),
        (None, Some((chr, start, end))) => Include::Range { chr: chr.into_bytes(), start, end },
        (None, None) => Include::All,
    };
    let mut file = BufReader::with_capacity(1 << 20, std::fs::File::open(&o.bgen).map_err(|e| format!("bgenFile {} cannot be read ({e})", o.bgen))?);
    file.seek(SeekFrom::Start(head.offset as u64 + 4)).map_err(|e| e.to_string())?;
    let mut lut = [0f64; 256];
    for (i, l) in lut.iter_mut().enumerate() { *l = i as f64 / 255.0; }
    let dec = Arc::new(Decode { path: o.bgen.clone(), zstd: compression == 2, n0: samples.len(), pos_in_model, n: model_ids.len(), lut, imputed: o.imputed });
    Ok(Bgen {
        file, dec, index: o.bgen_index.clone(), chrom: o.chrom.clone(), loco: o.loco, markers_per_chunk: o.chunk, include,
        rows: Vec::new(), chunks: 0, limited: true, chunk: 0, at: 0, handed: 0, ends: Vec::new(),
    })
}

/// The set tests (`SAIGE.Region()`).
impl Bgen {
    /// The table of markers R builds from the index: the rows of `SELECT ... FROM Variant`
    /// (`WHERE chromosome = ?` with `--chrom`), with the ID `chromosome:position:allele2:allele1`,
    /// a second ID with the alleles the other way round, the place of the marker in the file
    /// and the place behind it.
    pub(crate) fn region_info(&self) -> Result<super::region::MarkerInfo, String> {
        let mut rows = Vec::new();
        let index = self.index.clone();
        walk_variants(&index, &mut |r| {
            if !self.chrom.is_empty() && r.chr != self.chrom.as_bytes() { return Ok(()); }
            if r.start < 0 || r.size < 0 { return Err("a row of Variant has a negative place in the file".to_string()); }
            let t = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
            let (chr, a1, a2) = (t(r.chr), t(r.a1), t(r.a2));
            rows.push(super::region::InfoRow { id: format!("{chr}:{}:{a2}:{a1}", r.pos), id2: Some(format!("{chr}:{}:{a1}:{a2}", r.pos)), chrom: chr, pos: r.pos,
                                               gi: r.start as u64, gi_prev: (r.start + r.size) as u64 });
            Ok(())
        }).map_err(|e| format!("bgenFileIndex {index}: {e}"))?;
        // setkeyv(markerInfo, c("ID", "ID2"))
        rows.sort_by(|a, b| (a.id.as_bytes(), a.id2.as_ref().map(|s| s.as_bytes())).cmp(&(b.id.as_bytes(), b.id2.as_ref().map(|s| s.as_bytes()))));
        Ok(super::region::MarkerInfo { rows, numeric_chrom: false })
    }

    /// `getOneMarker(gIndex_prev, gIndex, ...)`: the marker at a place of the file. The move in
    /// the file and the texts and block taken from it happen here, in SAIGE's order; the block
    /// is decompressed and decoded by the job, on any thread. `None` at the end of the file.
    pub(crate) fn region_fetch(&mut self, g_index: u64, g_index_prev: u64) -> Result<Option<super::source::Job>, String> {
        if g_index > 0 {
            if g_index_prev > 0 {
                let step = g_index.wrapping_sub(g_index_prev);
                if step > 0 { let _ = self.file.seek_relative(step as i64); }
            } else {
                let _ = self.file.seek(SeekFrom::Start(g_index));
            }
        }
        match self.fetch()? {
            Some(raw) => { let dec = self.dec.clone(); Ok(Some(Box::new(move || dec.variant(raw)))) }
            None => Ok(None),
        }
    }
}

impl Bgen {
    /// The WHERE of SAIGE's queries: `by_chrom` when the query has `chromosome = ?`.
    fn selects(&self, r: &Row, by_chrom: bool) -> bool {
        let on_chrom = !by_chrom || r.chr == self.chrom.as_bytes();
        match &self.include {
            Include::All => on_chrom,
            // chromosome = ? AND (CONCAT(chromosome, ':', position, ':', allele1, ':', allele2)) IN (ids)
            //   OR (CONCAT(chromosome, ':', position, ':', allele2, ':', allele1)) IN (ids) OR (rsid) IN (ids):
            // AND binds before OR, so the chromosome holds for the first form only
            Include::Ids(ids) => {
                let form = |x: &[u8], y: &[u8]| -> Vec<u8> {
                    let mut k = r.chr.to_vec();
                    k.push(b':'); k.extend_from_slice(r.pos.to_string().as_bytes());
                    k.push(b':'); k.extend_from_slice(x);
                    k.push(b':'); k.extend_from_slice(y);
                    k
                };
                (on_chrom && ids.contains(&form(r.a1, r.a2))) || ids.contains(&form(r.a2, r.a1)) || ids.contains(r.rsid)
            }
            Include::Range { chr, start, end } => on_chrom && r.chr == chr.as_slice() && r.pos as f64 >= *start && r.pos as f64 <= *end,
        }
    }

    /// `getOneMarker` after its seek: the marker at the place of the file, `None` at the end of the file.
    #[cfg(test)]
    fn marker(&mut self) -> Result<Option<Variant>, String> {
        match self.fetch()? { Some(raw) => self.dec.variant(raw).map(Some), None => Ok(None) }
    }

    /// The part of `getOneMarker` that moves in the file: the texts of the marker and its
    /// compressed block.
    fn fetch(&mut self) -> Result<Option<Raw>, String> {
        let dec = self.dec.clone();
        let path = dec.path.as_str();
        let cut = |_: std::io::Error| format!("bgenFile {path}: the file ends within a marker");
        let mut b2 = [0u8; 2];
        let mut b4 = [0u8; 4];
        // fread(&LS, 2, 1, m_fin) reads nothing at the end of the file
        let mut got = 0;
        while got < 2 {
            match self.file.read(&mut b2[got..]) { Ok(0) => break, Ok(k) => got += k, Err(e) => return Err(e.to_string()) }
        }
        if got < 2 { return Ok(None); }
        // SAIGE keeps the texts in C strings, which end at a zero byte
        fn text(f: &mut BufReader<std::fs::File>, len: usize) -> std::io::Result<String> {
            let mut s = vec![0u8; len];
            f.read_exact(&mut s)?;
            if let Some(z) = s.iter().position(|&c| c == 0) { s.truncate(z); }
            Ok(String::from_utf8_lossy(&s).into_owned())
        }
        let snp_id = text(&mut self.file, u16::from_le_bytes(b2) as usize).map_err(cut)?;
        self.file.read_exact(&mut b2).map_err(cut)?;
        let rs_id = text(&mut self.file, u16::from_le_bytes(b2) as usize).map_err(cut)?;
        let id = if rs_id == "." { snp_id } else { rs_id };
        self.file.read_exact(&mut b2).map_err(cut)?;
        let chr = text(&mut self.file, u16::from_le_bytes(b2) as usize).map_err(cut)?;
        self.file.read_exact(&mut b4).map_err(cut)?;
        let position = u32::from_le_bytes(b4);
        self.file.read_exact(&mut b2).map_err(cut)?; // the number of alleles; Parse2 checks the one of the probability block
        self.file.read_exact(&mut b4).map_err(cut)?;
        let first_allele = text(&mut self.file, u32::from_le_bytes(b4) as usize).map_err(cut)?;
        self.file.read_exact(&mut b4).map_err(cut)?;
        let second_allele = text(&mut self.file, u32::from_le_bytes(b4) as usize).map_err(cut)?;
        self.file.read_exact(&mut b4).map_err(cut)?;
        let c = u32::from_le_bytes(b4) as usize;
        self.file.read_exact(&mut b4).map_err(cut)?;
        let d = u32::from_le_bytes(b4) as usize;
        if c < 4 { return Err(format!("bgenFile {path}: {id} has a probability block of {c} bytes")); }
        let mut z = vec![0u8; c - 4];
        self.file.read_exact(&mut z).map_err(cut)?;
        Ok(Some(Raw { chr, position, id, first_allele, second_allele, d, z }))
    }
}

thread_local! {
    /// the decompressed block of the marker a thread is reading
    static BLOCK: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

impl Decode {
    /// `Parse2` and the rest of `getOneMarker`: the dosages of the samples of the model.
    fn variant(&self, raw: Raw) -> Result<Variant, String> {
        BLOCK.with(|b| self.variant_with(raw, &mut b.borrow_mut()))
    }

    fn variant_with(&self, raw: Raw, buf: &mut Vec<u8>) -> Result<Variant, String> {
        let Raw { chr, position, id, first_allele, second_allele, d, z } = raw;
        let path = self.path.as_str();
        buf.clear();
        if self.zstd {
            // ZSTD_decompressDCtx: every frame of the input
            let mut src: &[u8] = &z;
            while !src.is_empty() {
                let mut dec = ruzstd::decoding::StreamingDecoder::new(&mut src).map_err(|e| format!("bgenFile {path}: {id}: Decompression failed: {e}"))?;
                dec.read_to_end(buf).map_err(|e| format!("bgenFile {path}: {id}: Decompression failed: {e}"))?;
            }
            if buf.len() > d { return Err(format!("bgenFile {path}: {id}: Decompression failed: Destination buffer is too small")); }
        } else {
            let mut dec = flate2::read::ZlibDecoder::new(&z[..]);
            dec.read_to_end(buf).map_err(|e| format!("bgenFile {path}: {id}: inflate failed ({e})"))?;
            if buf.len() > d { return Err(format!("bgenFile {path}: {id}: inflate failed (more than the {d} bytes its block announces)")); }
        }
        let buf = &buf[..];
        let short = || format!("bgenFile {path}: {id}: the probability block is shorter than its samples need");
        if buf.len() < 8 { return Err(short()); }
        let n_block = u32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]]) as usize;
        if n_block != self.n0 { return Err(format!("ERROR: {id} has N = {n_block} (mismatch with header block)")); }
        let k = u16::from_le_bytes([buf[4], buf[5]]);
        if k != 2 { return Err(format!("ERROR: {id} has K = {k} (non-bi-allelic)")); }
        let (pmin, pmax) = (buf[6], buf[7]);
        if pmin != 2 { return Err(format!("ERROR: {id} has minimum ploidy = {pmin} (not 2)")); }
        if pmax != 2 { return Err(format!("ERROR: {id} has maximum ploidy = {pmax} (not 2)")); }
        let n0 = self.n0;
        if buf.len() < 8 + n0 + 2 { return Err(short()); }
        let ploidy = &buf[8..8 + n0];
        if let Some(&p) = ploidy.iter().find(|&&p| p != 2 && p != 130) { return Err(format!("ERROR: {id} has ploidy/missingness byte = {p} (not 2 or 130)")); }
        let phased = buf[8 + n0];
        // SAIGE's message gives the maximum ploidy where it means the flag
        if phased != 0 { return Err(format!("ERROR: {id} has Phased = {pmax} (not 0)")); }
        let bits = buf[9 + n0];
        if bits != 8 { return Err(format!("ERROR: {id} has B = {bits} (not 8)")); }
        if buf.len() < 10 + 3 * n0 { return Err(short()); }
        let probs = &buf[10 + n0..10 + 3 * n0];
        let n = self.n;
        let (mut sum_eij, mut sum_fij_minus_eij2, mut sum_eij_sub) = (0f64, 0f64, 0f64);
        let mut g = vec![f64::NAN; n];
        let mut missing: Vec<usize> = Vec::new();
        for i in 0..n0 {
            let place = self.pos_in_model[i];
            if place < 0 { continue; }
            let place = place as usize;
            if ploidy[i] != 130 {
                let p11 = self.lut[probs[2 * i] as usize];
                let p10 = self.lut[probs[2 * i + 1] as usize];
                let dosage = 2.0 * p11 + p10;
                let dosage_new = 2.0 - dosage;
                let eij = dosage;
                let fij = 4.0 * p11 + p10;
                sum_eij += eij;
                sum_fij_minus_eij2 += fij - eij * eij;
                g[place] = dosage_new;
                sum_eij_sub += eij;
            } else {
                missing.push(place);
                g[place] = -1.0;
            }
        }
        let with_geno = n - missing.len();
        let ac = 2.0 * (with_geno as f64) - sum_eij_sub;
        let af = if with_geno == 0 { 0.0 } else { ac / 2.0 / (with_geno as f64) };
        let theta = sum_eij / ((2 * with_geno) as f64);
        let info = if self.imputed {
            if theta == 0.0 || theta == 1.0 { 1.0 } else { 1.0 - sum_fij_minus_eij2 / ((2 * with_geno) as f64 * theta * (1.0 - theta)) }
        } else { 1.0 };
        let missing_rate = missing.len() as f64 / n as f64;
        missing.sort_unstable();
        missing.dedup();
        // ref-first: the first allele is the reference (Allele1), the second is counted (Allele2)
        Ok(Variant { chr, pos: position.to_string(), id, allele1: first_allele, allele2: second_allele, alt_freq: af, alt_counts: ac, missing_rate, info, g, missing })
    }
}

impl Source for Bgen {
    /// `SAIGE.Marker()` before its first chunk: the number of markers of its counting query,
    /// the chunks, and the rows the queries of the chunks will give.
    fn begin(&mut self) -> Result<(), String> {
        if let Include::Ids(ids) = &self.include {
            if ids.iter().any(|i| i.contains(&b'\'')) { return Err("idstoIncludeFile: an ID with a quotation mark ' breaks SAIGE's query of the index".to_string()); }
        }
        if let Include::Range { chr, .. } = &self.include {
            if chr.contains(&b'\'') { return Err("rangestoIncludeFile: a chromosome with a quotation mark ' breaks SAIGE's query of the index".to_string()); }
        }
        // the counting query has `chromosome = ?` with LOCO only, the queries of the chunks
        // with LOCO or with a chromosome given
        let (count_by_chrom, chunk_by_chrom) = (self.loco, self.loco || !self.chrom.is_empty());
        let mut total = 0usize;
        let mut rows: Vec<(u64, u64)> = Vec::new();
        let index = self.index.clone();
        walk_variants(&index, &mut |r| {
            if self.selects(r, count_by_chrom) { total += 1; }
            if self.selects(r, chunk_by_chrom) {
                if r.start < 0 || r.size < 0 { return Err("a row of Variant has a negative place in the file".to_string()); }
                rows.push((r.start as u64, r.size as u64));
            }
            Ok(())
        }).map_err(|e| format!("bgenFileIndex {index}: {e}"))?;
        self.chunks = total.div_ceil(self.markers_per_chunk);
        if self.chunks == 0 { return Err(format!("No markers on chrom {} are found\n", self.chrom)); }
        if self.chunks == 1 { self.markers_per_chunk = total; }
        // with IDs and a chromosome the query of a chunk has no LIMIT: every chunk gives all its rows
        self.limited = !(matches!(self.include, Include::Ids(_)) && chunk_by_chrom);
        self.rows = rows;
        Ok(())
    }

    fn chunk_ends(&mut self) -> Option<Vec<(usize, bool)>> { Some(std::mem::take(&mut self.ends)) }

    /// with one chunk SAIGE sets nMarkersEachChunk to the number of markers
    fn each_chunk(&self, _given: usize) -> usize { self.markers_per_chunk }

    fn next(&mut self, max: usize) -> Result<Vec<Variant>, String> {
        let dec = self.dec.clone();
        self.next_raw(max)?.into_iter().map(|raw| dec.variant(raw)).collect()
    }

    /// The markers are taken from the file here, in SAIGE's order; the threads of the tests
    /// decompress and read them.
    fn next_jobs(&mut self, max: usize) -> Result<Vec<Job>, String> {
        let raws = self.next_raw(max)?;
        Ok(raws.into_iter().map(|raw| { let dec = self.dec.clone(); Box::new(move || dec.variant(raw)) as Job }).collect())
    }
}

impl Bgen {
    fn next_raw(&mut self, max: usize) -> Result<Vec<Raw>, String> {
        let mut out = Vec::new();
        while out.len() < max && self.chunk < self.chunks {
            let (from, to) = if self.limited {
                let from = (self.chunk * self.markers_per_chunk).min(self.rows.len());
                (from, (from + self.markers_per_chunk).min(self.rows.len()))
            } else { (0, self.rows.len()) };
            if from + self.at >= to { self.end_chunk(); continue; }
            // getOneMarker: from the second marker of a chunk on, SAIGE moves by the distance
            // between the end of the marker before (as the index has it) and this marker
            let g_index = self.rows[from + self.at].0;
            let g_index_prev = if self.at == 0 { 0 } else { let p = self.rows[from + self.at - 1]; p.0.wrapping_add(p.1) };
            if g_index > 0 {
                if g_index_prev > 0 {
                    let step = g_index.wrapping_sub(g_index_prev);
                    if step > 0 { let _ = self.file.seek_relative(step as i64); }
                } else {
                    let _ = self.file.seek(SeekFrom::Start(g_index));
                }
            }
            match self.fetch()? {
                Some(v) => { out.push(v); self.at += 1; self.handed += 1; }
                // the end of the file ends the chunk
                None => self.end_chunk(),
            }
        }
        Ok(out)
    }

    fn end_chunk(&mut self) {
        self.chunk += 1;
        self.at = 0;
        self.ends.push((self.handed, self.chunk == self.chunks));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// One marker of four samples as layout 2 stores it; the third sample has no genotype.
    fn block(zstd: bool, phased: u8, bits: u8) -> Vec<u8> {
        let mut probs: Vec<u8> = vec![4, 0, 0, 0, 2, 0, 2, 2, 2, 2, 130, 2, phased, bits];
        probs.extend_from_slice(&[255, 0, 0, 255, 0, 0, 0, 0]);
        let z = if zstd { ruzstd::encoding::compress_to_vec(&probs[..], ruzstd::encoding::CompressionLevel::Fastest) } else {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(&probs).unwrap();
            e.finish().unwrap()
        };
        let mut b: Vec<u8> = Vec::new();
        for s in ["snp1", "rs1", "07"] { b.extend_from_slice(&(s.len() as u16).to_le_bytes()); b.extend_from_slice(s.as_bytes()); }
        b.extend_from_slice(&123456u32.to_le_bytes());
        b.extend_from_slice(&2u16.to_le_bytes());
        for a in ["A", "CT"] { b.extend_from_slice(&(a.len() as u32).to_le_bytes()); b.extend_from_slice(a.as_bytes()); }
        b.extend_from_slice(&(z.len() as u32 + 4).to_le_bytes());
        b.extend_from_slice(&(probs.len() as u32).to_le_bytes());
        b.extend_from_slice(&z);
        b
    }

    fn reader(name: &str, bytes: &[u8], zstd: bool) -> Bgen {
        let path = std::env::temp_dir().join(format!("saige_fast_bgen_{}_{name}", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let file = BufReader::new(std::fs::File::open(&path).unwrap());
        let _ = std::fs::remove_file(&path);
        let mut lut = [0f64; 256];
        for (i, l) in lut.iter_mut().enumerate() { *l = i as f64 / 255.0; }
        // the model holds the samples 4, 1 and 3 of the file, in this order
        let dec = Arc::new(Decode { path: "test".to_string(), zstd, n0: 4, pos_in_model: vec![1, -1, 2, 0], n: 3, lut, imputed: true });
        Bgen { file, dec, index: String::new(), chrom: String::new(), loco: false, markers_per_chunk: 1000, include: Include::All, rows: Vec::new(), chunks: 0, limited: true,
               chunk: 0, at: 0, handed: 0, ends: Vec::new() }
    }

    #[test]
    fn a_marker_with_zlib_and_with_zstd_and_a_missing_sample() {
        for zstd in [false, true] {
            let mut r = reader(if zstd { "zstd" } else { "zlib" }, &block(zstd, 0, 8), zstd);
            let v = r.marker().unwrap().expect("a marker");
            assert_eq!((v.chr.as_str(), v.pos.as_str(), v.id.as_str(), v.allele1.as_str(), v.allele2.as_str()), ("07", "123456", "rs1", "A", "CT"));
            assert_eq!(v.g, vec![2.0, 0.0, -1.0]);
            assert_eq!(v.missing, vec![2]);
            assert_eq!((v.alt_counts, v.alt_freq, v.missing_rate, v.info), (2.0, 0.5, 1.0 / 3.0, 1.0));
            assert!(r.marker().unwrap().is_none());
        }
    }

    #[test]
    fn what_saiges_parser_does_not_read_stops() {
        let e = reader("phased", &block(false, 1, 8), false).marker().err().unwrap();
        assert_eq!(e, "ERROR: rs1 has Phased = 2 (not 0)");
        let e = reader("bits", &block(false, 0, 16), false).marker().err().unwrap();
        assert_eq!(e, "ERROR: rs1 has B = 16 (not 8)");
    }

    #[test]
    fn the_table_of_bgenix_is_recognised() {
        assert_eq!(squeeze("CREATE TABLE Variant (  chromosome TEXT NOT NULL,  position INT NOT NULL,  rsid TEXT NOT NULL,  number_of_alleles INT NOT NULL,  allele1 TEXT NOT NULL,  allele2 TEXT NULL,  file_start_position INT NOT NULL,  size_in_bytes INT NOT NULL,  PRIMARY KEY (chromosome, position, rsid, allele1, allele2, file_start_position )) WITHOUT ROWID"), BGENIX_VARIANT);
    }
}
