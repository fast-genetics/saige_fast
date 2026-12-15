// SPDX-License-Identifier: GPL-3.0-or-later
//! VCF and SAV input of step 2: what SAIGE 1.5.3 reads from `--vcfFile` and `--savFile`
//! through its `VcfClass` (src/VCF.cpp), the iterator of src/variant_group_iterator.hpp and
//! the library savvy 2.2.0.
//!
//! What is reproduced is the behaviour SAIGE sees, not the library: which records a query of
//! a region returns and in which order (the bins and virtual offsets of the CSI index), how
//! the columns of a record are split (at any white space, as C++ stream extraction does), how
//! a FORMAT field becomes numbers (GT: the allele numbers; DS: `strtof`; `.`: missing; a
//! shorter vector: the end-of-vector mark), how the values of a sample are added up (in
//! `float`, a missing or end-of-vector value makes the sample missing), and what
//! `VcfClass::getOneMarker` computes from them. Where savvy stops reading (a record it cannot
//! parse sets the stream bad), the markers end there, as they do for SAIGE.
#[path = "bgzf.rs"]
pub mod bgzf;
#[path = "sav.rs"]
pub mod sav;

use super::source::{Job, Source};
use super::{Opts, Variant};
use bgzf::Bgzf;
use std::collections::{HashMap, VecDeque};
use std::sync::Arc;

pub(crate) const T_INT8: u8 = 1;
pub(crate) const T_INT16: u8 = 2;
pub(crate) const T_INT32: u8 = 3;
pub(crate) const T_INT64: u8 = 4;
pub(crate) const T_REAL: u8 = 5;
pub(crate) const T_STR: u8 = 7;

/// savvy's missing value and end-of-vector mark of a `float` (both are NaN).
pub(crate) fn f_missing() -> f32 { f32::from_bits(0x7F80_0001) }
pub(crate) fn f_eov() -> f32 { f32::from_bits(0x7F80_0002) }

/// `savvy::genomic_region`: positions from 1, both ends included.
#[derive(Clone)]
pub(crate) struct Region { pub chrom: String, pub from: u64, pub to: u64 }

/// One record as SAIGE uses a `savvy::variant`.
#[derive(Default)]
pub(crate) struct Rec {
    pub chrom: String,
    pub pos: u32,
    pub id: String,
    pub ref_: String,
    pub alts: Vec<String>,
    /// for a VCF record whose ALT is `.` (no alternative allele): what SAIGE reads as the
    /// first one all the same, where that can be told
    pub ghost: Option<String>,
    /// `get_info("R2", float)`: `None` where savvy leaves the destination untouched
    pub r2: Option<f32>,
    /// the FORMAT field SAIGE asked for, as `get_format()` fills a `compressed_vector<float>`:
    /// its size (samples times values per sample) and the entries that are not zero
    pub size: usize,
    pub off: Vec<usize>,
    pub val: Vec<f32>,
}

/// A file opened as `savvy::reader` opens it.
pub(crate) trait Reader: Send {
    fn samples(&self) -> &[String];
    /// the IDs of the FORMAT lines of the header, in their order
    fn format_ids(&self) -> Vec<String>;
    /// which FORMAT field `read()` extracts
    fn set_field(&mut self, name: &str);
    /// `reader::reset_bounds(region)`
    fn reset_bounds(&mut self, reg: &Region);
    /// `reader::read(variant)`: whether the stream is good afterwards. An error where savvy
    /// would read outside its buffers (undefined behaviour that cannot be reproduced).
    fn read(&mut self, r: &mut Rec) -> Result<bool, String>;
    /// The threads the reader may use to decompress (the bytes it reads do not depend on them).
    fn set_threads(&mut self, _threads: usize) {}
    /// Asks the reader to leave the values of the samples of the records it reads from now
    /// on unparsed and to keep them as work for other threads (`take_deferred`); such a
    /// `read()` goes on as if the values could be parsed. Whether the reader can do that.
    fn defer(&mut self, _on: bool) -> bool { false }
    /// The work left by the records read since the last call, one for every record whose
    /// site could be read, in their order, each with the bytes it holds.
    fn take_deferred(&mut self) -> Vec<(usize, Deferred)> { Vec::new() }
    /// Remembers the place in the file and the state of the stream (readers that defer).
    fn mark(&mut self) {}
    /// Back to the place and state remembered.
    fn rewind(&mut self) {}
}

/// The values of the samples of one record still to be parsed: fills the size and the
/// entries of the record given, with a buffer to work in, and returns what the reader's
/// own parse returns (false: savvy cannot parse the record, the stream is bad from there).
pub(crate) type Deferred = Box<dyn FnOnce(&mut Rec, &mut Vec<f32>) -> Result<bool, String> + Send>;

// ---------------------------------------------------------------------------------------
// The C library's number parsing, as savvy calls it on the text of a record

#[inline]
fn at(l: &[u8], i: usize) -> u8 { if i < l.len() { l[i] } else { 0 } }

#[inline]
pub(crate) fn is_space(c: u8) -> bool { c == b' ' || (9..=13).contains(&c) }

/// `strtol(str, &str, 10)`: the value and the place behind it (the start when there is no number).
pub(crate) fn strtol(l: &[u8], start: usize) -> (i64, usize) {
    let mut p = start;
    while is_space(at(l, p)) { p += 1; }
    let neg = at(l, p) == b'-';
    if neg || at(l, p) == b'+' { p += 1; }
    if !at(l, p).is_ascii_digit() { return (0, start); }
    let mut v: i128 = 0;
    while at(l, p).is_ascii_digit() {
        if v < (1i128 << 80) { v = v * 10 + (at(l, p) - b'0') as i128; }
        p += 1;
    }
    if neg { v = -v; }
    (v.clamp(i64::MIN as i128, i64::MAX as i128) as i64, p)
}

/// A hexadecimal floating-point number rounded to `float` (nearest, ties to even).
fn hex_to_f32(neg: bool, mant: u64, sticky: bool, exp2: i64) -> f32 {
    let sign = if neg { 0x8000_0000u32 } else { 0 };
    if mant == 0 { return f32::from_bits(sign); }
    // the value is mant * 2^exp2 (plus a little when sticky); its leading bit has the weight 2^e
    let lead = 63 - mant.leading_zeros() as i64;
    let e = lead + exp2;
    if e > 127 { return f32::from_bits(sign | 0x7F80_0000); }
    // how many bits are kept: 24 for a normal number, fewer below 2^-126
    let keep = if e >= -126 { 24 } else { 24 - (-126 - e) };
    if keep < 0 { return f32::from_bits(sign); }
    let drop = lead + 1 - keep;
    let (mut m, half, rest) = if drop <= 0 { (mant << (-drop) as u32, false, sticky) } else if drop > 64 { (0, false, true) } else if drop == 64 { (0, mant >> 63 == 1, (mant << 1) != 0 || sticky) } else {
        let d = drop as u32;
        (mant >> d, (mant >> (d - 1)) & 1 == 1, (mant & ((1u64 << (d - 1)) - 1)) != 0 || sticky)
    };
    if half && (rest || m & 1 == 1) { m += 1; }
    // m counts units of 2^(e - keep + 1); for a subnormal that unit is 2^-149
    let unit = e - keep + 1;
    if e >= -126 {
        let (mut m, mut e) = (m, e);
        if m == 1 << 24 { m >>= 1; e += 1; }
        if e > 127 { return f32::from_bits(sign | 0x7F80_0000); }
        f32::from_bits(sign | (((e + 127) as u32) << 23) | (m as u32 & 0x007F_FFFF))
    } else {
        debug_assert!(unit == -149);
        f32::from_bits(sign | m as u32)
    }
}

/// `strtof(str, &str)` of glibc in the C locale: the value and the place behind it (the
/// start when there is no number). Decimal numbers are rounded correctly, as glibc does.
pub(crate) fn strtof(l: &[u8], start: usize) -> (f32, usize) {
    let mut p = start;
    while is_space(at(l, p)) { p += 1; }
    let neg = at(l, p) == b'-';
    if neg || at(l, p) == b'+' { p += 1; }
    let lower = |i: usize| at(l, i).to_ascii_lowercase();
    if lower(p) == b'i' && lower(p + 1) == b'n' && lower(p + 2) == b'f' {
        p += 3;
        if lower(p) == b'i' && lower(p + 1) == b'n' && lower(p + 2) == b'i' && lower(p + 3) == b't' && lower(p + 4) == b'y' { p += 5; }
        return (if neg { f32::NEG_INFINITY } else { f32::INFINITY }, p);
    }
    if lower(p) == b'n' && lower(p + 1) == b'a' && lower(p + 2) == b'n' {
        p += 3;
        if at(l, p) == b'(' {
            let mut q = p + 1;
            while at(l, q).is_ascii_alphanumeric() || at(l, q) == b'_' { q += 1; }
            if at(l, q) == b')' { p = q + 1; }
        }
        return (f32::NAN, p);
    }
    if at(l, p) == b'0' && lower(p + 1) == b'x' && (at(l, p + 2).is_ascii_hexdigit() || (at(l, p + 2) == b'.' && at(l, p + 3).is_ascii_hexdigit())) {
        p += 2;
        let (mut mant, mut sticky, mut exp2) = (0u64, false, 0i64);
        let mut take = |c: u8, frac: bool| {
            let d = (c as char).to_digit(16).unwrap() as u64;
            if mant >> 60 == 0 { mant = (mant << 4) | d; if frac { exp2 -= 4; } } else { if d != 0 { sticky = true; } if !frac { exp2 += 4; } }
        };
        while at(l, p).is_ascii_hexdigit() { take(at(l, p), false); p += 1; }
        if at(l, p) == b'.' { p += 1; while at(l, p).is_ascii_hexdigit() { take(at(l, p), true); p += 1; } }
        if lower(p) == b'p' {
            let mut q = p + 1;
            let eneg = at(l, q) == b'-';
            if eneg || at(l, q) == b'+' { q += 1; }
            if at(l, q).is_ascii_digit() {
                let mut e = 0i64;
                while at(l, q).is_ascii_digit() { if e < 1_000_000 { e = e * 10 + (at(l, q) - b'0') as i64; } q += 1; }
                exp2 += if eneg { -e } else { e };
                p = q;
            }
        }
        return (hex_to_f32(neg, mant, sticky, exp2), p);
    }
    let digits_start = p;
    let mut text = String::with_capacity(24);
    if neg { text.push('-'); }
    while at(l, p).is_ascii_digit() { text.push(at(l, p) as char); p += 1; }
    let int_digits = p - digits_start;
    let mut frac_digits = 0;
    if at(l, p) == b'.' {
        let mut q = p + 1;
        while at(l, q).is_ascii_digit() { q += 1; }
        frac_digits = q - p - 1;
        if int_digits + frac_digits > 0 {
            if int_digits == 0 { text.push('0'); }
            text.push('.');
            for i in p + 1..q { text.push(at(l, i) as char); }
            if frac_digits == 0 { text.push('0'); }
            p = q;
        }
    }
    if int_digits + frac_digits == 0 { return (0.0, start); }
    if lower(p) == b'e' {
        let mut q = p + 1;
        let eneg = at(l, q) == b'-';
        if eneg || at(l, q) == b'+' { q += 1; }
        if at(l, q).is_ascii_digit() {
            text.push('e');
            if eneg { text.push('-'); }
            while at(l, q).is_ascii_digit() { text.push(at(l, q) as char); q += 1; }
            p = q;
        }
    }
    (text.parse::<f32>().unwrap_or(0.0), p)
}

/// A value of an integer type of savvy as `float` (`reserved_transformation`): the lowest
/// eight values of the type are reserved, the second lowest is the end-of-vector mark and
/// the others read as missing.
pub(crate) fn int_to_f32(v: i64, ty: u8) -> f32 {
    macro_rules! conv { ($t:ty) => {{ let x = v as $t; if x <= <$t>::MIN + 7 { if x == <$t>::MIN + 1 { f_eov() } else { f_missing() } } else { x as f32 } }}; }
    match ty { T_INT8 => conv!(i8), T_INT16 => conv!(i16), T_INT32 => conv!(i32), _ => conv!(i64) }
}

/// The type savvy gives a number (`typed_value::type_code(val)`).
fn int_type_for(v: i64) -> u8 {
    if v <= i8::MAX as i64 && v > (i8::MIN + 7) as i64 { T_INT8 } else if v <= i16::MAX as i64 && v > (i16::MIN + 7) as i64 { T_INT16 } else if v <= i32::MAX as i64 && v > (i32::MIN + 7) as i64 { T_INT32 } else { T_INT64 }
}

/// `typed_value(type, text)` followed by `get(float&)`: the first value of an INFO field as
/// a `float`, or `None` where `get` returns false (no value, or a type that is not a number).
pub(crate) fn info_scalar(ty: u8, text: &[u8]) -> Option<f32> {
    if text.is_empty() { return None; }
    match ty {
        T_INT8 | T_INT16 | T_INT32 | T_INT64 => Some(if text[0] == b'.' { f_missing() } else { int_to_f32(strtol(text, 0).0, ty) }),
        T_REAL => Some(if text[0] == b'.' { f_missing() } else { strtof(text, 0).0 }),
        _ => None,
    }
}

/// `savvy::compressed_vector<float>::stride_reduce(vec, stride)` with `std::plus`: the entries of
/// one sample are added up in `float`, a sum of zero is dropped.
pub(crate) fn stride_reduce(off: &mut Vec<usize>, val: &mut Vec<f32>, stride: usize) {
    if stride <= 1 { return; }
    let nz = val.len();
    if nz == 0 { return; }
    let mut dest = usize::MAX;
    let mut i = 0;
    while dest != 0 && i < nz {
        let v = 0.0f32 + val[i];
        if v != 0.0 {
            dest = dest.wrapping_add(1);
            off[dest] = off[i] / stride;
            val[dest] = v;
        }
        i += 1;
    }
    if dest == 0 {
        while i < nz {
            if off[dest] == off[i] / stride {
                val[dest] += val[i];
            } else {
                let v = 0.0f32 + val[i];
                if v != 0.0 {
                    if val[dest] != 0.0 { dest += 1; }
                    off[dest] = off[i] / stride;
                    val[dest] = v;
                }
            }
            i += 1;
        }
        if val[dest] == 0.0 { dest = dest.wrapping_sub(1); }
    }
    off.truncate(dest.wrapping_add(1));
    val.truncate(dest.wrapping_add(1));
}

// ---------------------------------------------------------------------------------------
// The header (savvy::file::process_header_pair)

#[derive(Clone, Default)]
pub(crate) struct HeaderValue { pub id: String, pub ty: String, pub number: String, pub idx: String }

/// `savvy::parse_header_value`: the value of a meta line, `<ID=...,Number=...,Type=...>`,
/// split at every comma.
pub(crate) fn parse_header_value(val: &str) -> HeaderValue {
    let mut h = HeaderValue::default();
    let b = val.as_bytes();
    if b.len() < 2 { return h; }
    let inner = &b[1..b.len() - 1];
    for part in inner.split(|&c| c == b',') {
        if let Some(eq) = part.iter().position(|&c| c == b'=') {
            let v = String::from_utf8_lossy(&part[eq + 1..]).into_owned();
            match &part[..eq] { b"ID" => h.id = v, b"Type" => h.ty = v, b"Number" => h.number = v, b"IDX" => h.idx = v, _ => {} }
        }
    }
    h
}

/// An entry of savvy's dictionary: an ID with the type code of its values.
#[derive(Clone)]
pub(crate) struct Entry { pub id: String, pub ty: u8 }

/// What savvy keeps of a header: a dictionary of the INFO, FILTER and FORMAT IDs (one table
/// for the three; the first line of an ID counts), one of the contigs, and the INFO and
/// FORMAT lines in their order.
#[derive(Default)]
pub(crate) struct Header {
    pub id_map: HashMap<String, u32>,
    pub id_entries: Vec<Entry>,
    pub contig_map: HashMap<String, u32>,
    pub contig_entries: Vec<Entry>,
    pub info: Vec<HeaderValue>,
    pub format: Vec<HeaderValue>,
}

/// What a line of a header is (`reader::read_header`).
pub(crate) enum HeaderLine { Meta, Columns, Corrupt }

impl Header {
    pub fn new() -> Header {
        let mut h = Header::default();
        h.id_map.insert("PASS".to_string(), 0);
        h.id_entries.push(Entry { id: "PASS".to_string(), ty: 0 });
        h
    }

    /// The type code of an INFO or FORMAT ID; `None` when no line of the header names it.
    pub fn type_of(&self, id: &str) -> Option<u8> {
        self.id_map.get(id).and_then(|&i| self.id_entries.get(i as usize)).map(|e| e.ty)
    }

    /// `file::process_header_pair`
    pub fn pair(&mut self, key: &str, val: &str) {
        let hv = parse_header_value(val);
        if !hv.id.is_empty() {
            let dict = match key { "contig" => Some((&mut self.contig_map, &mut self.contig_entries)), "INFO" | "FILTER" | "FORMAT" => Some((&mut self.id_map, &mut self.id_entries)), _ => None };
            if let Some((map, entries)) = dict {
                if !map.contains_key(&hv.id) {
                    let e = Entry { id: hv.id.clone(), ty: match hv.ty.as_str() { "Integer" => T_INT32, "Float" => T_REAL, "String" => T_STR, _ => 0 } };
                    if !hv.idx.is_empty() {
                        let idx = strtol(hv.idx.as_bytes(), 0).0.clamp(0, 1 << 24) as usize;
                        if entries.len() < idx + 1 { entries.resize(idx + 1, Entry { id: "DELETED".to_string(), ty: 0 }); }
                        entries[idx] = e;
                        map.insert(hv.id.clone(), idx as u32);
                    } else {
                        map.insert(hv.id.clone(), entries.len() as u32);
                        entries.push(e);
                    }
                }
            }
        }
        if key == "INFO" {
            if !self.info.iter().any(|h| h.id == hv.id) { self.info.push(hv); }
        } else if key == "FORMAT" && !self.format.iter().any(|h| h.id == hv.id) {
            self.format.push(hv);
        }
    }

    /// One line of a header in text: a meta line is taken in, the line of the column names
    /// gives the samples.
    pub fn line(&mut self, line: &[u8], ids: &mut Vec<String>) -> HeaderLine {
        if line.len() > 1 && line[1] == b'C' {
            let cols: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
            if cols.len() > 9 { *ids = cols[9..].iter().map(|c| String::from_utf8_lossy(c).into_owned()).collect(); }
            return HeaderLine::Columns;
        }
        if line.len() < 2 { return HeaderLine::Corrupt; }
        if line[1] == b'#' {
            let Some(eq) = line.iter().position(|&c| c == b'=') else { return HeaderLine::Corrupt; };
            let key = String::from_utf8_lossy(&line[2.min(eq)..eq]).into_owned();
            let val = String::from_utf8_lossy(&line[eq + 1..]).into_owned();
            self.pair(&key, &val);
        }
        HeaderLine::Meta
    }
}

// ---------------------------------------------------------------------------------------
// The CSI index (savvy/csi.hpp)

struct Bin { loff: u64, chunks: Vec<(u64, u64)> }

struct Csi { good: bool, min_shift: i32, depth: i32, aux_contigs: Vec<String>, indices: Vec<HashMap<u32, Bin>> }

struct Cursor<'a> { b: &'a [u8], p: usize }
impl Cursor<'_> {
    fn take(&mut self, n: usize) -> Option<&[u8]> {
        if self.b.len() - self.p < n { self.p = self.b.len(); return None; }
        self.p += n;
        Some(&self.b[self.p - n..self.p])
    }
    fn u32(&mut self) -> Option<u32> { self.take(4).map(|s| u32::from_le_bytes([s[0], s[1], s[2], s[3]])) }
    fn u64(&mut self) -> Option<u64> { self.take(8).map(|s| u64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]])) }
}

fn c_strings(b: &[u8], from: usize) -> Vec<String> {
    let mut v = Vec::new();
    let mut off = from;
    while off < b.len() {
        let end = b[off..].iter().position(|&c| c == 0).map(|k| off + k).unwrap_or(b.len());
        v.push(String::from_utf8_lossy(&b[off..end]).into_owned());
        off = end + 1;
    }
    v
}

impl Csi {
    fn bins(c: &mut Cursor, with_loff: bool) -> Option<HashMap<u32, Bin>> {
        let n_bins = c.u32()?;
        let mut m = HashMap::new();
        for _ in 0..n_bins {
            let bin_id = c.u32()?;
            let loff = if with_loff { c.u64()? } else { 0 };
            let n_chunks = c.u32()?;
            let mut chunks = Vec::new();
            for _ in 0..n_chunks { let a = c.u64()?; let b = c.u64()?; chunks.push((a, b)); }
            m.insert(bin_id, Bin { loff, chunks });
        }
        Some(m)
    }

    fn parse(b: &[u8]) -> Option<Csi> {
        let mut c = Cursor { b, p: 0 };
        let magic = c.take(4)?.to_vec();
        if magic == b"CSI\x01" {
            let min_shift = c.u32()? as i32;
            let depth = c.u32()? as i32;
            let aux_sz = c.u32()? as usize;
            let aux = c.take(aux_sz)?.to_vec();
            let aux_contigs = c_strings(&aux, 28);
            let n = c.u32()?;
            let mut indices = Vec::new();
            for _ in 0..n { indices.push(Csi::bins(&mut c, true)?); }
            Some(Csi { good: true, min_shift, depth, aux_contigs, indices })
        } else if magic == b"TBI\x01" {
            let n = c.u32()?;
            c.take(24)?;
            let names_sz = c.u32()? as usize;
            let names = c.take(names_sz)?.to_vec();
            let aux_contigs = c_strings(&names, 0);
            let mut indices = Vec::new();
            for _ in 0..n {
                indices.push(Csi::bins(&mut c, false)?);
                let n_intv = c.u32()? as usize;
                c.take(8 * n_intv)?;
            }
            Some(Csi { good: true, min_shift: 14, depth: 5, aux_contigs, indices })
        } else {
            None
        }
    }

    /// The index beside a file; one that cannot be read is kept as not good, as savvy keeps it.
    fn open(path: &str) -> Csi {
        let bad = Csi { good: false, min_shift: 0, depth: 0, aux_contigs: Vec::new(), indices: Vec::new() };
        match bgzf::gunzip_all(path) { Some(b) => Csi::parse(&b).unwrap_or(bad), None => bad }
    }

    fn reg2bins(&self, beg: i64, mut end: i64) -> Vec<i32> {
        let mut bins = Vec::new();
        let mut s = self.min_shift + self.depth * 3;
        if beg >= end { return bins; }
        if end >= 1i64 << s { end = 1i64 << s; }
        end -= 1;
        let mut t: i32 = 0;
        for l in 0..=self.depth {
            let b = t as i64 + (beg >> s);
            let e = t as i64 + (end >> s);
            let mut i = b as i32;
            while i as i64 <= e { bins.push(i); i += 1; }
            s -= 3;
            t += 1 << (l * 3);
        }
        bins
    }

    /// `csi_index::query_intervals`: the stretches of the file (virtual offsets) that may hold
    /// records of the region, in the order of the file.
    fn query_intervals(&self, contig: &str, contig_to_id: &HashMap<String, u32>, beg: i64, end: i64) -> Vec<(u64, u64)> {
        let mut ret: Vec<(u64, u64)> = Vec::new();
        let bin_ids = self.reg2bins(beg, end);
        let contig_id: u32 = if !self.aux_contigs.is_empty() {
            self.aux_contigs.iter().position(|c| c == contig).map(|i| i as u32).unwrap_or(u32::MAX)
        } else {
            contig_to_id.get(contig).copied().unwrap_or(u32::MAX)
        };
        if (contig_id as usize) >= self.indices.len() { return ret; }
        let idx = &self.indices[contig_id as usize];
        let bin_first = |l: i32| -> i32 { ((1i64 << (l * 3)) - 1) as i32 / 7 };
        let bin_parent = |l: i32| -> i32 { (l - 1) >> 3 };
        let bin_limit = (((1i64 << ((self.depth + 1) * 3)) - 1) / 7) as i32;
        // the lowest offset: of the bin of the start, or of the nearest bin to its left or above it
        let mut bin: i32 = (bin_first(self.depth) as i64).wrapping_add(beg >> self.min_shift) as i32;
        let mut found;
        loop {
            found = idx.get(&(bin as u32));
            if found.is_some() { break; }
            let first = (bin_parent(bin) << 3) + 1;
            if bin > first { bin -= 1; } else { bin = bin_parent(bin); }
            if bin == 0 { break; }
        }
        if bin == 0 { found = idx.get(&0); }
        let min_off = found.map(|b| b.loff).unwrap_or(0);
        // the highest offset: the start of the first bin to the right of the end that has chunks
        let max_off;
        bin = (bin_first(self.depth) as i64).wrapping_add(end.wrapping_sub(1) >> self.min_shift).wrapping_add(1) as i32;
        if bin >= bin_limit { bin = 0; }
        loop {
            while bin % 8 == 1 { bin = bin_parent(bin); }
            if bin == 0 { max_off = u64::MAX; break; }
            if let Some(b) = idx.get(&(bin as u32)) { if !b.chunks.is_empty() { max_off = b.chunks[0].0; break; } }
            bin = bin.wrapping_add(1);
        }
        for id in &bin_ids {
            if let Some(b) = idx.get(&(*id as u32)) {
                for &(u, v) in &b.chunks {
                    if v > min_off && u < max_off { ret.push((min_off.max(u), max_off.min(v))); }
                }
            }
        }
        if ret.is_empty() { return ret; }
        ret.sort_by_key(|x| x.0);
        let mut n = ret.len();
        // chunks that lie within the one before
        let mut l = 0;
        for i in 1..n { if ret[l].1 < ret[i].1 { l += 1; ret[l] = ret[i]; } }
        n = l + 1;
        // overlaps
        for i in 1..n { if ret[i - 1].1 >= ret[i].0 { ret[i - 1].1 = ret[i].0; } }
        // neighbours in one block
        l = 0;
        for i in 1..n { if (ret[l].1 >> 16) == (ret[i].0 >> 16) { ret[l].1 = ret[i].1; } else { l += 1; ret[l] = ret[i]; } }
        ret.truncate(l + 1);
        ret
    }
}

// ---------------------------------------------------------------------------------------
// The text of a VCF as a C++ input stream reads it

struct In { z: Bgzf, eof: bool, fail: bool, bad: bool }

/// The place of the first line feed; 64 bytes at a time are looked at without a branch.
fn find_newline(s: &[u8]) -> Option<usize> {
    let mut at = 0;
    for chunk in s.chunks_exact(64) {
        if chunk.iter().fold(false, |any, &c| any | (c == b'\n')) { break; }
        at += 64;
    }
    s[at..].iter().position(|&c| c == b'\n').map(|k| at + k)
}

impl In {
    fn good(&self) -> bool { !(self.eof || self.fail || self.bad) }
    fn ok(&self) -> bool { !(self.fail || self.bad) }
    fn clear(&mut self) { self.eof = false; self.fail = false; self.bad = false; }

    /// `istream::peek()`
    fn peek(&mut self) -> Option<u8> {
        if !self.good() { self.fail = true; return None; }
        let c = self.z.peek();
        if c.is_none() { self.eof = true; }
        c
    }

    /// `istream::get()`
    fn get(&mut self) -> Option<u8> {
        if !self.good() { self.fail = true; return None; }
        match self.z.peek() { Some(c) => { self.z.bump(); Some(c) } None => { self.eof = true; self.fail = true; None } }
    }

    /// The start of a formatted extraction: leading white space is passed over.
    fn sentry(&mut self) -> bool {
        if !self.good() { self.fail = true; return false; }
        loop {
            match self.z.peek() {
                None => { self.eof = true; self.fail = true; return false; }
                Some(c) if is_space(c) => self.z.bump(),
                Some(_) => return true,
            }
        }
    }

    /// `is >> std::string`: the characters up to the next white space.
    fn token(&mut self, out: &mut Vec<u8>) -> bool {
        if !self.sentry() { return false; }
        out.clear();
        loop {
            match self.z.peek() {
                None => { self.eof = true; break; }
                Some(c) if is_space(c) => break,
                Some(c) => { out.push(c); self.z.bump(); }
            }
        }
        true
    }

    /// `is >> std::uint32_t`
    fn uint32(&mut self) -> Option<u32> {
        if !self.sentry() { return None; }
        let mut neg = false;
        match self.z.peek() { Some(b'-') => { neg = true; self.z.bump(); } Some(b'+') => self.z.bump(), _ => {} }
        let (mut v, mut digits, mut over) = (0u64, 0usize, false);
        loop {
            match self.z.peek() {
                None => { self.eof = true; break; }
                Some(c) if c.is_ascii_digit() => { v = v * 10 + (c - b'0') as u64; if v > u32::MAX as u64 { over = true; v = u32::MAX as u64; } digits += 1; self.z.bump(); }
                Some(_) => break,
            }
        }
        if digits == 0 || over { self.fail = true; return None; }
        Some(if neg { (v as u32).wrapping_neg() } else { v as u32 })
    }

    /// `std::getline(is, line, '\n')`: whether the stream is not failed afterwards.
    fn getline(&mut self, out: &mut Vec<u8>) -> bool {
        out.clear();
        if !self.good() { self.fail = true; return false; }
        loop {
            if self.z.peek().is_none() {
                self.eof = true;
                if out.is_empty() { self.fail = true; }
                break;
            }
            let rest = self.z.rest();
            match find_newline(rest) {
                Some(k) => { out.extend_from_slice(&rest[..k]); self.z.advance(k + 1); break; }
                None => { let n = rest.len(); out.extend_from_slice(rest); self.z.advance(n); }
            }
        }
        self.ok()
    }
}

// ---------------------------------------------------------------------------------------
// The reader of a bgzip-compressed VCF (savvy/reader.hpp, site_info.hpp, typed_value.hpp)

/// How the values of a FORMAT field are read.
#[derive(Clone, Copy, PartialEq)]
enum Kind { Int(u8), Real, Str, Untyped }

#[derive(Clone, Copy, Default)]
struct FmtStats { is_gt: bool, max_stride: usize, max_byte_length: usize }

#[derive(Clone)]
struct CsiQuery { reg: Region, intervals: VecDeque<(u64, u64)> }

pub(crate) struct VcfReader {
    inp: In,
    header: Arc<Header>,
    ids: Vec<String>,
    csi: Option<Csi>,
    query: Option<CsiQuery>,
    field: Arc<str>,
    tok: Vec<u8>,
    line: Vec<u8>,
    dense: Vec<f32>,
    /// the lines of the samples are kept unparsed (`Reader::defer`)
    deferring: bool,
    deferred: Vec<(usize, Deferred)>,
    /// the buffers of the lines that are parsed, to be used again (as many as one call of `next_jobs` cuts)
    pool: Arc<std::sync::Mutex<Vec<Vec<u8>>>>,
    /// `Reader::mark`: the virtual offset, the flags of the stream, the query, `alt_inline`
    marked: Option<(u64, bool, bool, bool, Option<CsiQuery>, bool)>,
    /// the first ALT of the record before was short enough to lie in savvy's string itself (15 characters)
    alt_inline: bool,
}

const UNDEFINED: &str = "the library SAIGE reads VCF with (savvy) reads outside its buffers on such a record, so what SAIGE does with it is not defined";

impl VcfReader {
    /// `savvy::reader::reader(path)` for a file that starts with the bytes of gzip.
    pub fn open(path: &str) -> Result<VcfReader, String> {
        let z = Bgzf::open(path).map_err(|e| format!("cannot read {path}: {e}"))?;
        let mut r = VcfReader { inp: In { z, eof: false, fail: false, bad: false }, header: Arc::new(Header::new()), ids: Vec::new(), csi: None, query: None,
                                field: Arc::from(""), tok: Vec::new(), line: Vec::new(), dense: Vec::new(), deferring: false, deferred: Vec::new(), pool: Arc::default(), marked: None, alt_inline: true };
        match r.inp.peek() {
            Some(b'#') => {}
            Some(b'B') => return Err(format!("{path} is a BCF file: BCF input is not ported, give a bgzip-compressed VCF with its .csi index")),
            Some(_) => return Err(format!("{path}: not a VCF file (it does not start with '#')")),
            None => return Err(format!("{path}: not a bgzip-compressed VCF file (no BGZF block can be read)")),
        }
        if !r.read_header() { return Err(format!("{path}: the header of the VCF cannot be read (savvy: corrupt header)")); }
        let (csi, tbi) = (format!("{path}.csi"), format!("{path}.tbi"));
        if std::path::Path::new(&csi).exists() { r.csi = Some(Csi::open(&csi)); } else if std::path::Path::new(&tbi).exists() { r.csi = Some(Csi::open(&tbi)); }
        Ok(r)
    }

    /// `reader::read_header()` for a VCF.
    fn read_header(&mut self) -> bool {
        let mut line = Vec::new();
        while self.inp.getline(&mut line) {
            match Arc::get_mut(&mut self.header).expect("the header is not shared yet").line(&line, &mut self.ids) { HeaderLine::Columns => return true, HeaderLine::Corrupt => break, HeaderLine::Meta => {} }
        }
        false
    }

    /// `site_info::deserialize_vcf`: the first eight columns.
    fn read_site(&mut self, r: &mut Rec) -> bool {
        r.chrom.clear();
        let mut tok = std::mem::take(&mut self.tok);
        let mut ok = true;
        macro_rules! text { ($dst:expr) => { if self.inp.token(&mut tok) { $dst = String::from_utf8_lossy(&tok).into_owned(); } else { ok = false; } }; }
        text!(r.chrom);
        match self.inp.uint32() { Some(p) => r.pos = p, None => ok = false }
        text!(r.id);
        text!(r.ref_);
        let mut alt = String::new();
        text!(alt);
        let (mut qual, mut filter) = (String::new(), String::new());
        text!(qual);
        text!(filter);
        let _ = (&qual, &filter);
        if ok {
            if alt == "." {
                // savvy reads the column into the first string of its list and then empties
                // the list; SAIGE takes the first allele of the empty list, which is that
                // string where it was, as long as its characters lie in the string itself
                r.alts = Vec::new();
                r.ghost = if self.alt_inline { Some(".".to_string()) } else { None };
                self.alt_inline = true;
            } else {
                r.alts = alt.split(',').map(|s| s.to_string()).collect();
                r.ghost = None;
                self.alt_inline = r.alts[0].len() <= 15;
            }
        }
        if !self.inp.token(&mut tok) {
            self.inp.fail = true;
            self.tok = tok;
            return false;
        }
        r.r2 = None;
        let mut seen_r2 = false;
        if tok != b"." {
            for pair in tok.split(|&c| c == b';') {
                let kvp: Vec<&[u8]> = pair.split(|&c| c == b'=').collect();
                if kvp.len() == 1 {
                    // a flag: a value without elements, for which get() returns false
                    if kvp[0] == b"R2" { seen_r2 = true; }
                } else if kvp.len() == 2 {
                    if kvp[0] == b"R2" && !seen_r2 {
                        seen_r2 = true;
                        let ty = self.header.type_of("R2").unwrap_or(T_STR);
                        r.r2 = info_scalar(ty, kvp[1]);
                    }
                } else {
                    self.inp.fail = true;
                    self.tok = tok;
                    return false;
                }
            }
        }
        self.tok = tok;
        let peekc = self.inp.peek();
        if peekc.map(is_space).unwrap_or(false) { self.inp.get(); }
        if peekc == Some(13) && self.inp.peek().map(is_space).unwrap_or(false) { self.inp.get(); }
        true
    }

    /// A malformed sample line ends the stream. In a deferred batch an earlier
    /// record may already have failed, so leave the diagnostic to the serial replay.
    fn missing_samples(&mut self, message: &str) -> Result<bool, String> {
        if self.deferring {
            self.deferred.push((0, Box::new(|_, _| Ok(false))));
        } else {
            eprintln!("Error: {message}");
        }
        Ok(false)
    }

    /// `variant::deserialize_vcf2`: the FORMAT column and the columns of the samples.
    fn read_samples(&mut self, r: &mut Rec) -> Result<bool, String> {
        r.size = 0;
        r.off.clear();
        r.val.clear();
        let mut tok = std::mem::take(&mut self.tok);
        let got = self.inp.token(&mut tok);
        let keys: Vec<Vec<u8>> = tok.split(|&c| c == b':').map(|k| k.to_vec()).collect();
        let empty = tok.is_empty();
        self.tok = tok;
        if !got || empty { return self.missing_samples("FMT column empty"); }
        if self.deferring {
            // the line is cut here and parsed by another thread
            let mut line = self.pool.lock().ok().and_then(|mut p| p.pop()).unwrap_or_default();
            if !self.inp.getline(&mut line) || line.is_empty() { return self.missing_samples("Truncated file. No indiv VCf data."); }
            let (header, field, n, n_alts, chrom, pos) = (self.header.clone(), self.field.clone(), self.ids.len(), r.alts.len(), r.chrom.clone(), r.pos);
            let bytes = line.len();
            let pool = self.pool.clone();
            self.deferred.push((bytes, Box::new(move |out: &mut Rec, dense: &mut Vec<f32>| {
                let res = parse_samples(&header, &field, n, n_alts, &keys, &line, dense, out, false).map_err(|()| format!("{chrom}:{pos}: {UNDEFINED}"));
                if let Ok(mut p) = pool.lock() { p.push(line); }
                res
            })));
            return Ok(true);
        }
        let mut line = std::mem::take(&mut self.line);
        let mut dense = std::mem::take(&mut self.dense);
        let res = if !self.inp.getline(&mut line) || line.is_empty() { self.missing_samples("Truncated file. No indiv VCf data.") } else {
            parse_samples(&self.header, &self.field, self.ids.len(), r.alts.len(), &keys, &line, &mut dense, r, true).map_err(|()| format!("{}:{}: {UNDEFINED}", r.chrom, r.pos))
        };
        self.line = line;
        self.dense = dense;
        res
    }

    /// `reader::read_vcf_record` through `reader::read_record`: whether the stream is good.
    fn read_record(&mut self, r: &mut Rec) -> Result<bool, String> {
        if self.inp.good() {
            if self.inp.peek().is_none() {
                self.inp.eof = true;
            } else if !self.read_site(r) {
                self.inp.bad = true;
            } else if !self.ids.is_empty() && !self.read_samples(r)? {
                self.inp.bad = true;
            } else if self.inp.eof && self.inp.ok() {
                self.inp.clear();
            }
        }
        Ok(self.inp.good())
    }
}

/// The columns of the samples of one record (`variant::deserialize_vcf2` after the FORMAT
/// column): the field asked for as the entries of `r` that are not zero. `Ok(false)` where
/// savvy gives the record up, `Err` where it reads outside its buffers. Report errors only
/// on the serial pass, which `next_jobs` repeats if a deferred record could not be parsed.
#[allow(clippy::too_many_arguments)]
fn parse_samples(header: &Header, field: &str, n: usize, n_alts: usize, keys: &[Vec<u8>], line: &[u8], dense: &mut Vec<f32>, r: &mut Rec, report: bool) -> Result<bool, ()> {
    let wrong_count = |what: &str| {
        if report { eprintln!("Error: incorrect number of {what} at position {}:{}", r.chrom, r.pos as i32); }
        Ok(false)
    };
    r.size = 0;
    r.off.clear();
    r.val.clear();
    let c_end = line.len();
    let mut stats = vec![FmtStats::default(); keys.len()];
    if keys[0] == b"GT" { stats[0].is_gt = true; }
    // the widest vector and the longest text of every field
    let (mut f, mut sample_cnt) = (0usize, 0usize);
    let (mut byte_length, mut stride) = (0usize, 1usize);
    let mut c = 1;
    while c <= c_end {
        match at(line, c) {
            b',' => stride += 1,
            b'|' | b'/' => { if stats[f].is_gt { stride += 1; } }
            ch @ (b':' | b'\t' | b'\r' | 0) => {
                if stats[f].max_stride < stride { stats[f].max_stride = stride; }
                if stats[f].max_byte_length < byte_length { stats[f].max_byte_length = byte_length; }
                byte_length = usize::MAX;
                stride = 1;
                if ch == b':' {
                    f += 1;
                    if f >= stats.len() { return wrong_count("FORMAT fields"); }
                } else {
                    f = 0;
                    sample_cnt += 1;
                }
            }
            _ => {}
        }
        c += 1;
        byte_length = byte_length.wrapping_add(1);
    }
    if sample_cnt != n { return wrong_count("sample columns"); }
    // the type of every field; the one SAIGE asked for is the first of its name
    let mut kinds = Vec::with_capacity(keys.len());
    let mut target = None;
    for (i, key) in keys.iter().enumerate() {
        let name = String::from_utf8_lossy(key);
        let ty = header.type_of(name.as_ref()).unwrap_or(T_STR);
        let mut kind = match ty { T_INT32 => Kind::Int(T_INT32), T_REAL => Kind::Real, T_STR => Kind::Str, _ => Kind::Untyped };
        if key.as_slice() == b"GT" {
            if i > 0 {
                if report { eprintln!("Error: GT must be first FMT field"); }
                return Ok(false);
            }
            kind = Kind::Int(int_type_for(n_alts as i64));
        }
        if kind == Kind::Str { stats[i].max_stride = stats[i].max_byte_length; }
        if target.is_none() && name == field { target = Some(i); }
        kinds.push(kind);
    }
    // a field of text is not given as numbers (get() returns false for it)
    let numeric = target.map(|t| matches!(kinds[t], Kind::Int(_) | Kind::Real)).unwrap_or(false);
    let target = if numeric { target } else { None };
    if let Some(t) = target {
        dense.clear();
        dense.resize(n * stats[t].max_stride, 0.0);
    }
    // the values, sample after sample
    let mut c = 0usize;
    let mut sample_idx = usize::MAX;
    let mut fmt_idx = 0usize;
    while c < c_end {
        if line[c] == b'\t' { fmt_idx = 0; sample_idx = sample_idx.wrapping_add(1); }
        c += 1;
        if fmt_idx >= kinds.len() || sample_idx >= n { return Err(()); }
        let st = stats[fmt_idx];
        let (mut idx, end) = (sample_idx * st.max_stride, (sample_idx + 1) * st.max_stride);
        let store = target == Some(fmt_idx);
        match kinds[fmt_idx] {
            Kind::Int(_) | Kind::Real => {
                while idx < end {
                    let v = if at(line, c) == b'.' {
                        c += 1;
                        f_missing()
                    } else {
                        match kinds[fmt_idx] {
                            Kind::Int(ty) => { let (x, p) = strtol(line, c); c = p; if store { int_to_f32(x, ty) } else { 0.0 } }
                            _ => { let (x, p) = strtof(line, c); c = p; x }
                        }
                    };
                    if store { dense[idx] = v; }
                    idx += 1;
                    let ch = at(line, c);
                    let more = if st.is_gt { ch == b'/' || ch == b'|' } else { ch == b',' };
                    if !more { break; }
                    c += 1;
                }
                if store { for k in idx..end { dense[k] = f_eov(); } }
            }
            Kind::Str => { while (at(line, c) as i8) > 13 && at(line, c) != b':' { c += 1; } }
            Kind::Untyped => {}
        }
        fmt_idx += 1;
    }
    if let Some(t) = target {
        r.size = n * stats[t].max_stride;
        for (i, &v) in dense.iter().enumerate() {
            if v != 0.0 { r.off.push(i); r.val.push(v); }
        }
    }
    Ok(true)
}

/// `savvy::region_compare` with `bounding_point::beg`.
pub(crate) fn region_compare(r: &Rec, reg: &Region) -> bool {
    r.pos as u64 >= reg.from && r.pos as u64 <= reg.to && (r.chrom == reg.chrom || reg.chrom.is_empty())
}

impl Reader for VcfReader {
    fn samples(&self) -> &[String] { &self.ids }
    fn format_ids(&self) -> Vec<String> { self.header.format.iter().map(|h| h.id.clone()).collect() }
    fn set_field(&mut self, name: &str) { self.field = Arc::from(name); }

    fn set_threads(&mut self, threads: usize) { self.inp.z.set_threads(threads); }
    fn defer(&mut self, on: bool) -> bool { self.deferring = on; true }
    fn take_deferred(&mut self) -> Vec<(usize, Deferred)> { std::mem::take(&mut self.deferred) }
    fn mark(&mut self) { self.marked = Some((self.inp.z.tell(), self.inp.eof, self.inp.fail, self.inp.bad, self.query.clone(), self.alt_inline)); }
    fn rewind(&mut self) {
        if let Some((at, eof, fail, bad, query, alt_inline)) = self.marked.take() {
            self.alt_inline = alt_inline;
            // the place has one name only (see bgzf.rs), so the reader is where it was
            self.inp.z.seek(at);
            (self.inp.eof, self.inp.fail, self.inp.bad) = (eof, fail, bad);
            self.query = query;
        }
        self.deferred.clear();
    }

    fn reset_bounds(&mut self, reg: &Region) {
        self.inp.clear();
        self.query = None;
        match &self.csi {
            Some(csi) if csi.good => {
                let iv = csi.query_intervals(&reg.chrom, &self.header.contig_map, reg.from as i64, reg.to.min(i64::MAX as u64) as i64);
                let q = CsiQuery { reg: reg.clone(), intervals: iv.into() };
                if let Some(first) = q.intervals.front() { self.inp.z.seek(first.0); }
                self.query = Some(q);
            }
            _ => self.inp.fail = true,
        }
    }

    fn read(&mut self, r: &mut Rec) -> Result<bool, String> {
        if !self.inp.good() { return Ok(false); }
        if self.query.is_none() {
            if !self.read_record(r)? && self.inp.good() { self.inp.bad = true; }
            return Ok(self.inp.good());
        }
        // reader::read_csi_indexed_record
        while self.inp.good() {
            let q = self.query.as_mut().unwrap();
            let Some(&(_, end)) = q.intervals.front() else { self.inp.eof = true; break; };
            if self.inp.z.tell() >= end {
                q.intervals.pop_front();
                match q.intervals.front() {
                    None => { self.inp.eof = true; return Ok(false); }
                    Some(&(start, _)) => self.inp.z.seek(start),
                }
            }
            if !self.read_record(r)? { self.inp.bad = true; }
            let q = self.query.as_ref().unwrap();
            if region_compare(r, &q.reg) { break; } else if r.pos as u64 > q.reg.to { self.inp.eof = true; }
        }
        Ok(self.inp.good())
    }
}

// ---------------------------------------------------------------------------------------
// SAIGE's iterator over a region or over a list of markers (src/variant_group_iterator.hpp)

struct Site { chrom: String, pos: u32, ref_: String, alts: Vec<String> }

/// `marker_id_to_site_info`: `CHROM:POS:REF:ALT`; anything shorter is an empty site.
fn marker_id_to_site(id: &str) -> Site {
    let empty = Site { chrom: String::new(), pos: 0, ref_: String::new(), alts: Vec::new() };
    let mut it = id.splitn(4, ':');
    let (Some(chrom), Some(pos), Some(ref_), Some(alt)) = (it.next(), it.next(), it.next(), it.next()) else { return empty; };
    // atoll, then cut to 32 bits
    let (p, _) = strtol(pos.as_bytes(), 0);
    Site { chrom: chrom.to_string(), pos: p as u64 as u32, ref_: ref_.to_string(), alts: vec![alt.to_string()] }
}

fn site_to_region(s: &Site) -> Region {
    let length = s.alts.iter().map(|a| a.len()).fold(s.ref_.len(), usize::max);
    if length > 0 { Region { chrom: s.chrom.clone(), from: s.pos as u64, to: s.pos as u64 + length as u64 - 1 } } else { Region { chrom: String::new(), from: 0, to: u64::MAX } }
}

struct Iter {
    live: bool, sites: VecDeque<Site>, regions: Vec<Region>, region_offset: usize, use_sites: bool,
    /// `mark()`: the region then, and the sites taken off the list since
    marked: Option<(usize, Vec<Site>)>,
}

impl Iter {
    fn pop(&mut self) {
        if let (Some(s), Some((_, log))) = (self.sites.pop_front(), self.marked.as_mut()) { log.push(s); }
    }

    /// Remembers where the iterator stands (it must be live).
    fn mark(&mut self) { self.marked = Some((self.region_offset, Vec::new())); }
    fn unmark(&mut self) { self.marked = None; }
    /// Back to where it stood.
    fn rewind(&mut self) {
        if let Some((region_offset, log)) = self.marked.take() {
            for s in log.into_iter().rev() { self.sites.push_front(s); }
            self.region_offset = region_offset;
            self.live = true;
        }
    }

    fn increment(&mut self, rdr: &mut dyn Reader, v: &mut Rec) -> Result<(), String> {
        while self.region_offset < self.regions.len() {
            while (!self.sites.is_empty() || !self.use_sites) && rdr.read(v)? {
                if !self.use_sites { return Ok(()); }
                while self.sites.front().map(|front| !(front.pos >= v.pos || front.chrom != v.chrom)).unwrap_or(false) { self.pop(); }
                match self.sites.front() { None => break, Some(front) if front.chrom != v.chrom => break, _ => {} }
                let front_pos = self.sites.front().unwrap().pos;
                for s in self.sites.iter() {
                    if s.pos != front_pos { break; }
                    if s.alts.is_empty() { continue; }
                    for a in &v.alts {
                        if s.chrom == v.chrom && s.pos == v.pos && s.ref_ == v.ref_ && &s.alts[0] == a { return Ok(()); }
                    }
                }
            }
            self.region_offset += 1;
            if self.region_offset < self.regions.len() {
                let reg = self.regions[self.region_offset].clone();
                rdr.reset_bounds(&reg);
                while self.sites.front().map(|front| front.chrom != reg.chrom).unwrap_or(false) { self.pop(); }
            }
        }
        self.live = false;
        Ok(())
    }

    /// `variant_group_iterator(reader, region)`
    fn region(rdr: &mut dyn Reader, v: &mut Rec, reg: Region) -> Result<Iter, String> {
        let mut it = Iter { live: true, sites: VecDeque::new(), regions: vec![reg], region_offset: 0, use_sites: false, marked: None };
        rdr.reset_bounds(&it.regions[0]);
        it.increment(rdr, v)?;
        Ok(it)
    }

    /// `variant_group_iterator(reader, "set1\tID\tID...")`
    fn list(rdr: &mut dyn Reader, v: &mut Rec, ids: &[String]) -> Result<Iter, String> {
        let sites: VecDeque<Site> = ids.iter().map(|s| marker_id_to_site(s)).collect();
        // merge_regions: neighbours in the list on one chromosome become one region
        let mut regions: Vec<Region> = Vec::new();
        for s in &sites {
            let r = site_to_region(s);
            match regions.last_mut() {
                Some(last) if last.chrom == r.chrom => { last.from = last.from.min(r.from); last.to = last.to.max(r.to); }
                _ => regions.push(r),
            }
        }
        let mut it = Iter { live: true, sites, regions, region_offset: 0, use_sites: true, marked: None };
        rdr.reset_bounds(&it.regions[0]);
        it.increment(rdr, v)?;
        Ok(it)
    }
}

// ---------------------------------------------------------------------------------------
// VcfClass (src/VCF.cpp) and the part of SAIGE.Marker() for genoType "vcf"

pub(crate) struct VcfSource {
    rdr: Box<dyn Reader>,
    it: Option<Iter>,
    /// the record the iterator stands on
    rec: Rec,
    sh: Arc<Shared>,
    chrom: String,
    threads: usize,
}

/// What `getOneMarker` needs besides the record.
struct Shared {
    /// for every sample of the file its place in the model, or -1
    pos_in_model: Vec<i64>,
    n0: usize,
    n: usize,
    imputed: bool,
}

/// One record read in a call of `next_jobs`.
struct Item {
    rec: Rec,
    /// a marker to hand over (not a record the iterator passed over, and not the record it stands on at the end)
    emit: bool,
    /// the values of the samples, still to be parsed
    work: Option<Deferred>,
    ok: Result<bool, String>,
}

/// The decoded records and the unparsed lines that one call of `next_jobs` may hold, in
/// bytes; two markers for every thread are held whatever they need.
const BUDGET: usize = 256 << 20;

/// The record for a job: the texts copied (a reader may leave one as it was for the next
/// record), the entries moved.
fn hand_over(r: &mut Rec) -> Rec {
    Rec { chrom: r.chrom.clone(), pos: r.pos, id: r.id.clone(), ref_: r.ref_.clone(), alts: r.alts.clone(), ghost: r.ghost.clone(), r2: r.r2, size: r.size, off: std::mem::take(&mut r.off), val: std::mem::take(&mut r.val) }
}

/// Parses the lines that were left unparsed, on the threads.
fn parse_items(items: &mut [Item], threads: usize) {
    let go = |part: &mut [Item]| {
        let mut dense = Vec::new();
        for item in part { if let Some(work) = item.work.take() { item.ok = work(&mut item.rec, &mut dense); } }
    };
    if threads <= 1 || items.len() < 2 {
        go(items);
    } else {
        let per = items.len().div_ceil(threads);
        std::thread::scope(|sc| { for part in items.chunks_mut(per) { sc.spawn(|| go(part)); } });
    }
}

impl Shared {
    /// `VcfClass::getOneMarker` for a record.
    fn one_marker(&self, r: &mut Rec) -> Result<Variant, String> {
        let allele2 = match (r.alts.first(), &r.ghost) {
            (Some(a), _) => a.clone(),
            (None, Some(a)) => a.clone(),
            (None, None) => return Err(format!("{}:{}: the record has no ALT allele; SAIGE reads the first one without looking, from memory that is no longer its own here (undefined behaviour), so there is nothing to reproduce", r.chrom, r.pos)),
        };
        let info = if self.imputed { r.r2.unwrap_or(1.0f32) as f64 } else { 1.0 };
        let mut alt_counts = 0.0f64;
        let mut missing = Vec::new();
        let mut g = vec![0.0f64; self.n];
        let ploidy = if self.n0 > 0 { r.size / self.n0 } else { 1 };
        stride_reduce(&mut r.off, &mut r.val, ploidy);
        for (&j, &v) in r.off.iter().zip(r.val.iter()) {
            if j >= self.pos_in_model.len() { return Err(format!("{}:{}: {UNDEFINED}", r.chrom, r.pos)); }
            let m = self.pos_in_model[j];
            if m >= 0 {
                if v.is_nan() {
                    g[m as usize] = -1.0;
                    missing.push(m as usize);
                } else {
                    g[m as usize] = v as f64;
                    alt_counts += v as f64;
                }
            }
        }
        let missing_cnt = missing.len();
        let (alt_freq, missing_rate) = if missing_cnt > 0 {
            (if missing_cnt == self.n { 0.0 } else { alt_counts / 2.0 / (self.n - missing_cnt) as f64 }, missing_cnt as f64 / self.n as f64)
        } else {
            (alt_counts / 2.0 / self.n as f64, 0.0)
        };
        Ok(Variant { chr: r.chrom.clone(), pos: r.pos.to_string(), id: r.id.clone(), allele1: r.ref_.clone(), allele2,
                     alt_freq, alt_counts, missing_rate, info, g, missing })
    }
}

impl Source for VcfSource {
    fn begin(&mut self) -> Result<(), String> {
        if self.it.is_none() {
            if self.chrom.is_empty() { return Err("chrom needs to be specified for single-variant assoc tests when using VCF as input\n".to_string()); }
            let reg = Region { chrom: self.chrom.clone(), from: 1, to: 250_000_000 };
            self.it = Some(Iter::region(self.rdr.as_mut(), &mut self.rec, reg)?);
        }
        if !self.it.as_ref().unwrap().live { return Err("No markers are left in VCF".to_string()); }
        Ok(())
    }

    fn next(&mut self, max: usize) -> Result<Vec<Variant>, String> {
        self.next_jobs(max)?.into_iter().map(|job| job()).collect()
    }

    fn at_end(&self) -> bool { self.it.as_ref().is_none_or(|it| !it.live) }

    /// `set_iterator_inVcf("condition\tID\tID...")`: the iterator of the list takes the place of
    /// any other (that of `--idstoIncludeFile`); one ID gets a second one that no file has.
    fn cond_lookup(&mut self, o: &Opts) -> Result<usize, String> {
        self.region_list(&super::cond::vcf_list(&o.condition))?;
        Ok(o.condition.len())
    }

    /// The markers the iterator hands over, at most `q`: a marker out of the order of the file
    /// is passed over, and the iterator ends early. `SAIGE.Marker()` then sets the iterator of
    /// `--chrom`, unless a list of markers was given: the iterator is then left where it stands.
    fn cond_read(&mut self, o: &Opts, q: usize) -> Result<Vec<Variant>, String> {
        let mut out = Vec::with_capacity(q);
        for _ in 0..q {
            match self.region_fetch()? { Some(job) => out.push(job()?), None => break }
        }
        if o.ids_file.is_empty() { self.it = None; }
        Ok(out)
    }

    /// The markers as work for the threads of the tests: a job holds the entries of a record
    /// that are not zero and makes the dosages of all samples from them, so that only the
    /// markers being tested are held in full. Where the reader can leave the values of the
    /// samples unparsed (a VCF), the records are cut here in the order of the file, their
    /// lines are parsed on the threads, and should one of them be a record that savvy cannot
    /// parse, which ends the stream, the call is done again from its start, one record after
    /// the other. A record that is an error is handed over as a job that fails, behind the
    /// markers before it.
    fn next_jobs(&mut self, max: usize) -> Result<Vec<Job>, String> {
        let Some(mut it) = self.it.take() else { return Ok(Vec::new()) };
        if !it.live { self.it = Some(it); return Ok(Vec::new()); }
        let rdr = self.rdr.as_mut();
        let floor = 2 * self.threads.max(1);
        let cap = max.min((BUDGET / (16 * self.sh.n0.max(1))).max(floor)).max(1);
        let ready = |rec: Rec| Item { rec, emit: true, work: None, ok: Ok(true) };
        let mut items = vec![ready(hand_over(&mut self.rec))];
        let mut bytes = 12 * items[0].rec.off.len();
        let mut emitted = 1usize;
        let mut error: Option<String> = None;
        let deferring = rdr.defer(true);
        if deferring { rdr.mark(); it.mark(); }
        let mut standing = None;
        loop {
            let res = it.increment(rdr, &mut self.rec);
            let mut pending = rdr.take_deferred();
            bytes += pending.iter().map(|p| p.0).sum::<usize>();
            if let Err(e) = res { error = Some(e); it.live = false; }
            let last = if it.live { pending.pop() } else { None };
            // records the iterator passed over: savvy parses them too
            for (_, work) in pending { items.push(Item { rec: Rec::default(), emit: false, work: Some(work), ok: Ok(true) }); }
            if !it.live { break; }
            if !deferring { bytes += 12 * self.rec.off.len(); }
            if emitted >= cap || (bytes >= BUDGET && emitted >= floor) {
                // the iterator stands on this record: it is handed over by the next call
                if let Some((_, work)) = last { standing = Some(items.len()); items.push(Item { rec: Rec::default(), emit: false, work: Some(work), ok: Ok(true) }); }
                break;
            }
            items.push(Item { rec: hand_over(&mut self.rec), emit: true, work: last.map(|p| p.1), ok: Ok(true) });
            emitted += 1;
        }
        if deferring {
            rdr.defer(false);
            parse_items(&mut items, self.threads);
            if items.iter().all(|i| matches!(i.ok, Ok(true))) {
                it.unmark();
                if let Some(k) = standing {
                    let parsed = &mut items[k].rec;
                    self.rec.size = parsed.size;
                    self.rec.off = std::mem::take(&mut parsed.off);
                    self.rec.val = std::mem::take(&mut parsed.val);
                }
            } else {
                // from the first record again, as savvy reads: one record after the other
                rdr.rewind();
                it.rewind();
                items.truncate(1);
                let first = &items[0].rec;
                self.rec = Rec { chrom: first.chrom.clone(), pos: first.pos, id: first.id.clone(), ref_: first.ref_.clone(), alts: first.alts.clone(), ghost: first.ghost.clone(), r2: first.r2, size: 0, off: Vec::new(), val: Vec::new() };
                error = None;
                loop {
                    if let Err(e) = it.increment(rdr, &mut self.rec) { error = Some(e); it.live = false; }
                    if !it.live || items.len() >= emitted { break; }
                    items.push(ready(hand_over(&mut self.rec)));
                }
            }
        }
        self.it = Some(it);
        let mut jobs: Vec<Job> = Vec::with_capacity(items.len() + 1);
        for item in items {
            if !item.emit { continue; }
            let (sh, mut rec) = (self.sh.clone(), item.rec);
            jobs.push(Box::new(move || sh.one_marker(&mut rec)));
        }
        if let Some(e) = error { jobs.push(Box::new(move || Err(e))); }
        Ok(jobs)
    }
}

/// `checkGenoInput()` and `setGenoInput()` for `--vcfFile` and `--savFile`.
pub fn open(o: &Opts, model_ids: &[String]) -> Result<Box<dyn Source>, String> { Ok(Box::new(open_vcf(o, model_ids)?)) }

/// The set tests (`SAIGE.Region()`).
impl VcfSource {
    /// `set_iterator_inVcf("<set>\tID\tID...")` and `check_Vcf_end()`: whether the iterator is at its end.
    pub(crate) fn region_list(&mut self, ids: &[String]) -> Result<bool, String> {
        let it = Iter::list(self.rdr.as_mut(), &mut self.rec, ids)?;
        let end = !it.live;
        self.it = Some(it);
        Ok(end)
    }

    /// `Unified_getOneMarker()`: the record the iterator stands on, and a step forward, here; the
    /// job makes the marker of the record, on any thread. `None` at the end.
    pub(crate) fn region_fetch(&mut self) -> Result<Option<super::source::Job>, String> {
        let Some(it) = self.it.as_mut() else { return Ok(None) };
        if !it.live { return Ok(None); }
        let mut rec = hand_over(&mut self.rec);
        it.increment(self.rdr.as_mut(), &mut self.rec)?;
        let sh = self.sh.clone();
        Ok(Some(Box::new(move || sh.one_marker(&mut rec))))
    }
}

pub(crate) fn open_vcf(o: &Opts, model_ids: &[String]) -> Result<VcfSource, String> {
    let exists = |p: &str| std::path::Path::new(p).exists();
    // checkGenoInput
    let (file, what, index_given, ext) = if !o.vcf.is_empty() { (&o.vcf, "vcf", &o.vcf_index, ".csi") } else { (&o.sav, "sav", &o.sav_index, ".s1r") };
    if !exists(file) { return Err(format!("ERROR! {what}File {file} does not exsit\n")); }
    let index = format!("{file}{ext}");
    if !index_given.is_empty() && *index_given != index { return Err(format!("ERROR! {what}FileIndex is specfied. Please note it must be {index}\n")); }
    if !exists(&index) { return Err(format!("ERROR! {what}FileIndex {index} does not exist\n")); }
    if o.vcf_field != "DS" && o.vcf_field != "GT" { return Err("vcfField has to be DS or GT\n".to_string()); }
    // setGenoInput
    if !o.ids_file.is_empty() && !o.ranges_file.is_empty() {
        return Err("We currently do not support both 'idstoIncludeFile' and 'rangestoIncludeFile' at the same time for vcf files\n".to_string());
    }
    let ids = if o.ids_file.is_empty() { None } else { Some(super::read_marker_ids(&o.ids_file)?) };
    if !o.ranges_file.is_empty() {
        // SAIGE looks the ranges up in a table of markers that it has for PLINK input only
        let text = std::fs::read_to_string(&o.ranges_file).map_err(|e| format!("cannot read {}: {e}", o.ranges_file))?;
        let cols = text.lines().find(|l| !l.trim().is_empty()).map(|l| l.split_whitespace().count()).unwrap_or(0);
        return Err(if cols != 3 { "rangestoIncludeFile should only include three columns.".to_string() } else { "object 'markerInfo' not found".to_string() });
    }
    // setVCFobjInCPP: savvy tells the formats apart by the first byte of the file
    let first = { use std::io::Read; let mut b = [0u8; 1]; std::fs::File::open(file).and_then(|mut f| f.read(&mut b).map(|k| (k, b[0]))).map_err(|e| format!("cannot read {file}: {e}"))? };
    let mut rdr: Box<dyn Reader> = match first {
        (1, 0x1f) => Box::new(VcfReader::open(file)?),
        (1, 0x28) => Box::new(sav::SavReader::open(file)?),
        _ => return Err(format!("{file}: neither a bgzip-compressed VCF nor a SAV file (a VCF must be compressed with bgzip and indexed, a .csi file)")),
    };
    // setVcfObj: the field, or HDS in its place when the header has no such FORMAT line
    let formats = rdr.format_ids();
    let field = if formats.iter().any(|f| *f == o.vcf_field) {
        o.vcf_field.clone()
    } else if formats.iter().any(|f| f == "HDS") {
        "HDS".to_string()
    } else {
        // SAIGE prints this and goes on with a field of no name: every dosage is then zero
        eprintln!("ERROR: vcfField ({}) not present in genotype file.", o.vcf_field);
        String::new()
    };
    rdr.set_field(&field);
    rdr.set_threads(o.threads);
    // setPosSampleInVcf
    let n0 = rdr.samples().len();
    let mut first_in_file: HashMap<&str, usize> = HashMap::with_capacity(n0);
    for (i, s) in rdr.samples().iter().enumerate() { first_in_file.entry(s.as_str()).or_insert(i); }
    if model_ids.iter().any(|s| !first_in_file.contains_key(s.as_str())) { return Err("At least one subject requested is not in VCF file.".to_string()); }
    let mut first_in_model: HashMap<&str, usize> = HashMap::with_capacity(model_ids.len());
    for (i, s) in model_ids.iter().enumerate() { first_in_model.entry(s.as_str()).or_insert(i); }
    let pos_in_model: Vec<i64> = rdr.samples().iter().map(|s| first_in_model.get(s.as_str()).map(|&i| i as i64).unwrap_or(-1)).collect();
    let sh = Arc::new(Shared { pos_in_model, n0, n: model_ids.len(), imputed: o.imputed });
    let mut src = VcfSource { rdr, it: None, rec: Rec::default(), sh, chrom: o.chrom.clone(), threads: o.threads };
    if let Some(ids) = ids { src.it = Some(Iter::list(src.rdr.as_mut(), &mut src.rec, &ids)?); }
    Ok(src)
}
