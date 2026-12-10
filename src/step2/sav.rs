// SPDX-License-Identifier: GPL-3.0-or-later
//! SAV input of step 2 (`--savFile` with its `.s1r` index), as SAIGE 1.5.3 reads it through
//! the library savvy 2.2.0: a stream of zstd frames, and the frames of a region found through
//! the S1R index (a tree of ranges for every chromosome; a leaf names a frame by its place in
//! the file and says how many records it holds). Two formats of records:
//!
//! * version 1 (`sav\x00\x01`, written by savvy 1.x, the format of SAIGE's example files):
//!   one sparse vector per record, of genotypes (GT) or of haplotype dosages in steps of
//!   1/128 (HDS);
//! * version 2 (`SAV\x02`, written by `sav import` of savvy 2): the records of BCF with
//!   typed vectors that may be sparse and may be sorted by the positional
//!   Burrows-Wheeler transform of the records before them, which is undone here.
use super::{info_scalar, int_to_f32, region_compare, Deferred, Header, HeaderLine, Reader, Rec, Region, T_INT32, T_INT8, T_REAL, T_STR};
use ruzstd::decoding::errors::{FrameDecoderError, ReadFrameHeaderError};
use ruzstd::decoding::{BlockDecodingStrategy, FrameDecoder};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};

/// The decompressed bytes of the frames from a place in the file on (shrinkwrap's `zstd::ibuf`).
struct Zst { rd: BufReader<File>, dec: FrameDecoder, in_frame: bool, buf: Vec<u8>, off: usize, dead: bool, count: u64 }

/// log2 of the width of a value of every type code (savvy's `bcf_type_shift`).
const SHIFT: [u32; 16] = [0, 0, 1, 2, 3, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
/// No vector of a record is larger than this many bytes (a larger size is a damaged record).
const MAX_BYTES: usize = 1 << 36;

impl Zst {
    fn open(path: &str) -> std::io::Result<Zst> {
        Ok(Zst { rd: BufReader::with_capacity(1 << 17, File::open(path)?), dec: FrameDecoder::new(), in_frame: false, buf: Vec::new(), off: 0, dead: false, count: 0 })
    }

    fn fill(&mut self) -> bool {
        loop {
            if self.dead { return false; }
            if !self.in_frame {
                match self.rd.fill_buf() { Ok([]) => return false, Ok(_) => {} Err(_) => { self.dead = true; return false; } }
                match self.dec.reset(&mut self.rd) {
                    Ok(()) => self.in_frame = true,
                    Err(FrameDecoderError::ReadFrameHeaderError(ReadFrameHeaderError::SkipFrame { length, .. })) => {
                        if std::io::copy(&mut (&mut self.rd).take(length as u64), &mut std::io::sink()).is_err() { self.dead = true; return false; }
                        continue;
                    }
                    Err(_) => { self.dead = true; return false; }
                }
            }
            let mut cut = false;
            if !self.dec.is_finished() && self.dec.decode_blocks(&mut self.rd, BlockDecodingStrategy::UptoBytes(1 << 18)).is_err() {
                // A block that cannot be read (the file ends in it) or decoded: zstd, which
                // savvy reads through in a stream, has given out the blocks before it. The
                // decoder holds them back until the frame ends, so it is given an end: a last
                // block without content (and the bytes of a checksum, should it want one).
                cut = true;
                let end: [u8; 7] = [1, 0, 0, 0, 0, 0, 0];
                let _ = self.dec.decode_blocks(&end[..], BlockDecodingStrategy::All);
            }
            let finished = self.dec.is_finished();
            let got = self.dec.collect();
            if finished { self.in_frame = false; }
            if cut { self.dead = true; }
            if let Some(v) = got { if !v.is_empty() { self.buf = v; self.off = 0; return true; } }
        }
    }

    #[inline]
    fn peek(&mut self) -> Option<u8> {
        if self.off >= self.buf.len() && !self.fill() { return None; }
        Some(self.buf[self.off])
    }

    #[inline]
    fn byte(&mut self) -> Option<u8> { let c = self.peek()?; self.off += 1; self.count += 1; Some(c) }

    fn bytes(&mut self, n: usize, out: &mut Vec<u8>) -> Option<()> {
        out.clear();
        if n > MAX_BYTES { return None; }
        while out.len() < n {
            self.peek()?;
            let k = (n - out.len()).min(self.buf.len() - self.off);
            out.extend_from_slice(&self.buf[self.off..self.off + k]);
            self.off += k;
            self.count += k as u64;
        }
        Some(())
    }

    fn text(&mut self, n: usize) -> Option<String> {
        let mut v = Vec::new();
        self.bytes(n, &mut v)?;
        Some(String::from_utf8_lossy(&v).into_owned())
    }

    fn u32(&mut self) -> Option<u32> {
        let mut b = [0u8; 4];
        for x in b.iter_mut() { *x = self.byte()?; }
        Some(u32::from_le_bytes(b))
    }

    /// A line of text without its line feed; `None` when the data ends before one.
    fn getline(&mut self, out: &mut Vec<u8>) -> Option<()> {
        out.clear();
        loop {
            let c = self.byte()?;
            if c == b'\n' { return Some(()); }
            out.push(c);
        }
    }

    /// `savvy::varint_decode` and the step over its last byte.
    fn varint(&mut self) -> Option<u64> {
        let (mut out, mut shift) = (0u64, 0u32);
        loop {
            let c = self.byte()?;
            if shift < 64 { out |= ((c & 0x7f) as u64) << shift; }
            if c & 0x80 == 0 { return Some(out); }
            shift += 7;
        }
    }

    /// `savvy::prefixed_varint<W>::decode`: the first `W` bits of the first byte, and the number in the rest.
    fn prefixed_varint(&mut self, width: u32) -> Option<(u8, u64)> {
        let c = self.byte()?;
        let cont: u8 = ((!(0xffu32 << (7 - width)) & 0xff) + 1) as u8;
        let prefix = (c & ((0xffu32 << (8 - width)) & 0xff) as u8) >> (8 - width);
        let mut out = (c & (cont - 1)) as u64;
        if c & cont != 0 {
            let mut shift = cont.trailing_zeros();
            loop {
                let c = self.byte()?;
                if shift < 64 { out |= ((c & 0x7f) as u64) << shift; }
                if c & 0x80 == 0 { break; }
                shift += 7;
            }
        }
        Some((prefix, out))
    }

    /// `typed_value::internal::deserialize_int`: a byte with the type, then the whole number.
    fn typed_int(&mut self) -> Option<i64> {
        let ty = self.byte()? & 0x0f;
        let width = 1usize << SHIFT[ty as usize];
        let mut b = [0u8; 8];
        for x in b.iter_mut().take(width) { *x = self.byte()?; }
        Some(le_int(&b, width))
    }

    /// `typed_value::internal::deserialize_vec` into a string.
    fn typed_string(&mut self) -> Option<String> {
        let tb = self.byte()?;
        let ty = tb & 0x0f;
        let mut sz = (tb >> 4) as i64;
        if sz == 15 { sz = self.typed_int()? as i32 as i64; }
        if sz < 0 { return None; }
        if sz == 0 { return Some(String::new()); }
        let mut v = Vec::new();
        match ty {
            7 => self.bytes(sz as usize, &mut v)?,
            1..=4 => {
                // whole numbers, each cut to a character
                let width = 1usize << SHIFT[ty as usize];
                let mut raw = Vec::new();
                self.bytes((sz as usize).checked_mul(width)?, &mut raw)?;
                v.extend(raw.chunks_exact(width).map(|c| c[0]));
            }
            _ => return None,
        }
        Some(String::from_utf8_lossy(&v).into_owned())
    }

    /// `typed_value::internal::deserialize_vec` into whole numbers (the FILTER column).
    fn typed_ints(&mut self) -> Option<Vec<i64>> {
        let tb = self.byte()?;
        let ty = tb & 0x0f;
        let mut sz = (tb >> 4) as i64;
        if sz == 15 { sz = self.typed_int()? as i32 as i64; }
        if sz < 0 { return None; }
        if sz == 0 { return Some(Vec::new()); }
        if !(1..=4).contains(&ty) { return None; }
        let width = 1usize << SHIFT[ty as usize];
        let mut raw = Vec::new();
        self.bytes((sz as usize).checked_mul(width)?, &mut raw)?;
        Some(raw.chunks_exact(width).map(|c| le_int(c, width)).collect())
    }

    /// `typed_value::internal::deserialize`: a vector of a record of version 2.
    fn typed(&mut self) -> Option<Typed> {
        let tb = self.byte()?;
        let ty = tb & 7;
        let mut t = Typed { pbwt: tb & 8 != 0, ..Typed::default() };
        let mut size = (tb >> 4) as i64;
        if size == 15 { size = self.typed_int()?; }
        if size < 0 { return None; }
        t.size = size as usize;
        if t.size > 0 && ty == 0 {
            let sp = self.byte()?;
            t.off_type = sp >> 4;
            t.val_type = sp & 0x0f;
            let n = self.typed_int()?;
            if n < 0 { return None; }
            t.sparse_size = n as usize;
            self.bytes(t.sparse_size.checked_mul(1usize << SHIFT[t.off_type as usize])?, &mut t.off)?;
            self.bytes(t.sparse_size.checked_mul(1usize << SHIFT[t.val_type as usize])?, &mut t.val)?;
        } else {
            t.val_type = ty;
            self.bytes(t.size.checked_mul(1usize << SHIFT[ty as usize])?, &mut t.val)?;
        }
        Some(t)
    }

    /// To the start of a frame (a place in the compressed file).
    fn seek(&mut self, pos: u64) {
        self.dead = self.rd.seek(SeekFrom::Start(pos)).is_err();
        self.in_frame = false;
        self.buf.clear();
        self.off = 0;
    }
}

/// A little-endian whole number of 1, 2, 4 or 8 bytes with its sign.
fn le_int(b: &[u8], width: usize) -> i64 {
    match width {
        1 => b[0] as i8 as i64,
        2 => i16::from_le_bytes([b[0], b[1]]) as i64,
        4 => i32::from_le_bytes([b[0], b[1], b[2], b[3]]) as i64,
        _ => i64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]),
    }
}

/// `savvy::typed_value` as a record of version 2 stores it: the values (of all elements, or
/// of the ones that are not zero together with the gaps between them).
#[derive(Default)]
struct Typed { val_type: u8, off_type: u8, size: usize, sparse_size: usize, off: Vec<u8>, val: Vec<u8>, pbwt: bool }

impl Typed {
    fn value(&self, k: usize) -> f32 {
        let w = 1usize << SHIFT[self.val_type as usize];
        let b = &self.val[k * w..(k + 1) * w];
        if self.val_type == T_REAL { f32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { int_to_f32(le_int(b, w), self.val_type) }
    }

    /// `get(float&)`: the first value, `None` where savvy returns false.
    fn scalar(&self) -> Option<f32> {
        if self.size == 0 || self.val.is_empty() || !(1..=5).contains(&self.val_type) { return None; }
        Some(self.value(0))
    }

    /// `get(compressed_vector<float>&)` into the record: the entries that are not zero.
    fn entries(&self, r: &mut Rec) {
        r.size = 0;
        r.off.clear();
        r.val.clear();
        if !(1..=5).contains(&self.val_type) { return; }
        if self.off_type != 0 {
            if !(1..=4).contains(&self.off_type) { return; }
            r.size = self.size;
            let w = 1usize << SHIFT[self.off_type as usize];
            let mut last = 0usize;
            for k in 0..self.sparse_size {
                let b = &self.off[k * w..(k + 1) * w];
                let mut full = [0u8; 8];
                full[..w].copy_from_slice(b);
                let o = u64::from_le_bytes(full) as usize;
                r.off.push(last.wrapping_add(o));
                last = last.wrapping_add(o).wrapping_add(1);
                r.val.push(self.value(k));
            }
        } else {
            r.size = self.size;
            let w = 1usize << SHIFT[self.val_type as usize];
            for k in 0..self.size {
                // bytes of zero are the value zero of every type
                if self.val[k * w..(k + 1) * w].iter().all(|&b| b == 0) { continue; }
                let v = self.value(k);
                if v != 0.0 { r.off.push(k); r.val.push(v); }
            }
        }
    }
}

/// The S1R index: for every chromosome the leaves of its tree, in the order of the file.
struct S1r { good: bool, trees: Vec<(String, Vec<(u32, u32, u64)>)> }

impl S1r {
    fn open(path: &str) -> S1r {
        S1r::parse(path).unwrap_or(S1r { good: false, trees: Vec::new() })
    }

    /// `s1r::reader::init()`: the footer, the list of trees before it, the blocks of the trees before that.
    fn parse(path: &str) -> Option<S1r> {
        let mut f = File::open(path).ok()?;
        let total = f.metadata().ok()?.len();
        if total < 26 { return None; }
        let at = |f: &mut File, pos: u64, n: usize| -> Option<Vec<u8>> {
            let mut v = vec![0u8; n];
            f.seek(SeekFrom::Start(pos)).ok()?;
            f.read_exact(&mut v).ok()?;
            Some(v)
        };
        let footer = at(&mut f, total - 26, 26)?;
        if &footer[19..22] != b"s1r" { return None; }
        let block_size = 1024 * (footer[0] as u64 + 1);
        let details_size = u16::from_be_bytes([footer[1], footer[2]]) as u64;
        if total < 26 + details_size { return None; }
        let details = at(&mut f, total - 26 - details_size, details_size as usize)?;
        let mut names: Vec<(String, u64)> = Vec::new();
        let mut p = 0;
        while p < details.len() {
            let end = details[p..].iter().position(|&c| c == 0).map(|k| p + k)?;
            if end + 9 > details.len() { return None; }
            let mut cnt = [0u8; 8];
            cnt.copy_from_slice(&details[end + 1..end + 9]);
            names.push((String::from_utf8_lossy(&details[p..end]).into_owned(), u64::from_be_bytes(cnt)));
            p = end + 9;
        }
        let (per_leaf, per_internal) = (block_size / 16, block_size / 8);
        let mut block_count = 0u64;
        let mut offsets = Vec::new();
        for (_, entry_count) in &names {
            offsets.push(block_count);
            let mut nodes = entry_count.div_ceil(per_leaf);
            while nodes > 1 { block_count = block_count.checked_add(nodes)?; nodes = nodes.div_ceil(per_internal); }
            block_count += 1;
        }
        let size = block_count.checked_mul(block_size)?.checked_add(26 + details_size)?;
        let start = total.checked_sub(size)?;
        let mut trees = Vec::new();
        for ((name, entry_count), block_offset) in names.into_iter().zip(offsets) {
            // the leaves are the first blocks of a tree, each one full but the last
            let n = usize::try_from(entry_count.checked_mul(16)?).ok()?;
            if n as u64 > total { return None; }
            let bytes = at(&mut f, start + block_offset * block_size, n)?;
            let leaves = bytes.chunks_exact(16).map(|e| {
                (u32::from_be_bytes([e[0], e[1], e[2], e[3]]), u32::from_be_bytes([e[4], e[5], e[6], e[7]]), u64::from_be_bytes([e[8], e[9], e[10], e[11], e[12], e[13], e[14], e[15]]))
            }).collect();
            trees.push((name, leaves));
        }
        Some(S1r { good: true, trees })
    }

    /// `s1r::reader::create_query(region)`: the values of the leaves whose range touches the region.
    fn query(&self, reg: &Region) -> Vec<u64> {
        let mut out = Vec::new();
        for (name, leaves) in &self.trees {
            if *name == reg.chrom || reg.chrom.is_empty() {
                for &(start, length, value) in leaves {
                    if start as u64 <= reg.to && start.wrapping_add(length) as u64 >= reg.from { out.push(value); }
                }
            }
        }
        out
    }
}

struct Query { reg: Region, frames: Vec<u64>, next: usize, in_block: u32, total_in_block: u32 }

pub(crate) struct SavReader {
    z: Zst,
    version: u8,
    eof: bool,
    fail: bool,
    bad: bool,
    header: Header,
    ids: Vec<String>,
    index: S1r,
    query: Option<Query>,
    field: String,
    scratch: Vec<u8>,
    /// for every FORMAT field and size of vector, the order of the values of the next record that is sorted
    pbwt: HashMap<String, HashMap<usize, Vec<usize>>>,
    /// `Reader::defer`: the vector of a record is made into its entries by another thread.
    /// Nothing of a record's validity is left open by that, so there is nothing to rewind.
    deferring: bool,
    deferred: Vec<(usize, Deferred)>,
}

impl SavReader {
    /// `savvy::reader::reader(path)` for a file that starts with the bytes of zstd.
    pub fn open(path: &str) -> Result<SavReader, String> {
        let z = Zst::open(path).map_err(|e| format!("cannot read {path}: {e}"))?;
        let mut r = SavReader { z, version: 0, eof: false, fail: false, bad: false, header: Header::new(), ids: Vec::new(), index: S1r { good: false, trees: Vec::new() }, query: None,
                                field: String::new(), scratch: Vec::new(), pbwt: HashMap::new(), deferring: false, deferred: Vec::new() };
        let mut magic = Vec::new();
        if r.z.bytes(5, &mut magic).is_none() { return Err(format!("{path}: not a SAV file (no zstd frame can be read)")); }
        let read = if &magic[..4] == b"SAV\x02" {
            r.version = 2;
            r.read_header_v2()
        } else if &magic[..3] == b"sav" {
            r.version = 1;
            r.z.bytes(2, &mut magic).and_then(|_| r.read_header_v1())
        } else if magic[0] == b'B' {
            return Err(format!("{path} is a BCF file: BCF input is not ported"));
        } else {
            return Err(format!("{path}: not a SAV file (savvy: Unsupported file format)"));
        };
        if read.is_none() { return Err(format!("{path}: the header of the SAV file cannot be read")); }
        let s1r = format!("{path}.s1r");
        r.index = S1r::open(if std::path::Path::new(&s1r).exists() { &s1r } else { path });
        Ok(r)
    }

    /// `reader::read_header_sav1()`
    fn read_header_v1(&mut self) -> Option<()> {
        let mut uuid = Vec::new();
        self.z.bytes(16, &mut uuid)?;
        let parse_ploidy = uuid[0] != 0;
        let n_headers = self.z.varint()?;
        for _ in 0..n_headers {
            let key_size = self.z.varint()? as usize;
            if key_size > 0 {
                let key = self.z.text(key_size)?;
                let val_size = self.z.varint()? as usize;
                let val = self.z.text(val_size)?;
                self.header.pair(&key, &val);
            }
        }
        let last = self.header.format.last()?;
        if parse_ploidy && c_atoi(&last.number) == 0 { return None; }
        let n_samples = self.z.varint()?;
        for _ in 0..n_samples {
            let n = self.z.varint()? as usize;
            let id = self.z.text(n)?;
            self.ids.push(id);
        }
        Some(())
    }

    /// `reader::read_header()` for version 2: the size of the header, then the header of a VCF.
    fn read_header_v2(&mut self) -> Option<()> {
        let block_size = self.z.u32()? as i64;
        let mut bytes_read = 0i64;
        let mut line = Vec::new();
        loop {
            self.z.getline(&mut line)?;
            bytes_read += line.len() as i64 + 1;
            match self.header.line(&line, &mut self.ids) {
                HeaderLine::Meta => {}
                HeaderLine::Corrupt => return None,
                HeaderLine::Columns => {
                    if block_size - bytes_read < 0 { return None; }
                    return self.z.bytes((block_size - bytes_read) as usize, &mut line);
                }
            }
        }
    }

    fn good(&self) -> bool { !(self.eof || self.fail || self.bad) }

    /// `site_info::deserialize_sav1` and `variant::deserialize_sav1`; `None` where the data ends early.
    fn read_v1(&mut self, r: &mut Rec, buf: &mut Vec<u8>) -> Option<bool> {
        let n = self.z.varint()? as usize;
        r.chrom = self.z.text(n)?;
        r.pos = self.z.varint()? as u32;
        let n = self.z.varint()? as usize;
        r.ref_ = self.z.text(n)?;
        let n = self.z.varint()? as usize;
        if n > 0 { r.alts = vec![self.z.text(n)?]; }
        r.id.clear();
        r.r2 = None;
        for i in 0..self.header.info.len() {
            let n = self.z.varint()? as usize;
            if n == 0 { continue; }
            self.z.bytes(n, buf)?;
            let h = &self.header.info[i];
            match h.id.as_str() {
                "ID" => r.id = String::from_utf8_lossy(buf).into_owned(),
                "QUAL" | "FILTER" => {}
                "R2" => {
                    r.r2 = if h.ty == "Flag" {
                        if c_atoi(&String::from_utf8_lossy(buf)) == 1 { Some(1.0) } else { None }
                    } else {
                        info_scalar(match h.ty.as_str() { "Integer" => T_INT32, "Float" => T_REAL, _ => T_STR }, buf)
                    };
                }
                _ => {}
            }
        }
        // the genotypes: the kind of the first FORMAT line of the header
        let (fmt_id, number) = { let f = &self.header.format[0]; (f.id.clone(), c_atoi(&f.number)) };
        let mut ploidy = number.max(0) as u64;
        if ploidy == 0 { ploidy = self.z.varint()?; }
        let sz = self.z.varint()? as usize;
        let kind = match fmt_id.as_str() { "GT" => T_INT8, "HDS" => T_REAL, _ => return Some(false) };
        let wanted = fmt_id == self.field;
        r.size = 0;
        r.off.clear();
        r.val.clear();
        if wanted { r.size = self.ids.len().wrapping_mul(ploidy as usize); }
        let mut at = 0usize;
        for i in 0..sz {
            let (allele, offset) = self.z.prefixed_varint(if kind == T_INT8 { 1 } else { 7 })?;
            // the offsets count the entries skipped since the one before
            at = at.wrapping_add(offset as usize).wrapping_add(if i > 0 { 1 } else { 0 });
            if wanted {
                r.off.push(at);
                r.val.push(if kind == T_INT8 { if allele != 0 { 1.0 } else { super::f_missing() } } else { (allele as f32 + 1.0f32) / 128.0f32 });
            }
        }
        Some(true)
    }

    /// The record of version 2 (`reader::read_record`): `site_info::deserialize_shared`,
    /// `variant::deserialize_indiv` and `variant::pbwt_unsort_typed_values`. `None` where the
    /// data ends early, `Some(false)` for a record savvy calls invalid.
    fn read_v2(&mut self, r: &mut Rec) -> Result<Option<bool>, String> {
        macro_rules! get { ($e:expr) => { match $e { Some(v) => v, None => return Ok(None) } }; }
        let shared_sz = get!(self.z.u32()) as u64;
        let indiv_sz = get!(self.z.u32()) as u64;
        let start = self.z.count;
        let chrom_id = get!(self.z.u32());
        let pos0 = get!(self.z.u32());
        let _rlen = get!(self.z.u32());
        let _qual = get!(self.z.u32());
        let counts = get!(self.z.u32());
        let (n_info, n_allele) = ((counts & 0xffff) as usize, (counts >> 16) as usize);
        let fmt_sample = get!(self.z.u32());
        let (n_fmt, n_sample) = ((fmt_sample >> 24) as usize, fmt_sample & 0x00ff_ffff);
        match self.header.contig_entries.get(chrom_id as usize) { Some(e) => r.chrom = e.id.clone(), None => return Ok(Some(false)) }
        r.pos = pos0.wrapping_add(1);
        r.id = get!(self.z.typed_string());
        if n_allele > 0 {
            r.ref_ = get!(self.z.typed_string());
            r.alts.clear();
            for _ in 1..n_allele { r.alts.push(get!(self.z.typed_string())); }
        }
        for f in get!(self.z.typed_ints()) {
            if (f as i32 as u32 as usize) >= self.header.id_entries.len() { return Ok(Some(false)); }
        }
        r.r2 = None;
        let mut seen_r2 = false;
        for _ in 0..n_info {
            let key = get!(self.z.typed_int()) as i32 as u32 as usize;
            if key >= self.header.id_entries.len() { return Ok(Some(false)); }
            let t = get!(self.z.typed());
            if !seen_r2 && self.header.id_entries[key].id == "R2" { seen_r2 = true; r.r2 = t.scalar(); }
        }
        if self.z.count - start != shared_sz { return Ok(Some(false)); }
        // a record may say that the order of the sorted vectors starts anew with it
        if n_sample & 0x0080_0000 != 0 {
            for sizes in self.pbwt.values_mut() { for map in sizes.values_mut() { for (i, m) in map.iter_mut().enumerate() { *m = i; } } }
        }
        let start = self.z.count;
        let mut wanted: Option<Typed> = None;
        for _ in 0..n_fmt {
            let key = get!(self.z.typed_int()) as i32 as u32 as usize;
            if key >= self.header.id_entries.len() { return Ok(Some(false)); }
            let name = self.header.id_entries[key].id.clone();
            let mut t = get!(self.z.typed());
            if t.pbwt { self.unsort(&name, &mut t)?; }
            if wanted.is_none() && name == self.field { wanted = Some(t); }
        }
        if self.z.count - start != indiv_sz { return Ok(Some(false)); }
        match wanted {
            Some(t) if self.deferring => {
                r.size = 0; r.off.clear(); r.val.clear();
                self.deferred.push((t.val.len() + t.off.len(), Box::new(move |out: &mut Rec, _: &mut Vec<f32>| { t.entries(out); Ok(true) })));
            }
            Some(t) => t.entries(r),
            None => {
                r.size = 0; r.off.clear(); r.val.clear();
                if self.deferring { self.deferred.push((0, Box::new(|out: &mut Rec, _: &mut Vec<f32>| { out.size = 0; out.off.clear(); out.val.clear(); Ok(true) }))); }
            }
        }
        Ok(Some(true))
    }

    /// `typed_value::internal::pbwt_unsort`: the values of a sorted vector back in the order
    /// of the samples, and the order of the next one (a stable sort of this one by its values
    /// as unsigned numbers).
    fn unsort(&mut self, name: &str, t: &mut Typed) -> Result<(), String> {
        t.pbwt = false;
        if t.off_type != 0 { return Err("SAV: a sparse vector that is sorted (PBWT); savvy stops here (PBWT sort not supported with sparse vectors)".to_string()); }
        if t.val_type == 0 { return Ok(()); }
        if t.val_type != 1 && t.val_type != 2 { return Err("SAV: a sorted vector (PBWT) of values wider than 16 bits; savvy stops here".to_string()); }
        let w = t.val_type as usize;
        let sz = t.size;
        let map = self.pbwt.entry(name.to_string()).or_default().entry(sz).or_default();
        if map.is_empty() { map.extend(0..sz); }
        let key = |k: usize| -> usize { if w == 1 { t.val[k] as usize } else { u16::from_le_bytes([t.val[2 * k], t.val[2 * k + 1]]) as usize } };
        let mut counts = vec![0usize; if w == 1 { 257 } else { 65537 }];
        for k in 0..sz { counts[key(k) + 1] += 1; }
        for i in 1..counts.len() { counts[i] += counts[i - 1]; }
        let mut dest = vec![0u8; sz * w];
        let mut next = vec![0usize; sz];
        for k in 0..sz {
            let unsorted = map[k];
            dest[unsorted * w..(unsorted + 1) * w].copy_from_slice(&t.val[k * w..(k + 1) * w]);
            let d = key(k);
            next[counts[d]] = unsorted;
            counts[d] += 1;
        }
        *map = next;
        t.val = dest;
        Ok(())
    }

    /// `reader::read_record`: whether the stream is good afterwards.
    fn read_record(&mut self, r: &mut Rec) -> Result<bool, String> {
        if self.good() {
            if self.version == 1 {
                if self.z.peek().is_none() {
                    self.eof = true;
                } else {
                    let mut buf = std::mem::take(&mut self.scratch);
                    let res = self.read_v1(r, &mut buf);
                    self.scratch = buf;
                    if res != Some(true) {
                        self.bad = true;
                    } else if self.deferring {
                        // nothing is left to parse: the entries go the way of the others
                        let (size, off, val) = (r.size, std::mem::take(&mut r.off), std::mem::take(&mut r.val));
                        self.deferred.push((12 * off.len(), Box::new(move |out: &mut Rec, _: &mut Vec<f32>| { out.size = size; out.off = off; out.val = val; Ok(true) })));
                    }
                }
            } else if self.read_v2(r)? != Some(true) {
                self.bad = true;
            }
        }
        Ok(self.good())
    }
}

/// `atoi` of C: the whole number a text starts with, 0 when it starts with none.
fn c_atoi(s: &str) -> i64 { super::strtol(s.as_bytes(), 0).0 }

impl Reader for SavReader {
    fn samples(&self) -> &[String] { &self.ids }
    fn format_ids(&self) -> Vec<String> { self.header.format.iter().map(|h| h.id.clone()).collect() }
    fn set_field(&mut self, name: &str) { self.field = name.to_string(); }
    fn defer(&mut self, on: bool) -> bool { self.deferring = on; true }
    fn take_deferred(&mut self) -> Vec<(usize, Deferred)> { std::mem::take(&mut self.deferred) }

    fn reset_bounds(&mut self, reg: &Region) {
        self.eof = false;
        self.fail = false;
        self.bad = false;
        self.query = None;
        if self.index.good {
            self.query = Some(Query { reg: reg.clone(), frames: self.index.query(reg), next: 0, in_block: 0, total_in_block: 0 });
        } else {
            self.fail = true;
        }
    }

    fn read(&mut self, r: &mut Rec) -> Result<bool, String> {
        if !self.good() { return Ok(false); }
        if self.query.is_none() {
            if !self.read_record(r)? && self.good() { self.bad = true; }
            return Ok(self.good());
        }
        // reader::read_indexed_record
        while self.good() {
            let q = self.query.as_mut().unwrap();
            if q.in_block >= q.total_in_block {
                if q.next >= q.frames.len() { self.eof = true; break; }
                let value = q.frames[q.next];
                q.total_in_block = (value & 0xffff) as u32 + 1;
                q.in_block = 0;
                q.next += 1;
                self.z.seek((value >> 16) & 0x0000_ffff_ffff_ffff);
            }
            if !self.read_record(r)? { self.bad = true; }
            if self.good() {
                let q = self.query.as_mut().unwrap();
                q.in_block += 1;
                if region_compare(r, &q.reg) { break; }
            }
        }
        Ok(self.good())
    }
}
