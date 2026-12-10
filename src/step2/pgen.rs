// SPDX-License-Identifier: GPL-3.0-or-later
//! PGEN input of step 2 (`--pgenPrefix`, the fileset of PLINK 2), as SAIGE 1.5.3 reads it:
//! `checkGenoInput()` and `setGenoInput()` of `R/Geno.R` for the variant table and the order
//! of the markers, `PgenClass` of `src/PGEN.cpp` for the samples and the values of a marker,
//! and what `PgrGet1D()` + `Dosage16ToDoubles()` of pgenlib (plink-ng 2.0.0-a.6.16) do for
//! one variant, allele 1 and all samples of the file.
//!
//! A genotype is decoded into one byte per sample of the file (0, 1, 2 copies of the
//! alternative allele, 3 missing), a dosage into the double `value * 2^-14`.
use super::source::Source;
use super::{marker_order, BimLine, Opts, Variant};
use std::collections::HashMap;
use std::io::{BufReader, Read, Seek, SeekFrom};

// pgenlib's error codes, as SAIGE prints them ("PgrGet1D() error 6")
const READ_FAIL: u32 = 4;
const MALFORMED: u32 = 6;
const NOT_YET_SUPPORTED: u32 = 63;

const VBLOCK: usize = 65536;
/// the record type pgenlib gives the records of a PLINK 1 .bed file
const VRTYPE_PLINK1: u32 = 256;
const MAX_VARIANT_CT: u32 = 0x7fff_fffd;
const MAX_SAMPLE_CT: u32 = 0x7fff_fffe;
const MAX_BYTES_PER_VARIANT: u64 = 0xfffd_ffc0;
/// entries of an exception list between two full sample numbers
const GROUP: usize = 64;

/// The four genotypes of a byte of a 2-bit track.
static NYPS: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 4 {
            t[b][k] = ((b >> (2 * k)) & 3) as u8;
            k += 1;
        }
        b += 1;
    }
    t
};

/// A line of the variant file as `PgenClass::readPvarFile` keeps it.
struct Row { chr: String, id: String, pos: i64, a_ref: String, a_alt: String }

/// What the reader met, for `SAIGE_FAST_PGEN_STATS=1`.
#[derive(Default)]
struct Stats {
    main: [u64; 8],
    plink1: u64,
    ld_base_loads: u64,
    multiallelic_patched: u64,
    multiallelic_main_only: u64,
    aux1a: [u64; 3],
    aux1b: [u64; 3],
    phase_skipped: u64,
    phase_ignored: u64,
    dosage_list: u64,
    dosage_all: u64,
    dosage_bits: u64,
    dosage_phase: u64,
}

/// The genotype file: `PgfiInitPhase1`, `PgfiInitPhase2` and the state of a `PgenReader`.
struct Pgen {
    r: BufReader<std::fs::File>,
    fsize: u64,
    /// where the file is read next
    at: u64,
    /// samples and variants of the file
    n: usize,
    m: u32,
    /// one type per variant and a zero behind the last; empty in the fixed-width modes
    vrtypes: Vec<u8>,
    /// where the record of a variant starts, and the end of the last; empty in the fixed-width modes
    fpos: Vec<u64>,
    const_vrtype: u32,
    const_width: u64,
    const_offset: u64,
    /// alleles per variant, when the header holds them (SAIGE loads them only then)
    allele_ct: Vec<u8>,
    /// the record read last
    buf: Vec<u8>,
    /// pgenlib's `fp_vidx`, `ldbase_vidx`, `ldbase_stypes != 0` and the cached genotypes of that variant
    fp_vidx: u32,
    ldbase_vidx: u32,
    ld_valid: bool,
    ldbase: Vec<u8>,
    /// the genotypes of the variant read last, one byte per sample of the file
    codes: Vec<u8>,
    /// the values of a variant with dosages, per sample of the file
    fbuf: Vec<f64>,
    ids: Vec<u32>,
    idx01: Vec<u32>,
    idx10: Vec<u32>,
    stats: Stats,
}

/// `GetVint31`: 2^31 when the record ends first.
#[inline]
fn vint(rec: &[u8], p: &mut usize) -> u64 {
    if *p < rec.len() {
        let mut v = rec[*p] as u32;
        *p += 1;
        if v <= 127 { return v as u64; }
        v &= 127;
        let mut shift = 7u32;
        while *p < rec.len() {
            let b = rec[*p] as u32;
            *p += 1;
            v |= (b & 127).wrapping_shl(shift);
            if b <= 127 { return v as u64; }
            shift += 7;
        }
    }
    0x8000_0000
}

/// `PtrAddCk`
#[inline]
fn advance(rec: &[u8], p: &mut usize, by: usize) -> Result<(), u32> {
    if rec.len() - *p < by { return Err(MALFORMED); }
    *p += by;
    Ok(())
}

/// `BytesToRepresentNzU32`
fn id_bytes(n: usize) -> usize { 1 + (31 - (n as u32).leading_zeros() as usize) / 8 }

/// `ParseDifflistHeader`: the length of the list, where the first sample numbers of its groups
/// are and where its genotypes are (`geno`); `p` is left at the first difference.
fn list_header(rec: &[u8], p: &mut usize, n: usize, geno: bool) -> Result<(usize, usize, usize), u32> {
    let len = vint(rec, p) as usize;
    let group_info = *p;
    if len == 0 { return Ok((0, group_info, 0)); }
    if len > n / 8 { return Err(MALFORMED); }
    let group_ct = len.div_ceil(GROUP);
    advance(rec, p, group_ct * (id_bytes(n) + 1) - 1)?;
    let raregeno = *p;
    if geno { advance(rec, p, len.div_ceil(4))?; }
    Ok((len, group_info, raregeno))
}

/// The sample numbers of a list: the first of every group in full, the others as differences.
#[inline]
fn list_ids(rec: &[u8], p: &mut usize, n: usize, len: usize, group_info: usize, mut f: impl FnMut(usize, usize)) -> Result<(), u32> {
    let sib = id_bytes(n);
    let mut id: u64 = 0;
    for i in 0..len {
        if i % GROUP == 0 {
            let at = group_info + (i / GROUP) * sib;
            id = 0;
            for k in 0..sib { id |= (rec[at + k] as u64) << (8 * k); }
        } else {
            id += vint(rec, p);
        }
        if id >= n as u64 { return Err(MALFORMED); }
        f(i, id as usize);
    }
    Ok(())
}

/// `ParseAndApplyDifflist`: the samples whose genotype differs, and their genotypes.
fn apply_difflist(rec: &[u8], p: &mut usize, codes: &mut [u8]) -> Result<(), u32> {
    let n = codes.len();
    let (len, group_info, raregeno) = list_header(rec, p, n, true)?;
    list_ids(rec, p, n, len, group_info, |i, id| { codes[id] = (rec[raregeno + i / 4] >> (2 * (i % 4))) & 3; })
}

/// `ParseAndSaveDeltalist`: a list of samples without genotypes.
fn deltalist(rec: &[u8], p: &mut usize, n: usize, ids: &mut Vec<u32>) -> Result<(), u32> {
    ids.clear();
    let (len, group_info, _) = list_header(rec, p, n, false)?;
    list_ids(rec, p, n, len, group_info, |_, id| ids.push(id as u32))
}

/// `Parse1or2bitGenoarrUnsafe`: the plain 2-bit track, or one bit per sample between two
/// genotypes followed by a list of exceptions.
fn parse_1or2bit(vrtype: u32, rec: &[u8], p: &mut usize, codes: &mut [u8]) -> Result<(), u32> {
    let n = codes.len();
    if vrtype & 3 != 0 {
        let start = *p;
        advance(rec, p, (n + 15) / 8)?;
        let common2 = rec[start];
        let lo = common2 / 4;
        let hi = lo.wrapping_add(common2 & 3);
        let bits = &rec[start + 1..];
        for (k, chunk) in codes.chunks_mut(8).enumerate() {
            let b = bits[k];
            for (j, c) in chunk.iter_mut().enumerate() { *c = (if (b >> j) & 1 != 0 { hi } else { lo }) & 3; }
        }
        return apply_difflist(rec, p, codes);
    }
    let start = *p;
    advance(rec, p, n.div_ceil(4))?;
    let bytes = &rec[start..];
    for (k, chunk) in codes.chunks_mut(4).enumerate() {
        let t = &NYPS[bytes[k] as usize];
        chunk.copy_from_slice(&t[..chunk.len()]);
    }
    Ok(())
}

/// `ParseNonLdGenovecSubsetUnsafe` without a subset of the samples.
fn parse_nonld(vrtype: u32, rec: &[u8], p: &mut usize, codes: &mut [u8]) -> Result<(), u32> {
    if vrtype & 4 == 0 { return parse_1or2bit(vrtype, rec, p, codes); }
    let low2 = (vrtype & 3) as u8;
    if low2 == 1 {
        codes.fill(0);
        return Ok(());
    }
    codes.fill(low2);
    apply_difflist(rec, p, codes)
}

fn popcount(bytes: &[u8]) -> usize { bytes.iter().map(|b| b.count_ones() as usize).sum() }

impl Pgen {
    /// `PgenClass::loadPgen`: the header, with pgenlib's and SAIGE's refusals.
    fn open(path: &str, n0: usize) -> Result<Pgen, String> {
        let file = std::fs::File::open(path).map_err(|e| format!("Failed to open {path} : {e}.\n"))?;
        let fsize = file.metadata().map_err(|e| format!("{path} read failure: {e}.\n"))?.len();
        if fsize < 4 { return Err(format!("{path} is too small to be a valid .pgen file.\n")); }
        let mut r = BufReader::with_capacity(1 << 20, file);
        let mut magic = [0u8; 3];
        r.read_exact(&mut magic).map_err(|e| format!("{path} read failure: {e}.\n"))?;
        let n0 = u32::try_from(n0).unwrap_or(u32::MAX - 1);
        if n0.wrapping_sub(1) > MAX_SAMPLE_CT - 1 { return Err("Invalid raw_sample_ct function parameter.\n".to_string()); }
        if magic[0] != 0x6c || magic[1] != 0x1b { return Err(format!("{path} is not a .pgen file (first two bytes don't match the magic number).\n")); }
        let mode = magic[2] as u32;
        let mut g = Pgen {
            r, fsize, at: 3, n: n0 as usize, m: 0, vrtypes: Vec::new(), fpos: Vec::new(), const_vrtype: 0, const_width: 0, const_offset: 0,
            allele_ct: Vec::new(), buf: Vec::new(), fp_vidx: 0, ldbase_vidx: u32::MAX, ld_valid: false, ldbase: Vec::new(), codes: Vec::new(),
            fbuf: Vec::new(), ids: Vec::new(), idx01: Vec::new(), idx10: Vec::new(), stats: Stats::default(),
        };
        if mode < 2 {
            if mode == 0 {
                return Err("pgenlib does not directly support sample-major PLINK 1 .bed files.\n(However, PLINK 2 automatically transposes and compresses them for you.)\n".to_string());
            }
            let width = (n0 as u64).div_ceil(4);
            let quotient = (fsize - 3) / width;
            if quotient > MAX_SAMPLE_CT as u64 || quotient * width + 3 != fsize {
                return Err(format!("Unexpected PLINK 1 .bed file size (since raw_sample_ct was {n0}, [file size - 3] should be divisible by {width} and the quotient should be smaller than 2^31 - 1).\n"));
            }
            g.m = quotient as u32;
            g.const_offset = 3;
            g.const_vrtype = VRTYPE_PLINK1;
            g.const_width = width;
            g.finish();
            return Ok(g);
        }
        // the header: in the file itself, or in an index file beside it
        let is_pgi = (mode & 0xfe) == 0x20;
        let mut pgi: Option<BufReader<std::fs::File>> = None;
        let header_name = if is_pgi { format!("{path}.pgi") } else { path.to_string() };
        if !is_pgi {
            if (mode & 0xfe) == 0x30 { return Err(format!("{path} is a .pgen.pgi index file, rather than a .pgen file.\n")); }
            if fsize < 12 { return Err(format!("{path} is too small to be a valid .pgen file.\n")); }
        } else {
            let f = std::fs::File::open(&header_name).map_err(|e| format!("Failed to open {header_name} : {e}.\n"))?;
            let mut hr = BufReader::with_capacity(1 << 20, f);
            let mut m3 = [0u8; 3];
            hr.read_exact(&mut m3).map_err(|e| format!("{header_name} read failure: {e}.\n"))?;
            if m3[0] != 0x6c || m3[1] != 0x1b || (m3[2] & 0xfe) != 0x30 {
                return Err(format!("{header_name} is not a .pgen.pgi file (first three bytes don't match the magic number).\n"));
            }
            pgi = Some(hr);
        }
        let ext = if is_pgi { ".pgi" } else { "" };
        let corrupted = format!(".pgen{ext} read failure: File appears to be corrupted.\n");
        let invalid = if is_pgi { "Invalid .pgen.pgi file.\n".to_string() } else { "Invalid .pgen header.\n".to_string() };
        // bytes of the header read so far, in the file that holds it
        let mut consumed: u64 = 3;
        let mut first = [0u8; 9];
        {
            let hr: &mut BufReader<std::fs::File> = pgi.as_mut().unwrap_or(&mut g.r);
            hr.read_exact(&mut first).map_err(|e| format!("{header_name} read failure: {e}.\n"))?;
            consumed += 9;
        }
        let m = u32::from_le_bytes([first[0], first[1], first[2], first[3]]);
        let n = u32::from_le_bytes([first[4], first[5], first[6], first[7]]);
        let ctrl = first[8] as u32;
        if m.wrapping_sub(1) > MAX_VARIANT_CT - 1 { return Err(format!("Invalid variant count in .pgen{ext} file.\n")); }
        if n0 != n {
            return Err(format!("PgfiInitPhase1() was called with raw_sample_ct == {n0}, but {path} contains {n} sample{}.\n", if n == 1 { "" } else { "s" }));
        }
        g.m = m;
        let nonref_storage = ctrl >> 6;
        let unsupported_mode = format!("Third byte of {path} does not correspond to a storage mode supported by this version of pgenlib.\n");
        if mode < 16 {
            // one record type and one width for every variant
            g.const_offset = 12;
            if nonref_storage == 3 { g.const_offset += (m as u64).div_ceil(8); }
            if mode > 4 { return Err(unsupported_mode); }
            if ctrl & 63 != 0 {
                return Err(format!("Third byte of {path} corresponds to a fixed-width storage mode, but twelfth byte is only consistent with a variable-width mode.\n"));
            }
            let mut width = (n as u64).div_ceil(4);
            if mode == 3 {
                g.const_vrtype = 0x40;
                width += n as u64 * 2;
            } else if mode == 4 {
                g.const_vrtype = 0xc0;
                width += n as u64 * 4;
            }
            let expected = m as u64 * width + g.const_offset;
            if expected != fsize { return Err(format!("Unexpected .pgen file size (expected {expected} bytes).\n")); }
            g.const_width = width;
            g.at = 12;
            g.finish();
            return Ok(g);
        }
        if mode >= 0x12 && !is_pgi { return Err(unsupported_mode); }
        let alt_allele_ct_bytes = (ctrl >> 4) & 3;
        if alt_allele_ct_bytes > 1 { return Err("This version of pgenlib does not support >254 alternate alleles for a single variant.\n".to_string()); }
        let storage = ctrl & 15;
        if storage & 8 != 0 && matches!(storage & 7, 5 | 7) {
            return Err(format!("Twelfth byte of {header_name} does not correspond to a format supported by this version of pgenlib.\n"));
        }
        // PgfiInitPhase2: the record types, the record lengths, the allele counts
        let m_us = m as usize;
        let vblock_ct = (m_us - 1) / VBLOCK + 1;
        let nonref_stored = nonref_storage == 3;
        let s4 = (n as u64).div_ceil(4);
        // the fused type-and-length entries of the special header modes
        let mut table: [Option<(u8, u64)>; 16] = [None; 16];
        let mut log2w = 0u32;
        if storage >= 8 {
            table[0] = Some((5, 0));
            table[1] = Some((0, s4));
            match storage {
                8 => {}
                9 => { log2w = 1; table[2] = Some((8, s4 + 2)); table[3] = Some((8, s4 + 3)); }
                10 => { log2w = 1; table[2] = Some((16, s4 + 1)); table[3] = Some((16, s4 + 2)); }
                11 => {
                    log2w = 2;
                    table[9] = Some((16, s4 + 1));
                    for k in 2..8u64 {
                        table[k as usize] = Some((8, s4 + k));
                        table[k as usize + 8] = Some((24, s4 + 1 + k));
                    }
                }
                12 => { log2w = 1; table[2] = Some((0x45, 2)); table[3] = Some((0x40, 3)); }
                _ => {
                    log2w = 2;
                    table[3] = Some((0x10, 2));
                    table[4] = Some((0x45, 2));
                    table[5] = Some((0x40, 3));
                    table[12] = Some((0xc5, 4));
                    table[13] = Some((0xc0, 5));
                    table[15] = Some((0xe0, 6));
                }
            }
        }
        let mut vrtypes: Vec<u8> = Vec::with_capacity(m_us + 1);
        let mut fpos: Vec<u64> = Vec::with_capacity(m_us + 1);
        let mut allele_ct: Vec<u8> = Vec::new();
        let mut max_width: u64 = 0;
        {
            let hr: &mut BufReader<std::fs::File> = pgi.as_mut().unwrap_or(&mut g.r);
            let mut take = |len: usize, buf: &mut Vec<u8>, consumed: &mut u64| -> Result<(), String> {
                buf.resize(len, 0);
                hr.read_exact(buf).map_err(|_| corrupted.clone())?;
                *consumed += len as u64;
                Ok(())
            };
            let mut buf: Vec<u8> = Vec::new();
            take(8, &mut buf, &mut consumed)?;
            let mut cur = u64::from_le_bytes([buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7]]);
            take((vblock_ct - 1) * 8, &mut buf, &mut consumed)?;
            for b in 0..vblock_ct {
                let cnt = (m_us - b * VBLOCK).min(VBLOCK);
                if storage >= 8 {
                    let width = 1usize << log2w;
                    let mask = (1u8 << width) - 1;
                    take(1 + ((cnt - 1) >> (3 - log2w)), &mut buf, &mut consumed)?;
                    for i in 0..cnt {
                        let bit = i << log2w;
                        let e = (buf[bit >> 3] >> (bit & 7)) & mask;
                        let (t, len) = table[e as usize].ok_or_else(|| invalid.clone())?;
                        vrtypes.push(t);
                        fpos.push(cur);
                        cur += len;
                    }
                } else {
                    if storage < 4 {
                        take(cnt.div_ceil(2), &mut buf, &mut consumed)?;
                        for i in 0..cnt { vrtypes.push((buf[i / 2] >> (4 * (i % 2))) & 15); }
                    } else {
                        take(cnt, &mut buf, &mut consumed)?;
                        vrtypes.extend_from_slice(&buf);
                    }
                    let lb = 1 + (storage & 3) as usize;
                    take(cnt * lb, &mut buf, &mut consumed)?;
                    for i in 0..cnt {
                        let mut len: u64 = 0;
                        for k in 0..lb { len |= (buf[i * lb + k] as u64) << (8 * k); }
                        fpos.push(cur);
                        cur += len;
                        if len > max_width { max_width = len; }
                    }
                    if lb == 4 && max_width > MAX_BYTES_PER_VARIANT { return Err(invalid.clone()); }
                }
                if alt_allele_ct_bytes != 0 {
                    take(cnt, &mut buf, &mut consumed)?;
                    allele_ct.extend_from_slice(&buf);
                }
                if nonref_stored { take(cnt.div_ceil(8), &mut buf, &mut consumed)?; }
            }
            fpos.push(cur);
            vrtypes.push(0);
        }
        // more may stand between the header and the first record, never less
        let header_end = if is_pgi { 3 } else { consumed };
        if header_end > fpos[0] { return Err(invalid); }
        // PgenClass::loadPgen: the alleles of a variant are only known when the header counts them
        let multiallelic_found = storage != 8 && storage >= 4 && vrtypes.iter().any(|&t| t & 8 != 0);
        if allele_ct.is_empty() && multiallelic_found {
            return Err("Multiallelic variants and phase/dosage info simultaneously present; not supported by SAIGE".to_string());
        }
        g.const_vrtype = u32::MAX;
        g.at = if is_pgi { 3 } else { consumed };
        g.vrtypes = vrtypes;
        g.fpos = fpos;
        g.allele_ct = allele_ct;
        g.finish();
        Ok(g)
    }

    fn finish(&mut self) {
        self.codes = vec![0; self.n];
        self.ldbase = vec![0; self.n];
    }

    /// `GetPgfiVrtype`
    #[inline]
    fn vrtype(&self, vidx: u32) -> u32 { if self.vrtypes.is_empty() { self.const_vrtype } else { self.vrtypes[vidx as usize] as u32 } }

    #[inline]
    fn alleles(&self, vidx: u32) -> u32 { if self.allele_ct.is_empty() { 2 } else { self.allele_ct[vidx as usize] as u32 } }

    /// `InitReadPtrs`: the record of a variant into `buf`.
    fn read_rec(&mut self, vidx: u32) -> Result<(), u32> {
        let (start, width) = if self.fpos.is_empty() {
            (self.const_offset + self.const_width * vidx as u64, self.const_width)
        } else {
            let (a, b) = (self.fpos[vidx as usize], self.fpos[vidx as usize + 1]);
            (a, b.checked_sub(a).ok_or(READ_FAIL)?)
        };
        if start.checked_add(width).is_none_or(|end| end > self.fsize) { return Err(READ_FAIL); }
        if self.at != start {
            let delta = start as i64 - self.at as i64;
            // a step within the buffer keeps the buffer
            if self.r.seek_relative(delta).is_err() {
                self.r.seek(SeekFrom::Start(start)).map_err(|_| READ_FAIL)?;
            }
        }
        self.buf.resize(width as usize, 0);
        self.r.read_exact(&mut self.buf).map_err(|_| READ_FAIL)?;
        self.at = start + width;
        self.fp_vidx = vidx.wrapping_add(1);
        Ok(())
    }

    /// `GetLdbaseVidx`: the last variant before this one whose record does not refer to another.
    fn ldbase_of(&self, vidx: u32) -> Result<u32, u32> {
        let mut i = vidx as usize;
        while i > 0 {
            i -= 1;
            let t = self.vrtypes[i];
            if t & 4 != 0 || t & 2 == 0 { return Ok(i as u32); }
        }
        Err(MALFORMED)
    }

    /// `LdLoadAndCopyGenovecSubset` and `LdLoadAndCopyRawGenovec`: the genotypes of the variant
    /// a record refers to, from pgenlib's one-variant cache when pgenlib takes them from there.
    fn ld_load(&mut self, vidx: u32, raw: bool) -> Result<(), u32> {
        // LdLoadNecessary
        let necessary = if self.ld_valid && vidx == self.fp_vidx {
            false
        } else {
            let old = self.ldbase_vidx;
            self.ldbase_vidx = self.ldbase_of(vidx)?;
            self.ldbase_vidx != old
        };
        if necessary {
            let base = self.ldbase_vidx;
            self.read_rec(base)?;
            self.stats.ld_base_loads += 1;
            let vrtype = self.vrtypes[base as usize] as u32;
            self.ld_valid = true;
            let mut p = 0;
            let res = if !raw || vrtype & 4 == 0 {
                parse_nonld(vrtype, &self.buf, &mut p, &mut self.codes)
            } else {
                self.codes.fill((vrtype & 3) as u8);
                apply_difflist(&self.buf, &mut p, &mut self.codes)
            };
            self.ldbase.copy_from_slice(&self.codes);
            return res;
        }
        self.codes.copy_from_slice(&self.ldbase);
        Ok(())
    }

    /// `ReadGenovecSubsetUnsafe`, or `ReadRawGenovec` (`raw`), for all samples: the main track
    /// of a variant into `codes`. The record stays in `buf`; returns where the main track ends.
    fn read_main(&mut self, vidx: u32, raw: bool) -> Result<usize, u32> {
        let vrtype = self.vrtype(vidx);
        let main = vrtype & 7;
        if vrtype == VRTYPE_PLINK1 { self.stats.plink1 += 1; } else { self.stats.main[main as usize] += 1; }
        if main & 6 == 2 {
            // the differences to an earlier variant
            self.ld_load(vidx, raw)?;
            self.read_rec(vidx)?;
            let mut p = 0;
            apply_difflist(&self.buf, &mut p, &mut self.codes)?;
            if main == 3 {
                // GenovecInvertUnsafe
                for c in self.codes.iter_mut() { if *c & 1 == 0 { *c ^= 2; } }
            }
            return Ok(p);
        }
        self.read_rec(vidx)?;
        let mut p = 0;
        if raw && vrtype & 4 != 0 {
            let low2 = (vrtype & 3) as u8;
            if low2 == 1 {
                self.codes.fill(0);
                return Ok(0);
            }
            self.codes.fill(low2);
            apply_difflist(&self.buf, &mut p, &mut self.codes)?;
        } else {
            parse_nonld(main, &self.buf, &mut p, &mut self.codes)?;
        }
        if vrtype == VRTYPE_PLINK1 {
            // PgrPlink1ToPlink2InplaceUnsafe
            const T: [u8; 4] = [2, 3, 1, 0];
            for c in self.codes.iter_mut() { *c = T[*c as usize]; }
        } else if !self.vrtypes.is_empty() && self.vrtypes[vidx as usize + 1] & 6 == 2 {
            // the next variant refers to this one
            self.ldbase.copy_from_slice(&self.codes);
            self.ldbase_vidx = vidx;
            self.ld_valid = true;
        }
        Ok(p)
    }

    /// `Get1Multiallelic` for allele 1 after its `ReadRawGenovec`: the patch tracks turn the
    /// counts of "any alternative allele" into counts of the first alternative allele.
    fn patch_allele1(&mut self, mut p: usize, allele_ct: u32) -> Result<(), u32> {
        let Pgen { buf, codes, ids, idx01, idx10, stats, .. } = self;
        let rec: &[u8] = buf;
        let n = codes.len();
        if p >= rec.len() { return Err(MALFORMED); }
        let first = rec[p];
        p += 1;
        let (mode_a, mode_b) = (first & 15, first >> 4);
        stats.aux1a[match mode_a { 0 => 0, 15 => 2, _ => 1 }] += 1;
        stats.aux1b[match mode_b { 0 => 0, 15 => 2, _ => 1 }] += 1;
        // the dense modes number the samples with genotype 1, or 2, of the main track
        idx01.clear();
        idx10.clear();
        if mode_a == 0 || mode_b == 0 {
            for (i, &c) in codes.iter().enumerate() {
                if c == 1 { idx01.push(i as u32); } else if c == 2 { idx10.push(i as u32); }
            }
        }
        // aux1a: reference with an alternative allele other than the first; 1 becomes 0
        let width_a: usize = match allele_ct { 0..=4 => (allele_ct as usize).saturating_sub(3), 5..=6 => 2, 7..=18 => 4, _ => 8 };
        if mode_a == 0 {
            let fset = p;
            let fset_bytes = idx01.len().div_ceil(8);
            if rec.len() - p < fset_bytes { return Err(MALFORMED); }
            let rare = if allele_ct > 3 { popcount(&rec[fset..fset + fset_bytes]) } else { 0 };
            p += fset_bytes;
            advance(rec, &mut p, (rare * width_a).div_ceil(8))?;
            for (i, &s) in idx01.iter().enumerate() {
                if (rec[fset + i / 8] >> (i % 8)) & 1 != 0 { codes[s as usize] ^= 1; }
            }
        } else if mode_a != 15 {
            deltalist(rec, &mut p, n, ids)?;
            advance(rec, &mut p, (ids.len() * width_a).div_ceil(8))?;
            for &s in ids.iter() { codes[s as usize] ^= 1; }
        }
        // aux1b: two alternative alleles, not both the first; 2 becomes 1 when one of them is the first, else 0
        let code_width: usize = match allele_ct { 0..=3 => 0, 4..=5 => 2, 6..=17 => 4, _ => 8 };
        let entry_width: usize = if code_width == 0 { 1 } else { 2 * code_width };
        // 1 when the lower allele of entry k is the first alternative allele
        let low_is_alt1 = |fvals: usize, k: usize| -> u8 {
            let bit = k * entry_width;
            if code_width == 0 { return ((rec[fvals + bit / 8] >> (bit % 8)) & 1) ^ 1; }
            let field = if code_width == 8 { rec[fvals + bit / 8] } else { (rec[fvals + bit / 8] >> (bit % 8)) & ((1u8 << code_width) - 1) };
            (field == 0) as u8
        };
        if mode_b == 0 {
            let fset = p;
            let fset_bytes = idx10.len().div_ceil(8);
            if rec.len() - p < fset_bytes { return Err(MALFORMED); }
            let rare = popcount(&rec[fset..fset + fset_bytes]);
            p += fset_bytes;
            let fvals = p;
            advance(rec, &mut p, (rare * entry_width).div_ceil(8))?;
            let mut k = 0;
            for (i, &s) in idx10.iter().enumerate() {
                if (rec[fset + i / 8] >> (i % 8)) & 1 != 0 {
                    codes[s as usize] ^= 2 + low_is_alt1(fvals, k);
                    k += 1;
                }
            }
        } else if mode_b != 15 {
            deltalist(rec, &mut p, n, ids)?;
            let fvals = p;
            advance(rec, &mut p, (ids.len() * entry_width).div_ceil(8))?;
            for (k, &s) in ids.iter().enumerate() { codes[s as usize] ^= 2 + low_is_alt1(fvals, k); }
        }
        Ok(())
    }

    /// `PgenClass::Read`: `PgrGet1D()` for allele 1 and `Dosage16ToDoubles()`. Afterwards the
    /// values of the samples of the file are in `fbuf` (returns true) when the variant has
    /// dosages, else their genotypes are in `codes`.
    fn read(&mut self, vidx: u32) -> Result<bool, u32> {
        let vrtype = self.vrtype(vidx);
        let allele_ct = self.alleles(vidx);
        let has_dosage = vrtype & 0x60 != 0;
        if allele_ct != 2 {
            if has_dosage { return Err(NOT_YET_SUPPORTED); }
            // IMPLPgrGet1
            if vrtype & 8 == 0 {
                self.stats.multiallelic_main_only += 1;
                if vrtype & 0x10 != 0 { self.stats.phase_ignored += 1; }
                self.read_main(vidx, false)?;
                return Ok(false);
            }
            let p = self.read_main(vidx, true)?;
            self.stats.multiallelic_patched += 1;
            if vrtype & 0x10 != 0 { self.stats.phase_ignored += 1; }
            self.patch_allele1(p, allele_ct)?;
            return Ok(false);
        }
        if !has_dosage {
            // IMPLPgrGetD without dosages: the main track alone
            if vrtype & 0x10 != 0 { self.stats.phase_ignored += 1; }
            self.read_main(vidx, false)?;
            return Ok(false);
        }
        // ReadGenovecHphaseSubsetUnsafe: the genotypes, and past the phase track
        let mut p;
        if vrtype & 0x18 == 0 {
            p = self.read_main(vidx, false)?;
        } else {
            p = self.read_main(vidx, true)?;
            // a patch track on a variant of two alleles: not a file PLINK 2 writes
            if vrtype & 8 != 0 { return Err(MALFORMED); }
            // SkipAux2 as ParseAux2Subset does it
            let het_ct = self.codes.iter().filter(|&&c| c == 1).count();
            if het_ct == 0 { return Err(MALFORMED); }
            let start = p;
            let first_part = 1 + het_ct / 8;
            advance(&self.buf, &mut p, first_part)?;
            if self.buf[start] & 1 != 0 {
                let present = popcount(&self.buf[start..start + first_part]) - 1;
                if present == 0 { return Err(MALFORMED); }
                advance(&self.buf, &mut p, present.div_ceil(8))?;
            }
            self.stats.phase_skipped += 1;
        }
        // Dosage16ToDoubles: the genotypes, then the dosages over them
        let Pgen { buf, codes, fbuf, ids, stats, .. } = self;
        let rec: &[u8] = buf;
        let n = codes.len();
        const T: [f64; 4] = [0.0, 1.0, 2.0, f64::NAN];
        fbuf.clear();
        fbuf.extend(codes.iter().map(|&c| T[c as usize]));
        if vrtype & 0x80 != 0 { stats.dosage_phase += 1; }
        let value = |at: usize| -> f64 { u16::from_le_bytes([rec[at], rec[at + 1]]) as f64 * 0.00006103515625 };
        match vrtype & 0x60 {
            0x20 => {
                // the samples with a dosage as a list
                stats.dosage_list += 1;
                deltalist(rec, &mut p, n, ids)?;
                if rec.len() - p < 2 * ids.len() { return Err(MALFORMED); }
                for (k, &s) in ids.iter().enumerate() { fbuf[s as usize] = value(p + 2 * k); }
            }
            0x40 => {
                // a dosage for every sample; 65535 is none
                stats.dosage_all += 1;
                if rec.len() - p < 2 * n { return Err(MALFORMED); }
                for (s, x) in fbuf.iter_mut().enumerate() {
                    let at = p + 2 * s;
                    if rec[at] != 0xff || rec[at + 1] != 0xff { *x = value(at); }
                }
            }
            _ => {
                // one bit per sample
                stats.dosage_bits += 1;
                let bits = p;
                advance(rec, &mut p, n.div_ceil(8))?;
                let ct = popcount(&rec[bits..p]);
                if rec.len() - p < 2 * ct { return Err(MALFORMED); }
                let mut k = 0;
                for s in 0..n {
                    if (rec[bits + s / 8] >> (s % 8)) & 1 != 0 {
                        fbuf[s] = value(p + 2 * k);
                        k += 1;
                    }
                }
                if k != ct { return Err(MALFORMED); }
            }
        }
        Ok(true)
    }
}

/// `PgenClass::readPvarFile`: the lines that do not start with `#`, split at every tab or
/// space; the columns POS, ID, REF and ALT by the header line `#CHROM ...`.
fn read_pvar(path: &str) -> Result<Vec<Row>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut rows: Vec<Row> = Vec::new();
    let mut cols: Option<[usize; 4]> = None;
    let mut body = bytes.as_slice();
    if body.last() == Some(&b'\n') { body = &body[..body.len() - 1]; }
    if body.is_empty() { return Ok(rows); }
    for (k, line) in body.split(|&b| b == b'\n').enumerate() {
        let line = String::from_utf8_lossy(line);
        let mut f: Vec<&str> = line.split(['\t', ' ']).collect();
        let last_clean;
        if let Some(last) = f.last_mut() {
            if last.contains('\r') {
                last_clean = last.replace('\r', "");
                *last = &last_clean;
            }
        }
        if line.starts_with('#') {
            if line.starts_with("#CHROM") {
                let find = |name: &str| f.iter().rposition(|x| *x == name);
                match (find("POS"), find("ID"), find("REF"), find("ALT")) {
                    (Some(p), Some(i), Some(r), Some(a)) => cols = Some([p, i, r, a]),
                    _ => return Err("pvar file does not have pos/id/ref/alt columns".to_string()),
                }
            }
            continue;
        }
        // data.table::fread(header = T) needs the header line for the columns CHROM, POS, REF and ALT
        let [cp, ci, cr, ca] = cols.ok_or_else(|| format!("{path}: no header line (#CHROM POS ID REF ALT) before the first variant; SAIGE needs it"))?;
        if f.len() <= cp.max(ci).max(cr).max(ca) { return Err(format!("{path}, line {}: too few columns", k + 1)); }
        // std::stoi
        let t = f[cp].trim_start();
        let digits = t.strip_prefix(['+', '-']).unwrap_or(t);
        let end = digits.bytes().position(|c| !c.is_ascii_digit()).unwrap_or(digits.len());
        let mut pos: i64 = digits[..end].parse().map_err(|_| format!("{path}, line {}: the position {} is not a whole number", k + 1, f[cp]))?;
        if t.starts_with('-') { pos = -pos; }
        rows.push(Row { chr: f[0].to_string(), id: f[ci].to_string(), pos, a_ref: f[cr].to_string(), a_alt: f[ca].to_string() });
    }
    Ok(rows)
}

/// `PgenClass::readPsamFile`: the first column of every line that does not start with `#`
/// is the sample; of a repeated sample the last line counts. Returns the place of every
/// sample and the number of different samples (SAIGE's `N0`).
fn read_psam(path: &str) -> Result<HashMap<String, usize>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut map: HashMap<String, usize> = HashMap::new();
    let mut body = bytes.as_slice();
    if body.last() == Some(&b'\n') { body = &body[..body.len() - 1]; }
    if body.is_empty() { return Ok(map); }
    let mut idx = 0usize;
    for line in body.split(|&b| b == b'\n') {
        if line.first() == Some(&b'#') { continue; }
        let end = line.iter().position(|&b| b == b'\t' || b == b' ').unwrap_or(line.len());
        map.insert(String::from_utf8_lossy(&line[..end]).into_owned(), idx);
        idx += 1;
    }
    Ok(map)
}

struct PgenSource {
    rows: Vec<Row>,
    /// the markers of every chunk of SAIGE, in SAIGE's order
    chunks: Vec<Vec<usize>>,
    chunk: usize,
    within: usize,
    pgen: Pgen,
    /// for every sample of the model its place in the file
    pos_sample: Vec<usize>,
    chrom: String,
    stats: bool,
}

impl PgenSource {
    /// `PgenClass::getOneMarker`
    fn marker(&mut self, gi: usize) -> Result<Variant, String> {
        let with_dosage = self.pgen.read(gi as u32).map_err(|code| format!("PgrGet1D() error {code}"))?;
        let n = self.pos_sample.len();
        let mut g: Vec<f64> = Vec::with_capacity(n);
        let mut missing: Vec<usize> = Vec::new();
        let mut alt_counts = 0.0f64;
        if with_dosage {
            let buf = &self.pgen.fbuf;
            for (i, &s) in self.pos_sample.iter().enumerate() {
                let x = buf[s];
                if x.is_nan() { missing.push(i); } else { alt_counts += x; }
                g.push(x);
            }
        } else {
            const T: [f64; 4] = [0.0, 1.0, 2.0, f64::NAN];
            let codes = &self.pgen.codes;
            for (i, &s) in self.pos_sample.iter().enumerate() {
                let c = codes[s] as usize;
                if c == 3 { missing.push(i); } else { alt_counts += T[c]; }
                g.push(T[c]);
            }
        }
        let count = n - missing.len();
        let missing_rate = missing.len() as f64 / n as f64;
        let alt_freq = if count > 0 { alt_counts / count as f64 / 2.0 } else { 0.0 };
        let row = &self.rows[gi];
        Ok(Variant {
            chr: row.chr.clone(), pos: (row.pos as u32).to_string(), id: row.id.clone(), allele1: row.a_ref.clone(), allele2: row.a_alt.clone(),
            alt_freq, alt_counts, missing_rate, info: 1.0, g, missing,
        })
    }

    fn report(&self) {
        let s = &self.pgen.stats;
        eprintln!("PGEN records read: plain 2-bit {}, 1-bit {}, differences to an earlier variant {} (inverted {}), list against 0 {}, all 0 {}, list against 2 {}, list against 3 {}, PLINK 1 {}; earlier variants loaded for them {}",
                  s.main[0], s.main[1], s.main[2], s.main[3], s.main[4], s.main[5], s.main[6], s.main[7], s.plink1, s.ld_base_loads);
        eprintln!("PGEN tracks: more than two alleles: patched {} (aux1a bit array {}, list {}, none {}; aux1b bit array {}, list {}, none {}), main track only {}; phase skipped before dosages {}, phase not needed {}; dosage list {}, for every sample {}, bit array {}, with dosage phase {}",
                  s.multiallelic_patched, s.aux1a[0], s.aux1a[1], s.aux1a[2], s.aux1b[0], s.aux1b[1], s.aux1b[2], s.multiallelic_main_only,
                  s.phase_skipped, s.phase_ignored, s.dosage_list, s.dosage_all, s.dosage_bits, s.dosage_phase);
        eprintln!("PGEN file: {} samples, {} variants, {}", self.pgen.n, self.pgen.m,
                  if self.pgen.vrtypes.is_empty() { format!("fixed width {} (record type {})", self.pgen.const_width, self.pgen.const_vrtype) } else { format!("variable width, allele counts {}", if self.pgen.allele_ct.is_empty() { "absent" } else { "present" }) });
    }
}

impl Source for PgenSource {
    fn begin(&mut self) -> Result<(), String> {
        if self.chunks.is_empty() { return Err(format!("No markers on chrom {} are found\n", self.chrom)); }
        Ok(())
    }

    fn next(&mut self, max: usize) -> Result<Vec<Variant>, String> {
        if self.chunk >= self.chunks.len() {
            if self.stats { self.report(); self.stats = false; }
            return Ok(Vec::new());
        }
        if self.within == 0 {
            // SAIGE writes its results chunk by chunk: what stops it within a chunk and is known
            // from the header leaves the chunks before it in the result file
            for &gi in &self.chunks[self.chunk] {
                if gi as u64 >= self.pgen.m as u64 { return Err(format!("variant_num out of range ({}; must be 1..{})", gi + 1, self.pgen.m)); }
                if self.pgen.alleles(gi as u32) != 2 && self.pgen.vrtype(gi as u32) & 0x60 != 0 { return Err(format!("PgrGet1D() error {NOT_YET_SUPPORTED}")); }
            }
        }
        let len = self.chunks[self.chunk].len();
        let end = (self.within + max.max(1)).min(len);
        let mut out = Vec::with_capacity(end - self.within);
        for k in self.within..end {
            let gi = self.chunks[self.chunk][k];
            out.push(self.marker(gi)?);
        }
        self.within = end;
        if end == len {
            self.chunk += 1;
            self.within = 0;
        }
        Ok(out)
    }
}

/// `checkGenoInput()` and `setGenoInput()` for a PGEN fileset.
pub fn open(o: &Opts, model_ids: &[String]) -> Result<Box<dyn Source>, String> {
    let (pgen_file, psam_file, pvar_file) = (format!("{}.pgen", o.pgen), format!("{}.psam", o.pgen), format!("{}.pvar", o.pgen));
    for (file, what) in [(&pgen_file, "pgen file (prefix + .pgen)"), (&psam_file, "psam file (prefix + .psam)"), (&pvar_file, "pvar file (prefix + .pvar)")] {
        if !std::path::Path::new(file).exists() { return Err(format!("ERROR! {what} {file} does not exsit\n")); }
    }
    if o.alt_first { return Err("genotype is in pgen, please set AlleleOrder=ref-first\n".to_string()); }
    let rows = read_pvar(&pvar_file)?;
    // the variant table of R: the ID is chromosome:position:REF:ALT, the table is keyed by it
    let numeric = rows.iter().all(|r| !r.chr.is_empty() && r.chr.len() <= 9 && r.chr.bytes().all(|c| c.is_ascii_digit()));
    let table: Vec<BimLine> = rows.iter().map(|r| {
        let chr = if numeric { r.chr.parse::<u64>().unwrap().to_string() } else { r.chr.clone() };
        BimLine { id: format!("{chr}:{}:{}:{}", r.pos, r.a_ref, r.a_alt), chr: r.chr.clone(), pos: r.pos, a5: String::new(), a6: String::new() }
    }).collect();
    // PgenClass: the variants (above), the samples, the samples of the model among them, the genotype file
    let in_psam = read_psam(&psam_file)?;
    let mut pos_sample: Vec<usize> = Vec::with_capacity(model_ids.len());
    for s in model_ids {
        match in_psam.get(s.as_str()) {
            Some(&i) => pos_sample.push(i),
            None => return Err(format!("At least one subject requested is not in pvar file({s}).")),
        }
    }
    let pgen = Pgen::open(&pgen_file, in_psam.len())?;
    // the places SAIGE read from must exist in the file
    if pos_sample.iter().any(|&i| i >= pgen.n) { return Err(format!("{psam_file} repeats samples: SAIGE reads past the genotypes of {} samples", pgen.n)); }
    // a list of markers or of ranges selects nothing for a PGEN fileset (the selection is made
    // for PLINK and VCF input only), and SAIGE is left without markers
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    if !o.ids_file.is_empty() || !o.ranges_file.is_empty() {
        for file in [&o.ids_file, &o.ranges_file] {
            if !file.is_empty() && !std::path::Path::new(file).exists() { return Err(format!("File '{file}' does not exist or is non-readable.")); }
        }
    } else {
        groups = marker_order(&table, o)?;
    }
    drop(table);
    let chunks: Vec<Vec<usize>> = groups.iter().flat_map(|(_, list)| list.chunks(o.chunk.max(1)).map(|c| c.to_vec())).collect();
    Ok(Box::new(PgenSource {
        rows, chunks, chunk: 0, within: 0, pgen, pos_sample, chrom: o.chrom.clone(),
        stats: std::env::var_os("SAIGE_FAST_PGEN_STATS").is_some(),
    }))
}
