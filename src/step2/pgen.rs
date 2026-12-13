// SPDX-License-Identifier: GPL-3.0-or-later
//! PGEN input of step 2 (`--pgenPrefix`, the fileset of PLINK 2), as SAIGE 1.5.3 reads it:
//! `checkGenoInput()` and `setGenoInput()` of `R/Geno.R` for the variant table and the order
//! of the markers, `PgenClass` of `src/PGEN.cpp` for the samples and the values of a marker,
//! and what `PgrGet1D()` + `Dosage16ToDoubles()` of pgenlib (plink-ng 2.0.0-a.6.16) do for
//! one variant, allele 1 and all samples of the file.
//!
//! The genotypes of a variant are two bits per sample of the file, as pgenlib holds them (0, 1,
//! 2 copies of the alternative allele, 3 missing); a dosage is the double `value * 2^-14`.
//!
//! One thread reads the records in SAIGE's order and keeps what pgenlib keeps between two
//! variants: where the file stands and which variant its one-variant cache holds. The bytes of
//! a record are decoded by the threads of the tests. A record that refers to an earlier
//! variant is handed over with that variant, which is decoded once, by whoever needs it first.
use super::source::{spare_values, Job, Source};
use super::{marker_order, BimLine, Opts, Variant};
use std::cell::RefCell;
use std::collections::HashMap;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::sync::{Arc, OnceLock};

// pgenlib's error codes, as SAIGE prints them ("PgrGet1D() error 6")
const READ_FAIL: u32 = 4;
const MALFORMED: u32 = 6;

const VBLOCK: usize = 65536;
/// the record type pgenlib gives the records of a PLINK 1 .bed file
const VRTYPE_PLINK1: u32 = 256;
const MAX_VARIANT_CT: u32 = 0x7fff_fffd;
const MAX_SAMPLE_CT: u32 = 0x7fff_fffe;
const MAX_BYTES_PER_VARIANT: u64 = 0xfffd_ffc0;
/// entries of an exception list between two full sample numbers
const GROUP: usize = 64;

/// The eight samples of a byte of a 1-bit track, each on the lower of its two bits.
static SPREAD: [u16; 256] = {
    let mut t = [0u16; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 8 {
            t[b] |= (((b >> k) & 1) as u16) << (2 * k);
            k += 1;
        }
        b += 1;
    }
    t
};

/// `PgrPlink1ToPlink2InplaceUnsafe`: the four genotypes of a byte of a PLINK 1 file as PLINK 2 codes them.
static FROM_PLINK1: [u8; 256] = {
    const T: [u8; 4] = [2, 3, 1, 0];
    let mut t = [0u8; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 4 {
            t[b] |= T[(b >> (2 * k)) & 3] << (2 * k);
            k += 1;
        }
        b += 1;
    }
    t
};

/// The genotype of a sample in a 2-bit track.
#[inline(always)]
fn code(geno: &[u8], s: usize) -> usize { ((geno[s >> 2] >> ((s & 3) * 2)) & 3) as usize }

/// A line of the variant file as `PgenClass::readPvarFile` keeps it.
struct Row { chr: String, id: String, pos: i64, a_ref: String, a_alt: String }

/// What the reader met, for `SAIGE_FAST_PGEN_STATS=1`.
#[derive(Default)]
struct Stats {
    main: [u64; 8],
    plink1: u64,
    ld_base_loads: u64,
    multiallelic: u64,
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
    /// pgenlib's `fp_vidx`, `ldbase_vidx`, `ldbase_stypes != 0` and the variant whose genotypes its cache holds
    fp_vidx: u32,
    ldbase_vidx: u32,
    ld_valid: bool,
    cache: Option<Arc<Base>>,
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

/// `ParseAndApplyDifflist`: the samples whose genotype differs, and their genotypes, into
/// the 2-bit genotypes of the `n` samples.
fn apply_difflist(rec: &[u8], p: &mut usize, n: usize, geno: &mut [u8]) -> Result<(), u32> {
    let (len, group_info, raregeno) = list_header(rec, p, n, true)?;
    list_ids(rec, p, n, len, group_info, |i, id| {
        let c = (rec[raregeno + i / 4] >> (2 * (i % 4))) & 3;
        let shift = (id & 3) * 2;
        let b = &mut geno[id >> 2];
        *b = (*b & !(3 << shift)) | (c << shift);
    })
}

/// `ParseAndSaveDeltalist`: a list of samples without genotypes.
fn deltalist(rec: &[u8], p: &mut usize, n: usize, ids: &mut Vec<u32>) -> Result<(), u32> {
    ids.clear();
    let (len, group_info, _) = list_header(rec, p, n, false)?;
    list_ids(rec, p, n, len, group_info, |_, id| ids.push(id as u32))
}

/// `ParseNonLdGenovecSubsetUnsafe` without a subset of the samples: the main track of a record
/// that does not refer to another variant, as 2-bit genotypes, and where the track ends. The
/// plain 2-bit track is returned as it stands in the record; the others are written to `out`:
/// one bit per sample between two genotypes followed by a list of exceptions, or one genotype
/// for everyone followed by a list of exceptions. `vrtype` is the main type, or that of PLINK 1.
fn parse_nonld<'a>(vrtype: u32, rec: &'a [u8], n: usize, out: &'a mut Vec<u8>) -> Result<(&'a [u8], usize), u32> {
    let nb = n.div_ceil(4);
    let mut p = 0;
    out.clear();
    if vrtype & 4 != 0 {
        let low2 = (vrtype & 3) as u8;
        if low2 == 1 {
            out.resize(nb, 0);
            return Ok((&out[..], 0));
        }
        out.resize(nb, low2 * 0x55);
        apply_difflist(rec, &mut p, n, out)?;
        return Ok((&out[..], p));
    }
    if vrtype & 3 != 0 {
        // Parse1or2bitGenoarrUnsafe, one bit per sample
        advance(rec, &mut p, (n + 15) / 8)?;
        let common2 = rec[0];
        let lo = (common2 / 4) & 3;
        let hi = (common2 / 4).wrapping_add(common2 & 3) & 3;
        let (low, diff) = (lo as u16 * 0x5555, (lo ^ hi) as u16);
        out.reserve(nb + 1);
        for &b in &rec[1..1 + n.div_ceil(8)] { out.extend_from_slice(&(low ^ (SPREAD[b as usize] * diff)).to_le_bytes()); }
        out.truncate(nb);
        apply_difflist(rec, &mut p, n, out)?;
        return Ok((&out[..], p));
    }
    advance(rec, &mut p, nb)?;
    if vrtype == VRTYPE_PLINK1 {
        out.extend(rec[..nb].iter().map(|&b| FROM_PLINK1[b as usize]));
        return Ok((&out[..], p));
    }
    Ok((&rec[..nb], p))
}

fn popcount(bytes: &[u8]) -> usize { bytes.iter().map(|b| b.count_ones() as usize).sum() }

/// The samples with one copy of the alternative allele among the `n` of a 2-bit track.
fn het_count(geno: &[u8], n: usize) -> usize {
    let hets = |b: u8| (b & !(b >> 1) & 0x55).count_ones() as usize;
    let full = n / 4;
    let mut ct: usize = geno[..full].iter().map(|&b| hets(b)).sum();
    if n % 4 != 0 { ct += hets(geno[full] & ((1u8 << (2 * (n % 4))) - 1)); }
    ct
}

/// A variant that later records may refer to: its record, and its genotypes once somebody
/// has needed them (pgenlib's cache of one variant holds the genotypes themselves).
struct Base {
    rec: Vec<u8>,
    vrtype: u32,
    /// loaded by `LdLoadAndCopyRawGenovec` for a record with a list of exceptions: pgenlib
    /// then reads a list also where the record type says that there is none (type 5)
    raw_ld: bool,
    n: usize,
    geno: OnceLock<Result<(Vec<u8>, usize), u32>>,
}

impl Base {
    fn new(rec: Vec<u8>, vrtype: u32, raw_ld: bool, n: usize) -> Arc<Base> { Arc::new(Base { rec, vrtype, raw_ld, n, geno: OnceLock::new() }) }

    /// The 2-bit genotypes and where the main track of the record ends.
    fn geno(&self) -> Result<(&[u8], usize), u32> {
        let nb = self.n.div_ceil(4);
        if !self.raw_ld && self.vrtype & 7 == 0 {
            if self.rec.len() < nb { return Err(MALFORMED); }
            return Ok((&self.rec[..nb], nb));
        }
        let decoded = self.geno.get_or_init(|| {
            let mut v: Vec<u8> = Vec::new();
            let mut p = 0;
            if self.raw_ld {
                v.resize(nb, (self.vrtype & 3) as u8 * 0x55);
                apply_difflist(&self.rec, &mut p, self.n, &mut v)?;
            } else {
                p = parse_nonld(self.vrtype & 7, &self.rec, self.n, &mut v)?.1;
            }
            Ok((v, p))
        });
        match decoded {
            Ok((v, p)) => Ok((v, *p)),
            Err(code) => Err(*code),
        }
    }
}

/// A record as it is handed to a thread: its type, where its bytes are in the block of the
/// records read together (not for a record kept as a `Base`), and the variant it refers to
/// or, for a record that does not refer to another, the record itself when a later one may refer to it.
struct Plan { vrtype: u32, at: (usize, usize), base: Option<Arc<Base>> }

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
            fp_vidx: 0, ldbase_vidx: u32::MAX, ld_valid: false, cache: None, stats: Stats::default(),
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
                    // The header counts the alleles of every variant. PgenClass::loadPgen tells
                    // pgenlib that it has loaded these counts already, which it has not, and
                    // pgenlib compares the file with that memory: SAIGE stops on every such file.
                    // (PLINK 2 does not write the counts.)
                    return Err(format!("Loaded allele_idx_offsets do not match values in .pgen{ext} file.\n"));
                }
                if nonref_stored { take(cnt.div_ceil(8), &mut buf, &mut consumed)?; }
            }
            fpos.push(cur);
            vrtypes.push(0);
        }
        // more may stand between the header and the first record, never less
        let header_end = if is_pgi { 3 } else { consumed };
        if header_end > fpos[0] { return Err(invalid); }
        // PgenClass::loadPgen: without the counts in the header SAIGE takes every variant as one
        // of two alleles, and refuses the file when a record has the track of further alleles and
        // the header is of the kind with phase or dosages (in the kind without, pgenlib does not
        // look, and SAIGE reads the main track: the copies of any alternative allele)
        if storage != 8 && storage >= 4 && vrtypes.iter().any(|&t| t & 8 != 0) {
            return Err("Multiallelic variants and phase/dosage info simultaneously present; not supported by SAIGE".to_string());
        }
        g.const_vrtype = u32::MAX;
        g.at = if is_pgi { 3 } else { consumed };
        g.vrtypes = vrtypes;
        g.fpos = fpos;
        Ok(g)
    }

    /// `GetPgfiVrtype`
    #[inline]
    fn vrtype(&self, vidx: u32) -> u32 { if self.vrtypes.is_empty() { self.const_vrtype } else { self.vrtypes[vidx as usize] as u32 } }

    /// `InitReadPtrs`: the record of a variant, appended to `out`; returns where it stands there.
    fn read_rec(&mut self, vidx: u32, out: &mut Vec<u8>) -> Result<(usize, usize), u32> {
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
        let begin = out.len();
        out.resize(begin + width as usize, 0);
        self.r.read_exact(&mut out[begin..]).map_err(|_| READ_FAIL)?;
        self.at = start + width;
        self.fp_vidx = vidx.wrapping_add(1);
        Ok((begin, width as usize))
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

    /// What `PgenClass::Read` (`PgrGet1D()` for allele 1) does to the reader for one variant,
    /// without the decoding: the record is read into `block`, or kept by itself when a later
    /// record may refer to it, and pgenlib's cache of one variant moves as it moves in
    /// `ReadGenovecSubsetUnsafe`, `ReadRawGenovec` and `LdLoadAndCopy...`.
    fn plan(&mut self, vidx: u32, block: &mut Vec<u8>) -> Result<Plan, u32> {
        let vrtype = self.vrtype(vidx);
        let main = vrtype & 7;
        let has_dosage = vrtype & 0x60 != 0;
        // with dosages and a phase track pgenlib reads the genotypes with ReadRawGenovec
        let raw = has_dosage && vrtype & 0x18 != 0;
        let s = &mut self.stats;
        if vrtype == VRTYPE_PLINK1 { s.plink1 += 1; } else { s.main[main as usize] += 1; }
        if vrtype & 8 != 0 { s.multiallelic += 1; }
        if has_dosage {
            if raw { s.phase_skipped += 1; }
            match vrtype & 0x60 { 0x20 => s.dosage_list += 1, 0x40 => s.dosage_all += 1, _ => s.dosage_bits += 1 }
            if vrtype & 0x80 != 0 { s.dosage_phase += 1; }
        } else if vrtype & 0x10 != 0 {
            s.phase_ignored += 1;
        }
        if main & 6 == 2 {
            // the differences to an earlier variant: LdLoadNecessary
            let necessary = if self.ld_valid && vidx == self.fp_vidx {
                false
            } else {
                let old = self.ldbase_vidx;
                self.ldbase_vidx = self.ldbase_of(vidx)?;
                self.ldbase_vidx != old
            };
            if necessary {
                let b = self.ldbase_vidx;
                let mut rec = Vec::new();
                self.read_rec(b, &mut rec)?;
                self.stats.ld_base_loads += 1;
                let base_type = self.vrtypes[b as usize] as u32;
                self.ld_valid = true;
                self.cache = Some(Base::new(rec, base_type, raw && base_type & 4 != 0, self.n));
            }
            let base = self.cache.clone().ok_or(MALFORMED)?;
            let at = self.read_rec(vidx, block)?;
            return Ok(Plan { vrtype, at, base: Some(base) });
        }
        if vrtype != VRTYPE_PLINK1 && !self.vrtypes.is_empty() && self.vrtypes[vidx as usize + 1] & 6 == 2 {
            // the next variant refers to this one: pgenlib keeps its genotypes
            let mut rec = Vec::new();
            self.read_rec(vidx, &mut rec)?;
            let base = Base::new(rec, vrtype, false, self.n);
            self.cache = Some(base.clone());
            self.ldbase_vidx = vidx;
            self.ld_valid = true;
            return Ok(Plan { vrtype, at: (0, 0), base: Some(base) });
        }
        let at = self.read_rec(vidx, block)?;
        Ok(Plan { vrtype, at, base: None })
    }
}

/// What a thread keeps between markers: 2-bit genotypes, the values of the samples of the
/// file of a variant with dosages, a list of samples.
#[derive(Default)]
struct Scratch { geno: Vec<u8>, values: Vec<f64>, ids: Vec<u32> }

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch::default());
}

/// What the threads need of the fileset.
struct Shared {
    rows: Vec<Row>,
    /// samples of the file
    n: usize,
    /// for every sample of the model its place in the file
    pos_sample: Vec<u32>,
}

impl Shared {
    /// `PgenClass::getOneMarker` for a record that was read: `PgrGet1D()` for allele 1,
    /// `Dosage16ToDoubles()`, and the values, the sum and the missing ones of the samples of the model.
    fn variant(&self, gi: usize, plan: &Plan, block: &[u8]) -> Result<Variant, String> {
        let (g, missing, alt_counts) = SCRATCH.with(|s| self.decode(plan, block, &mut s.borrow_mut())).map_err(|code| format!("PgrGet1D() error {code}"))?;
        let n = self.pos_sample.len();
        let count = n - missing.len();
        let missing_rate = missing.len() as f64 / n as f64;
        let alt_freq = if count > 0 { alt_counts / count as f64 / 2.0 } else { 0.0 };
        let row = &self.rows[gi];
        Ok(Variant { chr: row.chr.clone(), pos: (row.pos as u32).to_string(), id: row.id.clone(), allele1: row.a_ref.clone(), allele2: row.a_alt.clone(),
                     alt_freq, alt_counts, missing_rate, info: 1.0, g, missing })
    }

    fn decode(&self, plan: &Plan, block: &[u8], scratch: &mut Scratch) -> Result<(Vec<f64>, Vec<usize>, f64), u32> {
        let Scratch { geno: own, values, ids } = scratch;
        let (n, vrtype) = (self.n, plan.vrtype);
        let main = vrtype & 7;
        // every variant has two alleles for SAIGE (see `Pgen::open`): the main track
        let (rec, geno, mut p): (&[u8], &[u8], usize) = if main & 6 == 2 {
            // the genotypes of the earlier variant, and the samples that differ
            let rec = &block[plan.at.0..plan.at.0 + plan.at.1];
            let base = plan.base.as_ref().ok_or(MALFORMED)?;
            own.clear();
            own.extend_from_slice(base.geno()?.0);
            let mut p = 0;
            apply_difflist(rec, &mut p, n, own)?;
            if main == 3 {
                // GenovecInvertUnsafe: no copy and two copies change places
                for b in own.iter_mut() { *b ^= (!*b & 0x55) << 1; }
            }
            (rec, &own[..], p)
        } else if let Some(base) = &plan.base {
            let (geno, p) = base.geno()?;
            (&base.rec[..], geno, p)
        } else {
            let rec = &block[plan.at.0..plan.at.0 + plan.at.1];
            let (geno, p) = parse_nonld(if vrtype == VRTYPE_PLINK1 { vrtype } else { main }, rec, n, own)?;
            (rec, geno, p)
        };
        let pos = &self.pos_sample;
        let mut g = spare_values();
        g.clear();
        let mut missing: Vec<usize> = Vec::new();
        const T: [f64; 4] = [0.0, 1.0, 2.0, f64::NAN];
        if vrtype & 0x60 == 0 {
            // IMPLPgrGetD without dosages: the genotypes of the samples of the model. Their sum
            // is one of whole numbers, exact in any order: it is taken from the counts.
            let mut counts = [0usize; 4];
            g.extend(pos.iter().enumerate().map(|(i, &s)| {
                let c = code(geno, s as usize);
                counts[c] += 1;
                if c == 3 { missing.push(i); }
                T[c]
            }));
            return Ok((g, missing, (counts[1] + 2 * counts[2]) as f64));
        }
        if vrtype & 0x18 != 0 {
            // ReadGenovecHphaseSubsetUnsafe: past the phase track.
            // A track of further alleles here: `Pgen::open` has refused every file that has one.
            if vrtype & 8 != 0 { return Err(MALFORMED); }
            // SkipAux2 as ParseAux2Subset does it
            let het_ct = het_count(geno, n);
            if het_ct == 0 { return Err(MALFORMED); }
            let start = p;
            let first_part = 1 + het_ct / 8;
            advance(rec, &mut p, first_part)?;
            if rec[start] & 1 != 0 {
                let present = popcount(&rec[start..start + first_part]) - 1;
                if present == 0 { return Err(MALFORMED); }
                advance(rec, &mut p, present.div_ceil(8))?;
            }
        }
        // Dosage16ToDoubles: the genotypes, then the dosages over them
        values.clear();
        values.extend((0..n).map(|s| T[code(geno, s)]));
        let value = |at: usize| -> f64 { u16::from_le_bytes([rec[at], rec[at + 1]]) as f64 * 0.00006103515625 };
        match vrtype & 0x60 {
            0x20 => {
                // the samples with a dosage as a list
                deltalist(rec, &mut p, n, ids)?;
                if rec.len() - p < 2 * ids.len() { return Err(MALFORMED); }
                for (k, &s) in ids.iter().enumerate() { values[s as usize] = value(p + 2 * k); }
            }
            0x40 => {
                // a dosage for every sample; 65535 is none
                if rec.len() - p < 2 * n { return Err(MALFORMED); }
                for (s, x) in values.iter_mut().enumerate() {
                    let at = p + 2 * s;
                    if rec[at] != 0xff || rec[at + 1] != 0xff { *x = value(at); }
                }
            }
            _ => {
                // one bit per sample
                let bits = p;
                advance(rec, &mut p, n.div_ceil(8))?;
                let ct = popcount(&rec[bits..p]);
                if rec.len() - p < 2 * ct { return Err(MALFORMED); }
                let mut k = 0;
                for s in 0..n {
                    if (rec[bits + s / 8] >> (s % 8)) & 1 != 0 {
                        values[s] = value(p + 2 * k);
                        k += 1;
                    }
                }
                if k != ct { return Err(MALFORMED); }
            }
        }
        // the sum in the order of the samples of the model
        let mut alt_counts = 0.0f64;
        g.extend(pos.iter().enumerate().map(|(i, &s)| {
            let x = values[s as usize];
            if x.is_nan() { missing.push(i); } else { alt_counts += x; }
            x
        }));
        Ok((g, missing, alt_counts))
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
    shared: Arc<Shared>,
    /// the markers of every chunk of SAIGE, in SAIGE's order
    chunks: Vec<Vec<usize>>,
    chunk: usize,
    within: usize,
    /// the markers handed over so far, and the ends of chunks not yet reported (`Source::chunk_ends`)
    handed: usize,
    ends: Vec<(usize, bool)>,
    pgen: Pgen,
    /// the records handed over last, to be filled again when the threads are done with them
    block: Arc<Vec<u8>>,
    chrom: String,
    stats: bool,
    /// the conditioning markers (`cond_lookup`)
    cond_gis: Vec<u64>,
}

impl PgenSource {
    fn report(&self) {
        let s = &self.pgen.stats;
        eprintln!("PGEN records read: plain 2-bit {}, 1-bit {}, differences to an earlier variant {} (inverted {}), list against 0 {}, all 0 {}, list against 2 {}, list against 3 {}, PLINK 1 {}; earlier variants loaded for them {}",
                  s.main[0], s.main[1], s.main[2], s.main[3], s.main[4], s.main[5], s.main[6], s.main[7], s.plink1, s.ld_base_loads);
        eprintln!("PGEN tracks: records with further alleles (main track read) {}; phase skipped before dosages {}, phase not needed {}; dosage list {}, for every sample {}, bit array {}, with dosage phase {}",
                  s.multiallelic,
                  s.phase_skipped, s.phase_ignored, s.dosage_list, s.dosage_all, s.dosage_bits, s.dosage_phase);
        eprintln!("PGEN file: {} samples, {} variants, {}", self.pgen.n, self.pgen.m,
                  if self.pgen.vrtypes.is_empty() { format!("fixed width {} (record type {})", self.pgen.const_width, self.pgen.const_vrtype) } else { "variable width".to_string() });
    }
}

impl Source for PgenSource {
    fn begin(&mut self) -> Result<(), String> {
        if self.chunks.is_empty() { return Err(format!("No markers on chrom {} are found\n", self.chrom)); }
        Ok(())
    }

    fn next(&mut self, max: usize) -> Result<Vec<Variant>, String> {
        self.next_jobs(max)?.into_iter().map(|job| job()).collect()
    }

    /// The records are read here in the order SAIGE reads the markers, and decoded by the jobs.
    fn next_jobs(&mut self, max: usize) -> Result<Vec<Job>, String> {
        if self.chunk >= self.chunks.len() {
            if self.stats { self.report(); self.stats = false; }
            return Ok(Vec::new());
        }
        if self.within == 0 {
            // SAIGE writes its results chunk by chunk: a variant file with more lines than the
            // genotype file has variants stops it within a chunk, the chunks before are written
            for &gi in &self.chunks[self.chunk] {
                if gi as u64 >= self.pgen.m as u64 { return Err(format!("variant_num out of range ({}; must be 1..{})", gi + 1, self.pgen.m)); }
            }
        }
        let len = self.chunks[self.chunk].len();
        let end = (self.within + max.max(1)).min(len);
        // the block of the last call again, unless a job of it is still somewhere
        let mut block = std::mem::take(&mut self.block);
        if Arc::get_mut(&mut block).is_none() { block = Arc::new(Vec::new()); }
        let bytes = Arc::get_mut(&mut block).expect("a block of its own");
        bytes.clear();
        let mut plans: Vec<(usize, Plan)> = Vec::with_capacity(end - self.within);
        let mut failed: Option<u32> = None;
        for k in self.within..end {
            let gi = self.chunks[self.chunk][k];
            match self.pgen.plan(gi as u32, bytes) {
                Ok(plan) => plans.push((gi, plan)),
                Err(code) => { failed = Some(code); break; }
            }
        }
        self.block = block.clone();
        let mut out: Vec<Job> = Vec::with_capacity(plans.len() + 1);
        for (gi, plan) in plans {
            let (shared, block) = (self.shared.clone(), block.clone());
            out.push(Box::new(move || shared.variant(gi, &plan, &block)));
        }
        if let Some(code) = failed {
            // a record that cannot be read ends the run, after the markers before it
            out.push(Box::new(move || Err(format!("PgrGet1D() error {code}"))));
            self.chunk = self.chunks.len();
            return Ok(out);
        }
        self.within = end;
        self.handed += out.len();
        if end == len {
            self.chunk += 1;
            self.within = 0;
            self.ends.push((self.handed, self.chunk == self.chunks.len()));
        }
        Ok(out)
    }

    fn chunk_ends(&mut self) -> Option<Vec<(usize, bool)>> { Some(std::mem::take(&mut self.ends)) }

    /// R's table of a PLINK 2 fileset: ID `CHROM:POS:REF:ALT`, the markers of `--chrom`; empty
    /// with `--idstoIncludeFile` or `--rangestoIncludeFile` (R selects nothing for this format).
    fn cond_lookup(&mut self, o: &Opts) -> Result<usize, String> {
        let rows = &self.shared.rows;
        let numeric = rows.iter().all(|r| !r.chr.is_empty() && r.chr.len() <= 9 && r.chr.bytes().all(|c| c.is_ascii_digit()));
        let mut table: Vec<(String, u64)> = Vec::new();
        if o.ids_file.is_empty() && o.ranges_file.is_empty() {
            for (i, r) in rows.iter().enumerate() {
                let chr = if numeric { r.chr.parse::<u64>().unwrap().to_string() } else { r.chr.clone() };
                if !o.chrom.is_empty() && chr != o.chrom { continue; }
                table.push((format!("{chr}:{}:{}:{}", r.pos, r.a_ref, r.a_alt), i as u64));
            }
        }
        self.cond_gis = super::cond::lookup(&o.condition, table.iter().map(|(id, gi)| (id.as_str(), *gi)))?;
        Ok(self.cond_gis.len())
    }

    /// `PgenClass::getOneMarker()` of each conditioning marker, in the order of the list.
    fn cond_read(&mut self, _o: &Opts, _q: usize) -> Result<Vec<Variant>, String> {
        let mut out = Vec::with_capacity(self.cond_gis.len());
        for &gi in &self.cond_gis {
            if gi >= self.pgen.m as u64 { return Err(format!("variant_num out of range ({}; must be 1..{})", gi + 1, self.pgen.m)); }
            let mut bytes = Vec::new();
            let plan = self.pgen.plan(gi as u32, &mut bytes).map_err(|code| format!("PgrGet1D() error {code}"))?;
            out.push(self.shared.variant(gi as usize, &plan, &bytes)?);
        }
        Ok(out)
    }
}

/// The fileset for the set tests (`SAIGE.Region()`): one marker at a time, by its place in the variant table.
pub(crate) struct RegionPgen { shared: Arc<Shared>, pgen: Pgen }

impl RegionPgen {
    /// `PgenClass::getOneMarker(gIndex_prev, gIndex, ...)`: the records are read here, in
    /// SAIGE's order (a record may refer to the one read before it); the job decodes them, on
    /// any thread.
    pub(crate) fn region_fetch(&mut self, gi: u64) -> Result<super::source::Job, String> {
        if gi >= self.pgen.m as u64 { return Err(format!("variant_num out of range ({}; must be 1..{})", gi + 1, self.pgen.m)); }
        let mut block = Vec::new();
        let plan = self.pgen.plan(gi as u32, &mut block).map_err(|code| format!("PgrGet1D() error {code}"))?;
        let shared = self.shared.clone();
        Ok(Box::new(move || shared.variant(gi as usize, &plan, &block)))
    }

    /// `extract_genoIndex_condition()` on the table of markers of the set tests (`info`) and the
    /// reads of `assign_conditionMarkers_factors()`, through the reader of the regions.
    pub(crate) fn cond_markers(&mut self, o: &Opts, info: &super::region::MarkerInfo) -> Result<Vec<Variant>, String> {
        let gis = super::cond::lookup(&o.condition, info.rows.iter().map(|r| (r.id.as_str(), r.gi)))?;
        super::cond::check_weights(o, gis.len())?;
        let mut out = Vec::with_capacity(gis.len());
        for gi in gis { out.push(self.region_fetch(gi)?()?); }
        Ok(out)
    }
}

/// `setGenoInput()` for a PGEN fileset as the set tests use it: the reader, and the table of
/// markers of R (ID `CHROM:POS:REF:ALT`, of `--chrom` only when it is given; empty when a
/// list of markers or of ranges is given, which selects nothing for this format).
pub(crate) fn open_region(o: &Opts, model_ids: &[String]) -> Result<(RegionPgen, super::region::MarkerInfo), String> {
    let (pgen_file, psam_file, pvar_file) = (format!("{}.pgen", o.pgen), format!("{}.psam", o.pgen), format!("{}.pvar", o.pgen));
    for (file, what) in [(&pgen_file, "pgen file (prefix + .pgen)"), (&psam_file, "psam file (prefix + .psam)"), (&pvar_file, "pvar file (prefix + .pvar)")] {
        if !std::path::Path::new(file).exists() { return Err(format!("ERROR! {what} {file} does not exsit\n")); }
    }
    if o.alt_first { return Err("genotype is in pgen, please set AlleleOrder=ref-first\n".to_string()); }
    let rows = read_pvar(&pvar_file)?;
    let numeric = rows.iter().all(|r| !r.chr.is_empty() && r.chr.len() <= 9 && r.chr.bytes().all(|c| c.is_ascii_digit()));
    let mut info = Vec::new();
    if o.ids_file.is_empty() && o.ranges_file.is_empty() {
        for (i, r) in rows.iter().enumerate() {
            let chr = if numeric { r.chr.parse::<u64>().unwrap().to_string() } else { r.chr.clone() };
            if !o.chrom.is_empty() && chr != o.chrom { continue; }
            info.push(super::region::InfoRow { id: format!("{chr}:{}:{}:{}", r.pos, r.a_ref, r.a_alt), id2: None, chrom: chr, pos: r.pos, gi: i as u64, gi_prev: 0 });
        }
    }
    let in_psam = read_psam(&psam_file)?;
    let mut pos_sample: Vec<u32> = Vec::with_capacity(model_ids.len());
    for s in model_ids {
        match in_psam.get(s.as_str()) {
            Some(&i) => pos_sample.push(u32::try_from(i).unwrap_or(u32::MAX)),
            None => return Err(format!("At least one subject requested is not in pvar file({s}).")),
        }
    }
    let pgen = Pgen::open(&pgen_file, in_psam.len())?;
    if pos_sample.iter().any(|&i| i as usize >= pgen.n) { return Err(format!("{psam_file} repeats samples: SAIGE reads past the genotypes of {} samples", pgen.n)); }
    let shared = Arc::new(Shared { rows, n: pgen.n, pos_sample });
    Ok((RegionPgen { shared, pgen }, super::region::MarkerInfo { rows: info, numeric_chrom: numeric }))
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
    let mut pos_sample: Vec<u32> = Vec::with_capacity(model_ids.len());
    for s in model_ids {
        match in_psam.get(s.as_str()) {
            // fewer than 2^31 samples: `Pgen::open` refuses more
            Some(&i) => pos_sample.push(u32::try_from(i).unwrap_or(u32::MAX)),
            None => return Err(format!("At least one subject requested is not in pvar file({s}).")),
        }
    }
    let pgen = Pgen::open(&pgen_file, in_psam.len())?;
    // the places SAIGE read from must exist in the file
    if pos_sample.iter().any(|&i| i as usize >= pgen.n) { return Err(format!("{psam_file} repeats samples: SAIGE reads past the genotypes of {} samples", pgen.n)); }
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
    let shared = Arc::new(Shared { rows, n: pgen.n, pos_sample });
    Ok(Box::new(PgenSource {
        shared, chunks, chunk: 0, within: 0, handed: 0, ends: Vec::new(), pgen, block: Arc::new(Vec::new()), chrom: o.chrom.clone(),
        stats: std::env::var_os("SAIGE_FAST_PGEN_STATS").is_some(), cond_gis: Vec::new(),
    }))
}
