// SPDX-License-Identifier: GPL-3.0-or-later
//! A bgzip-compressed file read block by block, with the place in it reported as SAIGE's
//! reader does (the library savvy through shrinkwrap's `bgzf::ibuf`): a virtual offset, the
//! file offset of a block in the upper 48 bits and the offset within its data in the lower 16.
//! The reader of a region compares these numbers with the ends of the chunks of the index,
//! so which of the two names of a block boundary is reported is part of the behaviour: after
//! the last byte of a block it is the start of the next block with offset 0.
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

pub struct Bgzf {
    file: File,
    /// file offset of the block in `buf`; before the first block is read, and after a seek, of the block to read
    block: u64,
    /// file offset behind the block in `buf`
    next: u64,
    buf: Vec<u8>,
    off: usize,
    /// bytes still to skip after a seek
    discard: usize,
    /// a block was inflated since the start or the last seek
    loaded: bool,
    /// the end of the file, or a block that cannot be read: nothing more comes
    done: bool,
    raw: Vec<u8>,
}

impl Bgzf {
    pub fn open(path: &str) -> std::io::Result<Bgzf> {
        Ok(Bgzf { file: File::open(path)?, block: 0, next: 0, buf: Vec::new(), off: 0, discard: 0, loaded: false, done: false, raw: Vec::new() })
    }

    /// Reads exactly `n` bytes at the file's place into `raw[at..]`; false at the end of the file.
    fn read_raw(&mut self, at: usize, n: usize) -> bool {
        self.raw.resize(at + n, 0);
        self.file.read_exact(&mut self.raw[at..at + n]).is_ok()
    }

    /// The next block with data, as shrinkwrap's `underflow()`: empty blocks are passed over.
    fn fill(&mut self) -> bool {
        loop {
            if self.done { return false; }
            let pos = if self.loaded { self.next } else { self.block };
            if self.file.seek(SeekFrom::Start(pos)).is_err() || !self.read_raw(0, 12) { self.done = true; return false; }
            // a gzip member with the extra field of BGZF, which holds the size of the block
            if self.raw[0] != 0x1f || self.raw[1] != 0x8b || self.raw[2] != 8 || self.raw[3] & 4 == 0 { self.done = true; return false; }
            let xlen = u16::from_le_bytes([self.raw[10], self.raw[11]]) as usize;
            if !self.read_raw(12, xlen) { self.done = true; return false; }
            let (mut p, mut bsize) = (12usize, None);
            while p + 4 <= 12 + xlen {
                let slen = u16::from_le_bytes([self.raw[p + 2], self.raw[p + 3]]) as usize;
                if self.raw[p] == b'B' && self.raw[p + 1] == b'C' && slen == 2 && p + 6 <= 12 + xlen { bsize = Some(u16::from_le_bytes([self.raw[p + 4], self.raw[p + 5]]) as usize + 1); }
                p += 4 + slen;
            }
            let Some(bsize) = bsize else { self.done = true; return false; };
            if bsize < 12 + xlen + 8 || !self.read_raw(12 + xlen, bsize - 12 - xlen) { self.done = true; return false; }
            let tail = &self.raw[bsize - 8..bsize];
            let crc = u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]);
            let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]) as usize;
            self.buf.clear();
            self.buf.reserve(isize);
            let ok = flate2::read::DeflateDecoder::new(&self.raw[12 + xlen..bsize - 8]).read_to_end(&mut self.buf).is_ok();
            let mut sum = flate2::Crc::new();
            sum.update(&self.buf);
            if !ok || self.buf.len() != isize || sum.sum() != crc { self.buf.clear(); self.off = 0; self.done = true; return false; }
            self.block = pos;
            self.next = pos + bsize as u64;
            self.loaded = true;
            let skip = self.discard.min(self.buf.len());
            self.off = skip;
            self.discard -= skip;
            if self.off < self.buf.len() { return true; }
        }
    }

    /// The next byte without taking it; `None` at the end.
    #[inline]
    pub fn peek(&mut self) -> Option<u8> {
        if self.off >= self.buf.len() && !self.fill() { return None; }
        Some(self.buf[self.off])
    }

    #[inline]
    pub fn bump(&mut self) { self.off += 1; }

    /// The bytes of the current block that are left (empty when a new block has to be read).
    #[inline]
    pub fn rest(&self) -> &[u8] { &self.buf[self.off.min(self.buf.len())..] }

    #[inline]
    pub fn advance(&mut self, n: usize) { self.off += n; }

    /// The virtual offset as shrinkwrap's `seekoff(0, cur)` gives it.
    pub fn tell(&self) -> u64 {
        if !self.loaded { return (self.block << 16) | (self.discard as u64 & 0xffff); }
        if self.off >= self.buf.len() { return self.next << 16; }
        (self.block << 16) | (self.off as u64 & 0xffff)
    }

    /// To a virtual offset (shrinkwrap's `seekpos`): the block is read at the next byte asked for.
    pub fn seek(&mut self, voff: u64) {
        self.block = (voff >> 16) & 0x0000_ffff_ffff_ffff;
        self.next = self.block;
        self.discard = (voff & 0xffff) as usize;
        self.loaded = false;
        self.done = false;
        self.buf.clear();
        self.off = 0;
    }
}

/// A whole gzip file (one member or many, as bgzip writes an index) in memory; `None` when it
/// is not one or is damaged.
pub fn gunzip_all(path: &str) -> Option<Vec<u8>> {
    let f = File::open(path).ok()?;
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(std::io::BufReader::new(f)).read_to_end(&mut out).ok()?;
    Some(out)
}
