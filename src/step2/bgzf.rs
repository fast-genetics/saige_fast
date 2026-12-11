// SPDX-License-Identifier: GPL-3.0-or-later
//! A bgzip-compressed file read block by block, with the place in it reported as SAIGE's
//! reader does (the library savvy through shrinkwrap's `bgzf::ibuf`): a virtual offset, the
//! file offset of a block in the upper 48 bits and the offset within its data in the lower 16.
//! The reader of a region compares these numbers with the ends of the chunks of the index,
//! so which of the two names of a block boundary is reported is part of the behaviour: after
//! the last byte of a block it is the start of the next block with offset 0.
use std::collections::VecDeque;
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
    threads: usize,
    /// blocks inflated ahead of the reader: file offset, file offset behind, data
    ahead: VecDeque<(u64, u64, Vec<u8>, bool)>,
    /// behind the blocks of `ahead` the file ends, or a block cannot be read
    ahead_end: bool,
    /// the block in `buf` is one that the end of the file cuts short
    cut: bool,
}

/// What is at a place of the file.
enum Got {
    /// a whole block: its bytes, and where its deflate stream starts
    Block(Vec<u8>, usize),
    /// the start of a block, and then the end of the file
    Cut(Vec<u8>),
    /// the end of the file, or what is not a block
    Nothing,
}

impl Bgzf {
    pub fn open(path: &str) -> std::io::Result<Bgzf> {
        Ok(Bgzf { file: File::open(path)?, block: 0, next: 0, buf: Vec::new(), off: 0, discard: 0, loaded: false, done: false, threads: 1, ahead: VecDeque::new(), ahead_end: false, cut: false })
    }

    /// With more than one thread the blocks are read from the file a few hundred at a time
    /// and inflated on the threads; what the reader sees, block after block, is the same.
    pub fn set_threads(&mut self, threads: usize) { self.threads = threads.max(1); }

    /// Reads from the file's place until `raw` holds `n` bytes; false when the file ends before.
    fn read_raw(file: &mut File, raw: &mut Vec<u8>, n: usize) -> bool {
        let have = raw.len();
        raw.resize(n, 0);
        let mut got = have;
        while got < n {
            match file.read(&mut raw[got..]) {
                Ok(0) => break,
                Ok(k) => got += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(_) => break,
            }
        }
        raw.truncate(got);
        got == n
    }

    /// The bytes of the block at the file's place and where its deflate stream starts.
    fn read_block(file: &mut File) -> Got {
        let mut raw = Vec::new();
        let cut = |raw: Vec<u8>| if raw.is_empty() { Got::Nothing } else { Got::Cut(raw) };
        if !Self::read_raw(file, &mut raw, 12) { return cut(raw); }
        // a gzip member with the extra field of BGZF, which holds the size of the block
        if raw[0] != 0x1f || raw[1] != 0x8b || raw[2] != 8 || raw[3] & 4 == 0 { return Got::Nothing; }
        let xlen = u16::from_le_bytes([raw[10], raw[11]]) as usize;
        if !Self::read_raw(file, &mut raw, 12 + xlen) { return cut(raw); }
        let (mut p, mut bsize) = (12usize, None);
        while p + 4 <= 12 + xlen {
            let slen = u16::from_le_bytes([raw[p + 2], raw[p + 3]]) as usize;
            if raw[p] == b'B' && raw[p + 1] == b'C' && slen == 2 && p + 6 <= 12 + xlen { bsize = Some(u16::from_le_bytes([raw[p + 4], raw[p + 5]]) as usize + 1); }
            p += 4 + slen;
        }
        let Some(bsize) = bsize else { return Got::Nothing };
        if bsize < 12 + xlen + 8 { return Got::Nothing; }
        if !Self::read_raw(file, &mut raw, bsize) { return cut(raw); }
        Got::Block(raw, 12 + xlen)
    }

    /// What zlib gives for a gzip member that the end of the file cuts short, as shrinkwrap
    /// calls it (`inflate()` on what is left of the file): nothing while the header of the
    /// member is not whole, then every byte that the bits of the deflate stream at hand decide.
    fn inflate_cut(raw: &[u8]) -> Vec<u8> {
        let none = Vec::new();
        if raw.len() < 10 || raw[0] != 0x1f || raw[1] != 0x8b || raw[2] != 8 { return none; }
        let flags = raw[3];
        let mut p = 10usize;
        if flags & 4 != 0 {
            if raw.len() < p + 2 { return none; }
            p += 2 + u16::from_le_bytes([raw[p], raw[p + 1]]) as usize;
        }
        for bit in [8u8, 16] {
            if flags & bit != 0 {
                match raw.get(p..).and_then(|s| s.iter().position(|&c| c == 0)) { Some(k) => p += k + 1, None => return none }
            }
        }
        if flags & 2 != 0 { p += 2; }
        if p > raw.len() { return none; }
        // a block of BGZF holds at most 64 kB, the size of shrinkwrap's buffer for one call
        let mut out: Vec<u8> = Vec::with_capacity(1 << 16);
        let mut z = flate2::Decompress::new(false);
        loop {
            let (before_in, before_out) = (z.total_in(), z.total_out());
            let status = z.decompress_vec(&raw[p + before_in as usize..], &mut out, flate2::FlushDecompress::None);
            let moved = z.total_in() != before_in || z.total_out() != before_out;
            if !matches!(status, Ok(flate2::Status::Ok)) || !moved || out.len() == out.capacity() { break; }
        }
        out
    }

    /// The data of a block, its length and checksum checked; `None` for a damaged block.
    fn inflate(raw: &[u8], start: usize) -> Option<Vec<u8>> {
        let bsize = raw.len();
        let tail = &raw[bsize - 8..bsize];
        let crc = u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]);
        let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]) as usize;
        let mut buf = Vec::with_capacity(isize);
        let ok = flate2::read::DeflateDecoder::new(&raw[start..bsize - 8]).read_to_end(&mut buf).is_ok();
        let mut sum = flate2::Crc::new();
        sum.update(&buf);
        if !ok || buf.len() != isize || sum.sum() != crc { return None; }
        Some(buf)
    }

    /// The blocks from `pos` on into `ahead`: one, or with threads as many as they inflate at once.
    fn read_ahead(&mut self, pos: u64) {
        self.ahead_end = false;
        if self.file.seek(SeekFrom::Start(pos)).is_err() { self.ahead_end = true; return; }
        let want = if self.threads > 1 { 32 * self.threads } else { 1 };
        let mut raws: Vec<(u64, Vec<u8>, usize)> = Vec::with_capacity(want);
        let mut at = pos;
        let mut cut = None;
        while raws.len() < want {
            match Self::read_block(&mut self.file) {
                Got::Block(raw, start) => { let n = raw.len() as u64; raws.push((at, raw, start)); at += n; }
                Got::Cut(raw) => { cut = Some((at, raw)); self.ahead_end = true; break; }
                Got::Nothing => { self.ahead_end = true; break; }
            }
        }
        let mut data: Vec<Option<Vec<u8>>> = Vec::new();
        data.resize_with(raws.len(), || None);
        if self.threads > 1 && raws.len() > 1 {
            let per = raws.len().div_ceil(self.threads);
            std::thread::scope(|sc| {
                for (r, d) in raws.chunks(per).zip(data.chunks_mut(per)) {
                    sc.spawn(move || { for (x, y) in r.iter().zip(d.iter_mut()) { *y = Self::inflate(&x.1, x.2); } });
                }
            });
        } else {
            for (x, y) in raws.iter().zip(data.iter_mut()) { *y = Self::inflate(&x.1, x.2); }
        }
        for ((at, raw, _), d) in raws.into_iter().zip(data) {
            match d {
                Some(buf) => self.ahead.push_back((at, at + raw.len() as u64, buf, false)),
                // a damaged block: nothing comes after the blocks before it
                None => { self.ahead_end = true; return; }
            }
        }
        // the block the end of the file cuts short: what can be inflated of it is read too
        if let Some((at, raw)) = cut { self.ahead.push_back((at, at + raw.len() as u64, Self::inflate_cut(&raw), true)); }
    }

    /// The next block with data, as shrinkwrap's `underflow()`: empty blocks are passed over.
    fn fill(&mut self) -> bool {
        loop {
            if self.done { return false; }
            if self.ahead.is_empty() {
                if self.ahead_end { self.done = true; return false; }
                let pos = if self.loaded { self.next } else { self.block };
                self.read_ahead(pos);
                continue;
            }
            let (pos, next, buf, cut) = self.ahead.pop_front().unwrap();
            self.buf = buf;
            self.cut = cut;
            self.block = pos;
            self.next = next;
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
        // behind a whole block zlib is at the end of a stream; in a block cut short it is not
        if self.off >= self.buf.len() && !self.cut { return self.next << 16; }
        (self.block << 16) | (self.off as u64 & 0xffff)
    }

    /// To a virtual offset (shrinkwrap's `seekpos`): the block is read at the next byte asked for.
    pub fn seek(&mut self, voff: u64) {
        self.block = (voff >> 16) & 0x0000_ffff_ffff_ffff;
        self.next = self.block;
        self.discard = (voff & 0xffff) as usize;
        self.loaded = false;
        self.done = false;
        self.ahead.clear();
        self.ahead_end = false;
        self.cut = false;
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
