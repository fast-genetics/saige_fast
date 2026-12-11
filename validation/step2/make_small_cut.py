#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Files that were cut short, and a VCF record without an alternative allele, from the VCF and
SAV files of the bundled answer key (tests/key/step12/fmt), for cases_small_cut.txt:

  make_small_cut.py <directory of make_small_formats.sh> <output directory>

Needs bgzip and tabix on the PATH (for the one file that is written anew). Every cut file gets
a copy of the index of the whole file, as a file has that lost its end in a transfer.

  d_cut30.vcf.gz, d_cut60.vcf.gz   the first 30 and 60 percent of the bytes (inside a BGZF block)
  d_cutblock.vcf.gz                cut between two BGZF blocks
  d_cuttrailer.vcf.gz              cut inside the checksum that ends a BGZF block
  d_cuthdr.vcf.gz                  cut inside the first BGZF block, which holds the header
  d_cut30.sav, d_cut60.sav         the first 30 and 60 percent of the bytes
  d_cutframe.sav                   cut between two zstd frames
  d_cuthdr.sav                     cut inside the first zstd frame, which holds the header
  g_altdot.vcf.gz                  the hard calls; the ALT of the sixth record of chromosome 1 is "."
"""
import gzip, os, shutil, subprocess, sys

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)

def cut(name, new, data, n, index):
    with open(os.path.join(out, new + name), "wb") as f:
        f.write(data[:n])
    shutil.copy(os.path.join(src, "d" + name + index), os.path.join(out, new + name + index))
    print(f"{new + name}: {n} of {len(data)} bytes")

# the VCF: the places of its BGZF blocks from the sizes in their headers
v = open(os.path.join(src, "d.vcf.gz"), "rb").read()
blocks, p = [], 0
while p < len(v):
    assert v[p:p + 4] == b"\x1f\x8b\x08\x04" and v[p + 12:p + 14] == b"BC", "not a BGZF block"
    size = int.from_bytes(v[p + 16:p + 18], "little") + 1
    blocks.append((p, size))
    p += size
middle = blocks[len(blocks) // 2]
cut(".vcf.gz", "d_cut30", v, int(len(v) * 0.3), ".csi")
cut(".vcf.gz", "d_cut60", v, int(len(v) * 0.6), ".csi")
cut(".vcf.gz", "d_cutblock", v, middle[0], ".csi")
cut(".vcf.gz", "d_cuttrailer", v, middle[0] - 5, ".csi")
cut(".vcf.gz", "d_cuthdr", v, 300, ".csi")

# the SAV file: a zstd frame starts with four fixed bytes
s = open(os.path.join(src, "d.sav"), "rb").read()
frames, p = [], s.find(b"\x28\xb5\x2f\xfd")
while p >= 0:
    frames.append(p)
    p = s.find(b"\x28\xb5\x2f\xfd", p + 4)
cut(".sav", "d_cut30", s, int(len(s) * 0.3), ".s1r")
cut(".sav", "d_cut60", s, int(len(s) * 0.6), ".s1r")
cut(".sav", "d_cutframe", s, frames[len(frames) // 2], ".s1r")
cut(".sav", "d_cuthdr", s, 40, ".s1r")

# a record without an alternative allele among the hard calls
lines = gzip.open(os.path.join(src, "g.vcf.gz"), "rb").read().split(b"\n")
seen = 0
for i, line in enumerate(lines):
    if line.startswith(b"#") or not line:
        continue
    cols = line.split(b"\t", 5)
    if cols[0] == b"1":
        seen += 1
        if seen == 6:
            cols[4] = b"."
            lines[i] = b"\t".join(cols)
            print("g_altdot.vcf.gz: ALT of", cols[0].decode() + ":" + cols[1].decode(), "is now .")
            break
plain = os.path.join(out, "g_altdot.vcf")
with open(plain, "wb") as f:
    f.write(b"\n".join(lines))
subprocess.run(["bgzip", "-f", plain], check=True)
subprocess.run(["tabix", "-f", "-C", "-p", "vcf", plain + ".gz"], check=True)
