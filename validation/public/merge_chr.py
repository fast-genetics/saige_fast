#!/usr/bin/env python3
"""The 22 per-chromosome PLINK filesets PREFIX<chr>.bed/.bim/.fam (same individuals, same
order) as one fileset: the genotypes and the variant tables one after the other.

  merge_chr.py PREFIX OUT [FIRST LAST]"""
import shutil, sys
prefix, out = sys.argv[1], sys.argv[2]
first, last = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (1, 22)
fam = open(f"{prefix}{first}.fam").read()
with open(out + ".bed", "wb") as bed, open(out + ".bim", "w") as bim:
    bed.write(bytes([0x6c, 0x1b, 0x01]))
    for c in range(first, last + 1):
        assert open(f"{prefix}{c}.fam").read() == fam, f"chromosome {c} has other individuals"
        with open(f"{prefix}{c}.bed", "rb") as f:
            assert f.read(3) == bytes([0x6c, 0x1b, 0x01])
            shutil.copyfileobj(f, bed, 1 << 24)
        with open(f"{prefix}{c}.bim") as f:
            shutil.copyfileobj(f, bim, 1 << 24)
open(out + ".fam", "w").write(fam)
