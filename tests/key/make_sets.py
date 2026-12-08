#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Small PLINK filesets for the answer key, made from a seed with Python's own generator
(only random.Random.random(), which gives the same numbers in every Python 3).

Each set has unrelated people, families (parents with children, so parent-child and sibling
pairs), duplicated people, missing genotypes, and markers that sit on SAIGE's edges: no
variation, all missing, missing above the limit, and a frequency exactly at the lower limit.

  python3 make_sets.py <output directory>
"""
import os
import random
import sys


def missed_pair(n):
    """The pair SAIGE's loop over all pairs never reaches (from 0)."""
    k = n * (n - 1) // 2 - 1
    i, j = k // n, k % n
    if j <= i:
        i, j = n - i - 2, n - j - 1
    return i, j


def make(out, name, n, m, seed, fam=0.4, missing=0.01, dup_at_missed=False, ids="plain", sep=" ", last_newline=True):
    r = random.Random(seed)
    u = r.random
    # who is who: founders, then families of two parents and two children, then duplicates
    kind = [None] * n            # ("founder",) | ("child", pa, ma) | ("dup", of)
    order = list(range(n))
    for i in range(n - 1, 0, -1):           # a shuffle from random() alone
        j = int(u() * (i + 1))
        order[i], order[j] = order[j], order[i]
    reserved = set()
    if dup_at_missed and n >= 2:
        a, b = missed_pair(n)
        reserved = {a, b}
        order = [x for x in order if x not in reserved]
    n_fam = int(len(order) * fam) // 4
    pos = 0
    for _ in range(n_fam):
        pa, ma, c1, c2 = order[pos:pos + 4]
        pos += 4
        kind[pa] = ("founder",); kind[ma] = ("founder",)
        kind[c1] = ("child", pa, ma); kind[c2] = ("child", pa, ma)
    rest = order[pos:]
    n_dup = len(rest) // 12
    for k, x in enumerate(rest):
        if k < n_dup and len(rest) > 2 * n_dup:
            kind[x] = ("dup", rest[n_dup + k])
        else:
            kind[x] = ("founder",)
    if reserved:
        a, b = sorted(reserved)
        kind[a] = ("founder",); kind[b] = ("dup", a)
    # markers
    bpl = (n + 3) // 4
    code = {2: 0, 1: 2, 0: 3, None: 1}      # dosage of the first allele -> the two bits
    rows = []
    for l in range(m):
        special = None
        if m >= 200:
            special = {7: "mono0", 19: "mono2", 31: "allmiss", 43: "highmiss", 59: "edge", 71: "edgehigh", 83: "half"}.get(l % 97 if l < 97 else -1)
        p = 0.02 + 0.48 * u() if u() < 0.85 else 0.001 + 0.02 * u()
        if u() < 0.5:
            p = 1 - p
        hap = [[0, 0] for _ in range(n)]
        for i in range(n):
            if kind[i][0] == "founder":
                hap[i] = [1 if u() < p else 0, 1 if u() < p else 0]
        for i in range(n):
            if kind[i][0] == "child":
                _, pa, ma = kind[i]
                hap[i] = [hap[pa][0 if u() < 0.5 else 1], hap[ma][0 if u() < 0.5 else 1]]
        for i in range(n):
            if kind[i][0] == "dup":
                hap[i] = list(hap[kind[i][1]])
        g = [h[0] + h[1] for h in hap]
        miss_rate = missing
        if special == "mono0": g = [0] * n
        elif special == "mono2": g = [2] * n
        elif special == "allmiss": miss_rate = 1.1
        elif special == "highmiss": miss_rate = 0.3
        elif special == "edge":           # the first allele in exactly 1% of the chromosomes, when 2n/100 is whole
            g = [0] * n
            for c in range(max(1, (2 * n) // 100)): g[(c * 7) % n] += 1
            miss_rate = 0
        elif special == "edgehigh":       # and in exactly 99%
            g = [2] * n
            for c in range(max(1, (2 * n) // 100)): g[(c * 5) % n] -= 1
            miss_rate = 0
        elif special == "half":           # heavy missingness just under the limit, fill of 1
            miss_rate = 0.14
        g = [None if u() < miss_rate else x for x in g]
        row = bytearray(bpl)
        for i, x in enumerate(g):
            row[i // 4] |= code[x] << (2 * (i % 4))
        rows.append(bytes(row))
    with open(os.path.join(out, name + ".bed"), "wb") as f:
        f.write(bytes([0x6c, 0x1b, 0x01]))
        for row in rows: f.write(row)
    with open(os.path.join(out, name + ".bim"), "w") as f:
        lines = [sep.join([str(1 + l * 22 // m), f"rs{l + 1}", "0", str(1000 + 100 * l), "A", "G"]) for l in range(m)]
        f.write("\n".join(lines) + ("\n" if last_newline else ""))
    with open(os.path.join(out, name + ".fam"), "w") as f:
        lines = []
        for i in range(n):
            if ids == "plain": fid, iid = f"F{i + 1}", f"I{i + 1}"
            elif ids == "same": fid, iid = f"S{i + 1}", f"S{i + 1}"
            else: fid, iid = f"fam_{i % 7}", f"id-{i + 1}.x_{(i * 37) % 101}"
            lines.append(sep.join([fid, iid, "0", "0", str(1 + i % 2), "-9"]))
        f.write("\n".join(lines) + ("\n" if last_newline else ""))


SETS = [
    # name, n, m, seed, extras
    ("n2", 2, 300, 11, dict(dup_at_missed=True)),
    ("n3", 3, 300, 12, dict(dup_at_missed=True)),
    ("n4", 4, 300, 13, dict(dup_at_missed=True)),
    ("n5", 5, 300, 14, dict(dup_at_missed=True)),
    ("n8", 8, 400, 15, dict(dup_at_missed=True)),
    ("n9", 9, 400, 16, dict(dup_at_missed=True)),
    ("n33", 33, 600, 17, dict(ids="same")),
    ("n50", 50, 1500, 18, dict(missing=0.0)),
    ("n100", 100, 3000, 19, dict(missing=0.02, sep="\t")),
    ("n101", 101, 2500, 20, dict(missing=0.05, dup_at_missed=True, ids="odd")),
    ("n200", 200, 2500, 21, dict(missing=0.10, fam=0.7)),
    ("n257", 257, 2500, 22, dict(missing=0.02, fam=0.2)),
    ("n600", 600, 4000, 23, dict(missing=0.01, fam=0.5, dup_at_missed=True)),
    ("n64nonl", 64, 500, 24, dict(last_newline=False)),
    ("n150unrel", 150, 2000, 25, dict(fam=0.0, missing=0.0)),
]

if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for name, n, m, seed, extra in SETS:
        make(out, name, n, m, seed, **extra)
    print(len(SETS), "sets written to", out)
