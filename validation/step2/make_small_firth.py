#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The fileset of the Firth cases of the bundled answer key (cases_small_firth.txt): the 240
people of tests/key/step12 (small.fam, pheno.txt), all markers on chromosome 1:

  make_small_firth.py <tests/key/step12> <output directory>

  firth.bed, .bim, .fam   1,100 common markers (fc_1 ... at positions 1,000 apart), then the
                          markers below (fs_..., from position 2,000,000), which are the ones
                          the Firth estimate finds hard
  special.txt             the IDs of the fs_ markers (for --idstoIncludeFile)
  special_nospan.txt      the same without the last three
  stop.bed, .bim, .fam    the first 1,010 common markers, a marker of heterozygotes only
                          (fs_allhet), one more common marker

The fs_ markers: carriers among the cases or the controls only (complete separation), one to
four carriers (the exact test), 30 per cent missing, a monomorphic marker, markers that
follow the trait closely, and last, as they may stop the run, genotypes equal to the binary
covariate x2 (in the span of the covariates: the adjusted genotypes are rounding errors).
Everything comes from Python's generator with a fixed seed, so the files are the same on
every machine.
"""
import os, random, shutil, sys

key, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
rng = random.Random(20261212)
# the samples in the order of the sample table (examples/sim_fileset.rs: families of four)
n = 240
ids = [f"f{i // 4 + 1}_{i % 4 + 1}" for i in range(n)]
ph = {}
with open(os.path.join(key, "pheno.txt")) as f:
    head = f.readline().split()
    for line in f:
        v = dict(zip(head, line.split()))
        ph[v["IID"]] = (float(v["x1"]), int(v["x2"]), int(v["y_binary"]))
x1 = [ph[s][0] for s in ids]
x2 = [ph[s][1] for s in ids]
y = [ph[s][2] for s in ids]
cases = [i for i in range(n) if y[i] == 1]
ctrls = [i for i in range(n) if y[i] == 0]

def carriers(idx, dose=1):
    g = [0] * n
    for i in idx: g[i] = dose
    return g

markers = []
for k in range(1100):
    f = 0.05 + 0.45 * rng.random()
    markers.append((f"fc_{k + 1}", 1000 * (k + 1), [(rng.random() < f) + (rng.random() < f) for _ in range(n)]))
special = [
    ("fs_x2y", [x2[i] * y[i] for i in range(n)]),
    ("fs_x1pos", [int(v > 0) for v in x1]),
    ("fs_sep_case8", carriers(cases[:8])),
    ("fs_sep_case3hom", carriers(cases[:3], 2)),
    ("fs_sep_ctrl8", carriers(ctrls[:8])),
    ("fs_allcases", list(y)),
    ("fs_allctrls", [1 - v for v in y]),
    ("fs_homcases", [2 * v for v in y]),
    ("fs_strong", [y[i] if rng.random() > 0.1 else 1 - y[i] for i in range(n)]),
    ("fs_enriched6", carriers(cases[10:15] + ctrls[:1])),
    ("fs_mac1_case", carriers(cases[20:21])),
    ("fs_mac1_ctrl", carriers(ctrls[20:21])),
    ("fs_mac2", carriers(rng.sample(range(n), 2))),
    ("fs_mac3", carriers(rng.sample(range(n), 3))),
    ("fs_mac4", carriers(rng.sample(range(n), 4))),
    ("fs_all2_but1", [2] * (n - 1) + [1]),
    ("fs_mono", [0] * n),
]
miss = [rng.random() < 0.3 for _ in range(n)]
special.append(("fs_miss30", [None if miss[i] else (rng.random() < 0.3) + (rng.random() < 0.3) for i in range(n)]))
# last, as they may stop the run: genotypes in the span of the covariates
special += [("fs_x2", x2), ("fs_2x2", [2 * v for v in x2]), ("fs_1mx2", [1 - v for v in x2])]
for j, (name, g) in enumerate(special):
    markers.append((name, 2000000 + 1000 * j, g))

bpm = (n + 3) // 4
def write(prefix, markers):
    bed = bytearray([0x6C, 0x1B, 0x01])
    bim = []
    for name, pos, g in markers:
        row = bytearray(bpm)
        for i, d in enumerate(g):
            # the dosage counts the first allele of the marker table: 2 -> 00, 1 -> 10, 0 -> 11, missing -> 01
            code = 0b01 if d is None else {2: 0b00, 1: 0b10, 0: 0b11}[d]
            row[i // 4] |= code << (2 * (i % 4))
        bed += row
        bim.append(f"1\t{name}\t0\t{pos}\tA\tG\n")
    with open(os.path.join(out, prefix + ".bed"), "wb") as f: f.write(bed)
    with open(os.path.join(out, prefix + ".bim"), "w") as f: f.writelines(bim)
    shutil.copy(os.path.join(key, "small.fam"), os.path.join(out, prefix + ".fam"))
write("firth", markers)
# a marker of heterozygotes only after the first 1,010 common markers: without covariates its
# adjusted genotypes are one value for everybody, and the Fisher matrix of the fit is singular
write("stop", markers[:1010] + [("fs_allhet", 1011000, [1] * n)] + markers[1010:1011])
with open(os.path.join(out, "special.txt"), "w") as f: f.writelines(name + "\n" for name, _ in special)
with open(os.path.join(out, "special_nospan.txt"), "w") as f: f.writelines(name + "\n" for name, _ in special[:-3])
print(f"{n} samples, {len(markers)} markers ({len(special)} special)")
