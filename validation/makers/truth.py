#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The related pairs a simulated cohort holds, from its pedigree file (simulate.py):
   truth.py PREFIX.pedigree.tsv OUT.tsv
One line per pair with a common ancestor in the pedigree, or a copy: the two IDs (the one
with the smaller number first) and the expected value of the relationship matrix, which is
twice the kinship coefficient: 1 for copies, 0.5 for parent and child and for full siblings,
0.25 for grandparent and grandchild and for uncle or aunt, 0.125 for first cousins."""
import sys
from collections import defaultdict

rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
fam = defaultdict(list)
par, copy_of = {}, {}
for i, f, fa, mo, c in rows:
    if c != "0":
        copy_of[i] = c
    if f != "-":
        fam[f].append(i); par[i] = (fa, mo)
num = lambda s: int(s[2:])
pairs = {}
for f, members in fam.items():
    # parents before children
    order, seen = [], set()
    while len(order) < len(members):
        for i in members:
            if i not in seen and all(p == "0" or p in seen for p in par[i]):
                order.append(i); seen.add(i)
    phi = {}
    for a, i in enumerate(order):
        fa, mo = par[i]
        phi[i, i] = 0.5 * (1 + (phi.get((fa, mo), 0.0) if fa != "0" and mo != "0" else 0.0))
        for j in order[:a]:
            v = 0.5 * ((phi.get((fa, j), 0.0) if fa != "0" else 0.0) + (phi.get((mo, j), 0.0) if mo != "0" else 0.0))
            phi[i, j] = phi[j, i] = v
    for a, i in enumerate(order):
        for j in order[:a]:
            if phi[i, j] > 0:
                pairs[tuple(sorted((i, j), key=num))] = 2 * phi[i, j]
# a copy has the relatives of the one it copies, and is that one's copy
rel = defaultdict(dict)
for (i, j), v in pairs.items():
    rel[i][j] = v; rel[j][i] = v
for c, o in copy_of.items():
    pairs[tuple(sorted((c, o), key=num))] = 1.0
    for j, v in rel[o].items():
        pairs[tuple(sorted((c, j), key=num))] = v
with open(sys.argv[2], "w") as out:
    out.write("id1\tid2\texpected\n")
    for (i, j), v in sorted(pairs.items(), key=lambda kv: (num(kv[0][0]), num(kv[0][1]))):
        out.write(f"{i}\t{j}\t{v:g}\n")
