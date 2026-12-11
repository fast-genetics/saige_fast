#!/usr/bin/env python3
"""Derived inputs of the step 2 calls, made from SAIGE's step 1 files and the sparse matrices (run in job B2):
  model/<m>.vr1col.txt   the first column of the ratio file only (no row names)
  model/<m>.vr_nosparse.txt, .vr_sparseonly.txt   the rows 'null'/'null_noXadj' only, the rows 'sparse' only
  model/qFc.vr_trunc.txt  the ratio file of qFc without its last categorical row of each kind
  model/empty.vr.txt      an empty file
  in/sp_dup.ids.txt       the ID file of matrix a with the second ID replaced by the first
  in/sp_unk.ids.txt       the ID file with every ID changed to one that is in no file
  in/sp_blank.ids.txt     the ID file with a blank line after the 10th ID
  in/sp_trunc.mtx         matrix a cut at half its size
  in/sp_empty.mtx         an empty file
  in/sp_shift.mtx         matrix a with a header that says 1005 x 1005
usage: derive_inputs.py <set dir>"""
import os, sys
S = sys.argv[1]
M = os.path.join(S, "model"); I = os.path.join(S, "in")
for m in ("qF", "bF", "qFc", "bFc", "qP", "bP"):
    p = os.path.join(M, m + ".varianceRatio.txt")
    if not os.path.exists(p): print("missing", p); continue
    lines = open(p).read().splitlines()
    rows = [l.split() for l in lines]
    open(os.path.join(M, m + ".vr1col.txt"), "w").write("\n".join(r[0] for r in rows) + "\n")
    open(os.path.join(M, m + ".vr_nosparse.txt"), "w").write("".join(l + "\n" for l, r in zip(lines, rows) if r[1] != "sparse"))
    open(os.path.join(M, m + ".vr_sparseonly.txt"), "w").write("".join(l + "\n" for l, r in zip(lines, rows) if r[1] == "sparse"))
    if m == "qFc":
        keep = []
        for kind in ("null", "sparse", "null_noXadj"):
            kk = [l for l, r in zip(lines, rows) if r[1] == kind]
            keep += kk[:-1] if len(kk) > 1 else kk
        open(os.path.join(M, "qFc.vr_trunc.txt"), "w").write("".join(l + "\n" for l in keep))
open(os.path.join(M, "empty.vr.txt"), "w").close()
ids = open(os.path.join(I, "sp_a.ids.txt")).read().split("\n")
if ids[-1] == "": ids = ids[:-1]
d = list(ids); d[1] = d[0]
open(os.path.join(I, "sp_dup.ids.txt"), "w").write("\n".join(d) + "\n")
open(os.path.join(I, "sp_unk.ids.txt"), "w").write("".join(f"nobody{i}\n" for i in range(len(ids))))
b = list(ids); b.insert(10, "")
open(os.path.join(I, "sp_blank.ids.txt"), "w").write("\n".join(b) + "\n")
t = open(os.path.join(I, "sp_a.mtx"), "rb").read()
open(os.path.join(I, "sp_trunc.mtx"), "wb").write(t[: len(t) // 2])
open(os.path.join(I, "sp_empty.mtx"), "wb").close()
L = t.decode().split("\n")
k = [i for i, l in enumerate(L) if not l.startswith("%")][0]
f = L[k].split(); f[0] = str(int(f[0]) + 5); f[1] = str(int(f[1]) + 5); L[k] = " ".join(f)
open(os.path.join(I, "sp_shift.mtx"), "w").write("\n".join(L))
print("derived inputs written")
