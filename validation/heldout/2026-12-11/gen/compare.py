#!/usr/bin/env python3
"""Compare a run of the port with the expected output of the original, call by call.

  compare.py <expected dir> <run dir> [calls.tsv]  (step 2)

Each dir holds results.tsv (id, exit status, sha256 of the result file or ABSENT, lines, seconds)
and the result files <id>.txt. A call is IDENTICAL when
  * the exit status is zero in both or non-zero in both (error messages are not compared), and
  * the result file is absent in both, or present in both with the same bytes.
For every other call the first difference is printed: the line and column (1-based) of the
first differing byte, or which side lacks the file, or the two exit statuses.
Exit status: 0 if all calls are identical, 1 otherwise."""
import os, sys

def load(d):
    r = {}
    for l in open(os.path.join(d, "results.tsv")):
        t = l.rstrip("\n").split("\t")
        r[t[0]] = {"exit": int(t[1]), "sha": t[2]}
    return r

def first_diff(a, b):
    A = open(a, "rb").read(); B = open(b, "rb").read()
    if A == B: return None
    i = 0
    n = min(len(A), len(B))
    while i < n and A[i] == B[i]: i += 1
    line = A[:i].count(b"\n") + 1
    col = i - (A.rfind(b"\n", 0, i) + 1) + 1
    la = A.split(b"\n")[line - 1] if line - 1 < len(A.split(b"\n")) else b""
    lb = B.split(b"\n")[line - 1] if line - 1 < len(B.split(b"\n")) else b""
    na, nb = A.count(b"\n"), B.count(b"\n")
    return (f"first difference at byte {i} (line {line}, column {col}); sizes {len(A)} vs {len(B)}; "
            f"lines {na} vs {nb}\n      expected:{la[:300].decode(errors='replace')}\n      got:      {lb[:300].decode(errors='replace')}")

exp_d, run_d = sys.argv[1], sys.argv[2]
order = [l.split("\t")[0] for l in open(sys.argv[3])] if len(sys.argv) > 3 else None
E, R = load(exp_d), load(run_d)
ids = order or sorted(E)
same, diff = 0, []
for i in ids:
    if i not in E: continue
    if i not in R:
        diff.append((i, "not run")); continue
    e, r = E[i], R[i]
    why = []
    if (e["exit"] == 0) != (r["exit"] == 0):
        why.append(f"exit status {e['exit']} expected, {r['exit']} got")
    if (e["sha"] == "ABSENT") != (r["sha"] == "ABSENT"):
        why.append("result file " + ("absent in expected, present in run" if e["sha"] == "ABSENT" else "present in expected, absent in run"))
    elif e["sha"] != "ABSENT":
        d = first_diff(os.path.join(exp_d, i + ".txt"), os.path.join(run_d, i + ".txt"))
        if d: why.append(d)
    if why: diff.append((i, "; ".join(why)))
    else: same += 1
print(f"{run_d} vs {exp_d}: {same} of {same + len(diff)} calls identical, {len(diff)} different")
for i, w in diff:
    print(f"  DIFF {i}: {w}")
sys.exit(1 if diff else 0)
