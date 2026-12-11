#!/usr/bin/env python3
"""Compare a run of step 1 with the expected output of the original, call by call.

  compare1.py <expected dir> <run dir> [calls1.tsv]

Each dir holds model/<id>.rda, model/<id>.varianceRatio.txt (as written) and results1.tsv. A call is IDENTICAL when
  * the exit status is zero in both or non-zero in both (error messages are not compared),
  * the variance ratio file is absent in both, or present in both with the same bytes,
  * the model file is absent in both, or present in both and its serialization is the same: the level of agreement is
    printed as  bytes  (the file as written is the same),  stream  (the gunzipped serialization is the same, the gzip
    container differs) or, when neither holds, the model is compared object by object with compare_rda.R (run it where
    R is: `--rda-report <file>` takes its output per call as lines 'id<TAB>SAME|DIFF ...').
Other files written next to them (the log, the markers' result file) are listed, not compared.
For every other call the first difference is printed: the position of the first differing byte (and line, for the
ratio file), or which side lacks a file, or the two exit statuses.
Exit status: 0 if all calls are identical, 1 otherwise."""
import gzip, os, sys

def load(d):
    r = {}
    for l in open(os.path.join(d, "results1.tsv")):
        t = l.rstrip("\n").split("\t")
        r[t[0]] = {"exit": int(t[1]), "ratio": t[2], "rda": t[3], "stream": t[4], "others": t[5] if len(t) > 5 else ""}
    return r

def first_diff_bytes(A, B):
    n = min(len(A), len(B)); i = 0
    while i < n and A[i] == B[i]: i += 1
    line = A[:i].count(b"\n") + 1
    return f"first difference at byte {i} (line {line}); sizes {len(A)} vs {len(B)}"

def first_diff_text(a, b):
    A, B = open(a, "rb").read(), open(b, "rb").read()
    if A == B: return None
    i = 0
    n = min(len(A), len(B))
    while i < n and A[i] == B[i]: i += 1
    line = A[:i].count(b"\n") + 1
    la = A.split(b"\n")[line - 1] if line - 1 < len(A.split(b"\n")) else b""
    lb = B.split(b"\n")[line - 1] if line - 1 < len(B.split(b"\n")) else b""
    return f"ratio file: first difference at byte {i} (line {line}); sizes {len(A)} vs {len(B)}\n      expected:{la[:200].decode(errors='replace')}\n      got:      {lb[:200].decode(errors='replace')}"

args = sys.argv[1:]
rep = {}
if "--rda-report" in args:
    k = args.index("--rda-report")
    for l in open(args[k + 1]):
        t = l.rstrip("\n").split("\t", 1)
        if len(t) == 2: rep[t[0]] = t[1]
    del args[k:k + 2]
exp_d, run_d = args[0], args[1]
order = [l.split("\t")[0] for l in open(args[2])] if len(args) > 2 else None
E, R = load(exp_d), load(run_d)
ids = order or sorted(E)
same, diff, levels = 0, [], {"bytes": 0, "stream": 0, "objects": 0, "none": 0}
for i in ids:
    if i not in E: continue
    if i not in R:
        diff.append((i, "not run")); continue
    e, r = E[i], R[i]
    why = []
    if (e["exit"] == 0) != (r["exit"] == 0):
        why.append(f"exit status {e['exit']} expected, {r['exit']} got")
    if (e["ratio"] == "ABSENT") != (r["ratio"] == "ABSENT"):
        why.append("ratio file " + ("absent in expected, present in run" if e["ratio"] == "ABSENT" else "present in expected, absent in run"))
    elif e["ratio"] != "ABSENT" and e["ratio"] != r["ratio"]:
        why.append(first_diff_text(os.path.join(exp_d, "model", i + ".varianceRatio.txt"), os.path.join(run_d, "model", i + ".varianceRatio.txt")) or "ratio file differs")
    if (e["rda"] == "ABSENT") != (r["rda"] == "ABSENT"):
        why.append("model file " + ("absent in expected, present in run" if e["rda"] == "ABSENT" else "present in expected, absent in run"))
    elif e["rda"] != "ABSENT":
        if e["rda"] == r["rda"]: levels["bytes"] += 1
        elif e["stream"] == r["stream"]: levels["stream"] += 1
        else:
            ex = os.path.join(exp_d, "model", i + ".rda"); ru = os.path.join(run_d, "model", i + ".rda")
            msg = first_diff_bytes(gzip.open(ex).read(), gzip.open(ru).read())
            if rep.get(i, "").startswith("SAME"): levels["objects"] += 1
            else: why.append(f"model file: serialization differs ({msg}); objects: {rep.get(i, 'not compared')}")
    if why: diff.append((i, "; ".join(why)))
    else: same += 1
print(f"{run_d} vs {exp_d}: {same} of {same + len(diff)} calls identical, {len(diff)} different")
print("model files that agree at level: " + ", ".join(f"{k} {v}" for k, v in levels.items() if k != "none"))
for i, w in diff:
    print(f"  DIFF {i}: {w}")
sys.exit(1 if diff else 0)
