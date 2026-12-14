#!/usr/bin/env python3
"""Build manifest.tsv from calls.tsv, two runs of SAIGE (expected/run1, expected/run2) and the data directory.
   build_manifest.py DATADIR EXPECTED_DIR OUT_MANIFEST
A call enters the manifest when SAIGE gave the same exit status and the same set of files in both runs, and every file is
byte for byte the same, EXCEPT that res.txt may differ in some rows only (same header, same number of lines, same MarkerID in every
line): the call is then kept and the MarkerIDs of the differing rows are recorded as "SAIGE not repeatable" (column 9)."""
import sys, os, re, hashlib

data, exp, out = sys.argv[1], sys.argv[2], sys.argv[3]
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def load(run):
    r = {}
    for l in open(f"{exp}/{run}/results.tsv"):
        cid, code, secs, files = l.rstrip("\n").split("\t")
        fl = {}
        for it in files.split(";"):
            if not it: continue
            fn, sz, h = it.rsplit(":", 2)
            if h != "scratch": fl[fn] = h
        r[cid] = (int(code), fl)
    return r
r1, r2 = load("run1"), load("run2")
calls = [l.rstrip("\n").split("\t") for l in open("calls.tsv")]
def rowdiff(cid, fn):
    """keys (first three columns joined by |) of the rows of fn that differ between the two runs; None if the files differ otherwise"""
    a = open(f"{exp}/run1/{cid}/{fn}", "rb").read().split(b"\n")
    b = open(f"{exp}/run2/{cid}/{fn}", "rb").read().split(b"\n")
    if len(a) != len(b) or a[0] != b[0]: return None
    bad = []
    for x, y in zip(a[1:], b[1:]):
        if x == y: continue
        fx, fy = x.decode().split("\t"), y.decode().split("\t")
        if len(fx) != len(fy) or fx[:3] != fy[:3]: return None
        bad.append("|".join(fx[:3]))
    return bad

rows = [["#format", "saige_fast held-out set for conditioning in the set tests (--condition with --groupFile), manifest version 1"],
        ["#compared", "per call: exit status zero or not; the set of files SAIGE writes next to --SAIGEOutputFile; every file byte for byte, except the rows listed in column 9 (file:key, key = the first three columns joined by |; res.txt or res.txt.singleAssoc.txt) (SAIGE not repeatable: SAIGE's own two runs differed there), which the port must name in a Note line. Standard output and error are not compared. kind refuse: only a non-zero exit of the port. kind exact: SAIGE was run without --exact; the port must stop at the first test SAIGE's code leaves unset in the conditional approximation; for corrections 2 and 3 SAIGE's bytes."],
        ["#original", "SAIGE 1.5.3, pinned image docker.io/wzhou88/saige sha256:0354ffa5953e3869663a7c07ecff77184ed49edc8d992192946c9ac4fe255528, run as: pixi run step2_SPAtests.R <arguments> --nThreads=1, with RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell"]]
for run in ("run1", "run2"): rows.append([f"#cpu_{run}", open(f"{exp}/{run}/cpu.txt").read().strip()])
for l in open(f"{exp}/executable.txt").read().splitlines(): rows.append(["#executable", l])
used = set()
for cid, cat, kind, args in calls:
    for m in re.finditer(r"@([DMG])@/(\S+)", args):
        used.add({"D": "", "M": "models/", "G": "groups/"}[m.group(1)] + m.group(2))
allfiles = []
for root, _, files in os.walk(data):
    for fn in files: allfiles.append(os.path.relpath(os.path.join(root, fn), data))
inputs = {}
for rel in sorted(allfiles):
    if rel.endswith(".log") or rel.endswith("data.sha256") or rel.endswith("step1.log") or "_r2" in rel: continue
    inputs[rel] = sha(os.path.join(data, rel))
for rel, h in inputs.items(): rows.append(["input", rel, h, str(os.path.getsize(os.path.join(data, rel)))])
n = dict(compare=0, refuse=0, exact=0, nonrep=0); nexc = 0
for cid, cat, kind, args in calls:
    reason = None; nonrep = []
    if cid not in r1 or cid not in r2: reason = "missing in a run"
    elif r1[cid][0] != r2[cid][0]: reason = "exit status differs between SAIGE's two runs"
    elif set(r1[cid][1]) != set(r2[cid][1]): reason = "set of files differs between SAIGE's two runs"
    elif r1[cid][0] == 124: reason = "timeout"
    else:
        for fn in r1[cid][1]:
            if r1[cid][1][fn] != r2[cid][1][fn]:
                d = rowdiff(cid, fn) if fn in ("res.txt", "res.txt.singleAssoc.txt") else None
                if d is None: reason = f"{fn} differs between SAIGE's two runs (not in single rows)"
                else: nonrep += [fn + ":" + k for k in d]
    if reason:
        rows.append(["excluded", cid, cat, kind, reason]); nexc += 1; continue
    code, fl = r1[cid]
    want = []
    for a, b in re.findall(r"@([DMG])@/(\S+)", args): want.append({"D": "", "M": "models/", "G": "groups/"}[a] + b)
    got = sorted({k for k in inputs for x in want if k == x or k.startswith(x + ".")})
    outs = ";".join(f"{fn}={h}" for fn, h in sorted(fl.items()))
    rows.append(["call", cid, cat, kind, "0" if code == 0 else "nonzero", args, ",".join(got), outs, ",".join(nonrep)])
    n[kind] += 1
    if nonrep: n["nonrep"] += 1
with open(out, "w") as f:
    for r in rows: f.write("\t".join(r) + "\n")
print(n, nexc, "excluded;", len(inputs), "inputs")
