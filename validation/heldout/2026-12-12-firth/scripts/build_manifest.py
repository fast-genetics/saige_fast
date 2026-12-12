#!/usr/bin/env python3
"""Build manifest.tsv from calls.tsv, two runs of SAIGE (expected/run1, expected/run2) and the data directory.
   build_manifest.py DATADIR EXPECTED_DIR OUT_MANIFEST [excluded_by_hand.tsv]
A call enters the manifest only when SAIGE gave the same exit status and the same files, byte for byte, in both runs."""
import sys, os, re, hashlib, json

data, exp, out = sys.argv[1], sys.argv[2], sys.argv[3]
hand = {}
if len(sys.argv) > 4:
    for l in open(sys.argv[4]):
        p = l.rstrip("\n").split("\t")
        if len(p) >= 2: hand[p[0]] = p[1]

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

rows = []
rows.append(["#format", "saige_fast held-out set for the Firth estimate of step 2 (--is_Firth_beta, --pCutoffforFirth), manifest version 1"])
rows.append(["#compared", "per call: exit status zero or not; the set of output files that SAIGE writes (not its scratch files _P1Mat_Chunk_*.bin, _P2Mat_Chunk_*.bin, .singleAssoc.txt_temp); every such file byte for byte. Standard output and standard error are NOT compared, and not hashed (they hold times and paths); error message texts are not claimed identical. Calls of kind refuse: only a non-zero exit of the port."])
rows.append(["#original", "SAIGE 1.5.3, pinned image docker.io/wzhou88/saige sha256:0354ffa5953e3869663a7c07ecff77184ed49edc8d992192946c9ac4fe255528 (container/original/saige_1.5.3.def), run as: pixi run step2_SPAtests.R <arguments> --nThreads=1, with RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell"])
for run in ("run1", "run2"):
    rows.append([f"#cpu_{run}", open(f"{exp}/{run}/cpu.txt").read().strip()])
if os.path.exists(f"{exp}/executable.txt"):
    for l in open(f"{exp}/executable.txt").read().splitlines():
        rows.append(["#executable", l])
# inputs
used = set()
for cid, cat, kind, args in calls:
    for m in re.finditer(r"@([DMG])@/(\S+)", args):
        base = {"D": "", "M": "models/", "G": "groups/"}[m.group(1)]
        used.add(base + m.group(2))
allfiles = []
for root, _, files in os.walk(data):
    for fn in files:
        p = os.path.join(root, fn)
        allfiles.append(os.path.relpath(p, data))
inputs = {}
for rel in sorted(allfiles):
    if rel.endswith(".log") or rel.endswith("data.sha256") or rel.startswith("models/") and rel.endswith("step1.log"): continue
    inputs[rel] = sha(os.path.join(data, rel))
for rel, h in inputs.items():
    rows.append(["input", rel, h, str(os.path.getsize(os.path.join(data, rel)))])
ncomp = nref = nexc = 0
for cid, cat, kind, args in calls:
    reason = hand.get(cid)
    if cid not in r1 or cid not in r2: reason = reason or "missing in a run"
    elif r1[cid] != r2[cid]: reason = reason or "SAIGE differs between its two runs"
    elif r1[cid][0] == 124: reason = reason or "timeout"
    if reason:
        rows.append(["excluded", cid, cat, kind, reason]); nexc += 1
        continue
    code, fl = r1[cid]
    refs = sorted(u for u in re.findall(r"@([DMG])@/(\S+)", args))
    refs = ",".join({"D": "", "M": "models/", "G": "groups/"}[a] + b for a, b in refs)
    want = [x for x in refs.split(",") if x]
    got = sorted({k for k in inputs for x in want if k == x or k.startswith(x + ".")})
    refs = ",".join(got)
    outs = ";".join(f"{fn}={h}" for fn, h in sorted(fl.items()))
    rows.append(["call", cid, cat, kind, "0" if code == 0 else "nonzero", args, refs, outs])
    if kind == "compare": ncomp += 1
    else: nref += 1
with open(out, "w") as f:
    for r in rows: f.write("\t".join(r) + "\n")
print(f"{ncomp} compared calls, {nref} refused calls, {nexc} excluded, {len(inputs)} inputs")
