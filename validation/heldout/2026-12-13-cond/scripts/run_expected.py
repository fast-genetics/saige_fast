#!/usr/bin/env python3
"""Run SAIGE 1.5.3 (one thread) on the calls of calls.tsv, in the SAIGE image.
   run_expected.py RUNNAME [regex] [parallel]
Outputs (all files of a call except SAIGE's scratch files) go to <vol>/expected/RUNNAME/<id>/, the log
(gzip) beside it, a table results.tsv with exit status, seconds and the files of every call."""
import os, sys, re, subprocess, time, hashlib, shutil, gzip
from concurrent.futures import ThreadPoolExecutor

RUN = sys.argv[1]
PAT = re.compile(sys.argv[2]) if len(sys.argv) > 2 else re.compile(".")
PAR = int(sys.argv[3]) if len(sys.argv) > 3 else 4
VOL = "$VOLDIR"
D = f"{VOL}/data"
SCRATCH = re.compile(r"(_P1Mat_Chunk_\d+\.bin|_P2Mat_Chunk_\d+\.bin|\.singleAssoc\.txt_temp)$")
ENV = dict(os.environ, RCPP_PARALLEL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OPENBLAS_CORETYPE="Haswell", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")

# two small input files (marker ids with an odd position, and a range, on chromosome 1), made once
if False:
    rows = [l.split("\t") for l in open(f"{D}/ex" + ".bim").read().splitlines()]
    open(f"{D}/ex.ids_c1.txt", "w").write("".join(r[1] + "\n" for r in rows if r[0] == "1" and int(r[3]) % 2 == 1))
    open(f"{D}/ex.ranges_c1.txt", "w").write("1\t1000\t9000\n")

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

calls = [l.rstrip("\n").split("\t") for l in open(os.environ.get("CALLS", "calls.tsv"))]
calls = [c for c in calls if PAT.search(c[0])]
OUTROOT = f"/tmp/out_{RUN}"; KEEP = f"{VOL}/expected/{RUN}"
os.makedirs(OUTROOT, exist_ok=True); os.makedirs(KEEP, exist_ok=True)

def one(c):
    cid, cat, kind, args = c
    od = f"{OUTROOT}/{cid}"; shutil.rmtree(od, ignore_errors=True); os.makedirs(od)
    if kind == "exact": args = args.replace(" --exact", "")
    a = args.replace("@D@", D).replace("@M@", f"{D}/models").replace("@G@", f"{D}/groups").replace("@O@", od).split()
    cmd = ["pixi", "run", "step2_SPAtests.R"] + a + ["--nThreads=1"]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd="/app", env=ENV, capture_output=True, timeout=1500)
        code, out = p.returncode, p.stdout + b"\n----STDERR----\n" + p.stderr
    except subprocess.TimeoutExpired:
        code, out = 124, b"timeout"
    secs = time.time() - t0
    files = []
    for fn in sorted(os.listdir(od)):
        fp = f"{od}/{fn}"
        scratch = bool(SCRATCH.search(fn))
        files.append((fn, os.path.getsize(fp), "scratch" if scratch else sha(fp)))
    kd = f"{KEEP}/{cid}"; os.makedirs(kd, exist_ok=True)
    for fn, sz, h in files:
        if h != "scratch": shutil.copy(f"{od}/{fn}", f"{kd}/{fn}")
    with gzip.open(f"{KEEP}/{cid}.log.gz", "wb") as f: f.write(out)
    shutil.rmtree(od, ignore_errors=True)
    return cid, code, secs, files

res = []
with ThreadPoolExecutor(PAR) as ex:
    for r in ex.map(one, calls):
        res.append(r); print(r[0], r[1], f"{r[2]:.0f}s", len(r[3]), "files", flush=True)
with open(f"{KEEP}/results.tsv", "w") as f:
    for cid, code, secs, files in res:
        f.write(f"{cid}\t{code}\t{secs:.1f}\t" + ";".join(f"{fn}:{sz}:{h}" for fn, sz, h in files) + "\n")
print("done", len(res))
