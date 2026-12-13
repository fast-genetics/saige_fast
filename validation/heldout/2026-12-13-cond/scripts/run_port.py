#!/usr/bin/env python3
"""Run the tool under review on the calls of calls.tsv (to be run in a container job job, in any image).
   run_port.py BINARY RESULT_DIR THREADS DATA_DIR [regex] [parallel]
For every call, the files the tool writes go to RESULT_DIR/<id>/ and its exit status to RESULT_DIR/exit.tsv; the
standard output and error to RESULT_DIR/<id>.log.gz.  Then compare with compare.py."""
import os, sys, re, subprocess, time, gzip, shutil
from concurrent.futures import ThreadPoolExecutor

BIN, RES, THR, D = sys.argv[1:5]
PAT = re.compile(sys.argv[5]) if len(sys.argv) > 5 else re.compile(".")
PAR = int(sys.argv[6]) if len(sys.argv) > 6 else 2
os.makedirs(RES, exist_ok=True)
calls = [l.rstrip("\n").split("\t") for l in open(os.environ.get("CALLS", "calls.tsv"))]
calls = [c for c in calls if PAT.search(c[0])]
env = dict(os.environ, R_LIBS_USER="/nonexistent")

def one(c):
    cid, cat, kind, args = c
    od = f"{RES}/{cid}"; shutil.rmtree(od, ignore_errors=True); os.makedirs(od)
    a = args.replace("@D@", D).replace("@M@", f"{D}/models").replace("@G@", f"{D}/groups").replace("@O@", od).split()
    t0 = time.time()
    try:
        p = subprocess.run([BIN, "SPAtests"] + a + [f"--nThreads={THR}"], env=env, capture_output=True, timeout=3000)
        code, out = p.returncode, p.stdout + b"\n----STDERR----\n" + p.stderr
    except subprocess.TimeoutExpired:
        code, out = 124, b"timeout"
    with gzip.open(f"{RES}/{cid}.log.gz", "wb") as f: f.write(out)
    return cid, code, time.time() - t0

with ThreadPoolExecutor(PAR) as ex, open(f"{RES}/exit.tsv", "w") as ef:
    for cid, code, secs in ex.map(one, calls):
        ef.write(f"{cid}\t{code}\t{secs:.1f}\n"); ef.flush()
        print(cid, code, f"{secs:.0f}s", flush=True)
