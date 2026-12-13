#!/usr/bin/env python3
"""Check that expected/run1/<call>/<file>.gz decompresses to the bytes whose SHA-256 manifest.tsv
records for that call and file. Run from the held-out folder."""
import gzip, hashlib, os, sys

ok = bad = missing = 0
for line in open("manifest.tsv"):
    if not line.startswith("call\t"):
        continue
    f = line.rstrip("\n").split("\t")
    call = f[1]
    for item in f[7].split(";") if len(f) > 7 and f[7] else []:
        name, h = item.split("=")
        p = os.path.join("expected", "run1", call, name + ".gz")
        if not os.path.exists(p):
            missing += 1
            print("missing", p)
            continue
        if hashlib.sha256(gzip.decompress(open(p, "rb").read())).hexdigest() == h:
            ok += 1
        else:
            bad += 1
            print("differs", p)
print(f"ok {ok}, differ {bad}, missing {missing}")
sys.exit(1 if bad or missing else 0)
