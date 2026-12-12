#!/usr/bin/env python3
"""Compare the output of a tool with the manifest of the held-out set.
   compare.py manifest.tsv RESULT_DIR [EXPECTED_DIR]
RESULT_DIR holds, for every call, a directory <id>/ with the files the tool wrote, and exit.tsv (id TAB exit status).
EXPECTED_DIR (the files SAIGE wrote, expected/run1) is used to say WHERE the first difference is; without it the
comparison is by SHA-256 only.  Prints, for every call that differs, the first difference with its position, and
a summary.  Exit status 0 only if every call is identical.
   compare.py --selftest manifest.tsv EXPECTED_DIR   (changes one byte of one expected file in a copy and shows that it is reported)"""
import sys, os, hashlib, shutil, tempfile, subprocess

SCRATCH = ("_P1Mat_Chunk_", "_P2Mat_Chunk_")
def is_scratch(fn):
    return any(s in fn for s in SCRATCH) and fn.endswith(".bin") or fn.endswith(".singleAssoc.txt_temp")

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

def first_diff(a, b):
    """position of the first differing byte of two files, with line, column and the text around it"""
    x, y = open(a, "rb").read(), open(b, "rb").read()
    n = min(len(x), len(y))
    i = next((k for k in range(n) if x[k] != y[k]), n)
    line = x.count(b"\n", 0, i) + 1
    col = i - (x.rfind(b"\n", 0, i) + 1) + 1
    ls = x.rfind(b"\n", 0, i) + 1
    le = x.find(b"\n", i); le = len(x) if le < 0 else le
    ys = y.rfind(b"\n", 0, i) + 1
    ye = y.find(b"\n", i); ye = len(y) if ye < 0 else ye
    head = x.split(b"\n", 1)[0].decode("latin1").split("\t")
    # field name from the header
    fieldno = x[ls:i].count(b"\t")
    fname = head[fieldno] if fieldno < len(head) else "?"
    why = "one file ends first" if i == n and len(x) != len(y) else "bytes differ"
    return (f"{why}: byte {i} (line {line}, column {col}, field {fieldno + 1} '{fname}'); "
            f"expected {len(x)} bytes, got {len(y)}\n      expected: {x[ls:le][:200].decode('latin1')}\n      got     : {y[ys:ye][:200].decode('latin1')}")

def read_manifest(path):
    calls = {}; excluded = []
    for l in open(path):
        p = l.rstrip("\n").split("\t")
        if p[0] == "call":
            outs = {}
            for it in (p[7].split(";") if len(p) > 7 and p[7] else []):
                fn, h = it.split("=", 1); outs[fn] = h
            calls[p[1]] = dict(cat=p[2], kind=p[3], exit=p[4], args=p[5], outs=outs)
        elif p[0] == "excluded":
            excluded.append(p[1:])
    return calls, excluded

def compare(manifest, result, expected=None, quiet=False):
    calls, excluded = read_manifest(manifest)
    exits = {}
    ef = os.path.join(result, "exit.tsv")
    if os.path.exists(ef):
        for l in open(ef):
            a, b = l.split()[:2]; exits[a] = int(b)
    nid = nbad = 0; bad = []
    for cid, c in calls.items():
        probs = []
        if cid not in exits:
            probs.append("no exit status recorded (call not run)")
        else:
            got = exits[cid]
            if c["kind"] == "refuse":
                if got == 0: probs.append("the call was to be refused (non-zero exit) but exit status is 0")
            else:
                if (got == 0) != (c["exit"] == "0"):
                    probs.append(f"exit status: SAIGE {c['exit']}, tool {got}")
        if c["kind"] == "compare" and cid in exits:
            d = os.path.join(result, cid)
            have = {fn for fn in (os.listdir(d) if os.path.isdir(d) else []) if not is_scratch(fn)}
            want = set(c["outs"])
            for fn in sorted(want - have): probs.append(f"file missing: {fn}")
            for fn in sorted(have - want): probs.append(f"file not written by SAIGE: {fn}")
            for fn in sorted(want & have):
                if sha(os.path.join(d, fn)) != c["outs"][fn]:
                    if expected and os.path.exists(os.path.join(expected, cid, fn)):
                        probs.append(f"{fn}: " + first_diff(os.path.join(expected, cid, fn), os.path.join(d, fn)))
                    else:
                        probs.append(f"{fn}: SHA-256 differs")
                    break          # first difference of the call
        if probs:
            nbad += 1; bad.append(cid)
            if not quiet:
                print(f"DIFF {cid} [{c['cat']}]")
                for p in probs: print("   ", p)
        else:
            nid += 1
    print(f"calls in manifest: {len(calls)}; identical: {nid}; different: {nbad}; excluded from the manifest: {len(excluded)}")
    return nbad

if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        manifest, expected = sys.argv[2], sys.argv[3]
        calls, _ = read_manifest(manifest)
        tmp = tempfile.mkdtemp()
        res = os.path.join(tmp, "res")
        os.makedirs(res)
        with open(os.path.join(res, "exit.tsv"), "w") as f:
            for cid, c in calls.items():
                if c["kind"] == "compare":
                    shutil.copytree(os.path.join(expected, cid), os.path.join(res, cid), ignore=shutil.ignore_patterns("*.bin"))
                f.write(f"{cid}\t{0 if (c['exit'] == '0' and c['kind'] == 'compare') else 1}\n")
        print("--- unchanged copy of the expected files:")
        n0 = compare(manifest, res, expected, quiet=True)
        victim = next(cid for cid, c in calls.items() if c["kind"] == "compare" and "res.txt" in c["outs"])
        p = os.path.join(res, victim, "res.txt")
        b = bytearray(open(p, "rb").read()); k = len(b) // 2
        b[k] = ord("0") if b[k] != ord("0") else ord("1"); open(p, "wb").write(bytes(b))
        print(f"--- one byte of {victim}/res.txt changed (byte {k}):")
        n1 = compare(manifest, res, expected)
        sys.exit(0 if (n0 == 0 and n1 == 1) else 1)
    manifest, result = sys.argv[1], sys.argv[2]
    expected = sys.argv[3] if len(sys.argv) > 3 else None
    sys.exit(1 if compare(manifest, result, expected) else 0)
