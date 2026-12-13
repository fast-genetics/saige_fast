#!/usr/bin/env python3
"""Compare the output of a tool with the manifest of the conditioning set.
   compare.py manifest.tsv RESULT_DIR EXPECTED_ROOT [--list]
RESULT_DIR: <id>/ with the files the tool wrote, <id>.log.gz (standard output and error), exit.tsv (id TAB status).
EXPECTED_ROOT: holds run1/ and run2/ (the files SAIGE wrote; used for the first difference and for the rows).
Rules: exit status (zero or not); the set of files; every file byte for byte, except res.txt rows named in a
'Note: marker <id>:' line of the tool (standard error), which are listed and counted; a row SAIGE did not repeat (manifest column 9)
that the tool does not name is a difference; kind refuse: non-zero exit only; kind exact: see check_exact.
Also prints, per call, the rows predicted from SAIGE's code (predict.py) against the rows the tool names."""
import sys, os, gzip, hashlib, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from predict import predict, args_of

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
SCRATCH = re.compile(r"(_P1Mat_Chunk_\d+\.bin|_P2Mat_Chunk_\d+\.bin|\.singleAssoc\.txt_temp)$")

def read_manifest(path):
    calls = {}; excluded = []
    for l in open(path):
        p = l.rstrip("\n").split("\t")
        if p[0] == "call":
            outs = {}
            for it in (p[7].split(";") if len(p) > 7 and p[7] else []):
                fn, h = it.split("=", 1); outs[fn] = h
            calls[p[1]] = dict(cat=p[2], kind=p[3], exit=p[4], args=p[5], outs=outs, nonrep=set(x for x in (p[8].split(",") if len(p) > 8 else []) if x))
        elif p[0] == "excluded": excluded.append(p[1:])
    return calls, excluded

def notes_of(result, cid):
    """MarkerID -> note text, from the Note lines of the tool"""
    fp = os.path.join(result, cid + ".log.gz")
    if not os.path.exists(fp): return {}
    txt = gzip.open(fp, "rt", errors="replace").read().splitlines()
    return [l for l in txt if l.startswith("Note: marker ")]
def name_rows(lines, markerids):
    out = {}
    for l in lines:
        rest = l[len("Note: marker "):]
        best = None
        for m in markerids:
            if rest.startswith(m + ":") or rest.startswith(m + " "):
                if best is None or len(m) > len(best): best = m
        if best: out[best] = l
    return out

def rows_of(path):
    L = open(path, "rb").read().split(b"\n")
    hdr = L[0].decode().split("\t")
    mi = hdr.index("MarkerID") if "MarkerID" in hdr else 2
    rows = [l for l in L[1:] if l]
    return hdr, [(r.decode().split("\t")[mi], r) for r in rows], L[0]

def first_diff(a, b):
    x, y = open(a, "rb").read(), open(b, "rb").read()
    n = min(len(x), len(y)); i = next((k for k in range(n) if x[k] != y[k]), n)
    ls = x.rfind(b"\n", 0, i) + 1; le = x.find(b"\n", i); le = len(x) if le < 0 else le
    ys = y.rfind(b"\n", 0, i) + 1; ye = y.find(b"\n", i); ye = len(y) if ye < 0 else ye
    nl = x.count(b"\n", 0, i) + 1
    return f"byte {i} (line {nl}); expected {len(x)} bytes, got {len(y)}\n      expected: {x[ls:le][:220].decode('latin1')}\n      got     : {y[ys:ye][:220].decode('latin1')}"

def compare(manifest, result, exproot, listing=False):
    calls, excluded = read_manifest(manifest)
    exits = {}
    for l in open(os.path.join(result, "exit.tsv")):
        a, b = l.split()[:2]; exits[a] = int(b)
    stats = dict(identical=0, different=0, noted_calls=0, noted_rows=0, noted_same_as_saige=0, pred_rows=0, pred_named=0, named_not_pred=0, pred_not_named=0, nonrep_rows=0, nonrep_named=0)
    bad = []; report = []
    for cid, c in calls.items():
        probs = []
        if cid not in exits: bad.append(cid); print(f"DIFF {cid}\n    not run"); continue
        got = exits[cid]
        if c["kind"] == "refuse":
            if got == 0: probs.append("the call was to be refused (non-zero exit) but exit status is 0")
        elif c["kind"] == "exact":
            probs += check_exact(cid, c, result, exproot, got)
        else:
            if (got == 0) != (c["exit"] == "0"): probs.append(f"exit status: SAIGE {c['exit']}, tool {got}")
            d = os.path.join(result, cid)
            have = {fn for fn in (os.listdir(d) if os.path.isdir(d) else []) if not SCRATCH.search(fn)}
            want = set(c["outs"])
            for fn in sorted(want - have): probs.append(f"file missing: {fn}")
            for fn in sorted(have - want): probs.append(f"file not written by SAIGE: {fn}")
            for fn in sorted(want & have):
                p = os.path.join(d, fn); e1 = os.path.join(exproot, "run1", cid, fn)
                if fn != "res.txt" or not (c["outs"] and os.path.exists(e1)):
                    if sha(p) != c["outs"][fn]: probs.append(f"{fn}: " + first_diff(e1, p) if os.path.exists(e1) else f"{fn}: SHA-256 differs")
                    continue
                if sha(p) == c["outs"][fn] and not c["nonrep"]:
                    named = name_rows(notes_of(result, cid), []);
                    notes = notes_of(result, cid)
                    if notes: probs.append(f"{len(notes)} Note line(s) although the file is SAIGE's bytes")
                    continue
                # row by row
                h1, r1, hl1 = rows_of(e1); h2, r2, _ = rows_of(os.path.join(exproot, "run2", cid, fn)); hp, rp, hlp = rows_of(p)
                ids = [m for m, _ in r1]
                named = name_rows(notes_of(result, cid), ids)
                if hlp != hl1: probs.append(f"{fn}: header differs"); continue
                if [m for m, _ in rp] != ids: probs.append(f"{fn}: the MarkerIDs or their order differ ({len(rp)} rows, SAIGE {len(r1)})"); continue
                d1 = dict(r1); d2 = dict(r2)
                for (m, row) in rp:
                    if m in named:
                        stats["noted_rows"] += 1
                        if row == d1[m]: stats["noted_same_as_saige"] += 1
                    elif row != d1[m]:
                        probs.append(f"{fn}: row {m} differs and is not named in a Note: " + ("(a row SAIGE did not repeat)" if m in c["nonrep"] else "") + f"\n      expected: {d1[m].decode()[:230]}\n      got     : {row.decode()[:230]}")
                        break
                    elif m in c["nonrep"]:
                        probs.append(f"{fn}: row {m} is one SAIGE did not repeat, and the tool wrote SAIGE's run-1 bytes without naming it")
                # prediction
                spa, er = args_of(c["args"])
                pred = set(predict(e1, spa, er)) if "N_case" in h1 else set()
                stats["pred_rows"] += len(pred); stats["pred_named"] += len(pred & set(named)); stats["named_not_pred"] += len(set(named) - pred); stats["pred_not_named"] += len(pred - set(named))
                stats["nonrep_rows"] += len(c["nonrep"]); stats["nonrep_named"] += len(c["nonrep"] & set(named))
                if named: stats["noted_calls"] += 1
                if named or pred or c["nonrep"]:
                    report.append((cid, len(named), len(pred), len(pred & set(named)), sorted(set(named) - pred)[:5], sorted(pred - set(named))[:5], len(c["nonrep"]), len(c["nonrep"] & set(named)), len(c["nonrep"] & pred)))
        if probs:
            stats["different"] += 1; bad.append(cid)
            print(f"DIFF {cid} [{c['cat']}]")
            for p in probs: print("   ", p)
        else: stats["identical"] += 1
    print("calls in manifest:", len(calls), stats, "excluded from the manifest:", len(excluded))
    if listing:
        print("per call: id, rows named, rows predicted, both, named-not-predicted, predicted-not-named, SAIGE-not-repeatable, of those named, of those predicted")
        for r in report: print("  ", *r)
    return stats

def check_exact(cid, c, result, exproot, got):
    """--exact: SAIGE was run without --exact. The tool must stop (non-zero) iff some row is one SAIGE's code leaves unset
    (predicted), keep the rows of the chunks finished before it, and write no row of the stopped chunk; otherwise it must be SAIGE's bytes."""
    probs = []
    e1 = os.path.join(exproot, "run1", cid, "res.txt"); d = os.path.join(result, cid, "res.txt")
    spa, er = args_of(c["args"])
    pred = predict(e1, spa, er) if os.path.exists(e1) else []
    if c["exit"] != "0":
        if got == 0: probs.append("SAIGE stops, the tool does not")
        return probs
    if not pred:
        if got != 0: probs.append(f"no unset row predicted, but exit {got}")
        elif os.path.exists(d) and sha(d) != c["outs"].get("res.txt"): probs.append("no unset row predicted; res.txt differs from SAIGE: " + first_diff(e1, d))
        return probs
    if got == 0: probs.append(f"{len(pred)} unset rows predicted (first {pred[0]}) but the tool exits 0")
    if os.path.exists(d):
        _, rp, _ = rows_of(d); _, r1, _ = rows_of(e1); d1 = dict(r1)
        wrote = [m for m, _ in rp]
        if any(m in set(pred) for m in wrote): probs.append("the tool wrote a predicted unset row")
        for m, row in rp:
            if row != d1.get(m): probs.append(f"written row {m} differs from SAIGE's"); break
        ids = [m for m, _ in r1]
        first = min(ids.index(m) for m in pred)
        probs_info = f"(wrote {len(rp)} rows; SAIGE has {len(r1)}, first predicted row is number {first + 1})"
        print(f"   [exact] {cid}: exit {got}; {probs_info}")
    else:
        print(f"   [exact] {cid}: exit {got}; no result file")
    return probs

if __name__ == "__main__":
    manifest, result, exproot = sys.argv[1:4]
    st = compare(manifest, result, exproot, "--list" in sys.argv)
    sys.exit(1 if st["different"] else 0)
