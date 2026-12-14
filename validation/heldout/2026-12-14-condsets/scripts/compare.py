#!/usr/bin/env python3
"""Compare the output of a tool with the manifest of the conditioning-in-sets set.
   compare.py manifest.tsv RESULT_DIR EXPECTED_ROOT [--list]
RESULT_DIR: <id>/ (the files the tool wrote), <id>.log.gz (stdout+stderr), exit.tsv.  EXPECTED_ROOT: run1/ and run2/ of SAIGE.
Rules: exit status; the set of files; every file byte for byte, except the tests named in a `Note:` line of the tool:
  `Note: marker <id>:`                          a row of .singleAssoc.txt (MarkerID; the pseudo-marker of ultra-rare markers is Region:Group:maxMAF)
  `Note: the SKAT-O|BURDEN test of <R> <G> <M>:` a row of the region file; text 'Score/Phi' = correction 3, 'pseudo-marker' = correction 2
Named tests are listed, counted, and compared with the prediction of predict_sets.py.  A row of the region file or .singleAssoc.txt
that differs from SAIGE and is not named is a difference.  kind refuse: non-zero exit.  kind exact: see check_exact."""
import sys, os, gzip, hashlib, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from predict_sets import *

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
SCRATCH = re.compile(r"(_P1Mat_Chunk_\d+\.bin|_P2Mat_Chunk_\d+\.bin|\.singleAssoc\.txt_temp)$")
ROWFILES = ("res.txt", "res.txt.singleAssoc.txt")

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

def log_lines(result, cid):
    fp = os.path.join(result, cid + ".log.gz")
    return gzip.open(fp, "rt", errors="replace").read().splitlines() if os.path.exists(fp) else []

def parse_notes(lines):
    """-> {'marker': set of ids, 'skato2'/'skato3'/'burden': set of 'R|G|M'} and the count of lines"""
    out = dict(marker=set(), k2=set(), k3=set(), burden=set(), other=0)
    for l in lines:
        if not l.startswith("Note: "): continue
        m = re.match(r"Note: marker (.+?): the conditional", l)
        if m: out["marker"].add(m.group(1)); continue
        m = re.match(r"Note: the (SKAT-O|BURDEN) test of (\S+) (\S+) (\S+): (.*)", l)
        if m:
            key = f"{m.group(2)}|{m.group(3)}|{nm(m.group(4))}"
            if m.group(1) == "BURDEN": out["burden"].add(key)
            elif "Score/Phi" in m.group(5): out["k3"].add(key)
            elif "pseudo-marker" in m.group(5): out["k2"].add(key)
            else: out["other"] += 1
            continue
        out["other"] += 1
    return out

def nm(x):
    try: return '%.6f' % float(x)
    except ValueError: return x

def nkey(k):
    a = k.split('|'); a[-1] = nm(a[-1]); return '|'.join(a)

def rows_of(path):
    L = open(path, "rb").read().split(b"\n")
    hdr = L[0].decode().split("\t")
    rows = [(b"|".join(r.split(b"\t")[:3]).decode(), r) for r in L[1:] if r]
    return hdr, rows, L[0]

def first_diff(a, b):
    x, y = open(a, "rb").read(), open(b, "rb").read()
    n = min(len(x), len(y)); i = next((k for k in range(n) if x[k] != y[k]), n)
    ls = x.rfind(b"\n", 0, i) + 1; le = x.find(b"\n", i); le = len(x) if le < 0 else le
    ys = y.rfind(b"\n", 0, i) + 1; ye = y.find(b"\n", i); ye = len(y) if ye < 0 else ye
    nl = x.count(b"\n", 0, i) + 1
    return f"byte {i} (line {nl}); expected {len(x)} bytes, got {len(y)}\n      expected: {x[ls:le][:230].decode('latin1')}\n      got     : {y[ys:ye][:230].decode('latin1')}"

def predictions(c, e1dir):
    spa, er, r, gf = opts(c["args"])
    P = dict(k1s=set(), k1b=set(), k2=set(), k3=set())
    res = os.path.join(e1dir, "res.txt"); single = os.path.join(e1dir, "res.txt.singleAssoc.txt")
    binary = False
    if os.path.exists(single):
        h = open(single).readline().split("\t"); binary = "N_case" in h
        if binary: P["k1s"] = kind1_single(single, spa, er)
    if os.path.exists(res):
        hr = open(res).readline().split("\t")
        if "Beta_Burden_c" in hr and "/q_" not in c["args"]: binary = True; P["k1b"] = kind1_burden(res, spa, er)
        quant = "/q_" in c["args"]
        if "Pvalue_cond" in hr:
            P["k2"] = kind2(res, c["args"]); P["k3"] = kind3(res, c["args"], quant)
    return P

def compare(manifest, result, exproot, listing=False):
    calls, excluded = read_manifest(manifest)
    exits = {}
    for l in open(os.path.join(result, "exit.tsv")):
        a, b = l.split()[:2]; exits[a] = int(b)
    T = dict(identical=0, different=0)
    agg = {k: dict(named=0, pred=0, both=0, named_only=0, pred_only=0, same_bytes=0) for k in ("single", "burden", "k2", "k3")}
    nonrep = dict(rows=0, named=0)
    perc = []; k3check = []; k2check = []
    for cid, c in calls.items():
        probs = []
        if cid not in exits: print(f"DIFF {cid}\n    not run"); T["different"] += 1; continue
        got = exits[cid]; e1 = os.path.join(exproot, "run1", cid); e2 = os.path.join(exproot, "run2", cid)
        if c["kind"] == "refuse":
            if got == 0: probs.append("the call was to be refused (non-zero exit) but exit status is 0")
        elif c["kind"] == "exact":
            probs += check_exact(cid, c, result, e1, got)
        else:
            if (got == 0) != (c["exit"] == "0"): probs.append(f"exit status: SAIGE {c['exit']}, tool {got}")
            d = os.path.join(result, cid)
            have = {fn for fn in (os.listdir(d) if os.path.isdir(d) else []) if not SCRATCH.search(fn)}
            want = set(c["outs"])
            for fn in sorted(want - have): probs.append(f"file missing: {fn}")
            for fn in sorted(have - want): probs.append(f"file not written by SAIGE: {fn}")
            notes = parse_notes(log_lines(result, cid))
            named = dict(single=set(), burden=notes["burden"], k2=notes["k2"], k3=notes["k3"])
            P = predictions(c, e1) if c["exit"] == "0" else dict(k1s=set(), k1b=set(), k2=set(), k3=set())
            for fn in sorted(want & have):
                p = os.path.join(d, fn)
                if fn not in ROWFILES:
                    if sha(p) != c["outs"][fn]: probs.append(f"{fn}: " + (first_diff(os.path.join(e1, fn), p)))
                    continue
                h1, r1, hl1 = rows_of(os.path.join(e1, fn)); h2, r2, _ = rows_of(os.path.join(e2, fn)); hp, rp, hlp = rows_of(p)
                if hlp != hl1: probs.append(f"{fn}: header differs"); continue
                if [k for k, _ in rp] != [k for k, _ in r1]: probs.append(f"{fn}: the rows (keys or order) differ: {len(rp)} rows, SAIGE {len(r1)}"); continue
                d1 = dict(r1)
                mi = h1.index("MarkerID") if "MarkerID" in h1 else None
                namedkeys = set()
                for k, row in rp:
                    if fn == "res.txt.singleAssoc.txt":
                        mid = row.decode().split("\t")[mi]
                        isnamed = mid in notes["marker"]
                        if isnamed: named["single"].add(k)
                    else:
                        isnamed = nkey(k) in notes["burden"] or nkey(k) in notes["k2"] or nkey(k) in notes["k3"]
                    if isnamed: namedkeys.add(k)
                    if row != d1[k] and not isnamed:
                        probs.append(f"{fn}: row {k} differs and is not named in a Note" + (" (a row SAIGE did not repeat)" if f"{fn}:{k}" in c["nonrep"] else "") + f"\n      expected: {d1[k].decode()[:230]}\n      got     : {row.decode()[:230]}")
                        break
                for key in c["nonrep"]:
                    f2, k = key.split(":", 1)
                    if f2 == fn:
                        nonrep["rows"] += 1; nonrep["named"] += int(k in namedkeys)
                        if k not in namedkeys: probs.append(f"{fn}: row {k} is one SAIGE did not repeat; the tool does not name it")
                d_ = dict(rp); nmap = {nkey(k): k for k in d_}
                if fn == "res.txt.singleAssoc.txt":
                    pk, nk = P["k1s"], named["single"]; a = agg["single"]
                    a["named"] += len(nk); a["pred"] += len(pk); a["both"] += len(nk & pk); a["named_only"] += len(nk - pk); a["pred_only"] += len(pk - nk)
                    a["same_bytes"] += sum(1 for k in nk if d_[k] == d1[k])
                    if nk != pk: perc.append((cid, "single", sorted(nk - pk)[:3], sorted(pk - nk)[:3]))
                else:
                    for tag, pk, nk in (("burden", P["k1b"], notes["burden"]), ("k2", P["k2"], notes["k2"]), ("k3", P["k3"], notes["k3"])):
                        pk = {nkey(x) for x in pk}; a = agg[tag]; a["named"] += len(nk); a["pred"] += len(pk); a["both"] += len(nk & pk); a["named_only"] += len(nk - pk); a["pred_only"] += len(pk - nk)
                        a["same_bytes"] += sum(1 for k in nk if k in nmap and d_[nmap[k]] == d1[nmap[k]])
                        if nk != pk: perc.append((cid, tag, sorted(nk - pk)[:3], sorted(pk - nk)[:3]))
                    # plausibility of kind 3 and kind 2 rows
                    ix = {n: i for i, n in enumerate(hp)}
                    for k0 in notes["k3"]:
                        k = nmap.get(k0)
                        if k in d_:
                            f = d_[k].decode().split("\t"); g = d1[k].decode().split("\t")
                            try:
                                bp, sp_, bs, ss = float(f[ix["BETA_Burden_cond"]]), float(f[ix["SE_Burden_cond"]]), float(g[ix["BETA_Burden_cond"]]), float(g[ix["SE_Burden_cond"]])
                                phi = 1.0 / (sp_ * sp_); fl = math.floor(phi)
                                if fl >= 1:
                                    k3check.append((abs(bs / bp - phi / fl) / (phi / fl) if bp else None, abs(ss / sp_ - phi / fl) / (phi / fl), f[ix["Pvalue_cond"]] == g[ix["Pvalue_cond"]], fl))
                            except (ValueError, ZeroDivisionError): pass
                    for k0 in notes["k2"]:
                        k = nmap.get(k0)
                        if k in d_:
                            f = d_[k].decode().split("\t"); g = d1[k].decode().split("\t")
                            try:
                                pu = float(f[ix["Pvalue"]]); pc, ps = float(f[ix["Pvalue_cond"]]), float(g[ix["Pvalue_cond"]])
                                lg = lambda x: math.log10(x) if x > 0 else -300
                                k2check.append((abs(lg(pc) - lg(pu)), abs(lg(ps) - lg(pu)), f[ix["Pvalue_cond"]] == g[ix["Pvalue_cond"]]))
                            except (ValueError, ZeroDivisionError): pass
        if probs:
            T["different"] += 1
            print(f"DIFF {cid} [{c['cat']}]")
            for p in probs: print("   ", p)
        else: T["identical"] += 1
    print("calls in manifest:", len(calls), T, "excluded:", len(excluded))
    print("SAIGE-not-repeatable rows:", nonrep)
    for k, a in agg.items(): print(f"  {k:7s}", a)
    if perc:
        print("calls where named != predicted:")
        for x in perc: print("   ", x)
    if k3check:
        ok = [x for x in k3check if x[0] is not None and x[0] < 1e-7 and x[1] < 1e-7]
        print(f"kind 3: {len(k3check)} rows checked; SAIGE BETA/SE = port BETA/SE x Phi/floor(Phi), Phi = 1/SE_port^2, to 1e-7: {len(ok)}; Pvalue_cond equal: {sum(1 for x in k3check if x[2])}; floor(Phi) range {min(x[3] for x in k3check)} to {max(x[3] for x in k3check)}")
    if k2check:
        import statistics
        print(f"kind 2: {len(k2check)} cells; |log10 p_cond - log10 p| median: port {statistics.median(x[0] for x in k2check):.3f}, SAIGE {statistics.median(x[1] for x in k2check):.3f}; port within 1 of unconditional {sum(x[0] < 1 for x in k2check)}, SAIGE {sum(x[1] < 1 for x in k2check)}; Pvalue_cond equal to SAIGE's: {sum(1 for x in k2check if x[2])}")
    return T

def check_exact(cid, c, result, e1, got):
    """--exact; SAIGE ran without it. The tool must stop (non-zero) iff a test of correction 1 exists; otherwise exit 0 with SAIGE's bytes
    (corrections 2 and 3 give SAIGE's values). When it stops, what it wrote must be SAIGE's bytes."""
    probs = []; d = os.path.join(result, cid)
    P = predictions(c, e1)
    k1 = P["k1s"] | P["k1b"]
    if c["exit"] != "0":
        if got == 0: probs.append("SAIGE stops, the tool does not")
        return probs
    if not k1:
        if got != 0: probs.append(f"no test of correction 1 predicted, but exit {got}")
        else:
            for fn, h in c["outs"].items():
                p = os.path.join(d, fn)
                if not os.path.exists(p): probs.append(f"file missing: {fn}")
                elif sha(p) != h: probs.append(f"{fn}: " + first_diff(os.path.join(e1, fn), p))
        return probs
    if got == 0: probs.append(f"{len(k1)} tests of correction 1 predicted but the tool exits 0")
    info = []
    for fn in ROWFILES:
        p = os.path.join(d, fn)
        if os.path.exists(p) and os.path.exists(os.path.join(e1, fn)):
            _, rp, _ = rows_of(p); _, r1, _ = rows_of(os.path.join(e1, fn)); d1 = dict(r1)
            info.append(f"{fn}: {len(rp)} of {len(r1)} rows")
            for k, row in rp:
                if row != d1.get(k): probs.append(f"{fn}: written row {k} differs from SAIGE's"); break
    print(f"   [exact] {cid}: exit {got}; {len(P['k1s'])} single rows and {len(P['k1b'])} BURDEN cells predicted; wrote " + ("; ".join(info) or "no row file"))
    return probs

if __name__ == "__main__":
    manifest, result, exproot = sys.argv[1:4]
    T = compare(manifest, result, exproot, "--list" in sys.argv)
    sys.exit(1 if T["different"] else 0)
