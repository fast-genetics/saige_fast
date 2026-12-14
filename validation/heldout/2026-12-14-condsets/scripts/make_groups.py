#!/usr/bin/env python3
"""Group files of the conditioning-in-sets set, made from the group files of the Firth set (same genes) and the marker table:
  <style>.<name>.w.txt   the same genes with a weight line (seeded, 0.2 to 3)
  <style>.c1.one.txt     genes of one, two and three markers with MAC above 10 (no ultra-rare collapsing) and a one-marker gene of MAC 3
styles: bim (PLINK 1), plain (PLINK 2, VCF of chromosomes 2 and 3), chr (VCF of chromosome 1), bgen.
   make_groups.py DATADIR"""
import sys, csv, random, os
D = sys.argv[1]; G = f"{D}/groups"
rnd = random.Random(20261214)
rows = list(csv.DictReader(open(f"{D}/ex.markers.tsv"), delimiter="\t"))
def readg(path):
    L = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    genes = []
    for i in range(0, len(L), 2):
        genes.append((L[i][0], L[i][2:], L[i + 1][2:]))
    return genes
def writeg(path, genes, weights=None):
    with open(path, "w") as f:
        for name, ids, an in genes:
            f.write(name + "\tvar\t" + "\t".join(ids) + "\n" + name + "\tanno\t" + "\t".join(an) + "\n")
            if weights is not None:
                f.write(name + "\tweight\t" + "\t".join(f"{rnd.uniform(0.2, 3.0):.3f}" for _ in ids) + "\n")
for name in ("c1", "c2", "c3", "c1.small", "c2.small", "c3.small", "all"):
    for style in ("bim", "plain", "bgen", "chr"):
        p = f"{G}/{style}.{name}.txt"
        if not os.path.exists(p): continue
        rnd = random.Random(f"{name}")
        writeg(f"{G}/{style}.{name}.w.txt", readg(p), weights=True)
# one-marker genes: markers of chromosome 1 present in the group files c1 (so that every style has their ID)
pos = {}
for style in ("bim", "plain", "bgen", "chr"):
    base = readg(f"{G}/{style}.c1.txt")
    pos[style] = [i for g in base for i in g[1]]
ref = pos["bim"]
sel = {r["bim_id"]: r for r in rows if r["chr"] == "1"}
cand = [i for i in ref if i in sel and 11 <= float(sel[i]["mac"]) <= 200]
ultra = [i for i in ref if i in sel and float(sel[i]["mac"]) == 3][:1]
pick = rnd.sample(cand, 7)
spec = [("ONE_a", pick[:1], ["lof"]), ("ONE_b", pick[1:2], ["missense"]), ("TWO_a", pick[2:4], ["lof", "lof"]),
        ("THREE_a", pick[4:7], ["lof", "missense", "lof"]), ("ONE_ultra", ultra, ["lof"]), ("ONE_c", pick[1:2], ["lof"])]
for style in ("bim", "plain", "bgen", "chr"):
    conv = {a: b for a, b in zip(ref, pos[style])}
    genes = [(n, [conv[i] for i in ids], an) for n, ids, an in spec]
    writeg(f"{G}/{style}.c1.one.txt", genes)
    writeg(f"{G}/{style}.c1.one.w.txt", genes, weights=True)
print("done", pick, ultra)
