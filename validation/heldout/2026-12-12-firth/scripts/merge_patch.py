#!/usr/bin/env python3
"""The first full runs (run1, run2) used five calls whose arguments were then corrected (VCF with LOCO named --chrom twice;
--markers_per_chunk=50 is not allowed). The corrected calls were run again, twice, in separate jobs (p1, p2).  This puts the
rows of p1 into run1 and of p2 into run2 (replacing the old rows and files of the same ids).  Done before the manifest."""
import os, sys, shutil
V = sys.argv[1]
for full, patch in (("run1", "p1"), ("run2", "p2")):
    rows = {l.split("\t")[0]: l for l in open(f"{V}/expected/{full}/results.tsv")}
    new = {l.split("\t")[0]: l for l in open(f"{V}/expected/{patch}/results.tsv")}
    for cid, line in new.items():
        rows[cid] = line
        shutil.rmtree(f"{V}/expected/{full}/{cid}", ignore_errors=True)
        shutil.copytree(f"{V}/expected/{patch}/{cid}", f"{V}/expected/{full}/{cid}")
    with open(f"{V}/expected/{full}/results.tsv", "w") as f:
        f.write("".join(rows.values()))
    print(full, "replaced", sorted(new))
