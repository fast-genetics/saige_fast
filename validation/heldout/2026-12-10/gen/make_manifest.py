#!/usr/bin/env python3
"""manifest.tsv from calls.tsv, SAIGE's results (job B) and the hashes of the set (job H).
  make_manifest.py <set.sha256> <results_saige.tsv> <results_saige_repeat.tsv>
Writes manifest.tsv and manifest_files.sha256 (the hash list jobC.sh checks before the verdict)."""
import hashlib, sys, os
sha_file, res, rep = sys.argv[1:4]
H = {}
for l in open(sha_file):
    h, p = l.split(maxsplit=1); H[p.strip()] = h
R = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(res)}
RR = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(rep)}
fh = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
out = open("manifest.tsv", "w")
out.write("# Held-out set for saige_fast step 2 (BGEN, PGEN, VCF, SAV). Expected = SAIGE 1.5.3, pinned image, one thread.\n")
out.write("# Compared per call: the result file byte for byte (or its absence) and the exit status (zero vs non-zero).\n")
out.write("# Error messages, logs and SAIGE's .index file are not compared. Paths are relative to the set directory.\n")
out.write("# Runner adds: --GMMATmodelFile=model/<model>.rda --varianceRatioFile=model/<model>.varianceRatio.txt --SAIGEOutputFile=out/<id>.txt --nThreads=<n>\n")
out.write("kind\tname\tsha256\tdetail\n")
for p in ["calls.tsv"] + sorted("gen/" + f for f in os.listdir("gen") if f.endswith((".py", ".sh")) and not f.startswith("probe")):
    out.write(f"script\t{p}\t{fh(p)}\t\n")
for p in sorted(H):
    if p.startswith(("in/", "model/")): out.write(f"input\t{p}\t{H[p]}\t\n")
n_repeat_same = 0
for l in open("calls.tsv"):
    i, m, a = l.rstrip("\n").split("\t")
    r = R[i]
    exp_sha = r[2]
    if exp_sha != "ABSENT": assert H["expected/" + i + ".txt"] == exp_sha, i
    status = "zero" if r[1] == "0" else "nonzero"
    out.write(f"call\t{i}\t{exp_sha}\texit={r[1]} ({status}); lines={r[3]}; model={m}; args={a}\n")
    if i in RR: n_repeat_same += (RR[i][1] == r[1] and RR[i][2] == r[2])
out.close()
with open("manifest_files.sha256", "w") as f:
    for p in sorted(H):
        if p.startswith(("in/", "model/", "expected/")) and not p.endswith(".log"): f.write(f"{H[p]}  {p}\n")
print("calls", len(R), "repeat identical", n_repeat_same, "of", len(RR))
