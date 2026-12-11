#!/usr/bin/env python3
"""manifest.tsv from the calls, SAIGE's results and the hashes of the set (job H).
  make_manifest.py <set.sha256> <results1_saige.tsv> <results1_saige_repeat.tsv> <results_saige.tsv> <results_saige_repeat.tsv>
Run in the review directory (calls.tsv, calls1.tsv, gen/ are read from there). Writes manifest.tsv and
manifest_files.sha256 (the list of data files the verdict job checks before it runs).
A call whose two runs of SAIGE differ is written as kind 'unstable-call' / 'unstable-step1' (excluded from the verdict,
named in the report); its hash is the first run's."""
import hashlib, os, sys
sha_file, r1, r1r, r2, r2r = sys.argv[1:6]
H = {}
for l in open(sha_file):
    h, p = l.split(maxsplit=1); H[p.strip()] = h
rd = lambda p: {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(p) if l.strip()}
R1, R1R, R2, R2R = rd(r1), rd(r1r), rd(r2), rd(r2r)
fh = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
out = open("manifest.tsv", "w")
out.write("# Held-out set for saige_fast with a sparse relationship matrix: step 2 (SPAtests) and step 1 (fitNULLGLMM,\n")
out.write("# --useSparseGRMforVarRatio). Expected = SAIGE 1.5.3 in the pinned image, one thread, run by the reviewer.\n")
out.write("# Compared per step 2 call: the result file byte for byte (or its absence) and the exit status (zero vs non-zero).\n")
out.write("# Compared per step 1 call: the exit status (zero vs non-zero), the variance ratio file byte for byte (or its absence),\n")
out.write("# the model file: its serialization (gunzipped stream) byte for byte, else object by object (gen/compare_rda.R).\n")
out.write("# Not compared: error messages, logs, standard output, any other file written. Paths are relative to the set directory.\n")
out.write("# Step 2 runner adds: --GMMATmodelFile=model/<model>.rda --SAIGEOutputFile=<out>/<id>.txt --nThreads=<n>, and the ratio file by column vr.\n")
out.write("# Step 1 runner adds: --outputPrefix=model/<id> --nThreads=<n>. src=chain: step 2 reads the model of saige_fast's step 1.\n")
out.write("kind\tname\tsha256\tdetail\n")
for p in ["calls.tsv", "calls1.tsv"] + sorted("gen/" + f for f in os.listdir("gen") if f.endswith((".py", ".sh", ".R"))):
    out.write(f"script\t{p}\t{fh(p)}\t\n")
for p in sorted(H):
    if p.startswith("in/"): out.write(f"input\t{p}\t{H[p]}\t\n")
    elif p.startswith("model/"): out.write(f"model\t{p}\t{H[p]}\t\n")
n_rep1 = n_rep2 = bad1 = bad2 = 0
for l in open("calls1.tsv"):
    i, a = l.rstrip("\n").split("\t", 1)
    r = R1[i]
    ex = H.get(f"exp1/model/{i}.rda", "ABSENT")
    status = "zero" if r[1] == "0" else "nonzero"
    rep = ""
    kind = "step1"
    if i in R1R:
        n_rep1 += 1
        same = (R1R[i][1] == r[1] and R1R[i][2] == r[2] and R1R[i][4] == r[4])
        rep = f"; repeat={'identical' if same else 'DIFFERS'}"
        if not same: bad1 += 1; kind = "unstable-step1"
    out.write(f"{kind}\t{i}\t{r[2]}\texit={r[1]} ({status}); rda_stream_sha256={r[4]}; rda_file_sha256={r[3]}; other_files={r[5]}{rep}; args={a}\n")
for l in open("calls.tsv"):
    i, m, vr, a, src = l.rstrip("\n").split("\t")
    r = R2[i]
    if r[2] != "ABSENT": assert H["exp2/" + i + ".txt"] == r[2], i
    status = "zero" if r[1] == "0" else "nonzero"
    rep = ""
    kind = "call"
    if i in R2R:
        n_rep2 += 1
        same = (R2R[i][1] == r[1] and R2R[i][2] == r[2])
        rep = f"; repeat={'identical' if same else 'DIFFERS'}"
        if not same: bad2 += 1; kind = "unstable-call"
    out.write(f"{kind}\t{i}\t{r[2]}\texit={r[1]} ({status}); lines={r[3]}; model={m}; vr={vr}; src={src}; args={a}{rep}\n")
out.close()
with open("manifest_files.sha256", "w") as f:
    for p in sorted(H):
        if p.startswith(("in/", "model/", "exp2/")) and not p.endswith((".log", ".tsv")) and "/res/" not in p: f.write(f"{H[p]}  {p}\n")
print("step 1 calls", len(R1), "repeated", n_rep1, "differing", bad1, "| step 2 calls", len(R2), "repeated", n_rep2, "differing", bad2)
