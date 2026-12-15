#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A VCF of made-up dosages for the exact test of more than 12 carriers (docs/SAIGE_NOTES.md,
section 9), on the samples and the binary trait of the bundled answer key:

  make_small_er.py <tests/key/step12> <output directory>

Needs bgzip and tabix on the PATH. Writes d_er.vcf.gz and its CSI index d_er.vcf.gz.csi.

Each marker has a minor allele count of at most 4 (SAIGE's --max_MAC_for_ER), so the exact test
is used, shared by carriers whose dosage is above --dosage_zerod_cutoff (0.2):

  er4      4 cases with dosage 1          4 carriers: SAIGE 1.5.3 counts them right
  er12     12 cases with dosage 0.3       12 carriers: the most SAIGE 1.5.3 counts right
  er13     13 cases with dosage 0.3       13 carriers: SAIGE 1.5.3's factorials in int overflow
  er16mix  10 cases and 6 controls, 0.25  16 carriers, a p-value that is not extreme
  er19     19 cases with dosage 0.21      19 carriers: the most the defaults allow
"""
import os, subprocess, sys

key, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
ids = [l.split()[1] for l in open(os.path.join(key, "small.fam"))]
ph = [l.split() for l in open(os.path.join(key, "pheno.txt"))]
col = ph[0].index("y_binary")
status = {r[0]: r[col] for r in ph[1:]}
cases = [i for i in ids if status.get(i) == "1"]
controls = [i for i in ids if status.get(i) == "0"]
markers = [
    ("er4", {i: "1" for i in cases[:4]}),
    ("er12", {i: "0.3" for i in cases[:12]}),
    ("er13", {i: "0.3" for i in cases[:13]}),
    ("er16mix", {**{i: "0.25" for i in cases[:10]}, **{i: "0.25" for i in controls[:6]}}),
    ("er19", {i: "0.21" for i in cases[:19]}),
]
lines = ["##fileformat=VCFv4.2", "##contig=<ID=1>",
         '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Made-up dosage of the alternative allele">',
         "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + ids)]
for p, (name, dose) in enumerate(markers):
    lines.append("\t".join(["1", str(1000 * (p + 1)), name, "G", "A", ".", ".", ".", "DS"] + [dose.get(i, "0") for i in ids]))
vcf = os.path.join(out, "d_er.vcf")
with open(vcf, "w") as f:
    f.write("\n".join(lines) + "\n")
with open(vcf + ".gz", "wb") as f:
    subprocess.run(["bgzip", "-c", vcf], stdout=f, check=True)
subprocess.run(["tabix", "-f", "-C", "-p", "vcf", vcf + ".gz"], check=True)
os.remove(vcf)
for name, dose in markers:
    print(f"{name}: {len(dose)} carriers, dosage sum {sum(float(v) for v in dose.values()):g}")
