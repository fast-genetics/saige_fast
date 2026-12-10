#!/usr/bin/env python3
"""Adds a DS field to a VCF with GT, for the dosage cases of the bundled answer key.

    add_dosage.py < in.vcf > out.vcf

Made-up dosages, the same on every run: the genotype moved by a small amount from a fixed
sequence, three decimals; every seventh value is the genotype itself; a missing genotype
keeps a missing dosage. Not a model of imputation: it only gives step 2 dosages to read.
"""
import sys

state = 20261210


def rnd():
    global state
    state = (state * 1103515245 + 12345) % 2147483648
    return state / 2147483648.0


count = 0
for line in sys.stdin:
    if line.startswith("##"):
        sys.stdout.write(line)
        continue
    if line.startswith("#CHROM"):
        sys.stdout.write('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Made-up dosage of the alternative allele">\n')
        sys.stdout.write(line)
        continue
    f = line.rstrip("\n").split("\t")
    f[8] = "GT:DS"
    for i in range(9, len(f)):
        gt = f[i].split(":")[0]
        a = gt.replace("|", "/").split("/")
        if "." in a:
            f[i] = gt + ":."
            continue
        g = sum(int(x) for x in a)
        count += 1
        if count % 7 == 0:
            d = float(g)
        else:
            d = min(2.0, max(0.0, g + (rnd() - 0.5) * 0.6))
        f[i] = "%s:%.3f" % (gt, d)
    sys.stdout.write("\t".join(f) + "\n")
