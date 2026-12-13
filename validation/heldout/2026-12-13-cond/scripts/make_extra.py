#!/usr/bin/env python3
"""Input lists for the conditioning set, from the marker table of the cohort (ex.markers.tsv): lists of marker IDs
(to include) and ranges, per format.   make_extra.py DATADIR"""
import sys, csv, os
D = sys.argv[1]
rows = list(csv.DictReader(open(f"{D}/ex.markers.tsv"), delimiter="\t"))
def ids(fmt, chrom, every=1):
    out = []
    for r in rows:
        if r["chr"] != str(chrom) or int(r["idx"]) % every: continue
        if fmt == "plink": out.append(r["bim_id"])
        else: out.append(f"{'chr' if chrom == 1 else ''}{r['chr']}:{r['pos']}:{r['ref']}:{r['alt']}")
    return out
w = lambda name, lines: open(f"{D}/{name}", "w").write("".join(l + "\n" for l in lines))
w("cond_ids_plink_c1_all.txt", ids("plink", 1))
w("cond_ids_plink_c1_half.txt", ids("plink", 1, 2))
w("cond_ids_vcf_c1_all.txt", ids("vcf", 1))
w("cond_ranges_plink_c1.txt", ["1\t1000\t12000"])
w("cond_ranges_plink_c1_wide.txt", ["1\t1\t100000"])
w("cond_ranges_vcf_c1.txt", ["chr1\t1000\t12000"])
w("cond_ranges_vcf_c1_wide.txt", ["chr1\t1\t100000"])
print("done")
