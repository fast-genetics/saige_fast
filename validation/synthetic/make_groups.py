#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A group file for SAIGE's set tests (step2_SPAtests.R --groupFile) from a table of markers.

    make_groups.py --markers <file.bim | file.pvar> --out <group file> [options]

The marker table is what `plink2 --make-just-bim` or `--make-just-pvar` writes (no genotypes are
read). Genes are runs of consecutive markers of the table, on one chromosome, each marker with
one of three annotations (lof, missense, synonymous). The same options and seed give the same
file.

  --genes N            number of genes (default 100)
  --min-size, --max-size   markers per gene, drawn uniformly (default 5 and 200)
  --id-style id | cpra | cpar   the marker names: the ID column (what SAIGE matches for a PLINK 1
                       fileset), CHROM:POS:REF:ALT (PLINK 2, VCF, SAV, BGEN) or CHROM:POS:ALT:REF.
                       For a .bim the fifth column is taken as ALT and the sixth as REF, as
                       PLINK 2 writes it.
  --chrom C            only markers of this chromosome
  --freq <file.afreq> --rarest K   with the allele frequencies of `plink2 --freq`: keep only the
                       K markers with the lowest minor allele frequency (so that cut-offs like
                       0.01 or 0.001 keep some), then form the genes from what is left, in the
                       order of the table
  --weights            a third line per gene with a weight per marker (0.1 to 10)
  --annotations a,b,c  the names (default lof,missense,synonymous); --probabilities 0.2,0.5,0.3
  --seed S             (default 1)
Prints how many markers and genes were written, and with --freq how many markers have a minor
allele frequency of at most 0.01, 0.001 and 0.0001.
"""
import argparse
import random
import sys


def read_markers(path):
    """(chrom, id, pos, ref, alt) per marker, in the order of the table."""
    rows = []
    cols = None
    with open(path) as f:
        for line in f:
            if line.startswith("##") or not line.strip():
                continue
            t = line.split()
            if line.startswith("#"):
                cols = [c.lstrip("#") for c in t]
                continue
            if cols is not None:
                d = dict(zip(cols, t))
                rows.append((d["CHROM"], d["ID"], d["POS"], d["REF"], d["ALT"]))
            elif len(t) == 6:      # .bim: chromosome, ID, cM, position, ALT, REF
                rows.append((t[0], t[1], t[3], t[5], t[4]))
            elif len(t) == 5:      # .pvar without a header: chromosome, position, ID, REF, ALT
                rows.append((t[0], t[2], t[1], t[3], t[4]))
            else:
                sys.exit(f"{path}: a line of {len(t)} columns")
    return rows


def read_freq(path):
    """minor allele frequency by marker ID from plink2 --freq (ALT_FREQS)."""
    maf = {}
    with open(path) as f:
        cols = f.readline().lstrip("#").split()
        i, j = cols.index("ID"), cols.index("ALT_FREQS")
        for line in f:
            t = line.split()
            try:
                p = float(t[j].split(",")[0])
            except ValueError:
                continue
            maf[t[i]] = min(p, 1.0 - p)
    return maf


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--markers", required=True)
    a.add_argument("--out", required=True)
    a.add_argument("--genes", type=int, default=100)
    a.add_argument("--min-size", type=int, default=5)
    a.add_argument("--max-size", type=int, default=200)
    a.add_argument("--id-style", choices=["id", "cpra", "cpar"], default="id")
    a.add_argument("--chrom", default="")
    a.add_argument("--freq", default="")
    a.add_argument("--rarest", type=int, default=0)
    a.add_argument("--weights", action="store_true")
    a.add_argument("--annotations", default="lof,missense,synonymous")
    a.add_argument("--probabilities", default="0.2,0.5,0.3")
    a.add_argument("--prefix", default="GENE")
    a.add_argument("--seed", type=int, default=1)
    o = a.parse_args()
    rng = random.Random(o.seed)
    rows = read_markers(o.markers)
    if o.chrom:
        rows = [r for r in rows if r[0] == o.chrom]
    if o.freq:
        maf = read_freq(o.freq)
        known = [r for r in rows if r[1] in maf]
        for cut in (0.01, 0.001, 0.0001):
            print(f"markers with a minor allele frequency of at most {cut}: {sum(maf[r[1]] <= cut for r in known)} of {len(known)}")
        if o.rarest:
            limit = sorted(maf[r[1]] for r in known)[min(o.rarest, len(known)) - 1]
            ties = min(o.rarest, len(known)) - sum(maf[r[1]] < limit for r in known)
            rows = []
            for r in known:          # ties at the limit: the first ones of the table
                if maf[r[1]] < limit:
                    rows.append(r)
                elif maf[r[1]] == limit and ties > 0:
                    rows.append(r)
                    ties -= 1
            print(f"kept the {len(rows)} rarest markers (minor allele frequency up to {limit:g})")
    annos = o.annotations.split(",")
    probs = [float(x) for x in o.probabilities.split(",")]
    name = {"id": lambda r: r[1], "cpra": lambda r: f"{r[0]}:{r[2]}:{r[3]}:{r[4]}", "cpar": lambda r: f"{r[0]}:{r[2]}:{r[4]}:{r[3]}"}[o.id_style]
    genes, markers, at = 0, 0, 0
    with open(o.out, "w") as out:
        while genes < o.genes and at < len(rows):
            size = rng.randint(o.min_size, o.max_size)
            chrom = rows[at][0]
            members = []
            while at < len(rows) and len(members) < size and rows[at][0] == chrom:
                members.append(rows[at])
                at += 1
            if len(members) < o.min_size:
                continue
            genes += 1
            markers += len(members)
            g = f"{o.prefix}{genes}"
            out.write(" ".join([g, "var"] + [name(r) for r in members]) + "\n")
            out.write(" ".join([g, "anno"] + rng.choices(annos, weights=probs, k=len(members))) + "\n")
            if o.weights:
                out.write(" ".join([g, "weight"] + [f"{rng.randint(1, 100) / 10:g}" for _ in members]) + "\n")
    print(f"{o.out}: {genes} genes, {markers} markers")


if __name__ == "__main__":
    main()
