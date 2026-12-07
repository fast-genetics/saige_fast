#!/usr/bin/env python3
"""A simulated cohort with population structure and families as a PLINK fileset, of any size,
from a seed.

  simulate.py --n 5000 --m 100000 --out PREFIX [--k 10] [--fst 0.1] [--admixed 0.3]
              [--related 0.2] [--duplicates 0.001] [--spectrum common|sequencing]
              [--missing 0.0] [--seed 1] [--chunk 2000]

The model (Balding-Nichols subpopulations with admixture, the kind of structure popkin is
made for): every locus has an ancestral allele frequency p; each of K subpopulations has
its own frequency drawn from Beta(p (1 - F) / F, (1 - p)(1 - F) / F) with F = --fst; every
individual belongs to one subpopulation (its label), and a fraction --admixed of them draw
their ancestry from a Dirichlet distribution over all K instead; a genotype is two draws of
the allele with the individual's own frequency. A share --related of the individuals come in
families of eight over three generations (four founders A, B, C, D of one subpopulation; X
and Y, children of A and B; Z, child of X and C; W, child of Y and D), whose children get one
allele of each parent at every locus: parent and child, full siblings, grandparent and
grandchild, uncle or aunt, and first cousins, beside the unrelated. A share --duplicates are
copies of another individual (a sample genotyped twice, or identical twins).
--spectrum common draws p uniformly from 0.05 to 0.5 (a genotyping array); sequencing draws
it with density proportional to 1 / p from 1 / (4 n) to 0.5 (most variants rare, as
sequencing finds them). --missing sets that share of genotypes to missing, independently.

Writes PREFIX.bed/.bim/.fam, PREFIX.labs.txt (one label per individual), PREFIX.pedigree.tsv
(who is whose child or copy) and PREFIX.sim.txt (the settings, the numpy version and the
SHA-256 of the genotype file: the same settings and numpy version give the same file).
Needs numpy only. Synthetic data support claims about time and memory, not about identity
with the original."""
import argparse, hashlib, numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, required=True); ap.add_argument("--m", type=int, required=True); ap.add_argument("--out", required=True)
ap.add_argument("--k", type=int, default=10); ap.add_argument("--fst", type=float, default=0.1); ap.add_argument("--admixed", type=float, default=0.3)
ap.add_argument("--related", type=float, default=0.2); ap.add_argument("--duplicates", type=float, default=0.001)
ap.add_argument("--spectrum", choices=["common", "sequencing"], default="common"); ap.add_argument("--missing", type=float, default=0.0)
ap.add_argument("--seed", type=int, default=1); ap.add_argument("--chunk", type=int, default=2000)
a = ap.parse_args()
rng = np.random.Generator(np.random.PCG64(a.seed))
n, m, K, F = a.n, a.m, a.k, a.fst

# individuals: a home subpopulation, and for the admixed ones proportions over all of them
home = np.arange(n) % K
home.sort()
Q = np.zeros((n, K), dtype=np.float32)
Q[np.arange(n), home] = 1.0
mixed = rng.random(n) < a.admixed
if mixed.any():
    Q[mixed] = rng.dirichlet(np.full(K, 0.5), int(mixed.sum())).astype(np.float32)
# families: eight neighbours (so of one subpopulation, mostly) become A, B, C, D, X, Y, Z, W
father = np.full(n, -1); mother = np.full(n, -1); copy_of = np.full(n, -1); family = np.full(n, -1)
n_fam = int(a.related * n) // 8
starts = np.sort(rng.choice(n // 8, n_fam, replace=False)) * 8 if n_fam else np.array([], dtype=int)
for f, s0 in enumerate(starts):
    A, B, C, D, X, Y, Z, W = range(s0, s0 + 8)
    family[s0:s0 + 8] = f
    for child, pa, ma in ((X, A, B), (Y, A, B), (Z, X, C), (W, Y, D)):
        father[child], mother[child] = pa, ma
free = np.flatnonzero(family < 0)
n_dup = min(int(a.duplicates * n), len(free) // 2)
if n_dup:
    pick = rng.choice(free, 2 * n_dup, replace=False)
    copy_of[pick[:n_dup]] = pick[n_dup:]
is_child = father >= 0
gen1 = np.flatnonzero(is_child & ~is_child[np.maximum(father, 0)] & ~is_child[np.maximum(mother, 0)])   # X, Y
gen2 = np.setdiff1d(np.flatnonzero(is_child), gen1)                                                       # Z, W
dups = np.flatnonzero(copy_of >= 0)

pad = (-n) % 4
sha = hashlib.sha256()
with open(a.out + ".bed", "wb") as bed:
    head = bytes([0x6c, 0x1b, 0x01]); bed.write(head); sha.update(head)
    for start in range(0, m, a.chunk):
        L = min(a.chunk, m - start)
        if a.spectrum == "common":
            p = rng.uniform(0.05, 0.5, L)
        else:
            lo = 1.0 / (4 * n)
            p = lo * (0.5 / lo) ** rng.random(L)          # density proportional to 1 / p
        P = rng.beta(p[:, None] * (1 - F) / F, (1 - p[:, None]) * (1 - F) / F, (L, K)).astype(np.float32)
        pi = P @ Q.T                                        # L x n: every individual's own frequency
        g = (rng.random((L, n), dtype=np.float32) < pi).astype(np.uint8) + (rng.random((L, n), dtype=np.float32) < pi).astype(np.uint8)
        for kids in (gen1, gen2):                           # a child: one allele of each parent
            if len(kids):
                u = rng.random((2, L, len(kids)), dtype=np.float32)
                g[:, kids] = (u[0] < g[:, father[kids]] * np.float32(0.5)).astype(np.uint8) + (u[1] < g[:, mother[kids]] * np.float32(0.5)).astype(np.uint8)
        if len(dups):
            g[:, dups] = g[:, copy_of[dups]]
        code = np.array([3, 2, 0], dtype=np.uint8)[g]       # dosage 0, 1, 2 of the first allele as the codes of the file
        if a.missing > 0:
            code[rng.random((L, n), dtype=np.float32) < a.missing] = 1
        if pad:
            code = np.concatenate([code, np.zeros((L, pad), dtype=np.uint8)], axis=1)
        packed = (code[:, 0::4] | (code[:, 1::4] << 2) | (code[:, 2::4] << 4) | (code[:, 3::4] << 6)).tobytes()
        bed.write(packed); sha.update(packed)
with open(a.out + ".bim", "w") as f:
    for i in range(m):
        f.write(f"1\ts{i + 1}\t0\t{i + 1}\tA\tC\n")
name = lambda j: f"id{j + 1}" if j >= 0 else "0"
with open(a.out + ".fam", "w") as f, open(a.out + ".labs.txt", "w") as g:
    for i in range(n):
        f.write(f"pop{home[i] + 1}\tid{i + 1}\t{name(father[i])}\t{name(mother[i])}\t0\t-9\n"); g.write(f"pop{home[i] + 1}\n")
with open(a.out + ".pedigree.tsv", "w") as f:
    f.write("id\tfamily\tfather\tmother\tcopy_of\n")
    for i in np.flatnonzero((family >= 0) | (copy_of >= 0)):
        f.write(f"id{i + 1}\t{family[i] if family[i] >= 0 else '-'}\t{name(father[i])}\t{name(mother[i])}\t{name(copy_of[i])}\n")
with open(a.out + ".sim.txt", "w") as f:
    f.write(f"simulate.py --n {n} --m {m} --k {K} --fst {F} --admixed {a.admixed} --related {a.related} --duplicates {a.duplicates} --spectrum {a.spectrum} --missing {a.missing} --seed {a.seed} --chunk {a.chunk}\n")
    f.write(f"{n_fam} families of eight, {n_dup} copies\nnumpy {np.__version__}\nsha256 of the genotype file: {sha.hexdigest()}\n")
print(open(a.out + ".sim.txt").read(), end="")
