# Validation of saige_fast

What was compared with SAIGE 1.5.1, on what, with which result, and how to repeat it. Speed
and memory are in [BENCHMARKS.md](BENCHMARKS.md); what the result rests on and where SAIGE
itself fails in [SAIGE_NOTES.md](SAIGE_NOTES.md).

## The original, pinned

| | |
|---|---|
| SAIGE | 1.5.1, the image `wzhou88/saige@sha256:3ddcae781a74ceac3406ff2058fdd1fa4ba3df91ae00545359ffbb401d7a7a01` |
| In that image | R 4.4.3, OpenBLAS 0.3.30 (pthread), RcppArmadillo 15.0.2.2, RcppParallel 5.1.9, Matrix 1.7.4, data.table 1.17.8 |
| Recipe | `container/original/saige_original.def` |
| The other programs | GCTA 1.95.4, KING 2.3.2, PLINK 2.0.0-a.7.8, and R 4.4.3 with GMMAT 1.5.0, SKAT 2.2.5, GRAB 0.2.5, STAAR 0.9.8.2, GENESIS 2.36.0, FastSparseGRM 1.2: `container/original/grm_tools.def` |

**What "reproduced" means.** `createSparseGRM.R` writes two files: the matrix (Matrix Market
text) and the sample IDs. `saige_fast createSparseGRM --exact` with the same options writes
the same two files, byte for byte, under the same names; where SAIGE stops, it stops with
SAIGE's message. The method draws markers at random with a fixed seed (`set.seed(1)` in
SAIGE's script): the same markers are drawn, so there is nothing statistical to compare.

**SAIGE against itself.** Identity is asked against SAIGE held to one thread on a processor
with AVX2 and without AVX-512, where SAIGE wrote the same file every time it was run on the
same data (70 of 70 repeated runs, section 4). On processors with AVX-512, 4 of 22 runs of
SAIGE wrote a file that differs in one or two numbers, by less than 1e-4, from what SAIGE
wrote in its other runs of the same data on the same and on other machines; saige_fast
writes that usual file everywhere. The details are in section 4.

## 1. The bundled answer key (in `cargo test`, without SAIGE)

`tests/key/make_key.sh` runs SAIGE on 66 cases (`tests/key/cases.tsv`), each in its own R
process: SAIGE's example fileset and 15 small filesets made by `tests/key/make_sets.py`
(2 to 600 people, 300 to 4,000 markers; families, duplicates, 0 to 10% missing genotypes;
markers without variation, without any observed genotype, with a missing rate above the
limit, and with a frequency exactly at the limit; sample files with spaces or tabs, with and
without a last newline; a duplicate placed on the pair SAIGE does not compare). The options:
1 to 3,000 random markers (around the 32 and 64 elements where the dot product changes its
path), cut-offs from below zero (every pair is kept) to above one (none is), every filter,
the diagonal set to one (which gives the `pattern` header), 1 to 8 threads. In 4 cases SAIGE
stops for too few markers; the key then holds its message.

| What is compared with SAIGE 1.5.1 | How much | Different |
|---|---:|---:|
| The two files, or the message SAIGE stops with: every case with the threads of the key, with 1 and with 5 threads, and without vector instructions | 264 runs | **0** |
| The default mode against the exact mode: the same file (47 cases), or the same file with the one pair SAIGE does not compare added, and a note (15 cases) | 62 cases | as intended |
| Called from R (`validation/call_from_r.R`): the value `identical()` to that of `SAIGE::createSparseGRM()`, the files, the state of R's random number generator afterwards, the message of the stop; with and without files, after `set.seed()` and after further draws | 12 cases | **0** |

`saige_fast selftest` runs two of the cases (the defaults, and every pair) on both paths of
the machine it runs on.

The routines the result rests on have their own keys in
[fast_core](https://github.com/fast-genetics/fast_core) 0.11.0, tested on Linux x86-64 and
arm64, macOS and Windows: OpenBLAS's `sdot` and Armadillo's `dot` (354 pairs of vectors from
the real library, every bit), the file CHOLMOD writes (5,547 numbers and six matrices from
Matrix 1.7-4), R's `sample()`.

## 2. The public campaign: 1000 Genomes

The 30x panel of the 1000 Genomes Project (3,202 people of 26 populations, 602 trios among
them), prepared as a relationship matrix is prepared in practice
(`validation/public/prepare.sh`): single-nucleotide variants with a frequency of 1% or more,
pruned (`--indep-pairwise 500 50 0.2`), 200,000 of them drawn by PLINK. The filesets: all
people (`kg_all`), each of the five continental groups, and chromosome 22 unpruned (189,728
markers in strong linkage). The runs are in `validation/public/runs.tsv`: the defaults on
every fileset, and other cut-offs, numbers of random markers, frequency limits and the
diagonal of ones on some. SAIGE held to one thread and saige_fast back to back
(`validation/campaign.sh`). The panel has no missing genotypes; those are in the key and in
the simulated cohorts.

| What is compared with SAIGE 1.5.1 | How much | Different |
|---|---:|---:|
| The matrix and the sample IDs, 17 runs on 7 filesets (490 to 3,202 people; 757 to 1,045,410 entries) | 34 files | **0** |

## 3. Simulated cohorts

`validation/synthetic/simulate.py` (from popkin_fast): one population, a fifth of the people
in families of eight over three generations, 0.1% duplicates, 100,000 common markers, 0.5%
missing genotypes, from a seed. Synthetic data support claims about time and memory; the
comparisons below are a by-product, and are reported because they cover sizes the public
data cannot.

| What is compared with SAIGE 1.5.1 | How much | Different |
|---|---:|---:|
| SAIGE held to one thread, processors with AVX2 (AMD Zen 3): 2,000 to 100,000 people, in two jobs | 10 runs | **0** |
| The same, each fileset many times (`validation/repeat_saige.sh`): 2,000, 5,000 and 20,000 people | 70 runs | **0** |
| SAIGE on 5,000 people, 4 times with 16 threads and twice with one (the processor of this job was not recorded) | 6 runs | **0** |
| SAIGE on a GitHub runner (Intel Xeon with AVX-512), one thread and four: SAIGE's example and 2,000 to 20,000 people, and 5,000 people five more times | 15 runs | 1 (see section 4) |
| SAIGE with 16 threads on a processor with AVX-512 (AMD Zen 4): 2,000 to 200,000 people | 7 runs | 3 (see section 4) |

saige_fast itself wrote the same file for 100,000 people with 1, 2, 4, 8, 16 and 32 threads,
and the same files on Zen 3, Zen 4 and the Intel Xeon.

## 4. Where SAIGE differed from itself

In 4 runs SAIGE's file was not the file of saige_fast. In each of them it was also not the
file SAIGE wrote for the same data in another run:

| Data | The run of SAIGE | What differs | SAIGE's other runs of the same data |
|---|---|---|---|
| 5,000 people | 16 threads, AMD Zen 4 | the diagonal of sample 1, by 8.9e-5 | 44 runs in four jobs, on three kinds of processor, gave the file of saige_fast |
| 20,000 people | 16 threads, AMD Zen 4 | the diagonal of sample 3 by 2.7e-6, and the value of samples 3 and 7 by 1.1e-5 | 13 runs in four jobs gave the file of saige_fast |
| 200,000 people | 16 threads, AMD Zen 4 | the diagonals of samples 1 and 3, by 2.6e-5 and 1.2e-5 | not run again (20 minutes) |
| 20,000 people | one thread, Intel Xeon with AVX-512 | not kept (the file was not saved) | the run with four threads on the same machine, minutes earlier, gave the file of saige_fast |

All of them were on processors with AVX-512, where 18 other runs gave the usual file; none
of the more than 170 runs on processors known to be without AVX-512 differed. What differs is always a
value of one of the first four samples of the file, by less than 1e-4, and the set of
related pairs is the same. The cause was not established. It is not the kernel of the dot
product (section 2 of SAIGE_NOTES.md): that would change which pairs are candidates, not a
value. For the comparison it means: saige_fast reproduces the file SAIGE writes in all but
rare runs on such processors, and in those runs SAIGE does not reproduce itself.

## 5. Other programs

**SAIGE's own next step** (`validation/consumers/saige_step1.sh`): the null model of
SAIGE's documentation example (`step1_fitNULLGLMM.R` with
`--useSparseGRMtoFitNULL=TRUE`), binary and quantitative trait, once with the matrix SAIGE
made and once with the one saige_fast made in its default mode: the variance ratio files are
the same bytes and the null models `identical()`.

**The exports** (`validation/consumers/run.sh`), on 10,000 simulated people with a simulated
polygenic trait, a cut-off of 0.05, 20,000 markers tested. Each program was given the matrix
of saige_fast and, beside it, the matrix of its own documented route: GCTA's sparse matrix
(`--make-grm`, `--make-bK-sparse 0.05`), which is also what GRAB's own helper builds on.

| Check | Result |
|---|---|
| `read_sparse_grm()`: the matrix in R | a `dsCMatrix` with the sample IDs as names; the numbers of `Matrix::readMM()` of the file |
| `--export=gcta`, `--export=grab`: the files read back | the matrix, exactly |
| Related pairs: in both matrices / only saige_fast / only GCTA | 4,010 / 0 / 0 |
| Values of the pairs in both: largest difference, correlation | 0.0091, 0.999999 |
| Diagonal: largest difference, correlation | 0.0030, 0.9994 |
| GCTA fastGWA (`--grm-sparse`, `--fastGWA-mlm`): runs; -log10 p with the two matrices | correlation 1.000, largest difference 0.008 |
| GMMAT `glmmkin` (quantitative): variance components (residual, genetic) | 0.487, 0.513 against 0.490, 0.508 |
| GMMAT `glmmkin` (binary): genetic variance | 0.2155 against 0.2159 |
| GMMAT `glmm.score`: -log10 p with the two matrices | correlation 1.000, largest difference 0.0005 |
| STAAR `fit_null_glmmkin(use_sparse = TRUE)`: variance components | those of GMMAT |
| STAAR `STAAR()` on the null model, a set of 40 markers | runs |
| GRAB `GRAB.NullModel` and `GRAB.Marker` (POLMM, ordinal trait): -log10 p with the two matrices | correlation 0.999998, largest difference 0.012 |

The small differences between the two matrices are the two estimators (SAIGE fills missing
genotypes, GCTA skips them pair by pair), not the export.

**The programs that make such a matrix** (GCTA, KING, PLINK 2, FastSparseGRM), on the same
people: BENCHMARKS.md, section 4.

## The other platforms

The released binary is for Linux x86-64, and so is everything above. On Linux arm64, macOS
on Apple silicon and Windows x86-64 the program is built from source and was not run by us:
`cargo check --release --tests` passes for the three targets, the vector instructions have a
plain path beside them that the tests run on Linux x86-64 (the 66 runs "without vector
instructions" above), and the routines of fast_core are tested on all four platforms. That
is weaker than running the answer key there; `saige_fast selftest` and `cargo test
--release` do it on the user's machine in under a minute. Nothing in the method calls a
maths library, so a difference would have to come from the compiler, not from the platform's
library.

## Running it

```bash
cargo test --release                                  # the answer key: 264 runs, the default mode, no SAIGE needed
bash tests/key/make_key.sh                            # rebuild the key (inside the image of container/original/saige_original.def)

# the public campaign (inside the image of grm_tools.def for the preparation, of saige_original.def for the runs)
bash validation/public/prepare.sh <prefix of the per-chromosome filesets> <sample table> work/
SAIGE_ENV=RCPP_PARALLEL_NUM_THREADS=1 SAIGE_LABEL="SAIGE, one thread" bash validation/campaign.sh saige_fast out/ 1 work/kg_EUR
bash validation/repeat_saige.sh saige_fast work/kg_EUR 10 out/        # does SAIGE write the same file every time?

# simulated cohorts
python3 validation/synthetic/simulate.py --n 20000 --m 100000 --k 1 --fst 0.001 --admixed 0 --spectrum common --missing 0.005 --related 0.2 --out work/h20000

# the other programs (inside the image of grm_tools.def)
bash validation/consumers/run.sh saige_fast work/h10000 cons/ 8
bash validation/makers/run.sh saige_fast work/h10000 work/h10000.pedigree.tsv 10000 mk/ 16
bash validation/public/makers.sh saige_fast work/kg_all work/kg_dense <sample table> pmk/ 16
```

The per-chromosome filesets of the 1000 Genomes panel are made by
`validation/public/01c_build_1000g_panel.sh` of
[cojo_fast](https://github.com/fast-genetics/cojo_fast); the sample table is
`20130606_g1k_3202_samples_ped_population.txt` of the 1000 Genomes high-coverage collection.
The measurement on a GitHub runner was a one-off job that ran `validation/campaign.sh` there,
with SAIGE from its image through Docker; it is not kept in the repository.
