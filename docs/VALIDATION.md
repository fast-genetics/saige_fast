# Validation of saige_fast

What was compared with SAIGE, on what, with which result, and how to repeat it. Sections 1 to 5 are the sparse relationship matrix (against SAIGE 1.5.1), section 6 the null model and the single-variant tests, section 7 the genotype formats of step 2 (both against SAIGE 1.5.3). Speed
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

`validation/synthetic/simulate.py` (the reference script of the `port-tool` skill): one population, a fifth of the people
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
| `read_sparse_grm()` in R | `dsCMatrix`, 10,000 samples and 14,010 stored values. The comparison with `Matrix::readMM()` returned [`FALSE`](results/consumers_head.tsv). |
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

The two estimators handle missing genotypes differently. SAIGE fills them and GCTA skips
them pair by pair. The failed R check compares two readings of the **same** matrix, so
that difference between estimators cannot explain it. The saved result gives no location
or size of the discrepancy. The original script printed the failure and continued.
`validation/consumers/consumers.R` now stops if either the values or the nonzero counts
disagree. In a separate check with Matrix 1.7-6, all 16 matrices from the independent
review (300 to 321 samples) passed. Changing one stored value by 0.5 made the check
fail. The 10,000-sample result remains unresolved.

**The programs that make such a matrix** (GCTA, KING, PLINK 2, FastSparseGRM), on the same
people: BENCHMARKS.md, section 4.

## 6. Steps 1 and 2 (SAIGE 1.5.3)

| | |
|---|---|
| SAIGE | 1.5.3 (tag v1.5.3 of 2026-11-17). No image of 1.5.3 was published under that name; the authors' image `wzhou88/saige:1.5.3-test-noadjCov`, pinned by digest, holds the R code, the C++ code and the example data of the tag |
| In that image | R 4.5.2, OpenBLAS 0.3.34, SuperLU 7.0.1, RcppArmadillo 15.6.2, RcppParallel 5.1.11, Matrix 1.7-6, data.table 1.18.6, Boost 1.90 |
| Recipe | `container/original/saige_1.5.3.def` |

**What "reproduced" means.** `saige_fast fitNULLGLMM` writes the model file and the variance
ratio file of `step1_fitNULLGLMM.R`: the variance ratio file byte for byte, the model file
with the same stream inside its compression (R loads an `identical()` object).
`saige_fast SPAtests` writes the result file of `step2_SPAtests.R` byte for byte. Each reads
the other program's files: SAIGE's step 2 gives the same results from a model of saige_fast
(9 cases). The reference is SAIGE held to one thread
(`RCPP_PARALLEL_NUM_THREADS=1`), because its results change with the number of threads, and
OpenBLAS with its kernels for processors with AVX2 and without AVX-512
(`OPENBLAS_CORETYPE=Haswell`); on such processors SAIGE 1.5.3 wrote the same files in every
repeated run.

| What was compared | How much | Different |
|---|---:|---:|
| Step 1 on SAIGE's example data (1,000 people, 128,868 markers): both traits and the options (no leave-one-chromosome-out, covariates fitted or as offset, no transform, no covariates, a factor covariate, missing values, a subset of samples, categorical variance ratios, the fit's tolerances and starting values, the diagonal set to one, ...) | 29 runs | **0** |
| Every intermediate result of four of those runs (each solve, each trace estimate, each update of the variance components: 240 to 366 per run), bit for bit | 4 runs | **0** |
| Step 1 with a sparse relationship matrix on the same data (SAIGE's matrix of its example fileset): both traits, covariates fitted or as offset, a higher cut-off, categorical ratios, missing values, a subset and another order of the samples | 12 runs | **0** |
| Step 1 with a sparse matrix on 50,000 simulated people (19,054 related pairs), both traits (simulated data, an additional check) | 2 runs | **0** |
| Step 1 with the full matrix and a second set of variance ratios with the sparse one (`--useSparseGRMforVarRatio=TRUE`, the rows `sparse`): both traits, leave-one-chromosome-out on and off, covariates fitted or as offset, no covariates, a subset of the samples, categorical ratios (also eight categories); on one and on eight threads | 11 runs | **0** |
| Step 2 on the same data: both traits, the filters, the allele order, the exact test on and off, the saddlepoint cut-off, no covariate adjustment, categorical ratios, leave-one-chromosome-out on and off, models fitted with a sparse matrix | 31 runs, 405,161 tests | **0** |
| Step 2 with a sparse matrix and the fast test on the same data (`validation/step2/cases_sparse.txt`): both traits, the cut-off of the relatedness, the fast test and its cut-off, no covariate adjustment, categorical ratios, the variance ratio files step 2 stops on, models fitted with the full or the sparse matrix, PLINK 1, PLINK 2, BGEN, VCF and SAV files; on one, three and eight threads | 107 runs: 95 result files, 12 stops in both | **0** |
| End to end: the 92 of those runs on the models with the rows `sparse`, from the model and ratio file of saige_fast's own step 1, against SAIGE's step 2 on SAIGE's step 1; on one and on eight threads | 92 runs: 85 result files (38 with the fast test), 7 stops in both | **0** |
| The bundled answer key (240 simulated people in families, 2,640 markers, in `cargo test`): step 1 with the full and with a sparse matrix, step 2 with SAIGE's model and with the model of saige_fast, on one and on three threads; the variance ratios with a sparse matrix; step 2 with a sparse matrix and the fast test (without the `sp_` cases of the next row) | 12 + 11 + 9 cases | **0** |
| Damaged and missing files of the sparse matrix on the bundled set (`validation/step1/cases_small_odd.txt`, the `sp_` cases of `validation/step2/cases_small_sparse.txt`, in `cargo test`): a matrix file cut within an entry, at the end of a line, after more entries than counted; entries that are there more than once (added up before the cut-off); a blank line within and at the end of the file of IDs; an ID that is there twice; no ID of the matrix in the model; missing files and arguments; other stops of step 1 after its files are created. Compared: the exit status, the files left (absent, empty or written) and every written file | 27 step 1 runs (19 stops; 10 models and 8 ratio files written) + 17 step 2 runs on one and three threads (14 result files, 1 of them the header only, 4 stops) | **0** |
| *Additional checks on simulated data* (`validation/synthetic/cohorts.tsv`; not counted in the README): | | |
| Simulated cohort of 5,000 people, 100,000 markers, both traits: model, variance ratios, and the 100,000 tests of step 2 | 2 runs | **0** |
| Simulated cohorts of 50,000, 400,000 and 800,000 people: the 100,000 tests of step 2 with SAIGE's model (SAIGE's models there come from its threads and are not comparable themselves) | 6 runs, 600,000 tests | **0** |
| The same cohorts, step 2 with the sparse matrix of `createSparseGRM`: a model fitted on it, the full-matrix model with the rows `sparse`, and the fast test, both traits; saige_fast on one thread and on 8 (50,000) or 32 threads (400,000 and 800,000) against SAIGE on one ([BENCHMARKS.md](BENCHMARKS.md), section 8) | 18 result files, 36 runs of saige_fast, 1.8 million tests | **0** |
| Called from R (`fitNULLGLMM_fast`, `SPAGMMATtest_fast` against SAIGE's functions): model, variance ratios, the state of R's random generator afterwards, the result of step 2 (one case with the sparse ratios and the fast test, one conditioned on two markers); step 2 with a sparse matrix and the fast test (`validation/step2_sparse_from_r.R`) | 6 + 3 cases | **0** |
| SAIGE's own step 2 on the models of saige_fast | 9 cases | **0** |

The case of SAIGE's own list with `--is_Firth_beta=TRUE` (`b_firth`) is compared in section 9
and not counted above. Not compared at 50,000 people: the model of step 1,
because SAIGE on one thread would need hours there; SAIGE with 8 threads gave variance
ratios that differ from those of saige_fast from the eighth digit (1.28226735 and
1.28226734), as its own results differ between numbers of threads.

How to repeat it (the first inside the image of `saige_1.5.3.def`, the second with
`saige_fast` on the PATH):

```bash
bash validation/step1/run_cases.sh original <SAIGE extdata/input> s1/ 8      # SAIGE's files for the 41 cases (it makes the sparse matrix first)
bash validation/step1/run_cases.sh fast     <SAIGE extdata/input> s1/ 8      # compare
bash validation/step2/run_cases.sh original <SAIGE extdata/input> s1/ s2/ 8
bash validation/step2/run_cases.sh fast     <SAIGE extdata/input> s1/ s2/ 8
RECORD_OUT=rec.rds Rscript validation/step1/record.R <step 1 options>        # SAIGE's intermediate results
Rscript validation/step12_from_r.R run 1 saige|fast <program> tests/key/step12 out/    # the calls from R
```

The bundled key is made by `examples/sim_fileset.rs` and `examples/sim_pheno.rs` and the two
`cases_small.txt` files through the same scripts (`FILESET`, `PHENO` and `CASES` in the
environment).

### Held-out review of the sparse matrix

A review of step 2 with a sparse matrix and the fast test, and of step 1 with
`--useSparseGRMforVarRatio=TRUE`, by a second model on a set of its own, as the
[`review-port` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/review-port/SKILL.md)
of the organisation prescribes.

| | |
|---|---|
| Date | 2026-12-11 |
| Directed by | the repository owner |
| The port | written by Claude Fable 5.2 and Claude Opus 5.5 in Claude Code |
| The review | Claude Sonnet 5.5, a subagent in Claude Code. Before it fixed its set it had read only `AGENTS.md`, the recipe of the original, the help of the binary and SAIGE's source: not the port's tests, validation files, other documents or source |
| The set | `validation/heldout/2026-12-11/`; the SHA-256 of its `manifest.tsv`, `80ea138ad6bce00801df9eec90f42da9443a6a1c222a7a348382c6c1787dd525`, was posted in fast-genetics/skills, issue 86, before the port was run on it |
| Binary of the first run | commit 5937ca5 |
| Binary after the fixes | commit 835b689 |

**The set.** 373 calls of `SPAtests` and 42 of `fitNULLGLMM`, on **simulated data**: 1,000
people from the reference simulator (`simulate.py`), 40% of them in families of eight. Five
sparse matrices made by SAIGE's own `createSparseGRM.R` (cut-offs 0.125 and 0.05, the
samples in another order, 60 people left out, the diagonal set to one). The expected output
is that of SAIGE 1.5.3 in the pinned image on one thread. SAIGE ran the whole set twice with
the same bytes.

*What it covers:* both traits; models fitted on the sparse matrix (with and without
variance ratios) and on the full matrix with the rows `sparse`, with and without
categorical ratios and leave-one-chromosome-out; the fast test, also without a matrix with
`--is_noadjCov=TRUE`; `--relatednessCutoff` from 0.05 to 0.9; the five genotype formats; the
marker filters, missing genotypes, `--SPAcutoff`, `--max_MAC_for_ER`, `--is_output_moreDetails`;
ratio files of one column, without the rows `sparse`, with only those, empty or cut short;
ID files in another order, with model samples missing or extra samples, duplicated,
unknown or blank IDs; matrix files cut short, empty, with a shifted header; option values
SAIGE stops on; an extreme trait (smallest p-value about 1e-172); 38 calls of step 2 on the
model of saige_fast's own step 1, and 24 calls with options drawn at random (seed 20261211).

*Overlap with the porter's key:* about 300 of the 373 calls of step 2 and 25 of the 42 of
step 1 had a counterpart in substance in `validation/step2/cases_sparse.txt` and the step 1
lists; none of the three wrong behaviours of the first run did.

*What is compared:* step 2, the result file byte for byte or that there is none, and the
exit status, zero against non-zero; step 1, the exit status, the variance ratio file byte
for byte, and the model file as its uncompressed serialization (as claimed in this
section). Messages and logs are not compared. The comparison was shown to fail: with one
byte of one expected file changed it reports that call with the line and the column.

*How to run it again:* `validation/heldout/2026-12-11/README.md`. The inputs, models and
SAIGE's files (`set_small.tgz`, 38 MB, synthetic) are attached to the release v0.5.0.

**The first run: 366 of 373 calls of step 2 and 32 of 42 of step 1 identical**, with 1 and
with 8 threads alike:

| | Calls | What differed | What became of it |
|---:|---|---|---|
| 1 | `mat_ids_duplicated` | an ID file of the matrix with an ID twice: SAIGE runs, saige_fast stopped | fixed: the files of the matrix are read as R reads them (fast_core 0.18.0): an ID that is there twice gives its sample two rows, as `merge()` does |
| 2 | `mat_mtx_truncated` | a matrix file cut within a line: `readMM()` warns and SAIGE runs, saige_fast stopped | fixed: the file is read as far as `readMM()` reads it, an entry cut in the middle has the value NA |
| 3 | `mat_ids_short_lines` | a blank line in the ID file: SAIGE stops, saige_fast ran | fixed: a blank line is the empty ID, as `fread()` reads it |
| 4 to 6 | `e_nomtx`, `e_noids`, `e_noidsarg` | step 1 with a missing matrix or ID file: both stop, SAIGE leaves two empty files, saige_fast none | fixed: step 1 creates its two files before it checks its input, as SAIGE does |
| 7, 8 | `bed_qF_vr_sparseonly`, `bed_bF_vr_sparseonly` | a ratio file with only the rows `sparse`: SAIGE crashes after writing the header, saige_fast stops before it writes the file | not changed: a crash of SAIGE is not reproduced |
| 9 to 17 | 7 calls of step 1, 2 of step 2 | options the documents list as refused (the sparse ratios with a fit on the sparse matrix, `--skipVarianceRatioEstimation=TRUE` with that fit, `--sparseGRMFile` without either option, `--usePCGwithSparseGRM`, `--max_MAC_for_ER=20`) and a call on a refused model | not changed: not ported, refused with a message |

(From 0.10.0 `--max_MAC_for_ER=20` runs: the exact test of 13 to 20 carriers is counted
correctly in the default mode, section 6.1 below.)

**After the fixes: 369 of 373 calls of step 2 and 35 of 42 of step 1 identical**, with 1 and
with 8 threads alike; the calls left are rows 7 to 17. The reviewer ran 25 further inputs of
its own next to the three of rows 1 to 3 (a duplicated ID at other places, matrix files cut
at other places, blank lines elsewhere, line ends of Windows, no final line end, an entry
more than counted, a comment within the entries): all 25 gave SAIGE's files and exit status.

**Other findings, and what became of each.**

* The help of `fitNULLGLMM` listed the sparse variance ratios as refused. Corrected.
* "Stops as in SAIGE" held for the stops of the porter's own cases, not for every damaged
  file of the matrix and its IDs. After the review the porter also found that an entry of
  the matrix file that is there twice gave another model in step 1 without a message (R
  adds such entries up; now done here too) and that step 1 crashed when no ID of the matrix
  is in the model (now SAIGE's stop). The cases of all of these are in the bundled key
  (`validation/step1/cases_small_odd.txt`, the `sp_` cases of
  `validation/step2/cases_small_sparse.txt`).
* The reviewer found no test that cannot fail, no special-casing of a test input and no
  tolerance in a comparison.

### 6.1 The exact test of 13 to 20 carriers (0.10.0)

SAIGE 1.5.3 counts the configurations of its exact test with factorials in `int` and stops or
crashes from 13 carriers on (`docs/SAIGE_NOTES.md`, section 9). The default mode counts them
exactly; the reference for it is SAIGE 1.5.3 with only that count corrected
(`validation/step2/saige_er_count.diff`), and for `--exact` SAIGE 1.5.3 itself. Both were
built from the tag in this session's environment, not in the image above: on the other
single-variant cases of the bundled key that build gives the image's bytes, but its region
files of the set tests differ from the image's in the last digits, so only single-variant
files and `.singleAssoc.txt` were compared with it.

| What | Calls | Different |
|---|---:|---:|
| Bundled key (`validation/step2/cases_small_er.txt`): a VCF of dosages with 4, 12, 13, 16 and 19 carriers, and the PLINK fileset with `--max_MAC_for_ER=20` (3 tests of 13 to 16 carriers); 1 and 3 threads, the plain path, both modes | 12 runs | **0** |
| SAIGE's example data: chromosome 1 of the large fileset with `--max_MAC_for_ER=20` (5,858 markers, 7 tests of 13 to 20 carriers), and a VCF of dosages made from its samples (at the default settings) | 2 calls | **0** |
| The same with `--condition` (a conditioning marker of 15 carriers) and the set tests (`.singleAssoc.txt`, with and without `--condition` and `--MACCutoff_to_CollapseUltraRare=0`) | 5 calls | **0** |

With `--exact` saige_fast writes SAIGE 1.5.3's result and index files, the chunks finished
before the marker it stops at (none for the VCF of dosages, 8 of 22 for the fileset), and
stops at that marker with exit status 1, where SAIGE stops with `vector::_M_range_check`.
SAIGE 1.5.4 (the head of 15 December 2026) stops on the VCF of dosages too.

## 7. Step 2 on the other genotype formats (SAIGE 1.5.3)

Step 2 reads BGEN, PLINK 2 (PGEN), VCF and SAV files with readers of its own
(`src/step2/{source,bgen,pgen,vcf,bgzf,sav}.rs`). The reference is the same as in section 6:
SAIGE 1.5.3 in its image, held to one thread, which reads these files through its own BGEN
parser, pgenlib and savvy 2.2.0. A case counts as the same when the result file is the same
bytes, or, where SAIGE stops with an error, when saige_fast stops too with a non-zero exit
status.

**What is claimed where SAIGE stops, and what is not.** In the 23 cases of the key below
where SAIGE stops, the result file was also left in the same state by both (absent, or with
the header only). SAIGE writes its results a chunk of markers at a time
(`--markers_per_chunk`), and for these four formats saige_fast does the same, so a run that
stops at a marker in the middle of a file leaves the chunks that were finished, as SAIGE
does when it stops in order. (The first version wrote line by line and left the lines
before the marker; the held-out review below found that on a BGEN file with one haploid
sample at the eleventh marker, and it was changed.) Not claimed: the files on which SAIGE
itself does not stop in order but crashes, which in the review were damaged or unusual BGEN
files; saige_fast stops with a message and a non-zero exit status there, and what it leaves
is not what the crash leaves. Up to 0.6.1 the lines of a PLINK 1 fileset were written as
the markers were tested; since 0.7.0 they are written per chunk too (the Firth fit can stop
a run there, section 9).

**The answer key on SAIGE's files** (`validation/step2/cases_formats.txt`, 76 cases):

| Cases | On | How many | Success with identical files | Both stop | Different |
|---|---|---:|---:|---:|---:|
| `bgen_` | SAIGE's example BGEN files (`extdata/input`): both traits, imputed data with `--minInfo`, both allele orders, the two kinds of sample file and none, a list of IDs, ranges of one and of three lines, with and without leave-one-chromosome-out, two chromosomes, small chunks, the `mean` fill, a subset of the samples | 15 | 10 | 5 | **0** |
| `vcf_`, `sav_` | SAIGE's example VCF files (21 cases) and its SAV file (2): `GT` and `DS`, a field that the file does not hold, missing genotypes with the three fills, a contig named `chr1`, records with three alleles, a variant without any genotype, a list of IDs, a ranges file, small chunks, a `.tbi` index | 23 | 16 | 7 | **0** |
| `pgen_` | PLINK 2 filesets made from SAIGE's example data with PLINK 2 (`make_pgen_inputs.sh`): hard calls of 100 and of 128,868 markers, a compressed variant file, dosages, missing genotypes, three alleles, a list of IDs, a ranges file, both allele orders | 19 | 15 | 4 | **0** |
| `pgenm_` (*simulated genotypes; not counted in the README*) | small PLINK 2 filesets of simulated genotypes for the 1,000 samples of the models (`make_pgen_more.R`), made to reach what the example data does not: records that refer to an earlier variant, lists of differences, positions out of the order of the file, dosages with and without phase, 3 to 25 alleles, allele counts in the header (`pgen_add_allele_counts.R`), one fixed-width storage mode, a PLINK 1 file under the name of a PLINK 2 file, a sample table with the family first | 19 | 12 | 7 | **0** |
| All | | 76 | 53 | 23 | **0** |

**Recheck for 0.11.1.** The previous table counted 59 result files and 17
absent files. Six stops left a header, so the file counts overstated the
number of successful calls. The [76 comparisons](../validation/heldout/2026-12-15/results/formats.tsv)
record both exit status and file contents. Both modes matched SAIGE 1.5.3
on all 76 calls and all 112 files, including 53 indexes. One successful call
(`vcf_ds_asgt`) wrote a header and an index with no data rows.

This comparison isolates step 2. Both programs used the same five models
and variance ratios from the cases in section 6. SAIGE made `b_noloco`
and `b_include`. The candidate made `b_default` (the model stream and
ratio matched SAIGE), `q_default` and `q_noloco`. The two quantitative
fits were shared inputs. This check does not compare their fitting. The
run used one thread, the Haswell profile and PLINK 2 a.7.8.

**The bundled key** (`cargo test`, no SAIGE needed): the small simulated fileset of the key
of section 6 as PLINK 2, BGEN, VCF and SAV files, once with hard calls (`g.*`) and once with
made-up dosages (`d.*`), in `tests/key/step12/fmt`
(`validation/step2/make_small_formats.sh`, `make_small_sav.sh`, `add_dosage.py`), and SAIGE's
result files for the 11 cases of `validation/step2/cases_small_formats.txt` in
`tests/key/step12/s2f`. The test `step2_on_the_other_formats_gives_the_file_of_saige` runs
every case on one and on three threads: 11 cases, none different. `saige_fast selftest`
runs one of them (the PLINK 2 fileset with dosages, three threads).

**Files that were cut short, and a record without an alternative allele** (added after the
held-out review; simulated data, the files of the bundled key; not counted in the README):
`validation/step2/make_small_cut.py` cuts the VCF and SAV files with dosages of
`tests/key/step12/fmt` at several points (after 30 and 60 per cent of the bytes, between two
BGZF blocks, inside the checksum that ends a block, inside the header; for SAV after 30 and
60 per cent, between two zstd frames, inside the header), each with the index of the whole
file, and writes a VCF whose sixth record of chromosome 1 has ALT `.`. The 19 cases of
`validation/step2/cases_small_cut.txt` (10 on cut VCF files, 8 on cut SAV files, 1 on the
record with ALT `.`) were run through SAIGE and through saige_fast: 17 result files the same bytes, and 2 cases
where SAIGE stops and saige_fast stops too; none different. Their
result files are not in the repository; the rerun is below.

*Additional check on simulated data* (not counted in the README): the simulated cohorts of
`validation/synthetic/cohorts.tsv` in the four formats (`validation/synthetic/make_formats.sh`),
the result file of saige_fast against SAIGE's with SAIGE's model: at 400,000 and at 800,000 people, quantitative and binary, in each of the five formats (PLINK, PGEN and BGEN with 100,000 markers, VCF and SAV with 5,000), the result file is SAIGE's byte for byte on 1 thread and on 32 (20 files, 40 runs of saige_fast; [BENCHMARKS.md](BENCHMARKS.md), section 8).

**Not reached by any case.** PLINK 2 does not write them, and SAIGE's example data does not
hold them, so these parts follow the code of SAIGE's readers without a run of SAIGE behind
them: the fixed-width dosage modes, a separate `.pgi` index and the all-zero record type of
PLINK 2; a `.tbi` index read for a query in VCF; the sparse and PBWT-sorted vectors of SAV.
(Phased `GT` and haploid calls in VCF were on this list; the held-out set below reaches
both, and they give SAIGE's file.)

How to repeat it (`s1/` holds SAIGE's models of section 6; `PG` is the directory of the
PLINK 2 filesets, `PM` that of the simulated ones, by default `$PG/more`):

```bash
bash validation/step2/make_pgen_inputs.sh <SAIGE extdata/input> pg/            # needs plink2 and R (the image of grm_tools.def)
CASES=validation/step2/cases_formats.txt PG=pg bash validation/step2/run_cases.sh original <SAIGE extdata/input> s1/ s2f/ 8   # in SAIGE's image
CASES=validation/step2/cases_formats.txt PG=pg bash validation/step2/run_cases.sh fast     <SAIGE extdata/input> s1/ s2f/ 8   # compare
bash validation/step2/pgen_contents.sh s1/ pg/big pg/more/ld                   # which record types a fileset holds

# the bundled key again
bash validation/step2/make_small_formats.sh tests/key/step12/small fmt/        # needs plink2, bgenix, bcftools, bgzip, python3
bash validation/step2/make_small_sav.sh fmt/                                   # in SAIGE's image (the sav program of savvy)
CASES=validation/step2/cases_small_formats.txt PG=fmt bash validation/step2/run_cases.sh original <SAIGE extdata/input> tests/key/step12/s1 out/ 4

# the files that were cut short (from the files of the bundled key)
python3 validation/step2/make_small_cut.py tests/key/step12/fmt cut/           # needs bgzip and tabix
CASES=validation/step2/cases_small_cut.txt PG=cut bash validation/step2/run_cases.sh original <SAIGE extdata/input> tests/key/step12/s1 cutout/ 4   # in SAIGE's image
CASES=validation/step2/cases_small_cut.txt PG=cut bash validation/step2/run_cases.sh fast     <SAIGE extdata/input> tests/key/step12/s1 cutout/ 4
```

`run_cases.sh original` writes for every case the result file, the log and the exit status;
`run_cases.sh fast` prints for every case the two exit statuses and whether the result files
are the same bytes. It needs Python 3 and returns a nonzero status on any failed comparison
or an empty selection. It compares companion files even when using a bundled key without
a `.files` list. Older bundled keys omit `.exit` on success. For these keys the comparator
expects exit 0 when it finds a result and index without a manifest or log. It checks
Firth counts when the original's log is available.

### Held-out review

A review of the genotype formats by a second model on a set of its own, as the
[`review-port` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/review-port/SKILL.md) of the organisation
prescribes.

| | |
|---|---|
| Date | 2026-12-10 |
| Directed by | the repository owner |
| The port | written by Claude Fable 5.2 in Claude Code |
| The review | Claude Opus 5.5, a subagent in Claude Code. Before it fixed its set it had read only `AGENTS.md`, the recipe of the original, the help of the binary and SAIGE's source: not the port's tests, validation files, other documents or source |
| The set | `validation/heldout/2026-12-10/`; the SHA-256 of its `manifest.tsv`, `25a90f1cdde8229864cd0a16e78c69c90fbb70f1d9d22d90bfd87abc2e070ae4`, was posted in fast-genetics/skills, issue 86, before the port was run on it |
| Binary of the first run | commit 218a54e |

**The set.** 128 calls of `SPAtests` on **simulated data**: two cohorts of 800 people from
the reference simulator (`simulate.py`, seeds 20261210 and 99). The genotype files hold 803
samples in a shuffled order: 760 of the model, 3 that are in no other file, 40 without a
phenotype. Two null models from SAIGE's step 1 (a quantitative and a binary trait, with
covariates and leave-one-chromosome-out). The expected output is that of SAIGE 1.5.3 in the
pinned image on one thread; 7 calls were run twice through SAIGE and gave the same bytes.
By the names in `calls.tsv`: 38 calls on VCF, 13 on SAV, 23 on PLINK 2 and 38 on BGEN files,
and 16 whose options were drawn at random (seed 31337).

*What it covers:* both traits; leave-one-chromosome-out on and off; `DS`, `GT` and files
with `HDS` only; `--is_imputed_data` with `--minInfo`; `--minMAF`, `--minMAC`,
`--maxMissing`; the three fills for missing genotypes; the `dosage_zerod` options;
`--SPAcutoff`, `--max_MAC_for_ER`, `--is_output_moreDetails`; `--markers_per_chunk` of 1000
and 2000 on 2,500 variants, and values below 1000; lists of IDs that are sorted, unsorted or
match nothing; range files; a list of IDs for a BGEN file with leave-one-chromosome-out
across two chunks (SAIGE writes every row twice there; reproduced); sample files of 1, 2 and
4 columns; chromosomes named `01` and `chr1`; in PLINK 2 ties of position and chromosome 2
against 10; alleles in lower case; variants of several alleles, phased genotypes, haploid
calls, the alleles `*` and `<DEL>`, ALT `.`; positions above 250 Mb; BGEN files of layout 1,
phased, with 16 bits, uncompressed, with ploidy 1; a `.pvar.zst`; a `.psam` with the family
first; a `.tbi` index; samples missing from the file; files that were cut short; the default
allele orders.

*Overlap with the porter's key:* about 45 of the 112 calls that were written by hand had a
counterpart in the key of this section.

*What is compared:* per call the result file byte for byte, or that there is none, and the
exit status, zero against non-zero. Messages, logs and SAIGE's `.index` file are not
compared. The comparison was shown to fail: with one byte of one expected file changed it
reports that call with the line and the column.

*How to run it again:* `validation/heldout/2026-12-10/README.md`. In short, unpack
`set_small.tgz` (the inputs, the models and SAIGE's result files; 14 MB) into a directory
and run `SET_DIR=<that directory> SAIGE_FAST_BIN=<binary> bash gen/jobC.sh`, which checks
the files against `manifest_files.sha256`, runs the 128 calls with 1 and with 8 threads and
compares.

**The first run: 119 of 128 calls identical**, in the result bytes and in the exit status,
with 1 and with 8 threads; saige_fast on 1 and on 8 threads gave the same on all 128. None
of the 9 that differed was a wrong number on a valid file:

| | Call | What differed | What became of it |
|---:|---|---|---|
| 1 | `vcf_q_truncated_in_chrom` | a VCF cut inside a BGZF block; both end with exit status 0, SAIGE with 153 results, saige_fast with 144 | fixed: the block that was cut is inflated as far as zlib gets, as SAIGE's reader does |
| 2 | `sav_q_truncated_in_chrom` | a SAV file that was cut: SAIGE ends with exit status 0 and 116 results, saige_fast stopped with the header only | fixed: the whole blocks of a zstd frame that was cut are given out |
| 3 | `vcf_q_alt_dot` | a record with ALT `.`: saige_fast refused the file, SAIGE tests the record (`Allele2` is `.`) | fixed: the record is tested. Still refused when the first ALT of the record before it is longer than 15 characters, where SAIGE reads memory it has freed |
| 4 | `vcf_q_minmac0` | `--minMAC=0`: SAIGE stops in its check of the arguments, saige_fast ran | fixed: the range checks of SAIGE's `checkArgsListNumeric` (`max_missing` 0 to 1, `min_MAC` at least 0.5, `min_MAF` 0 to 0.5, `min_Info` 0 to 1, `SPAcutoff` at least 0.5, `dosage_zerod_cutoff` 0 to 0.5, `max_MAC_use_ER` at least 0), for every genotype format, PLINK 1 included |
| 5 | `bgen_q_ploidy1` | one sample with ploidy 1 at the eleventh marker: both stop with exit status 1; SAIGE leaves the header only, saige_fast the 10 results before | fixed: for these formats the result file is now written a chunk of markers at a time, as SAIGE writes it, so the lines of the chunk in which a marker stops the run are not written |
| 6 | `bgen_q_multiallelic_at1500_chunk1000` | SAIGE aborts (status 134) in the middle of writing and leaves 968 results and a line that is cut; saige_fast stops with a message and a non-zero exit status (in the first run with 1,024 lines) | not changed: a crash of SAIGE is not reproduced |
| 7 to 9 | `bgen_q_truncated_in_chrom`, `bgen_q_multiallelic_at30`, `bgen_q_layout1_samplefile` | SAIGE crashes (status 139, a segmentation fault) and leaves an empty file; saige_fast stops with a message and a non-zero exit status, with the header only or without a file | not changed: a crash of SAIGE is not reproduced |

**After the fixes: 124 of 128 calls identical**, with 1 and with 8 threads, and saige_fast
on 1 against 8 threads the same on all 128. The 4 that are left are rows 6 to 9 of the
table: in each SAIGE itself crashes, and saige_fast stops with a message and a non-zero
exit status.

**Other findings of the reviewer, and what became of each.**

* What happens on damaged files was in no document. Now in `SAIGE_NOTES.md`, section 10,
  and in `AGENTS.md`.
* This section listed phased `GT` and haploid calls in VCF as not reached by any case. The
  held-out set reaches both and they match; the list was corrected.
* The reviewer found no test that cannot fail, no special-casing of a test input and no
  tolerance in a comparison.
* After the review the cut files and the record with ALT `.` were added to the key (the 19
  cases of `cases_small_cut.txt` above).
* One change reaches step 2 as it was released: option values outside SAIGE's ranges
  (row 4) now stop, as they do in SAIGE, also for a PLINK 1 fileset.
* Between the first run and the last, one call on a PLINK 2 fileset that was cut short
  (`pgen_q_truncated`) differed for a time, after a change to the reader; with the result
  file written per chunk it is the same again and is among the 124.

## 8. The set tests of SAIGE-GENE+ (SAIGE 1.5.3)

`saige_fast SPAtests --groupFile=...`: BURDEN (`--r.corr=1`) and SKAT-O (the default), with
the full relationship matrix through the variance ratios or with a sparse one, and the fast
test, on the five genotype formats. The reference is SAIGE 1.5.3 in its image, held to one
thread, as in section 6. Compared: every file SAIGE writes beside `--SAIGEOutputFile` (the
region file, `.singleAssoc.txt`, `.markerList.txt`, `.index`), byte for byte, and whether it
exists; where SAIGE stops, the exit status and the files left. Not compared: SAIGE's scratch
files (`_P1Mat_Chunk_*.bin`, `_P2Mat_Chunk_*.bin`, `.singleAssoc.txt_temp`), which saige_fast
does not write.

| What | How many | The same bytes | SAIGE stops, saige_fast too | Different |
|---|---:|---:|---:|---:|
| SAIGE's example data (`validation/step2/cases_sets.txt`): the set-test commands of SAIGE's `extdata/cmd.sh` without `--condition` (6); BURDEN (51) and SKAT-O (61) on a PLINK fileset of many rare markers, both traits, with the full and with a sparse matrix, with the fast test, the options of the groups (annotations, frequency and count cut-offs, beta weights and no weights, the collapsing of ultra-rare variants, the single-variant rows and the marker lists, chunks of markers and of groups); 100 markers made for the edges (22: genes of one marker, genes without a marker in the file, exactly one chunk, empty chunks of groups); the other formats (34: BGEN, PLINK 2, VCF, SAV); wrong inputs (33); a model without covariates (4); on 1 and on 8 threads | 211 cases | 172 region files and 347 other files | 39 | **0** |
| The bundled key (`validation/step2/cases_small_sets.txt`, in `cargo test`): both traits, both tests, weights with leave-one-chromosome-out, a PLINK 2 fileset, a sparse matrix, the case of a beta weight below, and a model without covariates | 7 cases on 1 and on 3 threads | 7 | 0 | **0** |
| Simulated cohorts of 400,000 and 800,000 people with a sequencing spectrum (484 genes, about 19,000 rare markers): BURDEN and SKAT-O, both traits, SKAT-O also with a sparse matrix; saige_fast on 1 and on 32 threads against SAIGE on one ([BENCHMARKS.md](BENCHMARKS.md), section 8) | 12 runs, 24 of saige_fast | 12 (all files) | 0 | **0** |

**The beta weights.** SAIGE weights each marker by Boost's beta density at its frequency
(`dbeta(MAF, 1, 25)` by default), which Boost computes in `long double` through glibc's
functions `expl`, `logl`, `log1pl` and `powl`. On x86-64 these rest on the x87 instructions
`f2xm1`, `fyl2x` and `fyl2xp1`, whose last bit comes from the processor and is not always
the correctly rounded one. At 400,000 people one weight (a frequency of 0.00188 with the
default shapes) is one unit in the last place off the correctly rounded value on the AMD and
Intel processors measured, and with a correctly rounded weight 6 of the 4,591 rows of binary
SKAT-O differed from SAIGE in their last digits. saige_fast therefore runs those three
instructions on the processor itself (fast_core 0.20.0, `fast_boost::v190::native`), as
SAIGE does on the same machine; every file above is SAIGE's on x86-64. Built for another
target, the instructions are computed correctly rounded: the bundled case `gs_b_beta_x87`
then differs in 5 values, which `validation/step2/known_differences_small_sets.tsv` lists
with both texts, and the test requires exactly that list there. SAIGE's own files for the
same data can differ between processors where their instructions differ (fast_core keeps
the keys of three processors, AMD Zen 2 and Zen 3 and Intel family 6 model 85; the Intel one
differs from the AMD ones in 671 of 10,007 values of these functions, and in no beta
density of its key).

### Held-out review of the set tests

The reviewer (Claude Sonnet 5.5, which had not written the port) made a set of its own
before it read the port's tests and sources (`validation/heldout/2026-12-11-sets/`): a
simulated cohort of 1,003 people (four subpopulations, 30 % in families of eight, two
copies), 1,500 rare markers on three chromosomes with 0.4 % missing genotypes and markers
made for the edges (20 % and 60 % missing, monomorphic, the first allele the major one, a
singleton, one homozygote), one quantitative and two binary traits, the same people in the
five formats, in another order, with five people missing, and with dosages, and the null
models of every kind (full matrix with and without leave-one-chromosome-out, categorical
ratios, a sparse matrix both ways). 217 calls (210 against SAIGE, 7 options the port says it
refuses), each in the manifest only if SAIGE gave the same exit status and bytes in two
runs; the SHA-256 of the manifest was posted before the port was run.

**First run: 217 of 217 identical**, on 1 thread and on 8. A negative control (a byte
changed in the port's result) was reported with its position. After the verdict the
reviewer added 12 calls on genes with common variants (frequencies up to 0.5), run by both
programs on one Intel processor with AVX-512: 12 of 12 identical. After the beta weights
moved to the processor's instructions, the 217 calls were run again: 217 of 217.

**Finding of the reviewer:** this document had no section on the set tests (this one).

**Finding of the held-out review of the Firth estimates.** A later review, of the Firth
estimates (a set its reviewer made before reading the port: 1,503 simulated people, null
models of every kind, among them one without covariates), found a difference in the set
tests that has nothing to do with Firth: SKAT-O with a null model without covariates (the
intercept alone) differed from SAIGE in the last digit of some values of one gene, in 2 of
its 207 calls and in a call of the same options without Firth. The first number that
differs is `XV g`, by which the column of a cell is adjusted for the covariates after its
ultra-rare variants are added (SKAT-O only). With the intercept alone `XV` is one row, and
Armadillo then computes the product as BLAS's `dgemv` of the column transposed, where
saige_fast took `XV` times the column; the two sum in different orders, and in 19 of the 46
such cells of that call their last bits differed. Released 0.6.0 has the difference; 0.6.1
computes the product as Armadillo does, and the call without Firth gives SAIGE's files on 1
and on 8 threads; so do the two calls with Firth since 0.7.0 ported it ("Held-out review of the Firth estimate" below). No case had a set test with a model without covariates before: four were added
to `cases_sets.txt` (two of them, binary SKAT-O with the full and with a sparse matrix,
differed before the fix) and one to the bundled key (`gs_b_nocov`, which differed before
the fix).

## 9. Step 2 with the Firth estimate (SAIGE 1.5.3)

`saige_fast SPAtests --is_Firth_beta=TRUE`: SAIGE's approximate Firth estimate of `BETA` (and
`SE`) for binary traits, in the single-variant tests, the rows of `.singleAssoc.txt` and the
BURDEN tests of the set tests. The reference is SAIGE 1.5.3 in its image, held to one thread
with OpenBLAS's Haswell kernels (`RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
OPENBLAS_CORETYPE=Haswell`), as in section 6. Compared: every file SAIGE writes beside
`--SAIGEOutputFile`, byte for byte (the `.index` of the single-variant tests since the
held-out review below), the line `Firth approx was applied to ...` of each chunk on standard
output, and where SAIGE stops, the exit status and the lines written. What SAIGE does, and
what is copied: [SAIGE_NOTES.md](SAIGE_NOTES.md), section 13.

| What | How many | The same bytes | SAIGE stops, saige_fast too | Different |
|---|---:|---:|---:|---:|
| SAIGE's example data (`validation/step2/cases_firth.txt`): the default cut-off and every marker, with and without leaving a chromosome out, the bounds of the cut-off (0, below 0, above 1, 1e-300), the allele order, the saddlepoint cut-off, chunks; the exact test; the offsets of the chromosomes left out (`--isCovariateOffset=FALSE`, also with categorical ratios and without the transform); models without offset (SAIGE's `glm()` with one covariate, several, a factor; zeros without covariates); a quantitative trait; a sparse matrix, the fast test, no adjustment for the covariates; PLINK 2, BGEN (also as imputed data), VCF and SAV, dosages and missing genotypes; BURDEN and SKAT-O with and without the single-variant rows, on PLINK and BGEN; on 1 and on 4 threads | 49 cases: 42 of single-variant tests (176,460 tests, 65,628 Firth fits), 7 of set tests | 49 result files, 42 `.index` files of the single-variant tests, 14 other files of the set tests, the count line of every chunk | 0 | **0** |
| Markers whose p-values underflow (SAIGE's log p-values, to 1e-7272): 11 markers made from the trait of a simulated cohort of 50,000 people (`make_strong_markers.R`), at the default cut-off, every marker, and 1e-300 without the exact test | 3 cases (33 tests, 26 fits) | 3, with their `.index` | 0 | **0** |
| SAIGE's own case `b_firth` (`validation/step2/cases.txt`) | 1 case | 1 | 0 | **0** |
| The bundled key (`validation/step2/cases_small_firth.txt`, in `cargo test`): the default cut-off and every marker; 21 markers made for the edges (`make_small_firth.py`: one to four carriers for the exact test, carriers among the cases or the controls only, 30 % missing, a monomorphic marker, markers that follow the trait, and markers in the span of the covariates, which take all 50 steps to `BETA` 750); the offset of the chromosome left out with the exact test; `glm()` and zeros for models without offset; PLINK 2 dosages; BURDEN and SKAT-O; the stop (a marker of heterozygotes only, without covariates) and the same marker with covariates; on 1 and on 3 threads | 11 cases | 10, and the `.index` of all 11 | 1 (after its first chunk: the `.index` has that chunk's line) | **0** |
| The fit by itself against SAIGE's `fast_logistf_fit` called from R (`make_firth_fits.R`, in `cargo test`): 3 to 1,000 people, constant and tiny genotypes, separation, a single carrier, large offsets; both coefficients, every bit | 14 fits | 14 | – | **0** |
| *Additional check on simulated data* ([BENCHMARKS.md](BENCHMARKS.md), section 8): cohorts of 400,000 and 800,000 people, 8,000 markers at the default cut-off and 1,000 markers all fitted, and at 400,000 a BURDEN run on the rare-variant cohort with the estimate; saige_fast on 1 and on 32 threads against SAIGE on one | 5 runs, 10 of saige_fast | 5 (all files) | 0 | **0** |

**SAIGE's `.index` file of the single-variant tests.** Up to the held-out review below
saige_fast did not write it (it did for the set tests), and the keys of sections 6 and 7 hold
SAIGE's result files only. SAIGE 1.5.3 was run again on every list of single-variant cases,
on AMD Zen 3 with one thread: every result file and exit status came out as in those keys,
and its `.index` files were kept. saige_fast against them, on 1 and on 8 threads (the
bundled key in `cargo test`, on 1 and 3):

| List | Cases | `.index` the same | SAIGE stops within or before its first chunk: no `.index` in both | Different |
|---|---:|---:|---:|---:|
| `cases.txt` (section 6) | 32 | 31 | 1 | **0** |
| `cases_formats.txt` (section 7: BGEN, VCF, SAV, PLINK 2) | 76 | 53 | 23 | **0** |
| `cases_small_cut.txt` (section 7: files cut short) | 19 | 10 | 9 | **0** |
| `cases_sparse.txt` (a sparse matrix, the fast test) | 107 | 94 | 13 | **0** |
| `cases_firth.txt` (this section, with the set cases) | 52 | 52 | 0 | **0** |
| The bundled key (`s2`, `s2f`, `s2s`, `s2fi`) | 59 | 55 | 4 | **0** |

The files hold one chunk, or several: 22 for a fileset of 22 chromosomes without
`--LOCO`, 2 for PLINK 2 filesets of two chromosomes, 6 with `--markers_per_chunk=1000`, and
`nEachChunk = 100` where a BGEN file of 100 markers makes one chunk (SAIGE then sets the
size of the chunk to the number of markers). The case of the bundled key where the Firth fit
stops does so in the second chunk of a PLINK 1 fileset: both programs leave the result lines
and the `.index` line of the first. Every result file stayed the same bytes.

**The processor.** The key was first made on AMD Zen 4, a processor with AVX-512, with the
Haswell kernels. Against SAIGE's runs on Zen 3 it differed in two places: the SKAT-O region
file of `f17_skato` and `f17_skato_nosingle` (the last digit of two numbers of one gene;
SAIGE's region file is the same with and without the estimate, so this is SKAT-O, not the
fit) and 3 of the 14 fits by themselves (the last bits, in the fits with probabilities near 0
and 1, tiny genotypes and separation). Every other file was the same bytes. The key in use
is SAIGE's on Zen 3, as the reference asks for (section 6). saige_fast gives it on AMD Zen 3
and on Intel (family 6, model 106): its fit does not depend on the processor.

**Not reproduced, and refused with a message** (SAIGE_NOTES.md, section 13): a model of at
most two people (Armadillo's QR decomposition takes another route there), and for a model
without offset, covariates named in a way SAIGE's formula would read otherwise (not a
syntactic R name, `y`, a name given twice) or collinear covariates (an `NA` coefficient of
`glm()`). The stop of the fit is reproduced: the exit status, SAIGE's message, and the chunks
written before it.

How to repeat it (the scripts for SAIGE inside the image of `saige_1.5.3.def`; `s1/` holds the
models of section 6, `m/` those without offset):

```bash
Rscript validation/step2/make_firth_models.R m/ s1/b_default s1/b_noloco s1/b_onecov s1/b_factor s1/b_nocov s1/b_covfit
Rscript validation/step2/make_firth_fits.R fits/ 1000                     # the fits by themselves
Rscript validation/step2/make_strong_markers.R <model of 50,000 people>.rda strong/strong
CASES=validation/step2/cases_firth.txt S1B=m/ SETS=<group files> PG=<PLINK 2 files> \
  bash validation/step2/run_cases.sh original <SAIGE extdata/input> s1/ s2fi/ 8   # then: fast
python3 validation/step2/make_small_firth.py tests/key/step12 tests/key/step12/firth  # the bundled fileset
```

### Held-out review of the Firth estimate

The reviewer (Claude Sonnet 5.5, which had not written the port) made a set of its own
before it read the port's tests and sources (`validation/heldout/2026-12-12-firth/`): a
simulated cohort of 1,503 people (four subpopulations, 30 % in families of eight, a few
duplicates), 1,800 rare markers on three chromosomes with 0.4 % missing genotypes, 135 of
them causal, so that many p-values are below 0.01, and markers made for the fit (complete
and quasi-complete separation, carriers among the controls only, one carrier, a homozygote,
monomorphic markers, 3 % to 25 % missing, markers carried by every case, with p near
1e-72); three binary traits of 10 %, 3 % and 1.5 % cases and a quantitative one; the same
people as PLINK 1, PLINK 2, BGEN and VCF; 17 null models (covariates as offset or fitted,
with and without leaving a chromosome out, no covariates, categorical ratios, a sparse
matrix, models without offset as an older step 1 saved them); group files for BURDEN and
SKAT-O. 207 calls (197 against SAIGE, 10 options the port says it refuses), each in the
manifest only if SAIGE gave the same exit status and bytes in two runs; the SHA-256 of the
manifest was posted before the port was run. Compared: every file SAIGE writes beside the
result file (`.index`, `.singleAssoc.txt`, `.markerList.txt`), byte for byte, and whether it
exists.

**First run: 104 of 207 identical**, the same on 1 thread and on 8, no exit status
different, and every Firth `BETA` and `SE` the same, in the result files and in every
`.singleAssoc.txt`. The 103 others:

* 101 calls of single-variant tests: saige_fast did not write SAIGE's `<output>.index`
  (the result file was the same bytes in all of them). The documents said so only under the
  refused `--is_overwrite_output=FALSE`. Fixed: the file is written as SAIGE writes it, for
  every format (SAIGE_NOTES.md, section 10.5), and the lists above compare it.
* 2 calls of SKAT-O on the model without covariates (`T2_skato_b3_nocov0_cdef`, `_c1`): the
  last digit of the p-values of one gene (`0.768779789322191` against `0.76877978932219`).
  The same call without the estimate differs the same way and the model with covariates
  does not: an error of the SKAT-O sums of 0.6.0 for a model without covariates, not of the
  estimate; it is fixed in 0.6.1.

**After the fixes (0.7.0, on 0.6.1, with fast_core 0.23.0): 207 of 207 identical** on 1
thread and on 8. Not reached by the set: SAIGE's stop in the fit and a
fit that does not converge (the bundled key holds the stop).

## 10. Step 2 conditioned on markers (SAIGE 1.5.3)

The single-variant tests with `--condition`, against SAIGE 1.5.3 in its image on AMD Zen 3,
held to one thread with OpenBLAS's Haswell kernels, as in section 9. Compared: the result
file byte for byte, SAIGE's `.index`, the exit status, at a stop the lines written, and the
count lines of the Firth estimate. What SAIGE does, and what is copied: SAIGE_NOTES.md,
section 14.

**The corrected rows are not SAIGE's.** For a binary trait SAIGE computes some conditional
saddlepoint approximations from values it never set (SAIGE_NOTES.md, 14.2), and saige_fast
corrects those rows in its default mode. They are compared differently, and only they:
`validation/step2/corrected_rows.py` lists them from SAIGE's own result files (the rule:
a binary trait, `Tstat_c^2 / var_c > SPAcutoff^2`, and an unconditional test that ran no
saddlepoint approximation); every other line of saige_fast's file must be SAIGE's, the lines
`Note:` of saige_fast must name exactly the listed markers in their order, and with
`--exact` the run must stop at the first of them, leaving SAIGE's lines up to there (whole
chunks). The lists are `validation/step2/corrected_rows_cond.tsv` and
`corrected_rows_small_cond.tsv`; the tests require them exactly. In the rows themselves
saige_fast's `p.value_c` and `SE_c` are its own, checked against an independent computation
below, and every one of them differs from SAIGE's.

| What | Cases | The same bytes | The same bytes except the corrected rows | SAIGE stops, saige_fast too | `--exact`: stops at the first corrected row | Refused | Different |
|---|---:|---:|---:|---:|---:|---:|---:|
| SAIGE's example data (`validation/step2/cases_cond.txt`): 1 to 25 markers, binary and quantitative, on PLINK 1, PLINK 2, VCF and SAV, BGEN (SAIGE stops), the lookup and its stops, VCF lists that lose markers, the tested marker as its own condition, markers the filters would drop, markers of the exact test, rank-deficient matrices, `--weights_for_condition`, with and without leaving a chromosome out, the sparse matrix, the fast test and the test without covariates, categorical ratios, other cut-offs of the saddlepoint approximation and p-values that underflow (the cohort of 50,000), chunks, imputed data, the Firth estimate; on 1 and on 8 threads | 131 | 56 | 47 (209 corrected rows) | 22 | 5 | 1 (26 markers) | **0** |
| The bundled key (`validation/step2/cases_small_cond.txt`, `tests/key/step12/s2c`, in `cargo test`): PLINK 1, 2, VCF, SAV, BGEN, monomorphic markers, the Firth estimate, the sparse matrix and the fast test; each in both modes, on 1 and on 3 threads | 14 | 8 | 4 (8 corrected rows) | 2 | 4 | 0 | **0** |
| *Simulated cohorts* (BENCHMARKS.md, section 8): 400,000 and 800,000 people, the first 4,000 markers, 1 and 5 conditioning markers, binary and quantitative; saige_fast on 1 and on 32 threads against SAIGE on one | 8 runs, 16 of saige_fast | 8 (all files) | 0 | 0 | – | 0 | **0** |
| *Simulated cohorts with a sequencing spectrum* (BENCHMARKS.md, section 8): 400,000 and 800,000 people, the first 4,000 markers, 1 and 5 conditioning markers, binary; saige_fast on 1 and on 32 threads against SAIGE on one | 4 runs, 8 of saige_fast | 0 | 4 (19 corrected rows; 17 of them SAIGE's bytes, where saige_fast's approximation does not converge and both print the chi-squared p-value) | 0 | – | 0 | **0** |

The comparator reports the documented 26-marker refusal (`c11_q26`) as a difference
from SAIGE. Selecting it in a batch gives that batch a nonzero exit status.

All 131 cases gave the same on 1 thread and on 8. SAIGE's `.index` was the same in every
case that has one. The stops are SAIGE's: the lookup (a name not found, an ID twice in the
marker file, `--chrom`, the lists of markers and of ranges, `No markers are left in VCF`), BGEN
(`merge.data.table`), the weights, a monomorphic conditioning marker of a binary trait
(`mean(): object has no elements`). The cases of the first marker of a PLINK 1 fileset
(SAIGE_NOTES.md, 14.1) and of VCF lists that lose markers give SAIGE's bytes.

**SAIGE is not always repeatable in those rows.** The key of `cases_cond.txt` was made twice by
SAIGE, on the same processor with the same commands. 3 of the 50 result files that hold
corrected rows differed between the two, in such rows only (`c13_big`, `c18_chunks`,
`c20_firth_half`, one or two rows each); every other file and row was the same. The key in
use is the second. The held-out review below saw the same on a larger scale: 50 of 2,138 such
rows differed between SAIGE's two runs.

**The corrected values against an independent computation.** saige_fast built with
`--features cond_dump` writes, for each corrected row, what its approximation starts from
(`Tstat_c`, `var_c`, `var2`, and `mu`, `gtilde` and the carriers of every sample).
`validation/step2/check_corrected_spa.R` computes the approximation again in R from `mu` and
`gtilde` alone: `m1`, `q` and its mirror, the cumulant generating function of the form SAIGE
uses for the marker (the fast form with the carriers, `NAmu` and `NAsigma`, or the full one),
the saddle points by `uniroot()` to 1e-12, and the Lugannani-Rice tails. All 209 corrected
rows of `cases_cond.txt` converged in saige_fast, and against R in the same form their
`p.value_c` agree to a relative 1.6e-4 at most: of the 189 rows of the fast form 146 within
1e-6, 154 within 1e-5, 187 within 1e-4 and 2 at 1.5e-4; the 20 rows of the full form within
4e-5. These differences are of the size of the tolerance at which SAIGE's Newton steps stop
(`DBL_EPSILON^0.25` on the saddle point), which saige_fast keeps, so the computation is the
one meant. The fast form is SAIGE's own approximation: for markers with one or two carriers
it differs from the full form by up to a factor of 11 in these rows (as it does in the rows
SAIGE computes itself); the correction uses the form SAIGE's code chooses for the marker.

How to repeat it (the scripts for SAIGE inside the image of `saige_1.5.3.def`; `s1/` holds
the models of section 6, `s1s/` those of `models_sparse.txt`):

```bash
bash validation/step2/make_cond_inputs.sh <SAIGE extdata/input> ci/
CI=ci/ CASES=validation/step2/cases_cond.txt PG=<PLINK 2 files> \
  bash validation/step2/run_cases.sh original <SAIGE extdata/input> s1/ s2c/ 8 '^c(0[1-9]|1[0-35789]|2[0-9])_|^c16_spa'
python3 validation/step2/corrected_rows.py validation/step2/cases_cond.txt s2c/ > validation/step2/corrected_rows_cond.tsv
CI=ci/ CORR=validation/step2/corrected_rows_cond.tsv CASES=validation/step2/cases_cond.txt PG=<PLINK 2 files> \
  bash validation/step2/run_cases.sh fast <SAIGE extdata/input> s1/ s2c/ 8 '^c(0[1-9]|1[0-35789]|2[0-9])_|^c16_spa'
# c14_: S1B=s1/ with s1s/ in place of s1/; c16_strong: FILESET=strong/strong with the models of 50,000 people
cargo build --release --features cond_dump
SAIGE_FAST_COND_DUMP=dump/<case> saige_fast SPAtests ...      # each case with corrected rows
Rscript validation/step2/check_corrected_spa.R dump/*
# the bundled key: m/ = tests/key/step12/s1 with sb_default.rda copied to svb.rda
K=tests/key/step12; CASES=validation/step2/cases_small_cond.txt FILESET=$K/small PG=$K/fmt \
  G=$K/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx \
  bash validation/step2/run_cases.sh original <SAIGE extdata/input> m/ $K/s2c 4
python3 validation/step2/corrected_rows.py validation/step2/cases_small_cond.txt $K/s2c > validation/step2/corrected_rows_small_cond.tsv
```

### Held-out review of conditioning

The reviewer (Claude Sonnet 5.5, which had not written the port) made a set of its own
before it read the port's tests and sources (`validation/heldout/2026-12-13-cond/`), on the
data and null models of the review of the Firth estimate: 1,503 simulated people in
families, 1,800 rare markers on three chromosomes, three binary traits of 10 %, 3 % and
1.5 % cases and a quantitative one, 17 null models. The set has 154 calls: 136 against
SAIGE, 7 options the port says it refuses, and 11 with `--exact`. They vary:

* the number of conditioning markers (1 to 25, and 26);
* the kind of marker: common, rare and causal, a copy of a tested marker, separated, carried
  by all cases, 15 % missing, monomorphic, a singleton, on another chromosome, not in the
  file, given twice, an empty list;
* every null model, the Firth estimate, the sparse matrix with and without the fast test;
* the filters, the cut-offs of the saddlepoint approximation and of the exact test, and
  chunks;
* the formats (PLINK 1, PLINK 2, VCF in and out of order, BGEN), with lists of markers and
  ranges.

A call entered the manifest when SAIGE's two runs agreed in exit status and files. Where they
differed only in some rows, the call was kept and those rows were listed (50 rows in 28
calls), and the port had to name each of them in a `Note:` line. Before the port was run the
reviewer wrote its own rule for the rows SAIGE's code leaves unset, from SAIGE's sources
(`scripts/predict.py`). The SHA-256 of the manifest was posted before the port was run.

**154 of 154 identical, on 1 thread and on 8** (saige_fast 0.8.0). The exit status, the
`.index` and every row not named in a `Note:` line are SAIGE's bytes, also in the 18 calls
where SAIGE stops.

* The port named 2,138 rows in 96 calls, and the reviewer's prediction gave exactly these
  rows in every call.
* 49 of the named rows have SAIGE's bytes anyway. All 50 rows that SAIGE did not repeat are
  among the named rows.
* With `--exact`, the 10 binary calls stop at the first such row and the quantitative one
  gives SAIGE's bytes. A probe whose first such row lies in the second chunk kept the
  finished chunk of 413 rows, each of them SAIGE's.

`results/first_t1.txt` and `first_t8.txt` of the set hold the comparison with the per-call
list.

What the review adds to the rows above:

* **SAIGE mostly reads stale but stable memory.** Only 50 of the 2,138 rows (about 2 %)
  differed between SAIGE's two runs. The values are still not the approximation the code
  means. The reviewer took 992 rows where the conditioning left the statistic and the
  variance unchanged. There saige_fast's `p.value_c` is within an order of magnitude of the
  unconditional p-value in 89 % of rows, and SAIGE's in 45 %. SAIGE's is at times far off:
  1.4e-68 where saige_fast has 0.017 and the normal approximation 0.035. The unconditional
  p-value of the rarest markers comes from the exact test, so even the right approximation
  need not equal it.
* **How common such rows are.** Every binary call with conditioning in this set has some:
  2,138 of 100,498 rows (2.1 %), and 0.24 % to 9.5 % per call. The most are with
  `--SPAcutoff=0.5` (118 of 1,246 rows), `--SPAcutoff=1` (85) and `--max_MAC_for_ER=12`
  (58). For comparison, the simulated biobank runs have 19 of 10,284 rows (0.18 %) on a
  cohort with a sequencing spectrum and none on common markers.

## 11. The set tests conditioned on markers (SAIGE 1.5.3)

`--groupFile` with `--condition`, against SAIGE 1.5.3 in its image on AMD Zen 3, held to one
thread with OpenBLAS's Haswell kernels, as in sections 9 and 10. Compared: every file a case
leaves (the region file, `.singleAssoc.txt`, `.markerList.txt`, `.index`), the exit status,
at a stop the lines written. What SAIGE does, and what is copied: SAIGE_NOTES.md, section 14.3.

**The corrected tests are not SAIGE's.** The default mode corrects four errors of SAIGE
(SAIGE_NOTES.md, 14.3), each named by a line `Note:`: the conditional saddlepoint
approximation from values never set, in the rows of `.singleAssoc.txt` and in the BURDEN
tests of a binary trait; the weight of the ultra-rare markers' pseudo-marker in the
conditioning of SKAT-O with the weights of a group file; the BURDEN effect of a
quantitative SKAT-O test of one marker; and, from 0.11.0, `Phi_cond` of a binary SKAT-O
test of more than one marker, which SAIGE 1.5.4 computes as `Phi - VarMatAdjCond`. Every line the default mode changes has a line `Note:`
of its own: a cell that repeats a corrected test (R, and SAIGE's C++ code for BURDEN, fill a
cut-off above the largest frequency of an annotation with the result of the cell before) has
the Note of that test, and the Cauchy line of a region that combines a corrected test has one
too (`Note: the SKAT-O test of <region> Cauchy NA: ...`, or `the BURDEN test of`); the cut-off
in a Note is the text of the region file. `validation/step2/corrected_rows_sets.py` lists the
named lines and checks them against SAIGE's files in both directions: the rows of
`.singleAssoc.txt` by the rule of section 10 (for a pseudo-marker the exact test is taken only
when its weight is 1); every SKAT-O cell with ultra-rare markers of a group file whose weights
are not all 0 (SAIGE's `isWeightCustomized`), and the Cauchy line of its region; every
quantitative SKAT-O cell of one marker (`Number_rare` plus one if it has ultra-rare markers,
equal to 1); every binary SKAT-O cell of more than one marker, and the Cauchy line of its
region; the Cauchy line of a region with a corrected BURDEN test, and every cell that
repeats that test. The BURDEN tests themselves cannot be found from SAIGE's files (the region
file has no statistic of the unconditional BURDEN test); they are those saige_fast names. The
tests require exactly the list: every other line of every file SAIGE's, the lines `Note:`
naming exactly the listed lines, and with `--exact` a stop at the first corrected marker or
BURDEN test with the start of SAIGE's files, or SAIGE's files where only SKAT-O tests are
corrected (`--exact` gives SAIGE's values there).

Up to the held-out review below, the list also held lines that saige_fast changed without
naming them (marked `-`: the repeating cells and the Cauchy lines), and the tests allowed
them to differ unnamed; nor did the list check from SAIGE's files that every SKAT-O cell it
should hold was there. So neither the unnamed Cauchy lines nor the unnamed repeating cells
were caught. Both are closed: a list has no such lines now, and the checks from SAIGE's
files above run in both directions.

| What | Cases | The same bytes | The same bytes except the corrected tests | SAIGE stops, saige_fast too | `--exact`: stops at the first corrected marker or BURDEN test | Different |
|---|---:|---:|---:|---:|---:|---:|
| SAIGE's example data (`validation/step2/cases_sets_cond.txt`): binary and quantitative, BURDEN and SKAT-O, conditioning markers inside and outside the genes, 1 to 25 of them, `.singleAssoc.txt` and the list of markers, three annotations by three cut-offs, `--weights_for_condition`, `--weights.beta`, group files with weights and `--is_no_weight_in_groupTest`, chunks of markers and of groups, ultra-rare markers collapsed, regions of one marker, the fast test, no covariates, `r.corr` between 0 and 1, the five formats, binary cells of three markers and more, the Firth estimate, the sparse matrix, the stops; on 1 and on 8 threads | 86 | 24 (7 of them `--exact`) | 55 (4,259 notices on 3,828 distinct rows) | 4 | 3 | 0 reported outside the listed rows, subject to the limitation below |
| The bundled key (`validation/step2/cases_small_sets_cond.txt`, `tests/key/step12/s2gc`, in `cargo test`): binary and quantitative, BURDEN and SKAT-O, weights of the group file and of the conditioning, the sparse matrix with the fast test, the Firth estimate, PLINK 2; each in both modes, on 1 and on 3 threads | 9 | 1 | 8 (215 notices on 194 distinct rows, all 194 differ) | 0 | 3 | **0** outside the listed rows |
| *Simulated cohorts with a sequencing spectrum* (BENCHMARKS.md, section 8): 400,000 and 800,000 people, 484 genes, BURDEN and SKAT-O, binary and quantitative, 1 and 5 conditioning markers (at 800,000 people 5); saige_fast on 1 and on 32 threads against SAIGE on one; quantitative SKAT-O on a group file without the regions whose cells of one marker SAIGE cannot allocate | 12 comparisons with saige_fast 0.9.0 | 4 | 8 (BURDEN, binary: 1 corrected test in each of 2 runs; SKAT-O, binary: the region file the same bytes before the `Phi_cond` correction of 0.11.0, 81 corrected rows of `.singleAssoc.txt`; SKAT-O, quantitative: 432 corrected tests) | 0 | 3 (and 4 runs of `--exact` that give SAIGE's files: the 3 of quantitative SKAT-O and one without a corrected test) | **0** reported for 0.9.0 |

**What the 0.11.0 comparison checked.** The 86-case row gives the original campaign's
reported results. Its shell validator missed the `Phi_cond` notices and returned success
even when it printed a difference. In `gc_b_skato` it recognised 13 of the 47 notices.
The exit status of that validator cannot establish agreement. The Rust tests check
the bundled cases separately.

The [example list](../validation/step2/corrected_rows_sets_cond.tsv) has 4,281 entries.
Of these, 22 describe tests in the three `--exact` runs that stop at the first corrected
marker or BURDEN test. The remaining 4,259 entries cover 70 marker rows, 8 BURDEN tests,
8 BURDEN Cauchy lines, 854 SKAT-O weight corrections, 1,099 one-marker effects, 1,600
`Phi_cond` corrections in 30 cases and 620 SKAT-O Cauchy lines. A test can have both a
weight and a `Phi_cond` correction, so there are 3,828 distinct rows. The original
comparison reported 3,810 changed rows. The full 86 cases were not repeated with the
repaired validator.

The repaired validator uses the notice parser from `corrected_rows_sets.py` and compares
notices in order. A rerun of the nine bundled cases with the released 0.11.0 binary in
default mode on one thread matched all 215 notices, including 89 for `Phi_cond`. Every
file matched outside the 194 listed rows. The bundled `gc_b_skato` case had 34 `Phi_cond`
notices, 12 Cauchy lines and one marker. The regression test below checks all 47.

The original campaign reported the same files on 1 and 8 threads. The four shared stops
were due to a missing conditioning marker, `--weights_for_condition` of the wrong length,
BGEN and a conditioning marker on another chromosome than `--chrom` (`g01_sk_b_out`).

**The weight SAIGE never sets reads as 0.** `mainRegionInCPP()` multiplies the row of the
ultra-rare markers' pseudo-marker by `w0`, declared without a value and set only when the
weights come from the frequency. With 0 for it, saige_fast gives SAIGE's region file byte
for byte in all 10 cases of SKAT-O on group files with weights (also with
`--is_no_weight_in_groupTest=TRUE`); `--exact` uses 0. With an uninitialised variable this is
what SAIGE's build does, not a rule: another build of SAIGE could read another value.

**The identity matrix of `diag(Phi)`.** In SAIGE's example data SAIGE's `BETA_Burden_cond`
of a quantitative cell of one marker is its value divided by `floor(Phi)`, and `--exact`
reproduces it in every such cell (1,099). On
biobank data the matrix is the problem: see the last row of the table and SAIGE_NOTES.md,
14.3. saige_fast also ran quantitative SKAT-O on the full group files of the simulated
cohorts, which SAIGE cannot (on 32 threads: 378 and 359 corrected tests, one in each cell of one marker); with `--exact` it stops at the first cell whose matrix would need more than
64 GiB (`cannot allocate vector of size 586.6 Gb` at 400,000 people, `868.0 Gb` at 800,000).

**`Phi_cond` against SAIGE 1.5.4's form.** The reference is SAIGE 1.5.3 with only the change
of saigegit/SAIGE#219 applied to its R code (`Phi_cond = get_Phi_cond(re_phi$val,
VarMatAdjCond)`, that is `Phi - VarMatAdjCond`), built in the same environment as an
unchanged SAIGE 1.5.3, and run with it, saige_fast 0.10.0 and 0.11.0 on the 38 binary SKAT-O
cases of `cases_sets_cond.txt` (33 with a region file) and on the bundled key. In every case
the lines that the patch changes in SAIGE's region file are exactly the lines that 0.11.0
changes against 0.10.0, and these are the lines named (2,148 in SAIGE's example data, 553 of
them Cauchy lines; 121 in the bundled key, 32 of them Cauchy lines), with two kinds of
exceptions: 7 lines (3 cells and their Cauchy line in `g05_sk_b_w` and its repetition
`g05_sk_b_w_again`, one cell in `g05_sk_b_noweight`) that the patch cannot change in SAIGE,
because SAIGE's weight of 0 for the ultra-rare markers leaves the conditioning of those cells
degenerate (`SE_Burden_cond` is `Inf`), and that change in saige_fast, which gives that weight
1; and named lines whose conditional columns are `NA` in both forms. Region files of this
build of SAIGE differ from those of SAIGE's image in the last digits even unchanged, so the
values are compared to a tolerance: against the patched SAIGE, 0.11.0 agrees to a relative
1.9e-9 in every column but the combined SKAT-O p-values (`Pvalue`, `Pvalue_cond`), and to
9.0e-7 in those, which come from R's numerical integration; 0.10.0 against the unchanged
SAIGE of the same build shows exactly the same two bounds (the 9.0e-7 is an unconditional
`Pvalue`, which the correction does not touch). Cases with the weights of a group file are
left out of this comparison, because the correction of the weight changes their values too.
The 38 cases gave the same files on 1 thread and on 8. Not rerun for this correction: the held-out
set below (its comparison lets a line differ from SAIGE where saige_fast names it, but the
reviewer's prediction of the named tests predates the correction, so the binary SKAT-O tests of
more than one marker are now named and not predicted; the set is not changed) and the simulated
cohorts of the last row of the table, whose binary SKAT-O region files were SAIGE's bytes up to
0.10.0 and now differ from SAIGE 1.5.3 in the tests this correction names.

**The corrected approximations against an independent computation.** The rows of
`.singleAssoc.txt` and the BURDEN tests use the code of section 10; their dumps
(`--features cond_dump`) were checked with `validation/step2/check_corrected_spa.R` as
there: the 77 distinct approximations of the 78 listed in the default mode (two rows have
the same values) converged in saige_fast and agree with R in the same form to a relative
1.3e-4 at most; of the 69 of the fast form 51 within 1e-6 and 69 within 1.3e-4, the 8 of the
full form within 1.2e-7.

How to repeat it (as in section 10; `s1/` the models of section 6, `s1s/` those of
`models_sparse.txt`, `ci/` the inputs of `make_cond_inputs.sh`):

```bash
G=s1s/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx PG=<PLINK 2 files> SETS=<group files> CI=ci/ \
  CASES=validation/step2/cases_sets_cond.txt S1B=s1s/ bash validation/step2/run_cases.sh original <SAIGE extdata/input> s1/ s2gc/ 8
# Compare against the stored list first, then regenerate it separately for comparison.
G=s1s/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx PG=<PLINK 2 files> SETS=<group files> CI=ci/ \
  CASES=validation/step2/cases_sets_cond.txt S1B=s1s/ CORR=validation/step2/corrected_rows_sets_cond.tsv \
  bash validation/step2/run_cases.sh fast <SAIGE extdata/input> s1/ s2gc/ 8
python3 validation/step2/corrected_rows_sets.py validation/step2/cases_sets_cond.txt s2gc/ "${TMPDIR:-/tmp}/step2_fast" <group files> <SAIGE extdata/input> \
  > s2gc/check.tsv
cmp s2gc/check.tsv validation/step2/corrected_rows_sets_cond.tsv
# Regression of the validator with saige_fast on PATH, without SAIGE
bash validation/step2/test_run_cases.sh
# the bundled key: m/ = tests/key/step12/s1 with sb_default.rda copied to svb.rda
K=tests/key/step12; CASES=validation/step2/cases_small_sets_cond.txt FILESET=$K/small PG=$K/fmt SETS=$K/s2g/groups \
  G=$K/sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx \
  bash validation/step2/run_cases.sh original <SAIGE extdata/input> m/ $K/s2gc 4
```

### Held-out review of conditioning in the set tests

The reviewer (Claude Sonnet 5.5, which had not written the port) made a set of its own before
it read the port's sources, tests and validation (`validation/heldout/2026-12-14-condsets/`),
on the data and null models of the earlier reviews (1,503 simulated people in families, 1,800
rare markers with hand-made edges) and new group files: with and without weights, genes of
one, two and three markers, of one ultra-rare marker. The set has 151 calls: 132 against
SAIGE, 3 refusals and 16 with `--exact`. They vary the number and kind of conditioning
markers (1 to 25, and 26; in the gene, outside it, a copy of a tested marker, monomorphic, on
other chromosomes, absent, given twice), BURDEN and SKAT-O, binary and quantitative models,
the sparse matrix and the fast test, the Firth estimate, the formats, the weights
(`--weights_for_condition`, `--is_no_weight_in_groupTest`, `--weights.beta`), the collapsing
of ultra-rare markers, masks that leave one marker, chunks and cut-offs. Before the port was
run the reviewer wrote its own prediction of the corrected tests from SAIGE's code
(`scripts/predict_sets.py`) and posted the SHA-256 of the manifest.

**First run (0.9.0 as reviewed): 138 of 151 identical**, on 1 thread and on 8. No exit status
differed, and every value was right; what was wrong was the naming of corrected lines:

* in 12 calls, 68 Cauchy lines changed by the corrected weight of the ultra-rare markers had
  no line `Note:`;
* in 3 calls, 9 cells of a one-marker gene at the cut-off 0.01, which repeat the test of the
  cut-off below, were changed without a Note (the same cell at 0.001 was named);
* the Note printed the cut-off with six decimals, not as the region file prints it.

The port's own lists had not caught the first two: they held such lines unnamed (see above).

**After the naming fix in the 0.9.0 review, 151 of 151 matched** on 1 thread and on 8
with the reviewer's `compare.py`. This comparison predates the `Phi_cond` correction.
The reviewer predicted 38 rows of `.singleAssoc.txt`
(the 5 rows SAIGE did not repeat among them), 308 SKAT-O tests of the weight (240 cells and
their 68 Cauchy lines) and 405 SKAT-O tests of one marker. With `--exact` the 2 binary calls
with a row of the first correction stop with SAIGE's lines before it, and the other 14 give
SAIGE's bytes. The reviewer's checks of the values: in every named test of one marker whose
p-value is SAIGE's, SAIGE's `BETA_Burden_cond` and `SE_Burden_cond` are saige_fast's times
`Phi/floor(Phi)` to 1e-7 (`floor(Phi)` from 1 to 7,176); in the tests of the weight SAIGE's
conditional p-value is the unconditional one (the pseudo-marker left out), saige_fast's is
not. `results/` of the set holds both comparisons.

Not reached by the set: the first correction in a BURDEN test (no such test in its data). It is
covered by 8 BURDEN tests in default mode in `cases_sets_cond.txt` and one in
each binary BURDEN run of the simulated cohort of 400,000 people.

## Independent review of 0.11.0

On 15 December 2026, camwolford directed an independent review of
[0.11.0](https://github.com/fast-genetics/saige_fast/tree/f24cc10800db4e2d527f795701cedb8c85211c63)
in [issue 65](https://github.com/fast-genetics/skills/issues/65). The port was written
in Claude Code (Claude Fable 5.2 and Claude Opus 5.5). The reviewer was OpenAI GPT-6
in Codex. Separate agents implemented the fixes after the first report. The reviewer
checked the changes and reran the same cases.

The [manifest](../validation/heldout/2026-12-15/manifest.json) was fixed in the
review conversation before running the release or reading its code, tests, key and
validation documents. Its SHA-256 is
`6f2843f8a3a28f970fac30787eef25be9bf3b1df6ea99923266f70a3faf5fbe9`.
The [scripts and instructions](../validation/heldout/2026-12-15/README.md)
cover the public SHAPEIT4 chromosome 20 reference, three seeded simulations,
the images, input hashes, selection of messages and negative controls.

The 1,292 calls include 17 sparse matrices, 69 null fits, 1,194 step 2 calls,
ten R calls and two matrix exports. The exports use SAIGE's matrix as the
reference by sample and value. The tests include 960 random option combinations,
the five genotype formats, both traits, conditioning, Firth, set tests, damaged
input and a mixture of full pipelines and calls on saved SAIGE models.
There were 122 reference failures. No exact duplicate was identified among the
bundled cases and prior reviews checked. No cases were dropped.

### First result and replay

The [first ledger](../validation/heldout/2026-12-15/results/first-all-calls.tsv.gz)
and [0.11.1 ledger](../validation/heldout/2026-12-15/results/after-all-calls.tsv.gz)
give each call's first difference. All counts include compressed bytes, documented
corrections, differences in exit status and the selected messages. Each row totals
1,292 calls. For commands with one mode the same implementation ran in both passes.

| Pass | Identical | Different file or exit | Only messages differ |
|---|---:|---:|---:|
| 0.11.0 exact against original | 1,060 | 220 | 12 |
| 0.11.0 default against original | 1,059 | 225 | 8 |
| 0.11.1 exact against original | 1,063 | 218 | 11 |
| 0.11.1 default against original | 1,062 | 223 | 7 |
| Default against exact in each version | 1,247 | 45 | 0 |

**Why so many raw differences?** The original ran on one thread with the image's
default OpenBLAS kernel on a processor with AVX-512. The reference in section 6
uses `OPENBLAS_CORETYPE=Haswell`. After the first run, the reviewer repeated
the original on that profile for **all 196 cases with numerical differences**.
These included 67 models or ratios, 41 downstream calls using the corresponding
fits, 58 conditional associations and 30 group tests. The
[separate comparison](../validation/heldout/2026-12-15/results/haswell.tsv)
found matching exit statuses and **453 matching outputs**. The 67 R model streams
agreed after decompression and all other files agreed byte for byte. The gzip
bytes themselves differed. One failed fit, `Mdupid`, still gave different wording
for the same failure. This check leaves the first-run counts unchanged.

Of the 232 original exact differences, the other 36 consisted of 20 documented
conditional saddlepoint stops, four other exit changes and 12 messages.
The 45 changes from exact to default had correction notices in each version.
They cover four matrices with the missing pair restored, 20 conditional scans,
20 set tests and one region call (`FqO`) for which exact reproduces the original
error and default finishes.

### What changed

The [direct comparison](../validation/heldout/2026-12-15/results/changes.tsv)
checks both versions on every call. Only four cases changed in each pass.
Two exit codes changed.
`Mconstant` now stops with SAIGE's error instead of returning a model and
`Mnotfound` gives a controlled error for an empty sample intersection instead
of a panic. `Rfast` now reports the Firth count. Both tools diagnose the same
incomplete sample row in `Hcutvcf` at 7:49795680 and write 736 rows.
The frozen comparison counts this as a message difference because it also
captures the release's progress lines after the error. The other two exit
differences remain deliberate refusals of duplicate phenotype IDs (`Mdup`)
and a BED of the wrong size (`Hshort`). Other logged differences concern
candidate counts, counts on an early stop, and the wording of errors.

Small checks after the first run exposed failures beyond the frozen cases.
The regression tests use the bundled synthetic inputs and SAIGE answers.

| Finding in 0.11.0 | Check on the fix |
|---|---|
| A quoted separator before the requested trait changed 150 of 321 responses. The model used sex instead of disease. Empty text levels also removed 64 of 319 people. | [Step 1 tests](../tests/review_step1.rs) check spaces, tabs, commas, missing values and empty levels against the original model streams and ratios. The review example again has 72 cases. |
| Step 1 accepted 321 cases and no controls after matching. Step 2 wrote 73 results with p = 1. | The fit now rejects a missing class, fractional responses and empty intersections after sample selection. |
| A sample-major BED the same size as a variant-major BED changed a burden test's minor allele count from 70 to 819. | [Input tests](../tests/review_inputs.rs) require a refusal before reading markers in single, conditional and region scans. The reader also checks the two PLINK magic bytes. |
| With both BED and VCF specified the programs tested disjoint sets of 73 and 52 markers. A quoted inclusion ID vanished. Supplying both inclusion files lost the selected markers. | Both modes now follow SAIGE's input priority and include the expected markers. The review examples returned 52, two and eight markers respectively. |
| An incomplete VCF row ended a scan silently. Fractional hexadecimal weights turned all five conditional columns into missing values. | [VCF and weight tests](../tests/review_vcf.rs) check diagnostics and result prefixes on one and three threads, and equivalent hexadecimal and decimal weights. The R wrapper forwards the VCF warning. |
| The shell validator recognised only 13 of 47 correction notices in `gc_b_skato` and returned success after printing a difference. | [Validator checks](../validation/step2/test_run_cases.sh) recognise all 47 and reject an omitted notice, damaged output, a wrong status and an empty selection. See section 11 for limits on the earlier comparisons. |

The R consumer check now stops on disagreement. The historical 10,000-sample
comparison remains unexplained. The large-cohort claims in
[BENCHMARKS.md](BENCHMARKS.md) now identify what was actually compared.
No benchmarks were rerun. The reviewer regenerated the bundled `sb_default`
model stream and ratio and the four `gc_b_skato` files from SAIGE and found
no discrepancy in that sample of the answer key.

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
