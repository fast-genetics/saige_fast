# saige_fast (notes for people, scripts and AI agents)

saige_fast does three steps of SAIGE and writes SAIGE's files: the sparse genetic
relationship matrix of `createSparseGRM.R` (SAIGE 1.5.1), the null model and the variance
ratios of `step1_fitNULLGLMM.R` with the full or a sparse relationship matrix, and the single-variant
tests of `step2_SPAtests.R` for a PLINK fileset (both SAIGE 1.5.3), for binary and
quantitative traits. It also writes the sparse matrix in the formats of other programs. Not
here: survival traits, set-based tests (SAIGE-GENE+),
VCF, BGEN and PGEN input, conditioning, Firth estimates. Part 1 is how to use it, part 2 how
to work on this repository.

# Part 1: using the tool

## What of the original is here, and what is not

saige_fast holds three commands of SAIGE: the sparse relationship matrix (SAIGE 1.5.1), the
null model and the single-variant tests (SAIGE 1.5.3).

| Here | As |
|---|---|
| `createSparseGRM.R`, with its options, and `SAIGE::createSparseGRM()` | `createSparseGRM`, `createSparseGRM_fast()` in R |
| The matrix in the formats of GCTA fastGWA and GRAB, and read into R for GMMAT, STAAR and GENESIS | `--export`, `exportSparseGRM`, `read_sparse_grm()` |
| `step1_fitNULLGLMM.R` and `SAIGE::fitNULLGLMM()` for binary and quantitative traits, with the full relationship matrix or a sparse one | `fitNULLGLMM`, `fitNULLGLMM_fast()` in R |
| `step2_SPAtests.R` and `SAIGE::SPAGMMATtest()`: the single-variant tests for a PLINK fileset, with the saddlepoint approximation and the exact test of the rarest variants | `SPAtests`, `SPAGMMATtest_fast()` in R |

| Not here | Why |
|---|---|
| Survival traits, the sex-specific options, the low-memory leave-one-chromosome-out of step 1, a sparse matrix for the variance ratios only | not ported yet; refused with a message |
| VCF, BGEN, SAV and PGEN input of step 2, conditioning, Firth estimates, `--is_fastTest`, a sparse matrix in step 2 | not ported yet; refused with a message |
| The set-based tests of SAIGE-GENE+, SAIGE-QTL, RareEffect, the LD matrices | not ported; SAIGE-GENE+ is the next part proposed in fast-genetics/skills, issue 56 |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of SAIGE is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## When to use it, and when SAIGE is fine

* **Before SAIGE, SAIGE-GENE+ or SAIGE-QTL with a sparse matrix** (`--sparseGRMFile`,
  `--useSparseGRMtoFitNULL=TRUE`, `--useSparseGRMforVarRatio=TRUE`): run
  `saige_fast createSparseGRM` in place of `createSparseGRM.R`, with the same options. The
  files have SAIGE's names and SAIGE's bytes.
* **A sparse matrix for GCTA fastGWA, GRAB, GMMAT, STAAR or GENESIS:** the same command with
  `--export`, or `read_sparse_grm()` in R. See "For other programs" for what this matrix is
  and is not.
* **A few thousand people:** SAIGE itself needs under a minute when it is held to one thread
  (see "Do not"); little is gained, except that the result does not depend on the threads.
* **Tens of thousands to a biobank:** the cost grows with the square of the number of people.
  Numbers for both programs: `docs/BENCHMARKS.md`.
* **A sample of several ancestries:** SAIGE's matrix is not adjusted for ancestry, so people
  of one population pass the cut-off with each other and the "sparse" matrix has dense
  blocks. saige_fast reproduces that. For such a sample a matrix from KING's IBD segments or
  from FastSparseGRM is the better choice (`docs/BENCHMARKS.md`, "Other programs").

## Get it

```bash
curl -L -o saige_fast https://github.com/fast-genetics/saige_fast/releases/latest/download/saige_fast-x86_64-linux
chmod +x saige_fast && ./saige_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is released.
Build from source, which needs a Rust toolchain, and run `selftest`:

```bash
git clone https://github.com/fast-genetics/saige_fast && cd saige_fast
cargo build --release && target/release/saige_fast selftest
```

Containers: `ghcr.io/fast-genetics/saige_fast:X.Y.Z` and `saige_fast-X.Y.Z-x86_64.sif` on
the release page.

## The two modes

* **Default:** SAIGE's matrix, with one correction: SAIGE never compares one pair of samples
  (the two in the middle of the sample file when the number of samples is even; see the
  README, "Errors of SAIGE that are fixed here"). When that pair is related it is in the
  matrix here, and a line starting with `Note:` says so. Every other number is SAIGE's.
* **`--exact`:** SAIGE 1.5.1 exactly, without that pair. Use it to reproduce an existing
  analysis.

Both modes give the same file with any number of threads and on any processor. SAIGE itself
does not always: on processors with AVX-512 a few of its runs differed from its other runs
in one or two values, by less than 1e-4 (`docs/SAIGE_NOTES.md`, 3.3).

## `createSparseGRM`

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --nThreads=16
#   out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx
#   out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt
```

* Input: a PLINK fileset in variant-major mode, by its prefix (`--plinkFile`) or as three
  files (`--bedFile`, `--bimFile`, `--famFile`). Use what you would give SAIGE: common
  variants, pruned.
* Options, with SAIGE's names, meanings and defaults: `--numRandomMarkerforSparseKin=2000`
  (markers drawn at random to find the candidate pairs), `--relatednessCutoff=0.125` (pairs
  below it are left out), `--minMAFforGRM=0.01`, `--maxMissingRateforGRM=0.15`,
  `--isDiagofKinSetAsOne=FALSE`, `--nThreads` (default here: all; the result does not depend
  on it), `--memoryChunk` (accepted, not used). `--name=value` or `--name value`.
* Of its own: `--exact`; `--seed=N` (R's seed before the markers are drawn; 1, as SAIGE's
  script sets it); `--export=gcta,grab` (see below).
* Output: SAIGE's two files. The matrix is a Matrix Market file, symmetric, lower triangle
  with the diagonal, samples numbered from 1 in the order of the sample file; values are
  twice the kinship coefficient (0.5 for parent and child), the diagonal is about 1.
* The log (standard error) gives the samples, the markers, how many pass the filters, the
  candidate pairs and the pairs kept. Memory: the fileset is not held in memory; about
  8 kB per sample for the first stage (3.3 GB at 400,000 samples).

## `fitNULLGLMM` (step 1)

```bash
saige_fast fitNULLGLMM --plinkFile=grm_markers --phenoFile=pheno.txt --phenoCol=y --traitType=binary \
    --covarColList=age,sex,pc1,pc2 --qCovarColList=sex --sampleIDColinphenoFile=IID --outputPrefix=out --nThreads=16
# writes out.rda (the null model) and out.varianceRatio.txt, the two files step 2 takes
```

The options are those of `step1_fitNULLGLMM.R` under the same names and with the same
defaults (`saige_fast --help` lists them). The result is SAIGE 1.5.3's on one thread, with
any `--nThreads`: SAIGE's own result changes with its threads from about the seventh digit.
Time is spent in the passes over all markers and samples; it grows with their product and
with the number of iterations, which is larger for a binary trait. With several threads a
second copy of the packed genotypes is held (samples x markers / 4 bytes each).

With a sparse relationship matrix (the files of `createSparseGRM`), as in SAIGE:

```bash
saige_fast fitNULLGLMM --useSparseGRMtoFitNULL=TRUE --sparseGRMFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx \
    --sparseGRMSampleIDFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt \
    --plinkFile=grm_markers --phenoFile=pheno.txt --phenoCol=y --traitType=binary --covarColList=age,sex --sampleIDColinphenoFile=IID --outputPrefix=out
```

Only the samples of the matrix are analysed, no chromosome is left out, and the run uses one
thread, all as in SAIGE; it takes seconds to minutes where the full matrix takes hours. The
fileset is still needed, for the markers of the variance ratios. Every solve factorises the
sparse covariance matrix anew, as SAIGE does (SuperLU's order of operations is reproduced).

Refused with a message: `--traitType=survival` and the other trait types,
`--useSparseGRMforVarRatio=TRUE` and `--sparseGRMFile` without `--useSparseGRMtoFitNULL=TRUE`,
`--usePCGwithSparseGRM=TRUE`, `--skipVarianceRatioEstimation=TRUE` with a sparse matrix, `--isLowMemLOCO=TRUE`, `--skipModelFitting=TRUE`, the
sex-specific options, more than 32 covariates fitted in the mixed model
(`--isCovariateOffset=FALSE`), sample IDs outside printable ASCII.

## `SPAtests` (step 2)

```bash
saige_fast SPAtests --bedFile=chr1.bed --bimFile=chr1.bim --famFile=chr1.fam --chrom=1 --LOCO=TRUE \
    --GMMATmodelFile=out.rda --varianceRatioFile=out.varianceRatio.txt --SAIGEOutputFile=chr1.txt --nThreads=16
# writes chr1.txt: CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 MissingRate BETA SE Tstat var p.value ...
```

The options are those of `step2_SPAtests.R`. The model may come from SAIGE or from
saige_fast, and SAIGE's step 2 reads a model of saige_fast. The result file is SAIGE's byte
for byte, with any number of threads. For a binary trait the columns `p.value.NA`, `Is.SPA`,
`AF_case`, `AF_ctrl`, `N_case`, `N_ctrl` follow, with `--is_output_moreDetails=TRUE` the four
genotype counts; for a quantitative trait `N`. `AlleleOrder` is `alt-first` by default, as in
SAIGE: the first allele of the marker table is the one tested (`Allele2` of the output).

Per CPU second step 2 costs what SAIGE's costs: both spend it on the same sums over the
carriers of each marker. What is gained is threads, memory and the start-up of R.

Refused with a message: VCF, BGEN, SAV and PGEN input, `--groupFile` (set-based tests), a
sparse matrix, `--condition`, `--is_Firth_beta=TRUE`, `--is_fastTest=TRUE`,
`--subSampleFile`, the X chromosome rewrite for males, `--is_overwrite_output=FALSE` (no
restart; SAIGE's `.index` file is not written), `--max_MAC_for_ER` above 12.

## For other programs

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --relatednessCutoff=0.05 --export=gcta,grab
saige_fast exportSparseGRM --sparseGRMFile=out_....sparseGRM.mtx --format=gcta [--famFile=<sample file>] [--outputPrefix=p]
```

| Program | What it reads | Made by |
|---|---|---|
| SAIGE, SAIGE-GENE+ | `.mtx` and `.mtx.sampleIDs.txt` | `createSparseGRM` |
| GCTA fastGWA (`--grm-sparse p`) | `p.grm.sp`, `p.grm.id` | `--export=gcta` or `exportSparseGRM --format=gcta` |
| GRAB (`SparseGRMFile`) | `p.SparseGRM.txt` (`ID1 ID2 Value`) | `--export=grab` or `--format=grab` |
| GMMAT `glmmkin(kins = )`, STAAR `fit_null_glmmkin(kins = , use_sparse = TRUE)`, GENESIS | a sparse matrix in R with sample IDs as names | `read_sparse_grm("out_....mtx")` of `r/saige_fast.R` |

`exportSparseGRM` works on a matrix made by SAIGE as well. The numbers in every format are
the ones of the `.mtx` file. Each route was run through the real program
(`docs/VALIDATION.md`, "Other programs"). What to know:

* This is SAIGE's estimator: all markers that pass the filters, each standardised by its
  frequency in the whole sample, missing genotypes filled with the most likely genotype.
  GCTA's own matrix differs from it in the third decimal (it skips missing genotypes pair by
  pair).
* GCTA and GRAB make their sparse matrices with a cut-off of 0.05; SAIGE's default is 0.125,
  which keeps relatives up to the second degree and only some pairs of first cousins, whose
  expected value is the cut-off itself. Give `--relatednessCutoff=0.05` for a matrix like
  theirs.
* Not adjusted for ancestry (see "When to use it").

## From R

```r
source("r/saige_fast.R")                    # needs the program on the PATH, and the package Matrix
res <- createSparseGRM_fast(bedFile = b, bimFile = m, famFile = f, outputPrefix = "out", nThreads = 8)
res$sparseGRM; res$sparseGRMSampleID         # as SAIGE::createSparseGRM() returns them
K <- read_sparse_grm("out_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx")   # with names, for GMMAT and STAAR
export_sparse_grm("out_....mtx", format = "gcta")
```

`createSparseGRM_fast()` has the arguments of `SAIGE::createSparseGRM()` (note its default of
1,000 random markers, where the script has 2,000) plus `exact` and `program`. With
`exact = TRUE` the value is `identical()` to SAIGE's, the files are the same bytes, the
function stops with SAIGE's message where SAIGE stops, and R's random number generator is
left as SAIGE leaves it: like SAIGE's function, it draws the markers from the state of the
session (call `set.seed(1)` first for the script's result). It can be called any number of
times in a session; SAIGE's function cannot (`docs/SAIGE_NOTES.md`).

### Steps 1 and 2 from R

```r
source("r/saige_fast.R")
set.seed(1)   # step1_fitNULLGLMM.R does this before it calls fitNULLGLMM()
fitNULLGLMM_fast(plinkFile = "grm_markers", phenoFile = "pheno.txt", phenoCol = "y", traitType = "binary",
                 covarColList = c("age", "sex"), sampleIDColinphenoFile = "IID", outputPrefix = "out", nThreads = 8)
SPAGMMATtest_fast(bedFile = "chr1.bed", bimFile = "chr1.bim", famFile = "chr1.fam", chrom = "1",
                  GMMATmodelFile = "out.rda", varianceRatioFile = "out.varianceRatio.txt", SAIGEOutputFile = "chr1.txt")
```

The arguments and defaults are those of `SAIGE::fitNULLGLMM()` and `SAIGE::SPAGMMATtest()`
(which differ from the scripts' defaults in places: `isCovariateOffset` is FALSE in the
function and TRUE in the script). Like SAIGE's function, `fitNULLGLMM_fast()` draws from the
session's random generator and leaves it in the state SAIGE leaves it in.

## Exit status, warnings, errors

* 0: done. 1: stopped, with `Error: <message>` on standard error. Where SAIGE stops (fewer
  markers pass the filters than are to be drawn), the message is SAIGE's.
* `Note:` on standard error: the pair SAIGE does not compare was related and was added.
* As with SAIGE, the file of sample IDs is written before the markers are read, so it exists
  after a stop.

## Do not

* Do not give `--numRandomMarkerforSparseKin` more markers than pass the filters: the program
  stops, as SAIGE does.
* Do not conclude from one differing file of SAIGE that the port is off: on processors with
  AVX-512 SAIGE now and then differs from itself in a value or two. Run SAIGE again
  (`validation/repeat_saige.sh`). To run SAIGE cheaply, hold it to one thread:
  `RCPP_PARALLEL_NUM_THREADS=1 createSparseGRM.R ...` (`--nThreads=1` alone does not hold it).
* Do not use the matrix as a full relationship matrix: pairs below the cut-off are absent.
* Do not pass an unpruned sequencing fileset: it works, but SAIGE's method is meant for
  common, pruned markers, and the time of the second stage grows with the markers.
* Do not compare a model of step 1 with one SAIGE fitted on several threads, or without
  `RCPP_PARALLEL_NUM_THREADS=1`: SAIGE's own models differ between numbers of threads. Compare
  with SAIGE on one thread.
* Do not expect step 2 to need less CPU time than SAIGE's: it needs the same. Use the threads.
* saige_fast reads no table of statistics and no p-value: nothing here depends on one.

# Part 2: improving this repository

## Build and test

```bash
./build.sh                      # cargo build --release, then selftest
cargo test --release            # the bundled answer key (tests/key): 66 cases from SAIGE, every byte, with and without vector instructions
```

No R and no SAIGE are needed for the tests. The key is rebuilt inside the container of the
original (`container/original/saige_original.def`) with `bash tests/key/make_key.sh`; nothing
in `tests/key/cases` or `tests/key/sets` is edited by hand. A new case is a line in
`tests/key/cases.tsv` (and, for new data, a line in `SETS` of `tests/key/make_sets.py`).

## Which file holds what

| File | Holds |
|---|---|
| `src/geno.rs` | the fileset as SAIGE loads it: counts per marker, frequency, the fill for missing genotypes, the filters, the standardised values, all in SAIGE's `float` arithmetic |
| `src/sparse.rs` | the method: the markers R draws (`sample()` after `set.seed(1)`), the first stage (every pair on the drawn markers, through `arma::dot`, that is OpenBLAS's `sdot`), the pair SAIGE's loop leaves out, the cut-off |
| `src/refine.rs` | the second stage: every candidate pair and the diagonal on all markers, a `float` sum in the order of the markers, sixteen pairs at a time |
| `src/export.rs` | SAIGE's file read back; the files for GCTA and GRAB |
| `src/main.rs` | the commands, the options, `selftest` |
| `r/saige_fast.R` | the functions for R |
| `tests/key.rs`, `tests/key/` | the answer key and what makes it |
| `validation/` | `campaign.sh` (SAIGE and saige_fast back to back), `call_from_r.R`, `consumers/` (the matrix in GCTA fastGWA, GMMAT, STAAR, GRAB), `makers/` and `public/makers.sh` (GCTA, KING, PLINK 2, FastSparseGRM on the same people), `public/` (the 1000 Genomes campaign), `synthetic/` (simulated cohorts) |
| `container/` | the images of the tool; `container/original/` the recipes of SAIGE and of the other programs |
| `docs/` | VALIDATION, BENCHMARKS, SAIGE_NOTES (what the result rests on, the errors of SAIGE); `releases/vX.Y.Z.md` |

From [fast_core](https://github.com/fast-genetics/fast_core): `fast_openblas` (OpenBLAS's
`sdot` in the order of its kernel, for many pairs at once), `fast_rlib` (R's `set.seed` and
`sample`), `fast_rstats` (`matrixmarket`: the file `Matrix::writeMM` writes; numbers as R
pastes them into the file name).

Steps 1 and 2:

| Path | Holds |
|---|---|
| `src/step1/frame.rs`, `prep.rs` | the phenotype table as R builds it; the transform of the covariates and the fits without the relationship matrix |
| `src/step1/geno1.rs`, `kernel.rs`, `solver.rs` | the packed genotypes; the two inner loops with AVX2 and FMA; the product with the relationship matrix and the conjugate-gradient solve, on one or several threads |
| `src/step1/sparse_grm.rs` | the sparse relationship matrix cut to the samples of the model, its product with a vector and the solve through `fast_superlu` |
| `src/step1/fit.rs`, `varratio.rs`, `model.rs` | the average-information fit, the variance ratios, the model as R saves it |
| `src/step1/arma.rs`, `cli.rs` | Armadillo's operations on floats; the options of step 1 |
| `src/step2/mod.rs` | the model, the order of the markers, the score tests, the result file, the options |
| `src/step2/spa.rs`, `er.rs`, `num.rs` | the saddlepoint approximation; the exact test; printing, sums and tails |
| `tests/step12.rs`, `tests/key/step12/` | the bundled answer key of both steps (SAIGE 1.5.3 on 240 simulated people) |
| `tests/step1_record.rs`, `validation/step1/record.R` | every intermediate result of SAIGE's step 1, recorded and replayed (needs the records) |
| `validation/step1/`, `validation/step2/` | the case lists and `run_cases.sh` (SAIGE or saige_fast over the cases) |
| `validation/bench_step12.sh`, `validation/step12_from_r.R` | the benchmark of both steps; the calls from R against SAIGE's functions |
| `examples/sim_fileset.rs`, `examples/sim_pheno.rs` | the small simulated fileset and its phenotypes of the bundled key |
| `validation/synthetic/simulate.py`, `cohorts.tsv` | the reference simulator of the port-tool skill (with `--mixed-model-table` for the phenotype table of a mixed model) and the cohorts of the benchmarks with their hashes |

## Rules for a change

* **A change to a code path that affects results comes with the validation rerun:** `cargo
  test --release`, and for `src/geno.rs`, `src/sparse.rs` and `src/refine.rs` the public
  campaign (`docs/VALIDATION.md`, "Running it"). The exact mode must stay identical; do not
  loosen a comparison.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* **Everything is `float` arithmetic in a fixed order.** The first stage is OpenBLAS's
  kernel: four running sums of eight lanes with fused multiply-adds, folded in its order,
  the last elements in double. The second stage is a product rounded to `float`, then a sum
  rounded to `float`, marker after marker; never a fused multiply-add there. Tiles, threads
  and vectors may change which pair is computed when, never the order within a pair.
* **A correction** goes into the default mode only, is reported in a `Note:` line, has its
  case in the key (`tests/key.rs` checks that the default mode differs from the exact mode by
  nothing else) and its paragraph in `docs/SAIGE_NOTES.md` and in the README's folded section.
* **Never call a function of the system's maths library in code that produces results**
  (`sqrt` and `mul_add` are exact and allowed). Use fast_core's.
* **Vector instructions sit behind `#[cfg(target_arch = "x86_64")]` and a run-time check**,
  with the plain path beside them, which the tests run on every machine (`SAIGE_FAST_PLAIN=1`).
  Check the other targets before pushing: `cargo check --release --tests --target
  aarch64-apple-darwin` (and `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`). That is
  weaker than running the tests there.
* **Steps 1 and 2 have one mode:** SAIGE 1.5.3 on one thread. A speed-up there must keep
  every sum in SAIGE's order (the tests replay SAIGE's files byte for byte); a change of the
  arithmetic would be a second, named mode with its own validation, not a change of this one.
* **The threads of step 1** split the markers for the dot products and the samples for the
  sums, never a sum; `the_vector_forms_give_the_bits_of_the_plain_path` in `tests/step12.rs`
  holds the vector forms and the threads to the plain path.
* **A new export format** is added in `src/export.rs`, and is not announced before the real
  program has read it in `validation/consumers/`.
* **Releasing:** raise `version` in `Cargo.toml` and add `docs/releases/vX.Y.Z.md` in a pull
  request; the release is made when it is merged. See
  [CONTRIBUTING.md](CONTRIBUTING.md) and the organisation's rules linked there.

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
