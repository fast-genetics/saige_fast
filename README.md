<h1 align="center">saige_fast</h1>

<p align="center"><b>Three steps of SAIGE, with SAIGE's files byte for byte: the sparse relationship matrix,<br>the null model and the single-variant tests. The null model at 5× less CPU time, the matrix at 4 to 51×.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/saige_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/saige_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-384%20runs%20identical-1baf7a"></a>
</p>

| 5× | 51× | 0 of 384 | 1 file |
|:---:|:---:|:---:|:---:|
| less CPU time for the null model (step 1), on one thread and on eight | less CPU time for the sparse matrix over the 1000 Genomes campaign; 4 to 7× for 50,000 people and more | runs differ from SAIGE held to one thread | no dependencies, Linux, macOS, Windows |

saige_fast is a rewrite of three commands of [SAIGE](https://github.com/saigegit/SAIGE):

| Command of SAIGE | Here | Against SAIGE |
|---|---|---|
| `createSparseGRM.R`: the related pairs of a cohort as a sparse matrix | `saige_fast createSparseGRM` | the same file; 4 to 51× less CPU time |
| `step1_fitNULLGLMM.R`: the null mixed model and the variance ratios, with the full or a sparse relationship matrix, binary and quantitative traits | `saige_fast fitNULLGLMM` | the same two files; about 5× less CPU time with the full matrix up to 800,000 people, 6× with a sparse one |
| `step2_SPAtests.R`: the single-variant tests, for a PLINK fileset | `saige_fast SPAtests` | the same file; 1.2 to 2.3× less CPU time on one thread, and on many threads: 2 minutes at 800,000 people where SAIGE needs 25 |

The methods are unchanged and every operation is done in SAIGE's order, so the files are the
same, and each program reads the other's files. Not here: survival traits, the set-based tests of SAIGE-GENE+, VCF, BGEN and PGEN input
([limitations](#limitations)). The sparse matrix is also written for GCTA fastGWA and GRAB
and read into R for GMMAT and STAAR. For a few thousand people SAIGE itself is fine, if it
is held to one thread ([when SAIGE is fine](docs/BENCHMARKS.md#3-when-saige-itself-is-fine)).

It covers SAIGE's first command, `createSparseGRM`, not the null model or the association tests: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/headline-dark.svg">
  <img alt="CPU time of SAIGE and saige_fast for the sparse relationship matrix of 10,000, 100,000 and 400,000 people" src="docs/img/headline-light.svg" width="760">
</picture>

<sub>CPU time for 100,000 markers on simulated cohorts with families. Grey: SAIGE 1.5.1 held to one thread, its cheapest way to run (with its own threads it needs more CPU time, and for small cohorts more wall time too). Blue: saige_fast, one thread for the first two rows; for 400,000 people 32 threads, 4.6 minutes of wall time, with SAIGE's bar an estimate from its scaling. The number on the right is the ratio.</sub>

## Install

```bash
curl -L -o saige_fast https://github.com/fast-genetics/saige_fast/releases/latest/download/saige_fast-x86_64-linux
chmod +x saige_fast && ./saige_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform, where results are identical to SAIGE. On other systems build it from source, which
needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/saige_fast && cd saige_fast
cargo build --release && target/release/saige_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | expected identical (no maths library is involved); not run by us |
| macOS on Apple silicon | expected identical; not run by us |
| Windows, x86-64 | expected identical; not run by us |

`selftest` checks the build on your machine against two stored results of SAIGE. Containers:
`docker run ghcr.io/fast-genetics/saige_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/saige_fast:latest`), or the Apptainer image
of the release, `saige_fast-X.Y.Z-x86_64.sif`.

## Quick start

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --nThreads=16
```

In: the PLINK fileset you would give SAIGE (common, pruned markers), and SAIGE's options
under SAIGE's names. Out: `out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx`
and its `.sampleIDs.txt`, the two files `step1_fitNULLGLMM.R` takes. Add
`--export=gcta,grab` for the files of GCTA fastGWA and GRAB; in R,
`source("r/saige_fast.R")` gives `createSparseGRM_fast()` (the arguments and the value of
SAIGE's function) and `read_sparse_grm()` (the matrix for GMMAT and STAAR). A runnable
example is `examples/run.sh`.

The null model and the tests, with SAIGE's options under SAIGE's names:

```bash
saige_fast fitNULLGLMM --plinkFile=grm_markers --phenoFile=pheno.txt --phenoCol=y --traitType=binary \
    --covarColList=age,sex,pc1,pc2 --sampleIDColinphenoFile=IID --outputPrefix=out --nThreads=16
saige_fast SPAtests --bedFile=chr1.bed --bimFile=chr1.bim --famFile=chr1.fam --chrom=1 \
    --GMMATmodelFile=out.rda --varianceRatioFile=out.varianceRatio.txt --SAIGEOutputFile=chr1.txt --nThreads=16
```

`out.rda` and `out.varianceRatio.txt` are the files SAIGE's step 2 takes, and `chr1.txt` is
SAIGE's result file. In R: `fitNULLGLMM_fast()` and `SPAGMMATtest_fast()`. The result is
SAIGE's on one thread whatever `--nThreads` is; SAIGE's own null model changes from about the
seventh digit with its threads.

For `createSparseGRM`, by default saige_fast runs with the correction listed under
[Errors of SAIGE that are fixed here](#errors-that-are-fixed). `--exact` gives SAIGE's
results exactly, errors included, for reproducing an existing analysis.

## Is it really the same?

| What was compared with SAIGE (the matrix: 1.5.1; steps 1 and 2: 1.5.3) | How much | Different |
|---|---:|---:|
| The bundled answer key: 66 cases from SAIGE (2 to 1,000 people; missing genotypes; markers on the edges of the filters; every option; the stops), each with three numbers of threads and without vector instructions | 264 runs | **0** |
| 1000 Genomes: all 3,202 people, each continental group, an unpruned chromosome; several settings | 17 runs | **0** |
| Simulated cohorts of 2,000 to 100,000 people, SAIGE held to one thread | 10 runs | **0** |
| The same data again and again: does SAIGE itself write the same file? Processors without AVX-512 | 70 runs | **0** |
| Called from R: value, files, messages and the state of the random generator against `SAIGE::createSparseGRM()` | 12 cases | **0** |
| SAIGE's next step (`step1_fitNULLGLMM.R`) on the matrix of saige_fast and on SAIGE's: null model and variance ratios | 2 traits | **0** |
| **Step 1**, the model file and the variance ratios: SAIGE's example data over its options (29 with the full matrix, 12 with a sparse one), the bundled key (10) | 51 runs | **0** |
| **Step 2**, the result file: SAIGE's example data over its options (31 runs, 405,161 tests), the bundled key (11) | 42 runs | **0** |
| Steps 1 and 2 called from R against SAIGE's functions: model, variance ratios, results, the state of the random generator | 4 cases | **0** |
| SAIGE's own step 2 on the models of saige_fast | 9 cases | **0** |

The comparison is of the exact mode on Linux x86-64, the reference platform; the files are
compared byte for byte. The first two rows can be repeated from public data alone. On
processors with AVX-512, 4 of 22 runs of SAIGE differed from SAIGE's own other runs of the
same data in one or two values, by less than 1e-4; saige_fast writes the file of those other
runs on every processor ([docs/VALIDATION.md](docs/VALIDATION.md), section 4). The method
draws its 2,000 markers at random with the seed SAIGE's script sets: both modes draw exactly
SAIGE's markers, with any number of threads.

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of SAIGE that are fixed here</b></summary>

**One pair of samples is never compared.** SAIGE's loop over the pairs stops one short. For
an even number of samples the two in the middle of the sample file, for an odd number
samples (N-1)/2 and N, are never looked at: if they are relatives, even duplicates, they are
missing from the matrix. With two samples no pair is compared. By default saige_fast
compares the pair like every other and says so when it is kept (a line starting with
`Note:`). In 15 of the 62 cases of the answer key (which were built to hit it) the pair is related and
the default mode has this one line more than SAIGE. Nothing else differs between the modes, and no speed-up leaves SAIGE's path of
operations.

`--exact` turns this off.

Not errors of the result, but worth knowing about SAIGE itself (long form in
[docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md)): `--nThreads` does not hold its number of
threads, and the threads make it slower for small cohorts (2,000 people: 7.5 s with one
thread, 33 s with four); on processors with AVX-512 its file is not always the same from run
to run; a second call of `createSparseGRM()` in one R session crashes R.

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Does |
|---|---|
| `createSparseGRM` | SAIGE's `createSparseGRM.R`: `--plinkFile` (or `--bedFile`, `--bimFile`, `--famFile`), `--outputPrefix`, `--nThreads`, `--numRandomMarkerforSparseKin` (2000), `--relatednessCutoff` (0.125), `--minMAFforGRM` (0.01), `--maxMissingRateforGRM` (0.15), `--isDiagofKinSetAsOne` (FALSE), `--memoryChunk` (accepted, not used). Of its own: `--exact`, `--seed`, `--export=gcta,grab` |
| `exportSparseGRM` | a matrix of SAIGE or saige_fast for another program: `--sparseGRMFile`, `--sparseGRMSampleIDFile`, `--format=gcta` (`.grm.sp`, `.grm.id`) or `grab` (`.SparseGRM.txt`), `--famFile` (family IDs for GCTA), `--outputPrefix` |
| `fitNULLGLMM` | SAIGE's `step1_fitNULLGLMM.R` with the full relationship matrix or a sparse one (`--useSparseGRMtoFitNULL=TRUE --sparseGRMFile --sparseGRMSampleIDFile`): `--plinkFile`, `--phenoFile`, `--phenoCol`, `--traitType=binary\|quantitative`, `--covarColList`, `--qCovarColList`, `--sampleIDColinphenoFile`, `--invNormalize`, `--isCovariateOffset`, `--isCovariateTransform`, `--LOCO`, `--isCateVarianceRatio`, `--outputPrefix`, `--nThreads` and the tuning options of the fit, with SAIGE's defaults |
| `SPAtests` | SAIGE's `step2_SPAtests.R` for a PLINK fileset: `--bedFile`, `--bimFile`, `--famFile`, `--AlleleOrder`, `--chrom`, `--LOCO`, `--GMMATmodelFile`, `--varianceRatioFile`, `--SAIGEOutputFile`, `--minMAF`, `--minMAC`, `--maxMissing`, `--SPAcutoff`, `--max_MAC_for_ER`, `--is_noadjCov`, `--is_output_moreDetails`, `--idstoIncludeFile`, `--nThreads` |
| `selftest` | two bundled cases against stored results of SAIGE |

In R (`r/saige_fast.R`): `createSparseGRM_fast()`, `read_sparse_grm()`, `export_sparse_grm()`,
`fitNULLGLMM_fast()`, `SPAGMMATtest_fast()`. An option that is not ported stops with a
message. Everything is in [AGENTS.md](AGENTS.md).

</details>

<details>
<summary><b>The matrix in other programs</b></summary>

Each export was given to the real program on 10,000 simulated people, next to the matrix of
the program's own route (GCTA's `--make-grm`, then `--make-bK-sparse 0.05`):

| Program | Reads | Result with the two matrices |
|---|---|---|
| SAIGE `step1_fitNULLGLMM.R` | `.mtx` | identical null model |
| GCTA fastGWA | `--export=gcta` | the same 4,010 related pairs; -log10 p correlate at 1.000 |
| GMMAT `glmmkin`, `glmm.score` | `read_sparse_grm()` | genetic variance 0.513 and 0.508; -log10 p correlate at 1.000 |
| STAAR `fit_null_glmmkin`, `STAAR` | `read_sparse_grm()` | the variance components of GMMAT; the set test runs |
| GRAB (POLMM) | `--export=grab` | -log10 p correlate at 0.999998 |

GCTA and GRAB use a cut-off of 0.05 (`--relatednessCutoff=0.05`), SAIGE 0.125. SAIGE's
matrix is not adjusted for ancestry: in a cohort of several ancestries use KING or
FastSparseGRM ([docs/BENCHMARKS.md](docs/BENCHMARKS.md#4-other-programs), where saige_fast
is also measured against GCTA, KING, PLINK 2 and FastSparseGRM).

</details>

<details>
<summary><b>How it was validated</b></summary>

SAIGE 1.5.1 is pinned as its published image, by digest (`container/original/`). The answer
key holds what it wrote for 66 small cases; `cargo test` replays them without SAIGE. The
public campaign runs SAIGE and saige_fast back to back on filesets of the 1000 Genomes panel
prepared as SAIGE's documentation prepares them, and the simulated cohorts (families,
duplicates, missing genotypes) do the same up to 200,000 people; all files are compared with
`cmp`. Because SAIGE turned out to differ from itself now and then on some processors, the
same data were run through SAIGE up to 30 times. How to repeat all of it:
[docs/VALIDATION.md](docs/VALIDATION.md). Odd but intended behaviour of SAIGE that is
reproduced: missing genotypes are filled with the most likely genotype; a marker exactly at
the frequency limit counts for the values but is never drawn; the file of sample IDs is
written even when the run stops.

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/scaling-dark.svg">
  <img alt="CPU time of SAIGE and saige_fast against the number of people" src="docs/img/scaling-light.svg" width="760">
</picture>

The cost grows with the square of the number of people. One thread each, 100,000 markers:
45 s against 4.7 s at 10,000 people, 33 minutes against 7.5 at 100,000. With 32 threads
saige_fast needs 19 s for 100,000 people, 69 s for 200,000 and 4.6 minutes (2.3 CPU hours,
3.1 GB) for 400,000; the result does not depend on the threads. SAIGE with its own threads
needed 20 minutes of wall time for 200,000 people on 16 cores, where saige_fast needed 96 seconds. For a few thousand people
both take seconds and SAIGE is fine. All tables, the machines and the other programs:
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

</details>

<details>
<summary><b>Steps 1 and 2: time and memory</b></summary>

On **simulated** cohorts of 5,000 to 800,000 people with families, 100,000 markers
(`validation/synthetic/cohorts.tsv` makes them again); SAIGE 1.5.3 held to one thread except
where its threads are named:

| | SAIGE | saige_fast | CPU ratio |
|---|---:|---:|---:|
| Step 1, 5,000 people, quantitative, one thread | 569 CPU s | 112 CPU s | 5.1 |
| Step 1, 5,000 people, binary, one thread | 175 CPU s | 33 CPU s | 5.3 |
| Step 1, 50,000 people, quantitative and binary, 8 threads | 2.16 and 1.17 CPU h | 0.48 and 0.26 CPU h | 4.5 and 4.6 |
| Step 1, 400,000 people, quantitative and binary, 32 threads | 92 and 52 min (42.5 and 22.1 CPU h) | 19 and 10 min (7.4 and 3.5 CPU h) | 5.8 and 6.2 * |
| Step 1, 800,000 people, quantitative and binary, 32 threads | 2 h 52 and 2 h 6 (80.8 and 56.8 CPU h) | 58 and 37 min (24.5 and 15.9 CPU h) | 3.3 and 3.6 * |
| Step 1 with a sparse matrix, 50,000 people, one thread | 81 and 82 CPU s | 13 and 13 CPU s | 6.4 and 6.3 |
| Step 2, 50,000 people, 100,000 tests, one thread | 109 and 157 CPU s | 89 and 127 CPU s | 1.2 |
| Step 2, 800,000 people, 100,000 tests | 25 and 30 min (one thread) | 2 min (32 threads) | |

\* The two programs ran in separate containers that landed on different processor
generations (at 400,000 saige_fast on the newer, at 800,000 SAIGE), which moves the ratio by
ten per cent or more; up to 50,000 they ran on one machine.

Step 1 is where the time of an analysis goes; it is held to SAIGE's single-precision sums in
SAIGE's order, which bounds the gain at about five. Step 2 costs nearly what SAIGE's costs
per CPU second for a large cohort, because both do the same sums over the carriers of each
marker; it runs on many threads with the same result, where SAIGE's step 2 runs on one. With
32 threads step 1 needs more memory than SAIGE (39 GB against 24 GB at 800,000 people),
because the threads read a second copy of the packed genotypes. At every size step 2 of
saige_fast on SAIGE's own model gave SAIGE's result file byte for byte. Details:
[docs/BENCHMARKS.md](docs/BENCHMARKS.md), section 8.

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* The first stage (every pair of people on 2,000 markers) is OpenBLAS's dot product,
  operation for operation, but for a block of people at a time and in stretches that stay
  in the processor's first cache, where SAIGE fetches 8 kB from main memory for every pair.
* The second stage (the candidates on all markers) takes sixteen pairs at a time on the two
  bits per genotype of the file, with the same rounded product and sum per marker.
* The fileset is never unpacked into memory.
* Threads split the pairs, never the sum of a pair; SAIGE starts its threads twice for every
  marker.
* Step 1: every solve is a pass over all markers and samples. The dot product of a marker
  with a vector and the update of the result are read straight from the two bits per
  genotype, a stretch of samples at a time so that the vector stays in the first cache, with
  the running sums of OpenBLAS's kernel; threads split the markers for the dot products and
  the samples for the sums, never a sum.
* Step 2: the sums SAIGE takes over all samples of a marker are sums of whole numbers, which
  come from the counts of the genotypes; the rest is SAIGE's arithmetic on the carriers.

</details>

<a name="limitations"></a>
<details>
<summary><b>Limitations</b></summary>

* Step 1 for binary and quantitative traits, with the full relationship matrix or a sparse
  one; not survival traits, a sparse matrix for the variance ratios only
  (`--useSparseGRMforVarRatio`), the conjugate-gradient solver on a sparse matrix
  (`--usePCGwithSparseGRM`), the low-memory leave-one-chromosome-out, the sex-specific
  options. Of step 2 only the single-variant tests
  for a PLINK fileset; not the set-based tests of SAIGE-GENE+, VCF, BGEN, SAV and PGEN
  input, conditioning, Firth estimates, `--is_fastTest`, a restart. What is not ported stops
  with a message.
* Steps 1 and 2 give SAIGE's result on one thread on a processor with AVX2 and without
  AVX-512, with the sample IDs ordered as R orders them in SAIGE's image; SAIGE itself gives
  slightly different numbers with several threads.
* Step 2 is not much cheaper than SAIGE's per CPU second for a large cohort.
* Input: a PLINK fileset in variant-major mode.
* The candidates of the first stage are those of OpenBLAS's kernel for processors with AVX2;
  on a processor where OpenBLAS uses another kernel a pair exactly at the cut-off could in
  principle fall on the other side in SAIGE. None did in the runs on such processors.
* Memory: 8 kB per person (3.1 GB at 400,000 people).
* Released binary: Linux x86-64. Elsewhere, build from source.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [SAIGE](https://github.com/saigegit/SAIGE), by Wei Zhou and the SAIGE authors: 1.5.1 for the sparse matrix, 1.5.3 for steps 1 and 2 |
| Licence of the original | GPL (>= 2) |
| What was ported | `extdata/createSparseGRM.R`, `createSparseGRM()` of `R/SAIGE_createSparseGRM.R`, and the functions it calls in `src/SAIGE_fitGLMM_fast.cpp` (the loading of the fileset, the two stages, the diagonal); `extdata/step1_fitNULLGLMM.R` with `fitNULLGLMM()` and the C++ behind it for the full relationship matrix; `extdata/step2_SPAtests.R` with `SPAGMMATtest()` and the C++ of the single-variant tests, the saddlepoint approximation and the exact test; operation for operation ([THIRD_PARTY.md](THIRD_PARTY.md) lists the functions) |
| Other code followed | through [fast_core](https://github.com/fast-genetics/fast_core): OpenBLAS (BSD-3-Clause), SuperLU (BSD-3-Clause), Armadillo (Apache-2.0), R (GPL-2 or later), SuiteSparse CHOLMOD's writer (LGPL-2.1 or later) (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of saige_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): time and memory, the machines, the other programs
- [docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md): the methods step by step, what the results rest on, the errors and oddities of SAIGE
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

SAIGE is the work of Wei Zhou and colleagues. Please cite their papers:

* Zhou W, Nielsen JB, Fritsche LG, et al. (2018). [Efficiently controlling for case-control
  imbalance and sample relatedness in large-scale genetic association
  studies](https://doi.org/10.1038/s41588-018-0184-y). *Nature Genetics* 50:1335-1341. For the
  null model and the single-variant tests.
* Zhou W, Zhao Z, Nielsen JB, et al. (2020). [Scalable generalized linear mixed model for
  region-based association tests in large biobanks and
  cohorts](https://doi.org/10.1038/s41588-020-0621-6). *Nature Genetics* 52:634-639. For the
  sparse relationship matrix.

A sentence to copy if you have used saige_fast:

**The null model and the single-variant tests** (one mode):

> Association tests were performed with SAIGE ([Zhou et al., 2018](https://doi.org/10.1038/s41588-018-0184-y)) using saige_fast v0.2.0, a reimplementation of SAIGE 1.5.3 that reproduces exactly the results SAIGE gives on one thread.

**The sparse relationship matrix, with `--exact`:**

> The sparse genetic relationship matrix was computed as in SAIGE ([Zhou et al., 2020](https://doi.org/10.1038/s41588-020-0621-6)) using saige_fast v0.2.0, a reimplementation of `createSparseGRM` of SAIGE 1.5.1 that, run with `--exact` as here, reproduces its output exactly.

**The sparse relationship matrix, without `--exact` (the default mode):**

> The sparse genetic relationship matrix was computed as in SAIGE ([Zhou et al., 2020](https://doi.org/10.1038/s41588-020-0621-6)) using saige_fast v0.2.0, a reimplementation of `createSparseGRM` of SAIGE 1.5.1 that, in the default mode used here, gives SAIGE's matrix apart from one documented correction: it also compares the one pair of samples that SAIGE skips.
