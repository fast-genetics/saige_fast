<h1 align="center">saige_fast</h1>

<p align="center"><b>SAIGE's sparse relationship matrix, null model, single-variant tests and the set tests of SAIGE-GENE+, with SAIGE-compatible input and output.<br>The matrix at up to 51× less CPU time, the null model at about 5×, and the matrix also written for GCTA, GRAB, GMMAT and STAAR.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/saige_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/saige_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="Independent validation" src="https://img.shields.io/badge/validation-independent%20review-1baf7a"></a>
</p>

| 51× | 13× | 5× | [1,292](docs/VALIDATION.md#independent-review-of-0110) |
|:---:|:---:|:---:|:---:|
| less CPU time for the sparse relationship matrix over the public 1000 Genomes campaign | less wall time for the matrix of 200,000 people, both programs on 16 threads | less CPU time for the null model (step 1), up to 800,000 people | calls in the independent review, including failures and documented corrections |

saige_fast is a rewrite of three commands of [SAIGE](https://github.com/saigegit/SAIGE), in
one program with no dependencies:

| Command of SAIGE | Here | Against SAIGE |
|---|---|---|
| `createSparseGRM.R`: the related pairs of a cohort as a sparse relationship matrix | `saige_fast createSparseGRM` | SAIGE matrix format, with the missing pair restored by default. 4 to 51× less CPU time, 13× less wall time on 16 threads; also written for other programs |
| `step1_fitNULLGLMM.R`: the null mixed model and the variance ratios, with the full or a sparse relationship matrix, binary and quantitative traits | `saige_fast fitNULLGLMM` | R model and variance ratios. About 5× less CPU time with the full matrix, 6× with a sparse one |
| `step2_SPAtests.R`: the single-variant tests and the set tests of SAIGE-GENE+ (BURDEN, SKAT-O), for a PLINK 1 or PLINK 2 fileset, a BGEN, VCF or SAV file, with the full or a sparse relationship matrix, the fast test and the Firth estimate of the effect | `saige_fast SPAtests` | Includes conditioning on markers (`--condition`) with documented corrections. 1.2 to 2.3× less CPU time on one thread, and on many threads: 2 minutes at 800,000 people where SAIGE needs 25; with a sparse matrix, at 800,000 people, 46 s to 5.6 minutes on 32 threads where SAIGE needs 33 minutes to 2 hours; the set tests: 1.4 to 15× less CPU time on one thread, and on 32 threads 9 s to 2.4 minutes at 400,000 and 800,000 people where SAIGE needs 3 to 31 minutes |

The two programs can exchange sparse matrices and fitted models. For comparisons
with steps 1 and 2, the [reference settings](docs/VALIDATION.md#6-steps-1-and-2-saige-153)
are SAIGE 1.5.3 on one thread with the Haswell OpenBLAS kernel. Compare R model
streams after decompression. The default mode corrects several errors in SAIGE.
See the [limitations](#limitations) and [scope](AGENTS.md#what-of-the-original-is-here-and-what-is-not).
For a few thousand
people SAIGE itself is fine, if it is held to one thread
([when SAIGE is fine](docs/BENCHMARKS.md#3-when-saige-itself-is-fine)).

## The sparse relationship matrix (`createSparseGRM`)

The matrix of related pairs that SAIGE, SAIGE-GENE+ and SAIGE-QTL take, the same file as
SAIGE's `createSparseGRM.R`, at a fraction of the time:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/headline-dark.svg">
  <img alt="Time of SAIGE and saige_fast for the sparse relationship matrix: 1000 Genomes, and simulated cohorts of 10,000 to 400,000 people" src="docs/img/headline-light.svg" width="760">
</picture>

<sub>Grey: SAIGE 1.5.1; blue: saige_fast, both on the same machine. The first row is the whole public campaign on the 1000 Genomes panel (17 runs over its continental groups and settings, one thread each). The others are simulated cohorts with families and 100,000 markers: one thread each for 10,000 and 100,000 people (SAIGE's cheapest way to run); 16 threads each for 200,000, as SAIGE's documentation runs it, where its threads cost it more than they bring; for 400,000 people saige_fast on 32 threads (4.6 minutes of wall time) against an estimate of SAIGE from its scaling. The gain is largest for the cohorts of a few thousand people that most studies have, and settles at about four times in CPU time for very large cohorts, where both programs are bound by comparing every pair.</sub>

**The matrix for other programs.** The same command writes the matrix in the formats other
mixed-model tools take, so one matrix serves all of them:

| Program | How | Written or read |
|---|---|---|
| SAIGE, SAIGE-GENE+, SAIGE-QTL | the default | `<prefix>.sparseGRM.mtx` and `.sampleIDs.txt`, SAIGE's own files |
| GCTA fastGWA | `--export=gcta` | `.grm.sp` and `.grm.id`, for `--grm-sparse` |
| GRAB (run with POLMM) | `--export=grab` | `.SparseGRM.txt`, for `SparseGRMFile` |
| GMMAT, STAAR, GENESIS (R) | `read_sparse_grm()` in `r/saige_fast.R` | a sparse matrix with the sample IDs as names, the `kins` of `glmmkin()` and `fit_null_glmmkin()`, the `cov.mat` of `fitNullModel()` |
| A matrix made by SAIGE | `saige_fast exportSparseGRM --format=gcta\|grab` | the same files, from an existing `.mtx` |

Each export was run through the real program on 10,000 simulated people, next to that
program's own route: GCTA found the same 4,010 related pairs, and the -log10 p-values of
GCTA fastGWA, GMMAT and GRAB with this matrix and with their own correlate at 0.999998 or
better; STAAR's set test runs on it ([the details](#the-matrix-in-other-programs)).

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --nThreads=16 --export=gcta,grab
```

## The null model and the tests (steps 1 and 2)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/steps-dark.svg">
  <img alt="Time of SAIGE and saige_fast for the null model and the single-variant tests on simulated cohorts of 5,000 to 800,000 people" src="docs/img/steps-light.svg" width="760">
</picture>

<sub>Simulated cohorts with families, 100,000 markers, quantitative trait (the binary trait gives the same picture); SAIGE 1.5.3. Up to 50,000 people both programs ran one after the other on one machine. At 800,000 people each had its own container of 32 cores, and the two landed on different processor generations (SAIGE on the newer one), so that ratio leans in SAIGE's favour. Step 2 of SAIGE runs on one thread: with several it ended without a result file. All numbers, the binary trait and the memory: [docs/BENCHMARKS.md](docs/BENCHMARKS.md), section 8.</sub>

Step 1 takes most of the time. It follows the order of SAIGE's single-thread sums. In this
benchmark the model streams and variance ratios matched at 5,000 simulated people. At
larger sizes SAIGE ran on several threads and the full-matrix models were left out of
the comparison. Step 2 used SAIGE's models and matched the result files at every size.

**The genotype files of step 2.** `SPAtests` reads what SAIGE's step 2 reads, under SAIGE's
options:

| Format | Options | Notes |
|---|---|---|
| PLINK 1 | `--bedFile`, `--bimFile`, `--famFile` | |
| PLINK 2 | `--pgenPrefix` | with `--AlleleOrder=ref-first`, as SAIGE needs it |
| BGEN | `--bgenFile`, `--bgenFileIndex`, `--sampleFile` | layout 2 with zlib or zstd, the `.bgi` index of bgenix |
| VCF | `--vcfFile`, `--vcfFileIndex`, `--vcfField=GT\|DS` | compressed with bgzip, with a `.csi` index; `--chrom` is required |
| SAV | `--savFile`, `--savFileIndex`, `--vcfField=GT\|DS` | with its `.s1r` index; `--chrom` is required |

The readers are saige_fast's own code: no bgen library, no pgenlib, no savvy and no htslib
is linked. Each follows the published format and what SAIGE 1.5.3 does with it, so that the
result file is SAIGE's byte for byte, with any number of threads; that includes where SAIGE
stops and the behaviour that surprises ([docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md), section
10). Compared with SAIGE 1.5.3 on its example files and on PLINK 2 filesets made from them:
47 result files with the same bytes, and 10 cases where SAIGE stops and saige_fast stops
too; 11 more cases are in the bundled key ([docs/VALIDATION.md](docs/VALIDATION.md),
section 7). The threads also share the reading: BGEN markers are decompressed and decoded
on them, and the sample columns of a VCF are parsed on them. Not
read: BCF, and VCF files that are not compressed with bgzip.

## Install

```bash
curl -L -o saige_fast https://github.com/fast-genetics/saige_fast/releases/latest/download/saige_fast-x86_64-linux
chmod +x saige_fast && ./saige_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform used for the comparisons. On other systems build it from source, which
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

`selftest` checks the build on your machine against three stored results of SAIGE (two of
the matrix, one of step 2 on a PLINK 2 fileset). Containers:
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

`out.rda` and `out.varianceRatio.txt` are the files SAIGE's step 2 takes, `chr1.txt` is
SAIGE's result file, and `chr1.txt.index` SAIGE's record of the chunks of markers finished. For another genotype file give SAIGE's options in place of the fileset:
`--pgenPrefix=chr1 --AlleleOrder=ref-first`, or `--bgenFile=chr1.bgen --bgenFileIndex=chr1.bgen.bgi
--AlleleOrder=ref-first`, or `--vcfFile=chr1.vcf.gz --vcfFileIndex=chr1.vcf.gz.csi --vcfField=DS`,
or `--savFile=chr1.sav --savFileIndex=chr1.sav.s1r --vcfField=DS`. In R: `fitNULLGLMM_fast()` and `SPAGMMATtest_fast()`. The result is
SAIGE's on one thread whatever `--nThreads` is; SAIGE's own null model changes from about the
seventh digit with its threads.

For `createSparseGRM`, and for `SPAtests` with `--condition`, by default saige_fast runs
with the corrections listed under [Errors of SAIGE that are fixed here](#errors-that-are-fixed).
`--exact` gives SAIGE's results exactly, errors included, for reproducing an existing
analysis; for the conditioning it stops where SAIGE's result has no rule or cannot be
reproduced.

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
| **Step 2 with a sparse matrix and the fast test**: SAIGE's example data and the formats made from it (95 result files, and 12 cases where both stop), on 1, 3 and 8 threads; step 1 with the sparse variance ratios (11); both steps chained against SAIGE's two steps (85, and 7 stops in both); damaged and missing files of the matrix (27 runs of step 1, 17 of step 2) | 254 runs | **0** |
| **The set tests of SAIGE-GENE+** (BURDEN and SKAT-O): SAIGE's example data over the options of the groups, both traits, a sparse matrix, the fast test, the five formats, wrong inputs, a model without covariates (211 cases: 172 region files and 347 other files the same, 39 stops in both), on 1 and 8 threads; the bundled key (7) | 218 cases | **0** |
| **Step 2 with the Firth estimate** (`--is_Firth_beta`): SAIGE's example data over its options, the set tests and the five formats (49 cases, 176,460 tests, 65,628 fits), p-values that underflow (3), SAIGE's own case (1), the bundled key (11, the stop of the fit in both), the fit by itself (14), on 1 and 4 threads | 78 cases | **0** |
| **Step 2 conditioned on markers** (`--condition`): SAIGE's example data over the options and the formats, 1 to 25 markers, both traits, a sparse matrix, the Firth estimate, the stops (131 cases: 56 result files the same bytes, 47 the same except the 209 corrected rows, 22 stops in both, 5 cases of `--exact` that stop at the first such row, 1 refusal of 26 markers), on 1 and 8 threads; the bundled key (14, both modes); 400,000 and 800,000 simulated people (12 runs, 19 corrected rows) | 157 cases | **0** outside the corrected rows |
| **Step 2 on BGEN, PLINK 2, VCF and SAV files**: SAIGE's example files and PLINK 2 filesets made from them (47 result files, and 10 cases where SAIGE stops and saige_fast stops too, with the same exit status and the same state of the result file), the bundled key (11) | 68 cases | **0** |
| **The set tests conditioned on markers** (`--groupFile` with `--condition`), 0.11.0 | 86 cases on SAIGE's example data and 9 in the bundled key | The example campaign reported 24 byte matches, 55 with corrections, 4 shared stops and 3 `--exact` stops. Its validator missed `Phi_cond` notices. The [bundled comparison](docs/VALIDATION.md#11-the-set-tests-conditioned-on-markers-saige-153) verified 1 byte match and 8 with differences confined to 194 named rows. |
| Steps 1 and 2 called from R against SAIGE's functions: model, variance ratios, results (also conditioned on markers, and the set tests conditioned), the state of the random generator | 7 cases | **0** |
| SAIGE's own step 2 on the models of saige_fast | 9 cases | **0** |

These comparisons used Linux x86-64. The reference for steps 1 and 2 is single-threaded
SAIGE with OpenBLAS's Haswell kernels. Model comparisons use the uncompressed R stream.
Rows reporting corrections cover the default mode, with separate checks of `--exact`.
The first two rows can be repeated from public data alone. On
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

**Step 2 with `--condition`: a conditional p-value from values never set.** For a binary
trait SAIGE runs the saddlepoint approximation of the conditional test when the conditional
statistic is above `SPAcutoff^2`, with the values (`m1`, `NAmu`, `NAsigma`, the carriers'
vectors) that the approximation of the marker's own test set. When the marker's own test ran
no approximation (the exact test of the rarest variants took it, or its statistic was at
most `--SPAcutoff`) those variables were never set: SAIGE reads what earlier calls left in
memory. That memory is mostly stale but stable: in the held-out review only 50 of 2,138 such
rows (about 2 %) differed between two runs of SAIGE. It is not the approximation the code
means, though: in rows where conditioning changed nothing, saige_fast's `p.value_c` is within
an order of magnitude of the unconditional p-value in 89 % of rows, SAIGE's in 45 %.

How common: such a row is a marker that the exact test took (at most 4 copies of the allele,
by default) or whose statistic was at most the cut-off, and whose conditional statistic is
above it. Every binary call with conditioning in the held-out review had some: 2,138 of
100,498 rows (2.1 %), 0.24 % to 9.5 % per call. In SAIGE's example data it is 2 of 70
markers in most binary cases. In the simulated biobank runs it is 19 of 10,284 rows (0.18 %)
on the cohort with a sequencing spectrum, and none of 16,000 on common markers.

By default saige_fast computes
these rows from the marker's own values, as the code means to, and writes one line
`Note: marker <id>: ...` per row on standard error. Every other row is SAIGE's bytes, which
the tests check. The corrected values agree with an independent computation of the
conditional saddlepoint approximation in R to a relative 1.6e-4 or better, the tolerance of
SAIGE's Newton steps ([docs/VALIDATION.md](docs/VALIDATION.md), section 10); they are not
SAIGE's values. `--exact` stops at the first such marker instead, with the chunks finished
before written ([docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md), 14.2).

**The set tests with `--condition`.** The same correction reaches the rows of
`.singleAssoc.txt` and the conditional BURDEN tests of a binary trait (`Note: the BURDEN test
of <region> <group> <cut-off>: ...`). Three more errors of SAIGE are in the conditional SKAT-O
test, each corrected with a line `Note:` per test, and per line that changes with it: a cell that
repeats it at a higher cut-off, the Cauchy line of the region ([docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md), 14.3):

* With the weights of a group file, SAIGE multiplies the row of the ultra-rare markers'
  pseudo-marker in the conditioning by a variable it never set (`double w0;`), which its build
  reads as 0: the conditioning then leaves that pseudo-marker out. saige_fast gives it the
  weight 1, the weight it has in the test itself. Every SKAT-O test with ultra-rare markers
  of such a group file is affected.
* For a quantitative trait and a test of one marker, SAIGE computes `BETA_Burden_cond` and
  `SE_Burden_cond` with `sum(diag(Phi))`, where `Phi` has become a number: `diag()` of a
  number is an identity matrix of that order, so SAIGE divides by the integer part of `Phi`
  (by 0 when it is below 1) and allocates `8 Phi^2` bytes for it. On biobank data that is up
  to petabytes: in a simulated cohort of 400,000 people SAIGE was killed at the 19th of 484
  regions, which needed 630 GB, and 50 of the 378 such tests would need more than 1 TB.
  saige_fast divides by `Phi`, as the test without conditioning does. The p-values are not
  affected.
* For a binary trait SAIGE 1.5.3 computes `Phi_cond = Phi - diag(VarMatAdjCond)`: R recycles
  the diagonal down the columns, so every element of a row loses that row's diagonal element.
  SAIGE fixed it in 1.5.4 (saigegit/SAIGE#219); saige_fast subtracts the whole matrix, as 1.5.4
  does. Every SKAT-O test of more than one marker of a binary trait is affected.

`--exact` gives SAIGE 1.5.3's values for all three, and stops with R's message `cannot allocate vector
of size ... Gb` where SAIGE's identity matrix would need more than 64 GiB (SAIGE's own limit
is the memory of its machine).

**The exact test of more than 12 carriers.** For a binary trait, the rarest markers (an
allele count of at most `--max_MAC_for_ER`, 4) get SAIGE's exact test, which goes through
every way the carriers can be cases or controls. SAIGE counts those ways with factorials in
`int`, which overflow from 13 carriers on, and then stops with an error such as
`vector::_M_range_check: __n (which is 2538)` or crashes (saigegit/SAIGE#133 and #139). With
hard calls that needs `--max_MAC_for_ER` above 12; with dosages it happens at the default
settings, because a dosage of at most 0.2 is zeroed only after the allele count is taken, so
an allele count of 4 can be shared by up to 19 people. saige_fast counts them exactly, up to
20 carriers (above 20 SAIGE resamples at random, which is not ported: `--max_MAC_for_ER`
above 20 is refused), and writes one line `Note: marker <id>: ...` per such test. The values
are those of SAIGE 1.5.3 with only the count corrected, byte for byte. `--exact` stops at the
first such marker with the chunks SAIGE finished before it
([docs/SAIGE_NOTES.md](docs/SAIGE_NOTES.md), section 9).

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
| `fitNULLGLMM` | SAIGE's `step1_fitNULLGLMM.R` with the full relationship matrix or a sparse one (`--useSparseGRMtoFitNULL=TRUE --sparseGRMFile --sparseGRMSampleIDFile`), and the variance ratios with a sparse matrix (`--useSparseGRMforVarRatio=TRUE`): `--plinkFile`, `--phenoFile`, `--phenoCol`, `--traitType=binary\|quantitative`, `--covarColList`, `--qCovarColList`, `--sampleIDColinphenoFile`, `--invNormalize`, `--isCovariateOffset`, `--isCovariateTransform`, `--LOCO`, `--isCateVarianceRatio`, `--outputPrefix`, `--nThreads` and the tuning options of the fit, with SAIGE's defaults |
| `SPAtests` | SAIGE's `step2_SPAtests.R`. The genotype file: `--bedFile`, `--bimFile`, `--famFile` (PLINK 1), `--pgenPrefix` (PLINK 2), `--bgenFile`, `--bgenFileIndex`, `--sampleFile` (BGEN), `--vcfFile`, `--vcfFileIndex`, `--vcfField` (VCF), `--savFile`, `--savFileIndex`, `--vcfField` (SAV). Then `--AlleleOrder`, `--chrom`, `--LOCO`, `--GMMATmodelFile`, `--varianceRatioFile`, `--SAIGEOutputFile`, `--minMAF`, `--minMAC`, `--maxMissing`, `--SPAcutoff`, `--max_MAC_for_ER`, `--is_noadjCov`, `--is_output_moreDetails`, `--is_imputed_data`, `--minInfo`, `--impute_method`, `--dosage_zerod_cutoff`, `--dosage_zerod_MAC_cutoff`, `--markers_per_chunk`, `--idstoIncludeFile`, `--rangestoIncludeFile`, `--nThreads`, and for binary traits SAIGE's approximate Firth estimate of the effect, `--is_Firth_beta`, `--pCutoffforFirth`. Conditioning: `--condition`, `--weights_for_condition`, and of its own `--exact`. With a sparse matrix: `--sparseGRMFile`, `--sparseGRMSampleIDFile`, `--relatednessCutoff`, `--is_fastTest`. The set tests: `--groupFile`, `--annotation_in_groupTest`, `--maxMAF_in_groupTest`, `--maxMAC_in_groupTest`, `--MACCutoff_to_CollapseUltraRare`, `--weights.beta`, `--is_no_weight_in_groupTest`, `--is_single_in_groupTest`, `--is_output_markerList_in_groupTest`, `--markers_per_chunk_in_groupTest`, `--groups_per_chunk`, `--minGroupMAC_in_BurdenTest`, `--r.corr` |
| `selftest` | three bundled cases against stored results of SAIGE |

In R (`r/saige_fast.R`): `createSparseGRM_fast()`, `read_sparse_grm()`, `export_sparse_grm()`,
`fitNULLGLMM_fast()`, `SPAGMMATtest_fast()`. An option that is not ported stops with a
message. Everything is in [AGENTS.md](AGENTS.md).

</details>

<a name="the-matrix-in-other-programs"></a>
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

The [recorded comparison](docs/results/consumers_head.tsv) of `read_sparse_grm()` with
`Matrix::readMM()` returned `FALSE` on the 10,000-person matrix. The cause is unresolved.

GCTA and GRAB use a cut-off of 0.05 (`--relatednessCutoff=0.05`), SAIGE 0.125. SAIGE's
matrix is not adjusted for ancestry: in a cohort of several ancestries use KING or
FastSparseGRM ([docs/BENCHMARKS.md](docs/BENCHMARKS.md#4-other-programs), where saige_fast
is also measured against GCTA, KING, PLINK 2 and FastSparseGRM).

</details>

<details>
<summary><b>How it was validated</b></summary>

[The independent review of 0.11.0](docs/VALIDATION.md#independent-review-of-0110)
found 232 exact and 233 default differences in 1,292 calls on the first run, including
differences due to the reference CPU settings and documented corrections.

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

The genotype formats of step 2 were also reviewed by a second model on a held-out set of its
own, 128 calls on simulated data, fixed before the port was run on it: in the first run 119
of 128 calls gave SAIGE's result bytes and exit status. Of the 9 others none was a wrong
number on a valid file: two files that were cut short, a VCF record without an alternative
allele, an option value outside SAIGE's range, and a run that stops in the middle of a BGEN
file and left more lines than SAIGE (all five fixed), and four damaged or unusual BGEN
files on which SAIGE itself crashes. After the fixes 124 of 128 are identical; the four
left are those crashes, where saige_fast stops with a message
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review)).

Step 2 with a sparse matrix and the variance ratios with a sparse matrix in step 1 were
reviewed the same way, on 373 calls of step 2 and 42 of step 1: in the first run 366 and 32
were identical. The rest were refusals the documents list, a crash of SAIGE, and six
damaged or missing files of the sparse matrix that saige_fast read or left otherwise than
SAIGE (all six fixed: these files are now read as R reads them). After the fixes 369 and 35
are identical, and what is left are the refusals and SAIGE's crash
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review-of-the-sparse-matrix)).

The set tests were reviewed the same way, on 217 calls (BURDEN and SKAT-O, both traits, the
five formats, every kind of null model, people in another order or missing, dosages): all
217 were identical in the first run, on 1 and on 8 threads
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review-of-the-set-tests)).

The Firth estimate was reviewed the same way, on 207 calls (the single-variant and the set
tests, every kind of null model, the four formats, separated and monomorphic markers): in
the first run every Firth `BETA` and `SE` was SAIGE's, and 104 calls were identical. 101
others lacked SAIGE's `.index` file of the single-variant tests, which saige_fast now writes,
and two SKAT-O calls on a model without covariates differed in the last digit of one gene, an
error of 0.6.0 that 0.6.1 fixed. With 0.7.0 all 207 are identical, on 1 and on 8 threads
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review-of-the-firth-estimate)).

Conditioning was reviewed the same way, on 154 calls (1 to 25 markers of every kind, every
null model, the Firth estimate, the sparse matrix, the formats, `--exact`, the refusals): all
154 were identical in the first run, on 1 and on 8 threads. The exit status, the `.index` and
every row were SAIGE's bytes, except the rows saige_fast names as corrected. The reviewer
predicted those rows on its own from SAIGE's code, and the prediction gave exactly the 2,138
rows in 96 calls that saige_fast named
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review-of-conditioning)).

Conditioning in the set tests was reviewed the same way, on 151 calls (1 to 25 markers of
every kind, BURDEN and SKAT-O, both traits, group files with and without weights, genes of
one to three markers, the formats, `--exact`, the refusals). In the first run 138 were
identical: every value and exit status was right, but 13 calls had changed lines that no
`Note:` named (68 Cauchy lines that combine tests with the corrected weight, and 9 cells that
repeat a corrected test at a higher cut-off). After the naming fix all 151 matched the
reviewer's predictions on 1 and 8 threads in the 0.9.0 review. Those predictions predate
the `Phi_cond` correction in 0.11.0. Neither these 151 calls nor the 12 large simulated
runs of conditioned set tests were repeated for that correction
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review-of-conditioning-in-the-set-tests)).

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
| Step 2 with a sparse matrix, 50,000 people, 100,000 tests, one thread | 112 to 291 CPU s | 68 to 206 CPU s | 1.2 to 1.7 |
| Step 2 with a sparse matrix, 800,000 people, 100,000 tests | 33 min to 1 h 56 (one thread) | 46 s to 5.6 min (32 threads) | 1.3 to 1.5 (one thread) |
| Set tests, 400,000 and 800,000 people, 484 genes, BURDEN | 3 to 8 min (one thread) | 15 to 38 s (one thread), 9 to 15 s (32 threads) | 7 to 15 (one thread) |
| Set tests, 400,000 and 800,000 people, 484 genes, SKAT-O | 16 to 31 min (one thread) | 12 to 19 min (one thread), 1 to 2.4 min (32 threads) | 1.4 to 1.9 (one thread) |
| Step 2 with the Firth estimate, 400,000 and 800,000 people, 8,000 tests | 111 and 189 s (one thread) | 69 and 132 s (one thread), 7.7 and 15 s (32 threads) | 1.6 and 1.4 (one thread) |
| Set tests with the Firth estimate, 400,000 people, 484 genes, BURDEN | 260 s (one thread) | 24 s (one thread), 12 s (32 threads) | 10.8 (one thread) |
| Step 2 conditioned on 1 or 5 markers, 400,000 and 800,000 people, 4,000 tests | 58 to 151 s (one thread) | 39 to 102 s (one thread), 6 to 14 s (32 threads) | 1.4 to 1.7 (one thread) |

\* The two programs ran in separate containers that landed on different processor
generations (at 400,000 saige_fast on the newer, at 800,000 SAIGE), which moves the ratio by
ten per cent or more; up to 50,000 they ran on one machine.

Step 1 is where the time of an analysis goes; it is held to SAIGE's single-precision sums in
SAIGE's order, which bounds the gain at about five. Step 2 costs nearly what SAIGE's costs
per CPU second for a large cohort, because both do the same sums over the carriers of each
marker; it runs on many threads with the same result, where SAIGE's step 2 runs on one. With a
sparse matrix, where the solve of every marker takes the time, saige_fast needs 1.2 to 1.8
times less CPU time for the same steps in the same order. With
32 threads step 1 needs more memory than SAIGE (39 GB against 24 GB at 800,000 people),
because the threads read a second copy of the packed genotypes. At every size step 2 of
saige_fast on SAIGE's own model gave SAIGE's result file byte for byte, with and without the
sparse matrix. Details:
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
  one, and the variance ratios with a sparse matrix (`--useSparseGRMforVarRatio`); not
  survival traits, those ratios together with a fit on the sparse matrix, the
  conjugate-gradient solver on a sparse matrix
  (`--usePCGwithSparseGRM`), the low-memory leave-one-chromosome-out, the sex-specific
  options. Of step 2 only the single-variant tests (on PLINK 1, PLINK 2, BGEN, VCF and SAV
  files, also with a sparse matrix and `--is_fastTest`) and the set tests of SAIGE-GENE+
  (BURDEN and SKAT-O), both with the Firth estimate of the effect (`--is_Firth_beta`), the
  single-variant tests and the set tests also conditioned on up to 25 markers (not on BGEN
  files, where SAIGE itself fails); not the LD matrices of SAIGE-GENE+,
  `--vcfFilters`, BCF files and VCF files that are not compressed with bgzip, a restart. What is not ported stops with a message.
* The other genotype formats are read as SAIGE 1.5.3 reads them, with its restrictions: BGEN
  of layout 2 with two alleles, diploid, unphased, 8 bits per probability; a `.pvar` that is
  not compressed; a VCF index named `<file>.csi`. Parts of the formats that no file of the
  answer key holds follow the code of SAIGE's readers and were not checked against a run of
  SAIGE: the fixed-width dosage modes, a separate `.pgi` index and the all-zero record type
  of PLINK 2; the sparse and PBWT-sorted vectors of SAV.
* A truncated VCF or SAV can give partial results with exit status 0. A VCF record with
  the wrong number of sample columns gives a diagnostic. Check the input and the last
  marker before using those results. When a run stops in the middle of a file, the result file
  holds the chunks of markers that were finished, as SAIGE's does. On some damaged BGEN
  files SAIGE itself crashes; saige_fast stops there with a message, and what the crash
  leaves is not reproduced.
* Steps 1 and 2 give SAIGE's result on one thread on a processor with AVX2 and without
  AVX-512, with the sample IDs ordered as R orders them in SAIGE's image; SAIGE itself gives
  slightly different numbers with several threads.
* Step 2 is not much cheaper than SAIGE's per CPU second for a large cohort.
* Input of the matrix and of step 1: a PLINK fileset in variant-major mode.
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
| What was ported | `extdata/createSparseGRM.R`, `createSparseGRM()` of `R/SAIGE_createSparseGRM.R`, and the functions it calls in `src/SAIGE_fitGLMM_fast.cpp` (the loading of the fileset, the two stages, the diagonal); `extdata/step1_fitNULLGLMM.R` with `fitNULLGLMM()` and the C++ behind it for the full relationship matrix; `extdata/step2_SPAtests.R` with `SPAGMMATtest()` and the C++ of the single-variant tests, the saddlepoint approximation and the exact test, and SAIGE's reading of PLINK 2, BGEN, VCF and SAV files; operation for operation ([THIRD_PARTY.md](THIRD_PARTY.md) lists the functions) |
| Other code followed | through [fast_core](https://github.com/fast-genetics/fast_core): OpenBLAS (BSD-3-Clause), SuperLU (BSD-3-Clause), Armadillo (Apache-2.0), R (GPL-2 or later), SuiteSparse CHOLMOD's writer (LGPL-2.1 or later), Boost.Math (BSL-1.0), data.table (MPL-2.0); for the genotype formats of step 2 the behaviour of pgenlib (plink-ng, LGPL-3.0 or later) and of savvy (MPL-2.0) as SAIGE uses them; the crates flate2 (MIT or Apache-2.0) and ruzstd (MIT) for decompression (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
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

> Association tests were performed with SAIGE ([Zhou et al., 2018](https://doi.org/10.1038/s41588-018-0184-y)) using saige_fast v0.11.1, a reimplementation of SAIGE 1.5.3 using the single-thread reference settings described in the validation report.

**Conditioned on markers (`--condition`), in the default mode:**

> Conditional association tests were performed with SAIGE ([Zhou et al., 2018](https://doi.org/10.1038/s41588-018-0184-y)) using saige_fast v0.11.1, a reimplementation of SAIGE 1.5.3 with a correction to the conditional saddlepoint approximation for markers whose marginal test used none.

**The set tests conditioned on markers, in the default mode:**

> Conditional gene-based tests were performed with SAIGE-GENE+ ([Zhou et al., 2022](https://doi.org/10.1038/s41588-022-01178-w)) using saige_fast v0.11.1, a reimplementation of SAIGE 1.5.3 with corrections to the conditional saddlepoint approximation, the weight of collapsed ultra-rare variants, the single-variant BURDEN effect and the conditional covariance matrix in binary SKAT-O tests.

**The sparse relationship matrix, with `--exact`:**

> The sparse genetic relationship matrix was computed as in SAIGE ([Zhou et al., 2020](https://doi.org/10.1038/s41588-020-0621-6)) using saige_fast v0.11.1, a reimplementation of `createSparseGRM` of SAIGE 1.5.1 that, run with `--exact` as here, reproduces its output exactly.

**The sparse relationship matrix, without `--exact` (the default mode):**

> The sparse genetic relationship matrix was computed as in SAIGE ([Zhou et al., 2020](https://doi.org/10.1038/s41588-020-0621-6)) using saige_fast v0.11.1, a reimplementation of `createSparseGRM` of SAIGE 1.5.1 that also compares the one pair of samples that SAIGE skips.
