# Notes on SAIGE's sparse relationship matrix

What `createSparseGRM.R` of SAIGE 1.5.1 computes, what its result rests on, and what was
found on the way. Everything here was checked by running SAIGE itself (the image of
`container/original/saige_original.def`); the source references are to
`src/SAIGE_fitGLMM_fast.cpp` and `R/SAIGE_createSparseGRM.R`.

## What is reported to SAIGE's maintainers

Checked on 14 December 2026, and again on 15 December 2026 when the reports were filed: the head of saigegit/SAIGE is `253d9b4` (11 December 2026), with
version 1.5.4 in its DESCRIPTION; the last tag is `v1.5.3`, the version pinned here for steps
1 and 2. Every line quoted below for an error marked `report` is unchanged on that head. The
issues and pull requests of the repository were read by title, and the candidates opened.

The rule is in the port-tool skill (`references/UPSTREAM_REPORT.md`): a wrong number or
selection without a stop or a warning, or a documented feature that cannot run at all, is
reported, unless it is fixed on the default branch or reported already. Reports are filed by
a maintainer of fast-genetics, all at the same time; a filed report changes its mark to
`reported: <link>`. The sections below carry the same marks.

Errors to report, most severe first, and what became of each:

| # | Error | Where it is written down | Mark |
|---|---|---|---|
| 1 | The conditional saddlepoint approximation reads values never set for the marker (`double q, qinv, m1, ...` at line 532 of `src/SAIGE_test.cpp`) | 14.2 | reported: saigegit/SAIGE#224 (15 December 2026) |
| 2 | The weight `w0` of the ultra-rare pseudo-marker in the conditioning of SKAT-O, never set with the weights of a group file (`src/Main.cpp`) | 14.3 | reported: saigegit/SAIGE#225 (15 December 2026) |
| 3 | `BETA_Burden_cond` of a quantitative SKAT-O test of one marker divided by `sum(diag(Phi))` of a number (`R/SAIGE_SPATest_Region_Func.R`, line 340) | 14.3 | reported: saigegit/SAIGE#226 (15 December 2026) |
| 4 | `--weights.beta` is not used for the SKAT-O statistic in R (`dbeta(MAFVec, 1, 25)`, `R/SAIGE_SPATest_Region.R`, lines 537 and 846) | 12 | reported: saigegit/SAIGE#227 (15 December 2026) |
| 5 | `SE` from the halved logarithm of an underflowed p-value with `--is_Firth_beta=TRUE` (`R::qnorm(pval/2, 0, 1, false, true)`, line 718 of `src/SAIGE_test.cpp`) | 13 | already reported by others: saigegit/SAIGE#202 and #212 |
| 6 | One pair of samples is never compared by `createSparseGRM` (`src/SAIGE_fitGLMM_fast.cpp`, line 1841) | 3.1 | reported: saigegit/SAIGE#228 (15 December 2026) |
| 7 | `--rangestoIncludeFile` alone on a PLINK 1 or PLINK 2 fileset leaves no markers | 9, 10.2 | reported as a comment on saigegit/SAIGE#207 (15 December 2026): the same block of `R/Geno.R` as the VCF error there, and the fix proposed there would leave PLINK as it is |
| 8 | The exact test counts with factorials in `int`, wrong from 13 carriers on (`fact()` in `src/ER_binary_func.cpp`, line 79; corrected in the default mode from 0.10.0) | 9 | already reported by others: saigegit/SAIGE#133 and #139 (users met it with the default settings on dosage data, where the carriers can exceed the allele count) |

Already reported by others, or fixed upstream:

| Error | Mark |
|---|---|
| With `--condition` the first marker of a PLINK 1 fileset gets another marker's genotypes (9, 14.1) | already reported by others: saigegit/SAIGE#210 |
| `p.value_c` of the conditional saddlepoint approximation is half the sum of the two tails (14.1) | already reported by others: saigegit/SAIGE#211 |
| `--condition` with a BGEN file stops (14.1) | already reported by others: saigegit/SAIGE#190 |
| `--rangestoIncludeFile` with a VCF or SAV file stops (10.3) | already reported by others: saigegit/SAIGE#207 |
| `--idstoIncludeFile` with a PLINK 2 fileset selects nothing (10.2) | already reported by others: saigegit/SAIGE#215 |
| A buffer read before it is written: values of the first samples changed between runs (3.3, 9) | fixed upstream in 1.5.3 (saigegit/SAIGE#208) |
| `--is_fastTest` switched off without a message (11) | fixed upstream in 1.5.4: it is switched on only when it can run, with a message |
| `Phi_cond = Phi - diag(VarMatAdjCond)` of the binary conditional SKAT-O test (14.3) | fixed upstream in 1.5.4 (pull request saigegit/SAIGE#219); corrected in the default mode here from 0.11.0 |

Not reported: `--nThreads` that does not hold the threads, and step 1 results that change with
the threads in the seventh digit (3.2, 9: time and last digits, no discrete result); a second
call of `createSparseGRM()` in one session that crashes R (3.4: a crash, nothing wrong is
returned); step 2 on several threads that once ended without a result file (9: seen once, its
cause not found, so there is no example to give); a marker that is not on an autosome making
the variance ratios skip the next one (9: the markers are a random draw, and another draw
gives no wrong ratio); the defaults that differ between the R functions and the scripts (9:
documented in each); what section 10 lists for the formats (warned, a stop, a label, or what a
file cut short no longer holds); the last bits that change with `--markers_per_chunk_in_groupTest`
and the text of a Cauchy row (12); the stops of the Firth fit (13).

## 1. The method, step by step

1. **The markers.** For every marker of the fileset: the count of the first allele, the
   frequency among the observed genotypes, the missing rate. Missing genotypes are filled
   with the genotype nearest to twice the frequency (0, 1 or 2), and the frequency is taken
   again with them. A marker passes when its minor allele frequency is at least
   `--minMAFforGRM` and its missing rate at most `--maxMissingRateforGRM`. All of this is
   `float` arithmetic (`Get_OneSNP_Geno_atBeginning`).
2. **The draw.** R keeps the passing markers whose frequency lies between the limit and one
   minus the limit, now compared in double, and draws `--numRandomMarkerforSparseKin` of them
   with `sample()` after `set.seed(1)`. With too few it stops.
3. **Stage 1, every pair.** Each sample is a vector of its standardised genotypes at the
   drawn markers, `(g - 2f) / sqrt(2f(1 - f))` in `float`. For every pair the dot product of
   the two vectors, divided by the number of drawn markers, is compared with the cut-off; a
   pair at or above it is a candidate (`findIndiceRelatedSample`). The dot product is
   `arma::dot`, which for more than 32 elements is the BLAS routine `sdot`: in SAIGE's image,
   OpenBLAS 0.3.30.
4. **Stage 2, the candidates.** For every candidate, the same product summed over all
   passing markers, one marker after the other, in `float`: SAIGE looks the product up in a
   table of nine numbers per marker (`setSparseKinLookUpArr`, `refineKin`). The sum divided
   by the number of passing markers is the value; candidates below the cut-off are dropped.
5. **The diagonal.** The same sum of each sample with itself (`Get_Diagof_StdGeno`), or 1
   with `--isDiagofKinSetAsOne=TRUE`.
6. **The file.** `Matrix::sparseMatrix(i, j, x, symmetric = TRUE)` and `Matrix::writeMM()`:
   CHOLMOD's writer, which writes each number with the fewest digits that read back.

The values are twice the kinship coefficient: 0.5 for parent and child and for full
siblings, 0.25 for the second degree, 0.125 for first cousins. The default cut-off of 0.125
therefore keeps the first two degrees, and of first cousins only the pairs that happen to
lie above their expectation (38 of 250 in a simulated cohort; `docs/BENCHMARKS.md`).

## 2. What the bytes of the file rest on

| What | Where it comes from | How it is reproduced |
|---|---|---|
| frequencies, filters, standardised values | SAIGE's own `float` arithmetic | the same operations in the same order (`src/geno.rs`) |
| which markers are drawn | R's Mersenne Twister, `set.seed(1)`, `sample()` | `fast_rlib` of fast_core |
| which pairs become candidates | `sdot` of OpenBLAS 0.3.30 with the kernel of the processor | `fast_openblas` of fast_core: the kernel for AVX2 and FMA, in its order |
| the values | a `float` product and a `float` sum per marker, in the order of the markers | the same (`src/refine.rs`) |
| the text of the numbers, the order of the lines, the header | CHOLMOD's `cholmod_write_sparse` | `fast_rstats::matrixmarket` of fast_core |

**The kernel of OpenBLAS.** `sdot` does not add the products from first to last. The kernel
for processors with AVX2 and FMA (OpenBLAS calls them Haswell and Zen) keeps four running
sums of eight lanes each, adds with fused multiply-adds, folds the 32 partial sums in a
fixed order, and adds the last elements (beyond a multiple of 32) in double. saige_fast
performs these operations in this order for every pair, so its candidates are SAIGE's on
such a processor. The kernels for other processors (without FMA; with AVX-512, where the
sums are sixteen lanes wide) round differently in the last bit. That can matter only for a
pair whose stage 1 value equals the cut-off to within that last bit, and only for whether it
is a candidate: the value in the file comes from stage 2, which does not use the BLAS. In
SAIGE's own runs on a processor with AVX-512 the files were the ones saige_fast writes (four
simulated cohorts of 2,000 to 100,000 people), and forcing other kernels
(`OPENBLAS_CORETYPE=Sandybridge`, `Nehalem`) on a set of 600 people changed nothing.

**Not a matter of the platform.** No function of a maths library is involved: every
operation is an addition, a multiplication, a division, a square root or a fused
multiply-add, all of which are exactly rounded everywhere. The plain path of saige_fast
(no vector instructions) gives the same bytes and is what other processors run.

## 3. Errors of SAIGE

### 3.1 One pair of samples is never compared (fixed in the default mode)

The loop over the pairs of stage 1 counts `k` from 0 to `N(N-1)/2 - 2`, one short of the
number of pairs, and maps `k` to a pair. The pair of the last `k` is never reached: for an
even number of samples the two in the middle of the sample file (samples `N/2` and
`N/2 + 1`), for an odd number samples `(N-1)/2` and `N`. If these two are relatives, they
are missing from the matrix, whatever their relationship. With two samples no pair is
compared at all.

Seen with SAIGE: with a cut-off that lets every pair through, the file of 8 samples has 35
entries where 36 are due, of 9 samples 44 of 45, of 101 samples 5,150 of 5,151, of 600
samples 180,299 of 180,300; and a sample duplicated into exactly these two places is not
reported as related to itself (the cases `n8_allpairs`, `n9_allpairs`, `n101_default` and
others of the key).

By default saige_fast compares the pair like every other and says so when it is kept
(`Note:` on standard error). `--exact` leaves it out. In 15 of the 62 cases of the key that
SAIGE completes the pair is related and the two modes differ by this one line; nothing else
differs between the modes.

In a cohort the chance that the one pair is a related one is small. But the pair is fixed by
the order of the sample file, so a cohort sorted by family can hit it.

**Upstream:** reported: saigegit/SAIGE#228 (15 December 2026). A related pair left out of the matrix without a word. The loop
is unchanged on the head of SAIGE (`totalCombination = Ntotal2*(Ntotal2-1)/2 - 1`).

### 3.2 `--nThreads` does not hold the number of threads

`createSparseGRM()` passes `nThreads` to `RcppParallel::setThreadOptions()` only when it is
above 1, and in the runs made here the number of threads followed the machine, not the
option: with `--nThreads=1` or `--nThreads=2` SAIGE used every processor the machine showed.
Only the environment holds it (`RCPP_PARALLEL_NUM_THREADS=1`).

The threads cost more than they bring, because stage 2 starts two parallel loops for every
marker (`parallelcalsparseGRM` and `parallelsumTwoVec` inside the loop over the markers of
`refineKin`): for 100,000 markers, 200,000 times all threads are woken for a few
microseconds of work. On SAIGE's bundled example (1,000 people, 10,000 markers) one thread
needs 7.9 s of wall time and 9 s of CPU time on the cloud machine of the benchmarks, the
default 34 s and 650 s. That machine runs its jobs in a sandbox that makes threads dear; on
an ordinary one (a GitHub runner with 4 virtual processors) it is 2.7 s against 4.8 s of
wall time and 2.7 s against 12 s of CPU time, and at 2,000 people and 100,000 markers 7.5 s
against 33 s of wall time (`docs/BENCHMARKS.md`).

Nothing to fix here: saige_fast uses the threads it is given, and its result does not depend
on them.

**Upstream:** not reported: time, not a result.

### 3.3 On some processors the file is not always the same

On processors without AVX-512 SAIGE wrote the same file every time (70 of 70 repeated runs,
and every other run made here). On processors with AVX-512 (an AMD Zen 4 and an Intel Xeon)
4 of 22 runs wrote a file that differs from SAIGE's other runs of the same data in one or
two numbers: always a value of one of the first four samples of the file (a diagonal, once
also a pair), by 3e-6 to 9e-5. The related pairs were the same. Three of the four runs had
16 threads, one had one thread. The cause was not established; the runs are listed in
section 4 of [VALIDATION.md](VALIDATION.md).

saige_fast writes the same file on every processor and with every number of threads: the
one SAIGE writes in its other runs.

**Upstream:** fixed upstream in 1.5.3 (the buffer of section 9, saigegit/SAIGE#208).

### 3.4 A second call in one R session crashes R

`SAIGE::createSparseGRM()` can be called once per R session. A second call, on the same or
on another fileset, ends in a segmentation fault in `Get_MultiMarkersBySample_StdGeno_Mat()`
("caught segfault, memory not mapped"); the genotypes and the list of drawn markers of the
first call are still in SAIGE's memory. `createSparseGRM_fast()` of `r/saige_fast.R` can be
called any number of times.

**Upstream:** not reported: a crash; nothing wrong is returned.

## 4. Oddities that are reproduced

* **Two tests of the frequency.** The filter of step 1 compares in `float`, the test before
  the draw in double. A marker whose minor allele frequency is exactly the limit (one copy
  among 50 people at a limit of 0.01) passes the first, because the `float` nearest to 0.01
  is its own limit, and fails the second, because that `float` is a little below the double
  0.01. Such a marker counts for the values and is never drawn. SAIGE's log prints the two
  counts one after the other with the same words (in its example: 9,650 and 9,588).
* **Missing genotypes are filled, not skipped,** with the genotype nearest to twice the
  frequency. A pair of samples that both miss many markers looks alike on them. GCTA skips
  them pair by pair instead; on 10,000 simulated people with 0.5% missing genotypes the two
  matrices differ by at most 0.009 off the diagonal.
* **The file of sample IDs is written first,** so it exists when the run stops for too few
  markers.
* **A matrix of ones** (`--isDiagofKinSetAsOne=TRUE` and no related pair) is written by
  CHOLMOD with the header `pattern` and no values; a matrix of whole numbers with `integer`.
* **The name of the file** holds the cut-off as R pastes it (`0.125`, `1e-05`) and the number
  of random markers.

## 5. What SAIGE's matrix is not

It is not adjusted for ancestry. Every marker is standardised by its frequency in the whole
sample, so two people of the same population share more than two people of different ones
and get a positive value. In the 1000 Genomes panel (26 populations) the matrix with the
default cut-off has 214,825 pairs, of which 1,206 are the parent and child pairs of the
sample table, where KING's robust estimator reports 1,336 pairs; within one continental
group (the 633 Europeans) the two agree (219 and 222 pairs). For a cohort of several
ancestries a "sparse" matrix of SAIGE is dense within each ancestry, which costs time in
every later step, and a matrix from KING's IBD segments or from FastSparseGRM is the better
input (`docs/BENCHMARKS.md`, "Other programs").

# Notes on SAIGE's steps 1 and 2 (SAIGE 1.5.3)

## 6. Step 1, the null model, step by step

`step1_fitNULLGLMM.R` with the full relationship matrix (its default), for a binary or a
quantitative trait.

1. **The table.** The phenotype table is read with data.table's `fread`, rows with a missing
   value in a column that is used are dropped, the samples are matched to the fileset and put
   in its order. A covariate named in `--qCovarColList` becomes a factor with one column per
   level but the first. For a binary trait covariates that separate the cases perfectly are
   dropped. The covariates are replaced by an orthonormal basis (QR, `--isCovariateTransform`),
   a logistic or linear model without the relationship matrix is fitted with `glm`, and by
   default (`--isCovariateOffset=TRUE`) its linear predictor enters the mixed model as a fixed
   offset, so that the mixed model estimates the intercept only.
2. **The genotypes.** Every marker is read into two bits per sample, missing genotypes filled
   with the most likely genotype. Markers with a minor allele frequency of at least
   `--minMAFforGRM` and a missing rate of at most `--maxMissingRateforGRM` form the
   relationship matrix; 1,000 markers drawn at random (R's generator, `set.seed(1)` in the
   script) are set aside for the variance ratios when their minor allele count is at least 20.
3. **The fit.** Penalised quasi-likelihood with the average-information algorithm: the
   coefficients given the variance components, then the variance components from the score
   and the average information. Every product with the inverse covariance matrix is a
   conjugate-gradient solve in single precision whose every step is a pass over all markers
   and samples (the matrix is never formed). The trace in the score is estimated with 30
   random vectors (`set.seed(200)`, more when their coefficient of variation is above
   `--traceCVcutoff`). This is where the time goes.
4. **Leaving one chromosome out.** For every chromosome 1 to 22 the coefficients are fitted
   again with the matrix of the other chromosomes, each starting from the fit before it.
5. **The variance ratios.** For 30 of the markers set aside, in a random order, the variance
   of the score with the relationship matrix is divided by the variance without it; their
   mean is the ratio step 2 multiplies its variances with (10 more markers while the
   coefficient of variation is above `--ratioCVcutoff`). A second ratio is written for the
   test without covariate adjustment (`null_noXadj`).
6. **The files.** `<prefix>.rda`, an R list with the fit, the fits without each chromosome and
   the matrices of the score test, and `<prefix>.varianceRatio.txt`.

## 7. Step 2, the single-variant tests, step by step

1. The model for the chromosome named by `--chrom` (with `--LOCO=TRUE`) and the variance
   ratios are read. The markers of the fileset are put in order of chromosome, position and
   marker ID.
2. For every marker: allele frequency and missing rate over the samples of the model, the
   filters, the flip to the minor allele, missing genotypes filled (`--impute_method`).
3. The score test: the genotypes of the carriers are adjusted for the covariates and the
   score and its variance computed from the carriers alone; the variance is multiplied by the
   variance ratio (by the ratio of the marker's count category when step 1 wrote several).
   The p-value is the upper tail of a chi-square with one degree of freedom.
4. Binary traits: when the statistic is more than `--SPAcutoff` standard deviations from zero
   the p-value comes from a saddlepoint approximation of the null distribution of the score
   (the non-carriers by their mean and variance when at least half of the samples are
   non-carriers), and for markers with a minor allele count of at most `--max_MAC_for_ER`
   from an exact test that enumerates which carriers are cases.
5. One line per marker that passes the filters.

## 8. What the bytes rest on

| Piece | In the original | Here |
|---|---|---|
| The table | data.table 1.18.6 `fread`, R's `merge` and `order` | `fast_base::fread`, `fast_rstats::text` |
| The order of sample IDs (it numbers the rows of the model) | R's `sort` in the session's locale: the root collation of ICU in the image (C.UTF-8) | the same order for printable ASCII; other IDs stop |
| `glm`, `lm`, `qr`, `solve`, `%*%` | R 4.5.2 over OpenBLAS 0.3.34 | `fast_r_openblas` |
| Vectors and small matrices of the C++ code | Armadillo 15.6 over OpenBLAS (`sdot`, `sgemv`, `dgemv`, small inverses) | `src/step1/arma.rs`, `src/step2/num.rs`, `fast_openblas` |
| The pass over the markers | one dot product and one update per marker, in `float` | the same sums in the same order, read from the packed genotypes |
| With a sparse matrix: the solve | Sigma = tau1 K + diag(tau0 / W) built in double and solved by `arma::spsolve`, that is SuperLU 7.0.1's `dgssv` (column order by COLAMD, partial pivoting), factorised anew for every solve; K b by Armadillo's sparse product | `fast_superlu`, `src/step1/sparse_grm.rs` |
| Random draws | R's generator with the seeds above | `fast_rlib::rng` |
| The model file | `save()` | `fast_rstats::serialize`; the stream inside the compressed file is R's, byte for byte |
| `exp`, `log`, `pow` | glibc | `fast_libm` |
| Normal and chi-square tails, `lchoose` | R's `pnorm`, `qnorm`, `pchisq`; Boost 1.90 for the chi-square tail and the normal quantile of the exact test | `fast_rlib`; Boost's two functions are computed to 28 digits and rounded |
| Numbers in the result file | C++ streams (six significant digits), `%.6E` for p-values | the same formatting |

Two points on what "the same" means:

* **The model file** is compared by the stream inside the compressed file. R stores in it,
  beside the numbers, whether it had already turned the row names into text at the moment of
  saving. That depends on which options were used; saige_fast writes what R wrote in each of
  the 36 option sets that were run, so the stream is the same bytes there, and in any case R
  loads an object that is `identical()`.
* **The result file of step 2** holds numbers with six or seven significant digits. Boost
  computes the chi-square tail in the processor's extended precision, whose last bits are not
  specified across processors; saige_fast computes the value itself to 28 digits and rounds.
  The two can only differ when the exact value sits within about 1e-16 of the boundary
  between two printed numbers. No such case occurred in the 690,000 tests that were compared.

## 9. What was found in SAIGE on the way

Each is marked in "What is reported to SAIGE's maintainers" at the top of this page; they are
written down so that users know.

* **The results of step 1 depend on the number of threads.** With several threads SAIGE adds
  the markers' contributions per thread and then the partial sums, so the sums round
  differently: the variance components and everything after them change from about the
  seventh digit. `--nThreads=1` does not hold SAIGE to one thread either (the environment
  variable `RCPP_PARALLEL_NUM_THREADS=1` does). saige_fast gives the result of one thread
  with any number of threads.
* **The few samples whose genotypes varied between runs** on processors with AVX-512 in
  SAIGE 1.5.1 (section 3.3) came from a buffer that step 1 read before writing it. 1.5.3
  initialises it; this is why 1.5.3 is the pinned version for steps 1 and 2.
* **The numbering of the rows in the model file follows the locale of the R session**, because
  R sorts the sample IDs with the session's collation. The numbers are labels only; no result
  depends on them.
* **Step 2 with `--nThreads` above 1** ended without a result file and without an error in our
  run on 50,000 samples. All comparisons use one thread.
* **`--rangestoIncludeFile` alone with a PLINK fileset** leaves no markers and stops
  with "No markers on chrom ... are found". On PLINK 1 with both inclusion files,
  SAIGE selects the markers in `--idstoIncludeFile` and ignores the ranges. See
  section 10 for other formats.
* **A marker that is not on an autosome among those drawn for the variance ratios** makes the
  loop skip the marker after it as well. Reproduced.
* **The marker stored first in the fileset** is read from wherever the file happens to stand
  when it is not the first marker to be tested (the code seeks only to markers after the
  first). With markers in the order of the file, the usual case, nothing goes wrong;
  saige_fast follows the file position as SAIGE does and stops where SAIGE would read past
  the file. With `--condition` it does go wrong, in every run where the first marker is
  tested: section 14.1.
* **The exact test counts its configurations with factorials in `int`, which overflow from
  13 carriers on (corrected in the default mode).** For a binary trait, a marker whose minor
  allele count is at most `--max_MAC_for_ER` (4) and whose statistic is above `--SPAcutoff`
  gets SAIGE's exact test (`SKATExactBin_Work`), which goes through the 2^k ways the k
  carriers can be cases or controls. It counts them by number of cases, C(k, i), as
  `fact(k) / (fact(i) * fact(k - i))` with `int fact(int n)` (`src/ER_binary_func.cpp`,
  lines 79 to 91). 13! does not fit in an `int`: from 13 carriers on the counts are wrong, the
  arrays are made with the wrong sizes, and SAIGE stops with an error such as
  `vector::_M_range_check: __n (which is 2538) >= this->size() (which is 2538)` or crashes.
  It writes the chunks of markers it finished, and no line of the chunk with the marker.

  With hard calls the carriers are at most the allele count, so the default stays far below.
  With dosages they are not: a dosage of at most `--dosage_zerod_cutoff` (0.2) is set to 0
  only where the allele count is at most `--dosage_zerod_MAC_cutoff` (10), and the allele
  count is taken before that, so an allele count of 4 can be shared by up to 19 carriers
  with dosages just above 0.2. That is how users met it at the default settings
  (saigegit/SAIGE#133 and #139, with this message). On a VCF of dosages made from SAIGE's own
  example samples SAIGE 1.5.3 and the head (1.5.4) stop the same way.

  The default mode counts C(k, i) exactly and goes through the 2^k configurations up to 20
  carriers; above 20 SAIGE replaces the enumeration by random resampling (it does from
  2,000,000 configurations on, that is from 21 carriers), which is not ported, so
  `--max_MAC_for_ER` above 20 is refused in both modes. Each such test is named by a line
  `Note: marker <id>: the exact test of <k> carriers ...` on standard error (also a
  conditioning marker, a pseudo-marker of ultra-rare markers or a BURDEN test of the set
  tests), with a count at the end. Every value is the one SAIGE 1.5.3 gives with only the
  count corrected (`validation/step2/saige_er_count.diff`, which computes C(n, r) in
  double and compares the total in `long long`): on the bundled cases
  (`validation/step2/cases_small_er.txt`: a VCF of dosages with 4, 12, 13, 16 and 19
  carriers, and the PLINK fileset with `--max_MAC_for_ER=20`) the files are those bytes, on
  1 and 3 threads and on the plain path. On SAIGE's example data (5,858 markers of the large
  fileset with `--max_MAC_for_ER=20`, 7 tests of 13 to 20 carriers; a dosage VCF made from
  its samples; the set tests with and without `--condition`, whose `.singleAssoc.txt` were
  compared) every result file is that of the patched SAIGE. `--exact` stops at the first such
  marker with SAIGE 1.5.3's files: the chunks it finished, and its index file.

  How often: at the default settings only with dosages, for markers whose allele count of at
  most 4 is spread over more than 12 people with dosages above 0.2. It was not counted on a
  public imputed panel.
* **The defaults of the R functions differ from those of the scripts** (`isCovariateOffset`
  is FALSE in `fitNULLGLMM()` and TRUE in `step1_fitNULLGLMM.R`; the count categories of the
  variance ratios start at 10 in step 1 and at 10.5 in `SPAGMMATtest()`). The commands follow
  the scripts and the R functions of `r/saige_fast.R` follow SAIGE's R functions.

## 10. Step 2 on the other genotype formats: what SAIGE does, and is copied

SAIGE 1.5.3 reads BGEN files with a parser of its own (`src/BGEN.cpp`, the markers found
through the index of bgenix), PLINK 2 filesets through pgenlib (`src/PGEN.cpp`), and VCF and
SAV files through savvy 2.2.0 (`src/VCF.cpp`). saige_fast has a reader of its own for each
(`src/step2/`), written so that the result file is SAIGE's; the tests behind the reader are
those of section 7. What follows is the behaviour a user may not expect. It is reproduced,
and the answer key of VALIDATION.md, section 7, holds it to runs of SAIGE wherever a file of
the key reaches it. What of it is an error is marked in "What is reported to SAIGE's
maintainers" at the top of this page.

### 10.1 BGEN (`--bgenFile`, `--bgenFileIndex`, `--sampleFile`)

* **What is read:** layout 2, blocks compressed with zlib or zstd, two alleles, every sample
  diploid and unphased, 8 bits per probability. Anything else stops.
* **The allele order.** The usual files, with the reference allele first, need
  `--AlleleOrder=ref-first`; the default of the script is `alt-first`.
* **The order of the markers is the order of the index.** The table `Variant` that bgenix
  writes is `WITHOUT ROWID`, so a query without `ORDER BY` returns its rows by the primary
  key: the chromosome as text, then the position, then the rest of the key. That is the
  order of the result file. saige_fast reads the index file itself in that order, and stops
  when the table is not the one bgenix makes.
* **Two queries that differ.** SAIGE counts the markers with one query and reads the chunks
  with another, and the two are not restricted to `--chrom` under the same conditions. Both
  are reproduced.
* **Of a `--rangestoIncludeFile` only the first line is used.**
* **`--markers_per_chunk` below 1000 stops.**
* **A file without sample identifiers needs `--sampleFile`.** Without it SAIGE stops with an
  error of R (`argument "filetype" is missing, with no default`); saige_fast stops there too
  and says what is missing.
* **`--dosage_zerod_cutoff` and `--dosage_zerod_MAC_cutoff`** are honoured.
* **On some BGEN files SAIGE does not stop but crashes.** In the held-out review
  (VALIDATION.md, section 7) SAIGE 1.5.3 ended with a segmentation fault (status 139) and an
  empty result file on a BGEN file that was cut short, on one with a variant of more than
  two alleles among its first markers, and on a file of layout 1 given with a sample file;
  with a variant of more than two alleles further into the file it aborted (status 134)
  after 968 results and a line that was cut. A crash is not reproduced: saige_fast stops on
  these files with a message and a non-zero exit status, and its result file (the header,
  the chunks that were finished, or no file) is not what the crash leaves.

### 10.2 PLINK 2 (`--pgenPrefix`)

* **`--AlleleOrder=ref-first` is needed.** The default of the script, `alt-first`, is an
  error for this format.
* **The variant file must be there uncompressed.** A `.pvar.zst` is not found.
* **The first column of the `.psam` is the sample ID, whatever it is.** With a family column
  first the run stops with "At least one subject requested is not in pvar file".
* **The order of the markers.** The table of markers is keyed by `CHROM:POS:REF:ALT` and
  ordered by chromosome and position, ties by the alleles, so a file that is not sorted is
  tested in order of position. The ID that is printed is the file's own.
* **The alleles are not put in upper case** (SAIGE's `to_upper` takes its argument by value,
  so the call changes nothing).
* **Every variant has two alleles for SAIGE.** On a file with variants of several alleles and
  without phase or dosages it reads the main track, that is the copies of any alternative
  allele, and prints `Allele2` as `C,T`. Several alleles together with phase or dosages
  anywhere in the file are refused when the file is opened ("Multiallelic variants and
  phase/dosage info simultaneously present; not supported by SAIGE"). A genotype file whose
  header counts the alleles of every variant always stops SAIGE ("Loaded allele_idx_offsets
  do not match values in .pgen file."); PLINK 2 does not write such a header.
* **`--idstoIncludeFile` and `--rangestoIncludeFile` select nothing** for this format: SAIGE
  stops, and the result file holds the header only.
* **pgenlib keeps the genotypes of one earlier variant** for the records that are stored as
  differences to it. This cache of one variant is reproduced, so that a file read out of its
  own order gives what SAIGE gives.
* **Not reached by any case** (PLINK 2 does not write them; they follow pgenlib's code): the
  fixed-width dosage modes, a separate `.pgi` index, the all-zero record type.

### 10.3 VCF and SAV (`--vcfFile` or `--savFile`, with the index and `--vcfField`)

* **`--chrom` is required** for the single-variant tests on a VCF file.
* **The index must be exactly `<file>.csi`** (`<file>.s1r` for SAV); a `.tbi` index stops.
* **The name of the contig must be the file's.** It is looked up among the names in the CSI
  index and, failing that, among the `##contig` lines of the header. With `--chrom=1` on a
  file that says `chr1` no markers are left, and the run stops.
* **A `--vcfField` that the file does not hold.** If the file has `HDS`, that field is used
  instead, without a message. If it has not, SAIGE prints an error and carries on with
  dosages of zero for everyone: exit status 0 and a result file with the header only.
* **The dosage of a sample** is the sum, in `float`, of its values that are not zero; one
  missing value makes the sample missing.
* **`--rangestoIncludeFile` always fails** for these files, in R (`object 'markerInfo' not
  found`), before the result file exists.
* **`--idstoIncludeFile`** is matched against `CHROM:POS:REF:ALT` built from the record, not
  against the ID column, and the list must be in order of position.
* **A record with several alternative alleles** gives a warning only; the first alternative
  allele is used.
* **A record savvy cannot parse ends the stream:** the markers end there.
* **A file that was cut short can give a successful exit.** savvy reads files as streams (zlib and
  zstd through shrinkwrap), so SAIGE tests every record that lies whole before the cut,
  also those in the last, incomplete BGZF block of a VCF and in the complete blocks of the
  last, incomplete zstd frame of a SAV file, and ends with exit status 0. The record that
  is cut ends the stream like a record that cannot be parsed. With a VCF sample-count
  mismatch, SAIGE also prints an error giving the chromosome and position. From
  0.11.1 the program reports that error and the R wrapper forwards it as a warning.
* **A VCF record without an alternative allele (ALT `.`)** is tested like any other. SAIGE
  takes the first element of savvy's then empty list of alleles; what it finds there is the
  string the column was read into, `.`, which is `Allele2` of the result. (That holds as
  long as the first alternative allele of the record before has at most 15 characters;
  after a longer one SAIGE reads memory that was given back, and saige_fast stops with a
  message.)
* **SAV** files of format versions 1 and 2 are both read.
* **Refused here with a message of saige_fast's own:** BCF files, VCF files that are not
  compressed with bgzip.
* **Not reached by any case of the key** (read from the code only): a `.tbi` index, the
  sparse and PBWT-sorted vectors of SAV. Phased `GT` and haploid calls are reached by the
  held-out set (VALIDATION.md, section 7) and give SAIGE's file.

### 10.4 The threads

The result does not depend on the threads, but what they can do depends on the format.
BGEN: the worker threads decompress and decode the markers. PLINK 2: a record can refer to an earlier one, and pgenlib keeps the genotypes of one such variant, so one thread reads the records in order and follows which variant pgenlib would hold; the workers decode the records, and a variant that others refer to is decoded once, by the worker that needs it first.
VCF: one thread cuts the file into records, in order, because a record savvy cannot parse
ends the stream; the columns of the samples are parsed in the workers, and the BGZF blocks
are inflated ahead in parallel. SAV: the zstd frames are decoded in order, and the vectors
of a record are expanded in the workers. A batch of VCF or SAV records holds at most 256 MB.

### 10.5 The option ranges, and how the result file is written

* **SAIGE checks the ranges of its numeric options before it reads anything**
  (`checkArgsListNumeric`): `max_missing` 0 to 1, `min_MAC` at least 0.5, `min_MAF` 0 to
  0.5, `min_Info` 0 to 1, `SPAcutoff` at least 0.5, `dosage_zerod_cutoff` 0 to 0.5,
  `dosage_zerod_MAC_cutoff` from `dosage_zerod_cutoff` to 100, `max_MAC_use_ER` at least 0.
  So `--minMAC=0` stops. saige_fast makes the same checks, for every genotype format, a
  PLINK 1 fileset included.
* **SAIGE writes the result file a chunk of markers at a time** (`--markers_per_chunk`).
  When a run stops at a marker, its file holds the chunks that were finished, and the header
  only when the marker is in the first chunk. For BGEN, PLINK 2, VCF and SAV files
  saige_fast writes per chunk too, so a run that stops leaves the file SAIGE leaves when
  SAIGE stops in order; where SAIGE crashes (10.1), what it leaves is not reproduced. Up to
  0.6.1 saige_fast wrote the lines of a PLINK 1 fileset as the markers were tested; since
  0.7.0 (where the Firth fit can stop a run, section 13) it writes them per chunk as well.
* **After each chunk SAIGE writes a line to `<output>.index`** (`writeOutputFileIndex`, for
  the restart of `--is_overwrite_output=FALSE`): before the first chunk the head of three
  lines (`This is the output index file for SAIGE package ...`, `This is a Marker level
  analysis.`, `nEachChunk = <n>`), then `Have completed the analysis of chunk <i>` for every
  chunk, and after the last `Have completed the analyses of all chunks.`. The chunks are
  those of `splitMarker` for PLINK 1 and PLINK 2 (per chromosome, in the order of first
  appearance), of the queries with `LIMIT` and `OFFSET` for BGEN (`ceiling(count /
  markers_per_chunk)` chunks, some of them empty when the count and the rows of the queries
  differ; with a single chunk SAIGE sets `nMarkersEachChunk` to the count, which is then
  the `<n>` of the head), and of `--markers_per_chunk` records for VCF and SAV, the last one
  where `check_Vcf_end()` is true (no extra empty chunk when the number of records is a
  multiple). A chunk in which the run stops gets no line; a stop before the first chunk
  leaves no index file, and an index file that is there from an earlier run stays as it
  was. saige_fast writes the file the same way; up to 0.6.1 it wrote it for the set tests
  only. `--markers_per_chunk` is numeric in SAIGE: a value that is not a whole number gives
  chunks that leave markers out, and saige_fast refuses it.

## 11. Step 2 with a sparse relationship matrix and the fast test: what SAIGE does, and is copied

* **The covariance matrix is built in R** (`setSparseSigma_new()`) before the variance
  ratios are read: the matrix file is cut to the samples of the model, in the order of the
  model, entries below `--relatednessCutoff` (0 in step 2) are removed, the rest is
  multiplied by the second variance component, and the diagonal gets `1 / W` (binary) or
  the first variance component (quantitative). The diagonal entries and the weights are
  paired by place, not by sample: when a diagonal entry is missing or removed by the
  cut-off, the samples after it get the weights of others. The number of IDs is not
  compared with the size of the matrix. All of this is reproduced.
* **The solve of every marker** is conjugate gradients with the diagonal as preconditioner,
  stopped when the squared norm of the residual is at most 0.02, a number that is not
  relative to anything, or after 100 steps. The p-value therefore rests on a solve of that
  accuracy.
* **With the matrix the saddlepoint approximation is always the full one**, and
  `--is_noadjCov` is not used by the test with the matrix.
* **Which variance ratios are needed.** The rows `sparse` are written by step 1 with
  `--useSparseGRMforVarRatio=TRUE` only. A model fitted with `--useSparseGRMtoFitNULL=TRUE`
  has the rows `null` and `null_noXadj`: step 2 with the matrix and that file stops
  ("the variance ratio for sparse GRM was not estimatedin Step 1"). Without a variance
  ratio file the ratio is 1 with the matrix. A model fitted with the sparse matrix and
  `--skipVarianceRatioEstimation=TRUE` carries a correction of the variance for the
  covariates (`Sigma_iXXSigma_iX`), which is then subtracted.
* **A variance ratio file of one column stops SAIGE 1.5.3**, with or without the matrix
  (`object 'ratioVec_null_noXadj' not found`). saige_fast stops as well, with exit status 1.
  This is a change to released behaviour: up to 0.4.0 saige_fast read such a file when no
  matrix was given, and gave results where SAIGE gives none.
* **`--is_fastTest`** tests every marker without the matrix first and, when the p-value is
  below the cut-off, again with the covariates and, unless the minor allele count is above
  the last value of `--cateVarRatioMinMACVecExclude`, with the matrix. It is switched off
  without a word of error when there is no variance ratio file, when the cut-off is 0, and
  when there is neither a matrix nor `--is_noadjCov=TRUE`; so it also works without a
  matrix when `--is_noadjCov=TRUE`. Markers that go to the exact test are not tested again.
  The p-value compared with the cut-off is the printed text read back; a text that
  `std::stod` cannot hold counts as 0.
* **`--pval_cutoff_for_fastTest` is an argument of `SPAGMMATtest()` that
  `step2_SPAtests.R` does not hand on:** with the script the cut-off is always 0.05.
  saige_fast takes it as an option; the key for it was made with a copy of the script that
  has the option added (`validation/step2/run_cases.sh`).
* **None of the step 2 commands with `--sparseGRMFile` in SAIGE's `cmd.sh` is without
  `--groupFile`:** the cases marked "cmd" in `validation/step2/cases_sparse.txt` are those
  commands without the options of the set tests.
* **The rows `sparse` of step 1** (`--useSparseGRMforVarRatio=TRUE`): the model is fitted
  with the full matrix, and for every marker of the variance ratios the variance with the
  sparse covariance matrix comes from R's `solve(sparseSigma, g, sparse = TRUE)`, a sparse
  Cholesky factorisation of the Matrix package (CHOLMOD), reproduced through fast_core's
  `fast_cholmod`. The matrix of this solve is the file as it is: `--relatednessCutoff` is
  applied to another copy that the variance ratios do not use. Only the samples of the
  sparse matrix are analysed. The model file is the one of a run without the option. Where
  R would leave the Cholesky factorisation for another route (a pivot that is exactly zero,
  an ordering by METIS), saige_fast stops with a message.
* **Damaged files of the sparse matrix are read as R reads them** (`src/rsparse.rs`, with
  fast_core's readers, each held against R in SAIGE's image by its own key), in both steps (the cases: `validation/step1/cases_small_odd.txt` and the `sp_` cases of
  `validation/step2/cases_small_sparse.txt` with the damaged files of
  `validation/step2/make_sparse_inputs.sh`):
  * `Matrix::readMM()` reads the entries with `scan()`, number after number across lines,
    as many as the header counts and the rest of the line of the last of them (`scan()`
    looks at its limit only where a line ends); entries on later lines are ignored. A file that ends early gives the
    entries read, with a warning. An entry cut after its column gets the value NA: in step 2
    every variance with the matrix is then NaN (BETA, SE and var print as `nan` or `-nan`,
    the p-value as 1); in step 1 the ratio `sparse` is `NA`, and a fit on the matrix stops
    (`spsolve(): solution not found`), as it does when entries of the diagonal are missing.
    An entry cut before its column stops (`readMM(): column indices 'j' are not in
    1:ncol`).
  * `data.table::fread()` of the sample IDs skips blank lines before the first ID only: a
    blank line further down is an ID of its own, and the IDs after it move down by one. In
    step 2 the last ID then points past the matrix (`subscript out of bounds`, no result
    file); a blank line at the end is harmless there. Step 1 stops on either (`number of
    samples in the sparse GRM is not the same to the number of sample IDs`).
  * An ID that is there twice gives its sample two rows of the matrix in `merge()`, in the
    order R's Shell sort of the matches leaves them (`isort_with_index()`, not stable). In
    step 2, when another ID of the model is missing for it, the matrix keeps its size and its
    rows are paired with the samples by place: the run ends normally, with other numbers.
    Otherwise the matrix has more rows than the model has samples, and SAIGE stops at the
    first solve (step 2: after the header, `element-wise multiplication: incompatible matrix
    dimensions`; step 1: `Mat::operator(): index out of bounds` in a fit on the matrix, or
    `dims [product n] do not match the length of object` in the variance ratios, where step
    1 leaves the sample of the missing ID out first).
  * The readers are fast_core's (0.18.0): `fast_cholmod::matrix176::read_mm_scan` (`readMM`
    with R's warnings and stops, numbers as `scan()` reads them: `NA`, `NaN`, `Inf`),
    `fast_base::fread::one_character_column` (data.table 1.18.6.1: spaces around an ID are
    dropped, line ends of `\n`, `\r\n`, `\n\r` and `\r` alone as fread tells them apart, and
    fread's stops, which saige_fast prints as its error with exit status 1) and
    `fast_rstats::text::merge_rows_with_repeats`. Up to 0.4.0 saige_fast read the IDs line
    by line and the numbers with a correctly rounded parse; on every file of the validation
    the two give the same.
  * Refused with a message, as not ported: a file of IDs that fread could read as several
    columns or with quotes (a comma, `|`, `;`, a tab, a quote or a space within an ID), with
    control characters or with a carriage return within a line; a matrix file with
    hexadecimal numbers, quotes in its header or control characters. Such files were read
    line by line up to 0.4.0, where fread may give other IDs or columns.
  * An entry of the matrix file that is there more than once is added up, in the order of
    the file, when R first converts the triplets to columns (Matrix's `tsort`): in step 1 in
    `drop0()`, before the cut-off, in step 2 in the subset to the samples of the model, also
    before the cut-off, and in the variance ratios with the sparse matrix in the Cholesky
    factorisation. The same is done here (`fast_cholmod::matrix176::tsort`). A sum of 0 is
    removed by `drop0()` in step 1 and stays an entry in step 2 (only values below the cut-off
    go there). Up to 0.4.0 the fit with the sparse matrix kept the parts as entries of their
    own (another model, without a message), and the development versions of step 2 refused
    such a file.
  * When no ID of the matrix is among the samples of the model, step 1 stops as SAIGE does,
    in `lm.fit()` (`0 (non-NA) cases`), after creating its two files; up to 0.4.0 saige_fast
    crashed there (exit status 101). Step 2 stops with SAIGE's message (`<n> samples were
    not found in the sparse GRM`).
* **Step 1 creates its two files before its checks:** `fitNULLGLMM()` empties
  `<prefix>.rda` (also one that is there) and creates `<prefix>.varianceRatio.txt` when none
  is there, before it checks the files of the sparse matrix, the phenotype file, the
  covariates and everything after. A stop from there on leaves the two files empty; a stop in
  the variance ratios leaves the model written and the ratio file empty (or as it was). Up to
  0.4.0 saige_fast left no file behind on such a stop and kept a model file that was there;
  it now leaves what SAIGE leaves.

## 12. Step 2, the set tests of SAIGE-GENE+: what SAIGE does, and is copied

`SAIGE.Region()` (R) reads the group file `--groups_per_chunk` regions at a time. For every
region `mainRegionInCPP()` (C++) reads its markers from the genotype file, tests each one
(the rows of `.singleAssoc.txt`), collapses the markers with a MAC at most
`--MACCutoff_to_CollapseUltraRare` into one pseudo-marker per annotation and frequency
cut-off (per person the largest genotype; with weights in the group file the largest
weighted genotype), and sums the weighted genotypes of each cell (`genoSumMat`). BURDEN
(`--r.corr=1`) is tested in C++ on those sums, with a Cauchy row (`CCT_cpp()`); SKAT-O
(`--r.corr=0`) in R, with the covariance `P1 * P2` of the markers, `SKAT`'s
`Met_SKAT_Get_Pvalue()` and, with more than one annotation or cut-off, a Cauchy row
(`CCT()` of R). All of it is reproduced in SAIGE's order; what the bytes rest on, and what
was found on the way:

* **The beta weights are `boost::math::pdf(beta_distribution<>(a, b), MAF)` in C++,
  computed in `long double`** (Boost promotes `double` to it). The headers used are those
  of the R package BH (Boost 1.90); the formulas of `ibeta_power_terms()` changed between
  Boost 1.85 and 1.90, and only 1.90's give SAIGE's sums. Boost's `log1p`, `expm1`, `exp`,
  `log` and `pow` for `long double` call glibc's `log1pl`, `expm1l`, `expl`, `logl` and
  `powl`, which rest on the x87 instructions `fyl2x`, `fyl2xp1` and `f2xm1`. These are not
  correctly rounded and are documented to differ between processors, so SAIGE's weights,
  in their last bit, can depend on the processor. saige_fast reproduces the glibc routines
  step by step (fast_core's `fast_libm::v231::x87`) and, on x86-64, runs the three
  instructions on the processor's own x87 unit (`fast_boost::v190::native::BetaDistribution`,
  fast_core 0.20.0; fast-genetics/skills#86, option B, 2026-12-12), so its weights are the
  ones SAIGE computes on the same machine, every bit. Without x87 instructions (other
  targets) the module computes them correctly rounded. How often the two differ: against
  SAIGE's image on AMD processors (families 23 and 25, which gave the same bytes) and an
  Intel one (family 6, model 85, the same densities), of fast_core's key of 6,046 densities
  (counts of up to 60 in samples of 240 to 100,000 people on twelve pairs of shapes, the
  default 1 and 25 among them, and random shapes and frequencies) all but two are the same
  when the instructions are correctly rounded; the native module gives every one on each of
  those processors. The functions themselves differ more often in the last bit of the
  64-bit result (about 2 to 3% of the arguments of `logl` and `log1pl` on AMD, about 10% on
  that Intel processor), almost never after rounding to `double`. Where a weight differs, so
  do the last digits of a set test: the weight enters the sums of the genotypes
  (`genoSumMat`), and for a binary trait through them SKAT-O's adjustment of the covariance
  (the burden p-value, its ratio `r`). Found with correctly rounded instructions (0.5.0's
  set-test branch): one weight of 5,140 in the simulated rare-variant cohort of 400,000
  people (frequency 0.00187875, shapes 1 and 25: the processor's `fyl2xp1` gives the
  neighbour of the correctly rounded value), which changed 44 values of binary SKAT-O at
  400,000 and 800,000 people; and, on the bundled fileset, the case `gs_b_beta_x87`
  (`--weights.beta=3,16`, frequency 15/480), in `cargo test`. With the processor's
  instructions both give SAIGE's bytes, and on x86-64 the test compares every byte. The
  five values of `gs_b_beta_x87` that differ on other targets are listed with both texts in
  `validation/step2/known_differences_small_sets.tsv`, which the test reads only there; the
  list of the cohort runs is gone, as those runs are made on x86-64 only. SAIGE gave the
  same bytes on an AMD and on an Intel processor (family 6, model 143) for the bundled case,
  and on Intel for one of the cohort runs. A processor whose instructions round otherwise
  at one of these arguments would give other last digits, in SAIGE as in saige_fast.
* **`--weights.beta` is used in C++ only.** In R the SKAT-O weights of a group file without
  weights are `dbeta(MAF, 1, 25)` whatever `--weights.beta` says, so with other shapes the
  sums (C++) and the SKAT-O statistic (R) are weighted differently.
* **The covariance of the markers depends on `--markers_per_chunk_in_groupTest`.** With all
  markers of a region in one chunk it is `P1 * P2` at once; with more chunks the blocks on
  and below the diagonal are computed one at a time and the blocks above the diagonal are
  the transposes of those below. The two give different last bits, and so SAIGE's own
  p-values change with this option (case `sk_b_mchunk20`). The chunks are kept.
* **The pseudo-marker's column of the sums is adjusted for the covariates
  (`g - XXVX_inv (XV g)`) for SKAT-O only**; for BURDEN it is not.
  With the intercept alone (a model without covariates) `XV` is one row, and Armadillo
  computes `XV g` as BLAS's `dgemv` of `g` transposed, which sums in another order than `XV`
  times `g`; the last bit differs in many cells (case `gs_b_nocov`; found by the held-out
  review of the Firth estimates, fixed in 0.6.1).
* **A Cauchy row turns the columns into text.** R binds the rows of a chunk of regions
  into one data frame; when one of them has the Cauchy row (`NA` in numeric columns as
  text), all columns of the chunk are character, and `fwrite()` prints the numbers with
  15 significant digits (`as.character()`), not with its own 17. Chunks without such a row
  are printed by `fwrite()` itself. Both are reproduced, chunk by chunk.
* **VCF and SAV:** a region none of whose markers is in the file is left out with a
  warning, without a row; a region of one marker is queried with a second, made-up marker
  (`CHR:POS+2:N:N`) beside it.
* **Files left behind:** for SKAT-O SAIGE saves `P1` and `P2` of every chunk of markers to
  `<output>_P1Mat_Chunk_<k>.bin` and `_P2Mat_Chunk_<k>.bin`, and removes them only when a
  region needed more than one chunk; with `--is_fastTest` it writes
  `<output>.singleAssoc.txt_temp`. These hold no results and are not written by saige_fast
  (`run_cases.sh` lists them per case in `<name>.leftover`).
* **Refused:** survival traits; step 3 (the LD matrices) is not ported. Conditioning
  (`--condition`) is section 14.3. The Firth estimate (section 13) is made for the
  single-variant rows and the BURDEN tests as SAIGE makes it.

## 13. Step 2 with the Firth estimate (`--is_Firth_beta=TRUE`): what SAIGE does, and is copied

For a binary trait SAIGE can replace `BETA` (and `SE`) of a marker by an approximate Firth
estimate: a logistic regression of the trait on an intercept and the marker's genotypes
adjusted for the covariates, with Firth's penalty, and the offset of the null model. The
p-value, `Tstat`, `var`, `p.value.NA` and `Is.SPA` stay those of the score test. Where it is
made, and how (`SAIGEClass::getMarkerPval` and `fast_logistf_fit_simple`, SAIGE_test.cpp;
`ReadModel`, readInGLMM.R), all reproduced:

* **Which markers.** Every marker that `getMarkerPval` tests: the single-variant tests (on
  both passes of `--is_fastTest`), the rows of `.singleAssoc.txt` and the BURDEN tests of the
  set tests. A marker of the exact test of the rarest variants gets the estimate when the
  exact p-value is at most `--pCutoffforFirth` (default 0.01); any other binary marker when
  its p-value is: the saddlepoint p-value where the approximation converged, else that of
  the normal approximation. A quantitative trait ignores the option.
* **The quantile behind `SE`.** `SE = |BETA| / |q|`, where `q` is the normal quantile of half
  the p-value, so `SE` keeps the p-value of the score test. Where the p-value has
  underflowed and SAIGE carries its logarithm, the comparison is with `log(cut-off)` and the
  quantile is `qnorm(log p / 2, log.p = TRUE)`: the logarithm is halved, which is the
  quantile of the square root of p, not of p/2. Such markers get a smaller `|q|` and a
  larger `SE` than the formula means (the cases `f04_` on 50,000 simulated people, with
  p-values to 1e-7272). Reproduced. For the exact test `q` is Boost's quantile of
  `p/2` (infinite, and `SE` 0, where it overflows).
* **The fit** starts at (0, 0) and takes at most 50 Newton steps, each cut to a largest
  element of 15, without step halving; it ends when the step and the score are both at most
  1e-5, or after the 50th step. It always "converges" (the count SAIGE prints), unless it
  stops the run. Complete separation still gives a finite estimate, as Firth's penalty
  intends (10 steps for the fit `separated` of `make_firth_fits.R`). Where the adjusted
  genotypes are of rounding size (a marker in the span of the covariates, tiny genotypes)
  every step is cut to 15 and the fit takes all 50: `BETA` is 750, with `SE` of 3.6e10 or
  `inf` on the bundled fileset (the p-value is 1 there).
* **Its numbers.** Every Armadillo expression of the fit is computed as Armadillo 15.6
  dispatches it with OpenBLAS 0.3.34 on one thread (the module documentation of
  `src/step2/firth.rs` lists them): `dgemv` with `alpha = -1` for `-x * beta`, glibc's
  `exp`, `dgeqrf` and `dorgqr` for the economical QR decomposition, `dgemv` for `h` and the
  score, `syrk` for the Fisher matrix (two dot products up to 24 people, else `dsyrk`), and
  `inv_sympd` in its three routes (the 2 x 2 formula where the determinant lies in
  `[eps, 1/eps]`, the inverse of a diagonal matrix, else `dpotrf` and `dpotri`). The fit is
  sensitive to the kernels of OpenBLAS: on a processor with AVX-512 SAIGE's own fit with its
  native kernels differed from that with the Haswell kernels in the last bits of `BETA` (4
  units in the last place at 50 people). The key is made with `OPENBLAS_CORETYPE=Haswell` on
  AMD Zen 3. Even with those kernels SAIGE on AMD Zen 4 gave other last bits than on Zen 3
  in 3 of the 14 fits of `make_firth_fits.R` (probabilities near 0 and 1, tiny genotypes,
  separation); saige_fast gives Zen 3's on every processor tried.
* **The stop.** Where `inv_sympd` fails (a Fisher matrix that is not positive definite in
  floating point), Armadillo empties the inverse, the loop ends, and the next read of it
  throws `Mat::operator(): index out of bounds`: the run stops with an R error. It happens
  when the adjusted genotypes are one value for everybody (a marker of heterozygotes only,
  without covariates, in `cargo test`); a marker in the span of covariates gives adjusted
  genotypes of rounding size that still vary, and no stop. saige_fast stops there with the
  same message; the result file holds the chunks of markers finished before.
* **The offset.** With `--LOCO=TRUE` the offset saved for the chromosome left out (step 1
  with `--isCovariateOffset=FALSE`), else the model's (`modglmm$offset`). A model without an
  offset (from an older step 1) gets `glm(y ~ covariates, family = binomial)` fitted
  in step 2, and the covariates times its coefficients (`ReadModel()` prints `Applying
  is_Firth_beta = TRUE ...`); without covariates, zeros. saige_fast fits that `glm()` as R
  does (`fast_r_openblas::glm`); the formula is built from the names of the columns of
  `X`, and names R would read otherwise in a formula (not syntactic, `y`, twice) are refused,
  as is a `glm()` with an aliased coefficient.
* **What is printed.** At the end of each chunk of markers of the single-variant tests:
  `Firth approx was applied to <m> markers. <m> sucessfully converged.` (SAIGE's spelling),
  on standard output, as saige_fast does. With `--r.corr=0` SAIGE prints that the
  correction "has not been implemented for Burden test effect sizes when SKAT-O test is
  conducted" (and, with `--is_single_in_groupTest=TRUE`, that it "will be used for effect
  sizes of single variant tests"), both as R's `print()` writes them. The region file of
  SKAT-O is indeed the same with and without the estimate (SAIGE's own, compared): SKAT-O
  takes the score statistics and the p-values, which the estimate does not change; only the
  rows of `.singleAssoc.txt` get it.
* **Refused:** a model of at most two people (Armadillo takes another route for the QR
  decomposition there).

## 14. Step 2 conditioned on markers (`--condition`): what SAIGE does, and is copied

`--condition=<id>,<id>,...` makes every single-variant test conditional on up to 25 markers of
the same genotype file. Each row gets the columns `BETA_c`, `SE_c`, `Tstat_c`, `var_c`,
`p.value_c` and, for a binary trait, `p.value.NA_c`, after `Is.SPA` (after `p.value` for a
quantitative trait); the other columns are those of the unconditional test. Where SAIGE does
it: `extract_genoIndex_condition()` (R/Geno.R), `assign_conditionMarkers_factors()`
(src/Main.cpp) and the block `if(t_isCondition)` of `SAIGEClass::getMarkerPval()`
(src/SAIGE_test.cpp). With `--groupFile` the set tests are conditioned too (14.3). Everything
below is reproduced, except where 14.2 and 14.3 say otherwise.

### 14.1 The conditioning, step by step

* **The markers, per format.** The names are split at commas (an empty name counts, and is
  not found).
  * PLINK 1: R's table of the marker file (its IDs, restricted to `--chrom` and to
    `--idstoIncludeFile`. A range file alone empties the table, and an ID file
    takes precedence when both are supplied). The names are
    merged with the table; when the rows found are not as many as the names, the run stops
    with `<k> conditioning markers are not found in the geno file. Please Check.`, where `k`
    is the number of names minus the rows found: an ID that is twice in the marker file
    gives `-1`, and together with an absent name it balances, passes, and that marker is
    read twice. The markers are read in the order of the list.
  * PLINK 2: the IDs of R's table are `CHROM:POS:REF:ALT`, built from the variant table (not
    its ID column); with `--idstoIncludeFile` or `--rangestoIncludeFile` the table is empty
    and every name is not found.
  * VCF and SAV: there is no table. The list becomes the iterator of the file (records
    matched as `CHROM:POS:REF:ALT`; a list of one name gets a second, `CHROM:(POS+2):N:N`, that
    no file has), and the markers are read by one pass of it. A name out of the order of the
    file, or absent, ends that pass: it and the names after it are not read, their rows of
    the matrices below stay zero, and the result is that of conditioning on the markers read
    before, without a message (the reversed list `1:79:A:C,1:13:A:C` of SAIGE's example
    conditions on `1:79:A:C` alone). Reproduced. With `--idstoIncludeFile` SAIGE then stops,
    `No markers are left in VCF`, leaving the header line of the result file; with
    `--rangestoIncludeFile` it stops on `object 'markerInfo' not found`.
  * BGEN: SAIGE 1.5.3 cannot. R's table of markers is `NULL` for this format, and the merge
    stops: `Error in merge.data.table(conditionDat, markerInfo, ...): The following columns
    listed in 'by.y' are missing from y: [ID]`. saige_fast stops with that message, before
    any marker is read and without a result file. Copying the failure was chosen over a
    refusal of its own: the outcome is the same (exit status 1, no file), and the message
    says why.
* **The conditioning markers' own tests** (`assign_conditionMarkers_factors()`). Each marker
  is read as a tested marker is, without any filter; it gets the variance ratio of its minor
  allele count before the imputation, the imputation of missing genotypes and the flip to
  the minor allele, and the score test with the covariates (with the sparse matrix where one
  is given). Then, with `r` its variance ratio and `gtilde` its adjusted genotypes, the row
  of `P1Mat` is `sqrt(r) gtilde` and the column of `P2Mat` `sqrt(r) mu2 tau0 gtilde` (with a
  sparse matrix: `sqrt(r)` times the solution of the conjugate gradients). `VarMat = P1Mat *
  P2Mat` (`dgemm`; `dgemv('T')` for one marker), its pseudo-inverse by Armadillo's `pinv()`
  (`dgesdd`; singular values below `max(rows, columns) * s0 * eps` dropped), and the scores in
  `TstatVec`. For a monomorphic marker SAIGE prints `ERROR: Conditioning marker is
  monomorphic` and goes on; for a binary trait the exact test of such a marker (no carrier)
  then stops the run with Armadillo's `mean(): object has no elements`. Both reproduced.
* **Each tested marker.** `G = sqrt(r) gtilde' P2Mat` (`dgemv('T')` with `alpha = sqrt(r)`:
  Armadillo folds the scalar into the call), `Tstat_c = Tstat - G VarInv TstatVec` and
  `var_c = var - G VarInv G'` (the products from left to right), `p.value.NA_c` the
  chi-squared p-value of `stat_c = Tstat_c^2 / var_c` (1 where `var_c` is at most `DBL_MIN`
  or the statistic is not finite; its logarithm where it underflows), `BETA_c = Tstat_c /
  var_c`, `SE_c = |BETA_c| / sqrt(stat_c)`; the signs flip with the allele as in the other
  columns. Quantitative trait: `p.value_c` is that p-value. Binary trait with `stat_c >
  SPAcutoff^2`: the saddlepoint approximation at `q_c = Tstat_c / sqrt(var_c / var2) + m1`
  and its mirror around `m1`, in the form the unconditional test took (the fast one, with
  the carriers, `NAmu` and `NAsigma`, where most samples have no copy of the allele and there
  is no sparse matrix); `p.value_c` is half the sum of the two tails (the sum itself where the
  chi-squared p-value underflowed and SAIGE carries logarithms), and `SE_c` comes from Boost's
  normal quantile of that half. Where the approximation does not converge, `p.value_c` is
  `p.value.NA_c`.
* **The Firth estimate** changes `BETA` and `SE` only, as without conditioning; the
  conditional columns do not use it.
* **`--is_fastTest=TRUE`** is switched off: with a sparse matrix or `--is_noadjCov=TRUE`
  SAIGE prints `is_fastTest is not working for conditional analysis.`; with the full matrix
  the message of the full matrix comes first. Reproduced.
* **`--weights_for_condition`** is read as R's `as.numeric()` reads it (a text that is not a
  number stops: `weights_for_condition is not numeric`), its length must be the number of
  markers (SAIGE's message, after the lookup), and it changes nothing in the single-variant
  tests: it weights the set tests only. Where it is absent or all zero SAIGE evaluates the
  Beta density of `--weights.beta` at each conditioning marker's frequency, which can stop on
  a value Boost refuses; copied.
* **The first marker of a PLINK 1 fileset** (see section 9). SAIGE's reader seeks to a
  marker only when its index is above 0 (from the start for the first marker of a list,
  else from where the file stands, by the markers between: a product in unsigned 64 bits,
  which goes back when the difference is negative); the marker stored first is read wherever
  the file stands. Without conditioning that is the start of the genotypes. After the
  conditioning markers it is just after the last of them, so the row of the first marker
  holds the genotypes of the marker stored after the last conditioning marker, under the
  first marker's name, and passes the filters or not according to them; where the last
  conditioning marker is the last of the file nothing is read, and SAIGE's buffer keeps it.
  In SAIGE's example data the first marker (`rs1`) has no row without conditioning, and with
  `--condition=rs2` it has one with the genotypes of `rs3`; in the biobank runs of
  BENCHMARKS.md the first marker's row likewise holds the genotypes of the marker after the
  last conditioning marker. The rule follows from the file and the options alone:
  reproduced, not refused (saige_fast follows the file position as SAIGE does, and stops
  where SAIGE would read outside the file).
* **Refused:** more than 25 markers (`pinv()` then takes the divide-and-conquer route of
  `dgesdd`, not ported); a PLINK 1 fileset whose marker IDs are all numbers (R
  reads them as numbers, and the merge with the names is then not the one of text);
  `--weights.beta` of fewer than two values (SAIGE reads past the vector).

### 14.2 A conditional saddlepoint approximation from values never set (corrected in the default mode)

`getMarkerPval()` declares `q`, `qinv`, `m1`, `NAmu`, `NAsigma`, `tol1` and
`p_iIndexComVecSize` without a value (src/SAIGE_test.cpp, line 532), and the carriers'
vectors `gNA`, `gNB`, `muNA`, `muNB` with `arma::fill::none`. Only the branch of the
unconditional test that runs the saddlepoint approximation sets them (lines 562 to 660). The
conditional block uses them whenever the trait is binary and `stat_c > SPAcutoff^2`. When the
unconditional test ran no approximation, because its standardised statistic was at most
`--SPAcutoff` (or NaN), or because the exact test of the rarest variants took the marker (a
minor allele count of at most `--max_MAC_for_ER` with a statistic above the cut-off), these
variables hold what the stack held: under a debugger, of 43 conditional approximations of a
run on SAIGE's example data, 30 read the marker's own `m1` and 13 read leftovers of the
frames of earlier calls (`SPA`, `qnorm`), not even the previous marker's values. The
`p.value_c` and `SE_c` of such a row follow no rule, and they are not repeatable: two keys of
`cases_cond.txt`, made by SAIGE on the same processor with the same commands, differed in 3
of the 50 result files that have such rows, in such rows only (`rs5932` of `c13_big`:
`p.value_c` 4.492918E-02 in one run, 2.098121E-01 in the other). Mostly, though, the memory
is stale but stable: in the held-out review (VALIDATION.md, section 10) 50 of 2,138 such rows
differed between SAIGE's two runs. Stable values are not the right ones, though: in 992 rows of that review where the
conditioning left the statistic and the variance unchanged, saige_fast's `p.value_c` is within
an order of magnitude of the unconditional p-value in 89 % of rows and SAIGE's in 45 %.

It is not rare. The exact-test route gives such a row for nearly every binary marker with at
most four copies of the allele and a statistic above the cut-off, since the conditional
statistic is then usually above it as well: in SAIGE's example data 2 of the 70 markers
(`rs44`, `rs56`) in most binary cases, and 250 rows in 55 of the 131 cases of
`cases_cond.txt`. In the held-out review every binary call with conditioning had such rows:
2,138 of 100,498 rows (2.1 %), 0.24 % to 9.5 % per call. In the simulated biobank runs of
BENCHMARKS.md, section 8, there were 19 of 10,284 rows (0.18 %) on a cohort with a sequencing
spectrum and none of 16,000 on common markers.

**The correction (default mode).** Such a row gets the approximation from what the
approximation of the unconditional test would have set for this marker, by the same
statements (lines 562 to 660), in SAIGE's order: `m1 = dot(mu, gtilde)`;
`p_iIndexComVecSize` the number of samples without a copy of the allele over `n`; where that
is at least 0.5 and there is no sparse matrix (the fast form), `gNB` and `muNB` the adjusted
genotypes and the means of the carriers, `NAmu = m1 - dot(gNB, muNB)` and `NAsigma = var2 -
sum(muNB (1 - muNB) gNB^2)`, else the full form over all samples; `tol1 = DBL_EPSILON^0.25`.
Each such row is announced on standard error, in the order of the result file:
`Note: marker <id>: the conditional saddlepoint approximation is made with this marker's own
values, where SAIGE 1.5.3 reads values it never set for the marker (--exact stops here
instead)`, and at the end `Note: <k> markers got the corrected conditional saddlepoint
approximation (...)`. Every other row is SAIGE's, byte for byte.

**`--exact`** (the name `createSparseGRM` uses for its exact mode) stops at the first such
marker: `Error: marker <id>: the conditional test statistic is above SPAcutoff^2 while ...`,
exit status 1, with the chunks of markers finished before it written, as at any other stop.

Which rows these are is found from SAIGE's own files (`validation/step2/corrected_rows.py`),
and the tests require exactly those rows to be corrected (VALIDATION.md, section 10). The
corrected values were checked against an independent computation in R
(`validation/step2/check_corrected_spa.R`, which recomputes it from `mu` and `gtilde` alone
with `uniroot()`): the 209 corrected rows of `cases_cond.txt` agree to a relative 1.6e-4 at
most, the tolerance of SAIGE's Newton steps, which saige_fast keeps. These rows are not
SAIGE's: they are what its code computes when the variables are set.

**Upstream:** reported: saigegit/SAIGE#224 (15 December 2026). Values that follow no rule, without a stop or a warning, in 2.1 %
of the rows of binary conditional runs. The declarations are unchanged on the head of SAIGE.

### 14.3 The set tests conditioned on markers

With `--groupFile` and `--condition` SAIGE conditions every single-variant row of the set tests
(the columns `_c` of `.singleAssoc.txt`, also of the pseudo-markers of the ultra-rare markers),
every BURDEN test (`Pvalue_Burden_c`, `Beta_Burden_c`, `seBeta_Burden_c`, and a conditional
Cauchy line) and every SKAT-O test (`Pvalue_cond`, `Pvalue_Burden_cond`, `Pvalue_SKAT_cond`,
`BETA_Burden_cond`, `SE_Burden_cond`). Where SAIGE does it: `assign_conditionMarkers_factors()`
(src/Main.cpp) for the conditioning markers, `mainRegionInCPP()` for the rows and the BURDEN
tests, `SAIGE.Region()` (R/SAIGE_SPATest_Region.R) for SKAT-O. Reproduced, in SAIGE's order:

* **The conditioning markers** are looked up in the table of markers of the set tests and read
  through the reader of the regions, with the stops of 14.1. Beside the matrix `P1 * P2` and its
  `pinv()`, the set tests keep each marker's frequency, its weight `w0G2_cond`
  (`--weights_for_condition`, or the beta density of its frequency with `--weights.beta`), its
  p-value and the weighted sums `qsum` and `gsumtilde`.
* **Each marker of a region** gets `G1tilde_P_G2tilde`, `sqrt(ratio) * gtilde' * P2`; its row in
  the conditioning of the sets is that vector times the marker's weight and the conditioning
  markers' weights. The rows of `.singleAssoc.txt` are the single-variant test of 14.1.
* **BURDEN** (C++): the conditional test of the weighted sum of each cell, with the conditional
  saddlepoint approximation for a binary trait, and the Cauchy line of the conditional p-values.
* **SKAT-O of a quantitative trait** (R): `wStatVec_cond = wStatVec - TstatAdjCond` and
  `wadjVarSMat_cond = wadjVarSMat - VarMatAdjCond` over all rows of the region, cut to the
  markers of each cell.
* **SKAT-O of a binary trait** (R): the rows scaled by `sqrt()` of the cell's scale factors and
  of the conditioning markers' (`G1tilde_P_G2tilde_Mat_scaled`), `adjCondTemp` with the scaled
  `pinv()` (`VarInvMat_G2_cond_scaled`, through `dgesdd`, fast_core 0.23.0), and
  `Phi_cond = re_phi$val - diag(VarMatAdjCond)`: R recycles the vector down the columns, so
  every element of row `a` loses the `a`-th diagonal element of `VarMatAdjCond`, not only the
  diagonal. `--exact` reproduces it as R computes it; the default mode corrects it (below).
  **Upstream:** fixed upstream in 1.5.4 (pull request saigegit/SAIGE#219, 10 December 2026:
  `Phi_cond = Phi - VarMatAdjCond`).
* `--is_fastTest=TRUE` is switched off with SAIGE's message, as for the single-variant tests.
  `--weights_for_condition` weights the conditioning markers here, and only here.

**Corrected in the default mode** (each with a line `Note:` on standard error and a count at the
end; `--exact` gives SAIGE's values, or stops where they cannot be reproduced). Every line the
default mode changes is named by a Note of its own: a cell that repeats a corrected test (a
cut-off above the largest frequency of an annotation, which R and SAIGE's C++ code fill with
the result of the cell before) has the Note of that test, and the Cauchy line of a region
that combines a corrected test has `Note: the SKAT-O test of <region> Cauchy NA: ...` (or `the
BURDEN test of`). The cut-off in a Note is the text of the region file, so a Note can be
matched to its line as a string.

* **The conditional saddlepoint approximation from values never set (14.2)** reaches the rows of
  `.singleAssoc.txt`, markers and pseudo-markers of ultra-rare markers alike (for a
  pseudo-marker the exact test is taken only without the weights of a group file, or with
  weights that are all 1), and the BURDEN tests of a binary trait: `Note: marker <id>: ...` and
  `Note: the BURDEN test of <region> <group> <cut-off>: ...`; the cells that repeat it and the
  Cauchy line of the region change with it and are named too.
  `--exact` stops at the first, as in 14.2. The BURDEN tests cannot be found from SAIGE's files
  (the region file has no statistic of the unconditional BURDEN test); they are saige_fast's, by
  the rule and the code of the rows.
* **The weight of the ultra-rare markers' pseudo-marker in the conditioning of SKAT-O.** With
  the weights of a group file (and with `--is_no_weight_in_groupTest=TRUE`, which gives weights
  that are all 1), `mainRegionInCPP()` multiplies that row of `G1tilde_P_G2tilde_Weighted_Mat`
  by `w0`, a variable declared without a value (`double w0;`) and set only when the weights come
  from the frequency. SAIGE's build reads 0: with 0, saige_fast gives SAIGE's region file byte for
  byte in every case of the validation, and SAIGE's conditional and unconditional p-values are
  then the same in the cells of ultra-rare markers only. The default mode gives the row the
  weight 1, the weight R gives the pseudo-marker in the test itself (`AnnoWeights`): `Note: the
  SKAT-O test of <region> <group> <cut-off>: ...` for every SKAT-O test whose cell holds the
  pseudo-marker, and for the Cauchy line of its region. It changes the SKAT-O columns `_cond`
  and that Cauchy line only. `--exact`
  gives SAIGE's 0. Common: every SKAT-O test with ultra-rare markers of a group file with weights.
* **The BURDEN effect of a conditional SKAT-O test of one marker (quantitative trait).** For a
  cell of one marker `wadjVarSMat_cond[tempPos, tempPos]` is a number, not a 1 x 1 matrix, and
  `get_SKAT_pvalue()` computes `BETA_Burden = sum(Score) / sum(diag(Phi))` outside its `try()`:
  `diag()` of a number is the identity matrix of order `as.integer(Phi)`, so the effect is
  divided by the integer part of `Phi` (by 0 when `Phi` is below 1: `Inf`), and R allocates
  `8 Phi^2` bytes for it. The p-values do not depend on it; `SE_Burden_cond` does. The default
  mode divides by `Phi` (what the unconditional test of the same cell computes): `Note: the
  SKAT-O test of <region> <group> <cut-off>: BETA_Burden_cond and SE_Burden_cond are Score/Phi
  ...`. `--exact` divides by SAIGE's integer, with R's stops (an order that is NA or below 0,
  more than 2^52 elements), and stops with R's message `cannot allocate vector of size <x> Gb`
  where the matrix would need more than 64 GiB. SAIGE's own limit is the memory of its machine:
  in the simulated cohort of 400,000 people SAIGE, on a machine of the cloud, got through cells
  of order 53,342 and 64,898 (23 and 34 GB) and was killed at region 19 of 484, a cell of order
  280,595 (630 GB), in two runs, without a line of the region file. Of the one-marker cells of
  that cohort (378 at 400,000 people, 359 at 800,000) 134 and 156 need more than 16 GB and 50 and
  72 more than 1 TB (the largest 173 TB and 1.1 PB). SAIGE cannot run quantitative SKAT-O with
  conditioning on such data; saige_fast can.
* **`Phi_cond` of a conditional SKAT-O test of a binary trait** (from 0.11.0). The default mode
  subtracts the whole matrix, `Phi_cond = Phi - VarMatAdjCond`, as SAIGE 1.5.4 does
  (saigegit/SAIGE#219, the helper `get_Phi_cond()`); every other operation stays in SAIGE
  1.5.3's order. For a cell of one marker the two forms are the same number, so only cells of
  more than one marker (`Number_rare`, plus one if the cell has ultra-rare markers) change:
  `Note: the SKAT-O test of <region> <group> <cut-off>: Phi_cond is Phi minus the whole matrix
  VarMatAdjCond, ...` for every such test, for a cell that repeats it and for the Cauchy line of
  its region. It changes the SKAT-O columns `_cond` (the p-values, `BETA_Burden_cond`,
  `SE_Burden_cond`) and that Cauchy line only; the quantitative test never had the error.
  `--exact` gives SAIGE 1.5.3's values. A test can carry this Note and that of the weight `w0`.
  Checked against SAIGE 1.5.3 with only the change of #219 applied (docs/VALIDATION.md,
  section 11): the lines it changes are exactly the lines named, and the values agree to a
  relative 1.9e-9 (9.0e-7 in the combined SKAT-O p-values, which come from R's numerical
  integration: the same bounds as between 0.10.0 and the unchanged SAIGE of the same build).

**Upstream:** the weight `w0`: reported, saigegit/SAIGE#225; the BURDEN effect of one marker: reported, saigegit/SAIGE#226 (both 15 December 2026). Both are
unchanged on the head of SAIGE, which fixed the binary `Phi_cond` beside them but not these. The conditional saddlepoint approximation: as in 14.2. `Phi_cond`: fixed upstream in 1.5.4, not reported.
