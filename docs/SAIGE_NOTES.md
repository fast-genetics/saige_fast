# Notes on SAIGE's sparse relationship matrix

What `createSparseGRM.R` of SAIGE 1.5.1 computes, what its result rests on, and what was
found on the way. Everything here was checked by running SAIGE itself (the image of
`container/original/saige_original.def`); the source references are to
`src/SAIGE_fitGLMM_fast.cpp` and `R/SAIGE_createSparseGRM.R`.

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

### 3.4 A second call in one R session crashes R

`SAIGE::createSparseGRM()` can be called once per R session. A second call, on the same or
on another fileset, ends in a segmentation fault in `Get_MultiMarkersBySample_StdGeno_Mat()`
("caught segfault, memory not mapped"); the genotypes and the list of drawn markers of the
first call are still in SAIGE's memory. `createSparseGRM_fast()` of `r/saige_fast.R` can be
called any number of times.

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
