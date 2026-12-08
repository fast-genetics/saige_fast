# Benchmarks of saige_fast

Time and memory of saige_fast and of SAIGE 1.5.1 for the sparse relationship matrix, and of
the other programs that find the related pairs of a cohort. Identity of the results is in
[VALIDATION.md](VALIDATION.md). The tables behind every number are in `docs/results/`.

## How it was measured

* **Compared: CPU time** (user plus system), with wall time and peak memory beside it, from
  `/usr/bin/time`. For a run with several threads CPU time is summed over the threads.
* **SAIGE in two ways.** SAIGE starts as many threads as the machine shows whatever
  `--nThreads` says, and its threads cost it more than they bring
  ([SAIGE_NOTES.md](SAIGE_NOTES.md), 3.2). So SAIGE was measured (a) held to one thread
  through the environment (`RCPP_PARALLEL_NUM_THREADS=1`), which is the cheapest way to run
  it and what the CPU comparisons below use, against saige_fast with one thread; and (b) as
  its documentation runs it, with `--nThreads`, against saige_fast with the same number.
* **Two machines, never mixed in a table.**
  * *The cloud machine:* AMD EPYC (Zen 3, AVX2; some runs landed on Zen 4 with AVX-512, said
    where it matters), 2 to 32 cores reserved per job, 8 to 96 GB, the data on the local disk
    of the job, one job per container; SAIGE and saige_fast back to back in the same container
    (`validation/campaign.sh`). The containers run in a sandbox (gVisor), where starting and
    waking threads is much dearer than on an ordinary kernel, and the container shows more
    processors than it may use. Both make SAIGE's threads look worse than they are, so:
  * *A GitHub Actions runner:* Intel Xeon Platinum 8573C (AVX-512), 4 virtual processors,
    16 GB, an ordinary Linux kernel, SAIGE from the same image through Docker
    (`.github/workflows/bench.yml`). This is where SAIGE's threads are measured fairly.
* **Data.** Simulated cohorts (`validation/synthetic/simulate.py`: one population, a fifth of
  the people in families of eight over three generations, 0.1% duplicates, 100,000 common
  markers, 0.5% missing genotypes) from 2,000 to 400,000 people, and filesets of the 1000
  Genomes panel (`validation/public/prepare.sh`).
* **No run of hours.** SAIGE was run where it needs up to about an hour; beyond that its
  time is an estimate from its scaling, marked as an estimate wherever it appears. saige_fast
  was run on every case.

## 1. The public campaign: 1000 Genomes

One thread each, the cloud machine (Zen 3). The filesets: 200,000 pruned markers for all
3,202 people and for each continental group, and chromosome 22 unpruned (189,728 markers).
The files of all runs are identical to SAIGE's (VALIDATION.md).

PUBLIC_TABLE

In these filesets most of the time of both programs is the second stage, because the sample
has few people and, where it spans several ancestries, very many pairs above the cut-off
(1,045,410 entries for chromosome 22 with a cut-off of 0.05).

## 2. As the cohort grows (simulated)

### One thread each

The cloud machine (Zen 3), 100,000 markers.

| people | SAIGE, CPU s | saige_fast, CPU s | ratio | SAIGE, memory | saige_fast, memory |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 12.9 | 0.34 | 38 | 393 MB | 39 MB |
| 5,000 | 21.4 | 1.33 | 16 | 519 MB | 75 MB |
| 10,000 | 45.0 | 4.66 | 9.7 | 676 MB | 90 MB |
| 20,000 | 117 | 17.9 | 6.5 | 990 MB | 177 MB |
| 50,000 | 785 | 106 | 7.4 | 1.9 GB | 421 MB |
| 100,000 | SAIGE_100K | 411 | SAIGE_100K_RATIO | SAIGE_100K_MEM | 807 MB |

The same on the GitHub runner (Intel, an ordinary kernel):

| people | SAIGE, CPU s | saige_fast, CPU s | ratio |
|---:|---:|---:|---:|
| 1,000 (SAIGE's example, 10,000 markers) | 2.67 | 0.07 | 38 |
| 2,000 | 7.54 | 0.32 | 24 |
| 5,000 | 16.7 | 1.52 | 11 |
| 10,000 | 38.1 | 5.01 | 7.6 |
| 20,000 | 125 | 18.8 | 6.7 |

Both programs do the same two things. Reading the markers and the second stage grow with the
number of people; there SAIGE needs about ten seconds for 100,000 markers at 2,000 people,
and saige_fast a third of a second. The first stage, every pair of people on
2,000 markers, grows with the square and is all that counts from about 20,000 people on:
SAIGE needs 0.6 microseconds per pair, saige_fast 0.09. So the ratio falls from about 40 for
a small cohort to about 7 for a large one, and stays there.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/scaling-dark.svg">
  <img alt="CPU time of SAIGE and saige_fast against the number of people" src="img/scaling-light.svg" width="760">
</picture>

### A biobank

saige_fast alone, 32 threads, the cloud machine (Zen 3, 32 cores):

| people | wall | CPU, summed over the threads | memory | related pairs |
|---:|---:|---:|---:|---:|
| 100,000 | 19 s | 8.7 min | 0.8 GB | 38,084 |
| 200,000 | 69 s | 33 min | 1.6 GB | 76,228 |
| 400,000 | 4.6 min | 2.3 h | 3.1 GB | 152,384 |

**SAIGE at 400,000 people is an estimate:** SAIGE_400K_ESTIMATE

### Threads

saige_fast on 100,000 people, the cloud machine (Zen 3, 32 cores). The file is the same for
every number of threads.

| threads | wall, s | CPU, s | speed-up |
|---:|---:|---:|---:|
| 1 | 417 | 411 | 1 |
| 2 | 214 | 419 | 2.0 |
| 4 | 112 | 434 | 3.7 |
| 8 | 57 | 439 | 7.3 |
| 16 | 32 | 466 | 13 |
| 32 | 19 | 524 | 22 |

### SAIGE with its threads

On the GitHub runner (4 virtual processors, an ordinary kernel), `--nThreads=4` for both:

| people | SAIGE, wall s | SAIGE, CPU s | saige_fast, wall s | saige_fast, CPU s |
|---:|---:|---:|---:|---:|
| 1,000 (SAIGE's example) | 4.8 | 12.4 | 0.05 | 0.10 |
| 2,000 | 33 | 116 | 0.21 | 0.56 |
| 5,000 | 39 | 123 | 0.84 | 2.65 |
| 10,000 | 51 | 145 | 2.7 | 9.5 |
| 20,000 | 90 | 253 | 9.6 | 36 |

Compare with the table of one thread above: up to 10,000 people SAIGE with four threads is
slower than SAIGE with one, in wall time too (33 s against 7.5 s at 2,000 people), because
of the two parallel loops it starts for every marker. From 20,000 people on the threads
begin to pay (90 s against 125 s).

On the cloud machine, 16 cores reserved, `--nThreads=16` for both. Here the sandbox makes
SAIGE's threads dearer still (most of its CPU time is system time); the wall times are what
a user of such a machine sees:

| people | SAIGE, wall | SAIGE, CPU | saige_fast, wall | saige_fast, CPU |
|---:|---:|---:|---:|---:|
| 2,000 | 8.5 min | 4.3 h | 0.13 s | 0.7 s |
| 10,000 | 5.2 min | 2.6 h | 0.57 s | 4.9 s |
| 50,000 | 7.5 min | 3.2 h | 7.4 s | 99 s |
| 100,000 | 10.5 min | 3.4 h | 26 s | 6.3 min |
| 200,000 | 20.5 min | 4.7 h | 96 s | 24 min |

(This campaign ran on a processor with AVX-512, AMD Zen 4.)

## 3. When SAIGE itself is fine

For a few thousand people SAIGE held to one thread needs 10 to 20 seconds. If the matrix is
made once, nothing much is gained; set `RCPP_PARALLEL_NUM_THREADS=1`, which makes SAIGE
several times faster at this size than its default. The gain is worth having from tens of
thousands of people on (two minutes become 18 seconds at 20,000, 13 minutes become under
two at 50,000, one thread each), and whenever the matrix is made often: per ancestry, per
subset, per cut-off.

## 4. Other programs

What SAIGE's matrix is good for, next to the other ways of finding the related pairs. These
are other estimators, not ports of SAIGE's; the question here is what each costs and which
pairs it finds.

### Simulated cohorts with a known pedigree

The cloud machine (Zen 3), 16 threads each, 100,000 markers; CPU time summed over the
threads (wall time in brackets). GCTA makes the full matrix of all pairs first
(`--make-grm`), then thins it (`--make-bK-sparse 0.05`); KING is `--kinship --degree 3`;
PLINK 2 is `--make-king-table --king-table-filter 0.0442`.

MAKERS_TABLE

All five ways find every duplicate, every pair of the first and second degree, and no pair
outside the pedigree, at every size. First cousins have an expected value of 0.125, which is
SAIGE's default cut-off: with it saige_fast (like SAIGE) keeps about a fifth of them; with
0.05, the cut-off of GCTA and GRAB, all of them (all but one of 500 at 20,000 people).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/makers-dark.svg">
  <img alt="CPU time of saige_fast, GCTA, KING and PLINK 2 against the number of people" src="img/makers-light.svg" width="760">
</picture>

Why saige_fast is the cheapest of them: SAIGE's method looks at every pair on 2,000 markers
only and at all markers only for the candidates, where the others look at every pair on
every marker. That is SAIGE's idea, not this port's.

### Real people: 1000 Genomes

The cloud machine (Zen 3), 16 threads. `kg_all`: all 3,202 people (26 populations), 200,000
pruned markers; `kg_EUR`: the 633 Europeans. KING's IBD segments and FastSparseGRM (which
runs KING's segments, estimates ancestry, and adjusts for it) got markers as dense as an
array's for the segments, as FastSparseGRM's documentation asks.

PUBLIC_MAKERS_TABLE

**Where the others are better.** In one continental group all programs agree to within a
few pairs. In the whole panel SAIGE's matrix (and GCTA's) holds 200,000 to 800,000 pairs,
most of them between people of different populations of one continent: shared ancestry, not
relatedness. KING's robust estimator and PLINK 2's implementation of it report about 1,330
pairs, KING's segments about 5,800, FastSparseGRM about 7,900 (it reaches to the fourth
degree). For a cohort of several ancestries use one of those; a matrix made by saige_fast is
exactly as unsuitable as SAIGE's own. For a cohort of one ancestry, or within each ancestry
of a larger one, SAIGE's matrix is fine and saige_fast is the cheapest way to it.

## 5. The matrix in other programs

On 10,000 simulated people (the cloud machine, 8 threads), a cut-off of 0.05, 20,000 markers
tested; `validation/consumers/run.sh`. "GCTA's own" is the sparse matrix GCTA makes from its
full one.

| Step | CPU | wall |
|---|---:|---:|
| saige_fast: the matrix with `--export=gcta,grab` | 22 s | 3.5 s |
| GCTA: the full matrix, then the sparse one | 609 s | 124 s |
| GCTA fastGWA with the matrix of saige_fast | 6.1 s | 6.0 s |
| GCTA fastGWA with GCTA's own | 5.1 s | 5.0 s |
| GMMAT `glmmkin`, quantitative trait | 5.9 s | 1.0 s |
| GMMAT `glmmkin`, binary trait | 17 s | 2.3 s |
| STAAR `fit_null_glmmkin` (sparse) | 8.0 s | 2.9 s |
| GRAB `GRAB.NullModel` (POLMM, ordinal trait) | 48 s | 6.2 s |

The exports are written from memory together with the matrix; their time is inside the first
line.

## 6. Called from R

`createSparseGRM_fast()` starts the program and reads the file back. On the cloud machine
the call takes about one second for a small fileset, nearly all of it the start of a process
from R in the sandbox; the program itself needs 10 ms for 50 people. SAIGE's own function
needs 0.05 to 6 s for the same small filesets and 22 s for its example of 1,000 people (with
its threads), where `createSparseGRM_fast()` needs one second (`validation/call_from_r.R`,
VALIDATION.md).

## 7. How it is fast without changing the result

* **The first stage is the same arithmetic, arranged for the cache.** A pair's dot product
  is OpenBLAS's kernel operation for operation. SAIGE walks through all people for each
  person, 8 kB per pair from main memory; saige_fast takes eight people against six at a
  time, a stretch of 512 markers of all 48 pairs before the next stretch, so the data stay
  in the first cache, and one person meets three others per pass, which the processor's
  multiply-add units need to be kept busy.
* **The second stage is sixteen pairs at a time** on the two bits per genotype of the file,
  with the same rounded product and rounded sum per marker, and it reads the markers once
  for all candidates instead of starting threads for every marker.
* **The fileset is never unpacked into memory.**
* **Threads split the pairs, not a pair.** So the result cannot depend on them.
