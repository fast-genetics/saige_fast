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
    16 GB, an ordinary Linux kernel, SAIGE from the same image through Docker (a one-off
    job, not kept in the repository). This is where SAIGE's threads are measured fairly.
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

| fileset | people | markers | entries of the matrix | SAIGE, CPU s | saige_fast, CPU s | ratio | SAIGE, memory | saige_fast, memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `kg_EUR` | 633 | 200,000 | 852 | 17.6 | 0.20 | 88 | 368 MB | 24 MB |
| `kg_AFR` | 893 | 200,000 | 1,318 | 14.5 | 0.26 | 56 | 383 MB | 29 MB |
| `kg_EAS` | 585 | 200,000 | 757 | 13.2 | 0.16 | 82 | 363 MB | 26 MB |
| `kg_SAS` | 601 | 200,000 | 785 | 14.4 | 0.17 | 85 | 364 MB | 23 MB |
| `kg_AMR` | 490 | 200,000 | 782 | 13.8 | 0.20 | 69 | 361 MB | 18 MB |
| `kg_EUR_cut005` | 633 | 200,000 | 858 | 18.4 | 0.30 | 62 | 368 MB | 24 MB |
| `kg_EUR_cut02` | 633 | 200,000 | 849 | 13.6 | 0.19 | 72 | 368 MB | 24 MB |
| `kg_EUR_k1000` | 633 | 200,000 | 852 | 13.9 | 0.20 | 70 | 365 MB | 24 MB |
| `kg_EUR_k5000` | 633 | 200,000 | 852 | 13.8 | 0.27 | 51 | 375 MB | 24 MB |
| `kg_EUR_maf005` | 633 | 200,000 | 852 | 13.7 | 0.17 | 80 | 364 MB | 36 MB |
| `kg_EUR_diag1` | 633 | 200,000 | 852 | 14.0 | 0.17 | 82 | 368 MB | 24 MB |
| `kg_AFR_cut005` | 893 | 200,000 | 1,421 | 24.3 | 0.53 | 46 | 383 MB | 29 MB |
| `kg_EAS_k500_maf01` | 585 | 200,000 | 761 | 13.3 | 0.11 | 121 | 356 MB | 32 MB |
| `kg_chr22` | 3,202 | 189,728 | 474,397 | 885 | 18.8 | 47 | 541 MB | 76 MB |
| `kg_chr22_cut005` | 3,202 | 189,728 | 1,045,410 | 1,940 | 40.6 | 48 | 583 MB | 97 MB |
| `kg_all` | 3,202 | 200,000 | 218,026 | 491 | 11.0 | 45 | 549 MB | 72 MB |
| `kg_all_cut005` | 3,202 | 200,000 | 727,736 | 1,235 | 19.6 | 63 | 564 MB | 89 MB |
| **all 17 runs** | | | | **4,750** | **93** | **51** | | |

The suffix of a name is the setting that differs from the defaults (`validation/public/runs.tsv`): the cut-off, the number of random markers, the frequency limit, the diagonal of ones. Wall time is close to CPU time in every run (one thread, local disk); it is in `docs/results/public.tsv`.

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
| 100,000 | 1,994 | 448 | 4.5 | 3.5 GB | 807 MB |

A second job on the same kind of processor, another day's neighbours on the machine:

| people | SAIGE, CPU s | saige_fast, CPU s | ratio |
|---:|---:|---:|---:|
| 10,000 | 51.0 | 4.83 | 11 |
| 20,000 | 117 | 18.1 | 6.5 |
| 50,000 | 567 | 107 | 5.3 |
| 100,000 | 2,042 | 418 | 4.9 |

saige_fast needs the same time in both jobs. SAIGE's first stage fetches its data from main
memory for every pair, and what it gets there depends on the machine and on what else runs
on it: 785 s and 567 s for the same 50,000 people.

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
SAIGE needs 0.4 to 0.6 microseconds per pair, saige_fast 0.085. So the ratio falls from about
40 for a small cohort to between 4.5 and 7.5 for a large one.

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

**SAIGE at 400,000 people is an estimate:** about 9 CPU hours with one thread, which is its
0.40 microseconds per pair at 100,000 people (both jobs) times the 80 billion pairs; the rest
of its work is minutes. With one thread that is also 9 hours of waiting. With its threads
SAIGE needed 20 minutes of wall time and 4.7 CPU hours for 200,000 people on 16 cores (next
section), four times fewer pairs. saige_fast: 2.3 CPU hours, measured, about a quarter.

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
thousands of people on (two minutes become 18 seconds at 20,000, half an hour becomes seven
minutes at 100,000, one thread each; with threads the gap is wider, section 2), and whenever the matrix is made often: per ancestry, per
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

| people | saige_fast, cut-off 0.125 | saige_fast, cut-off 0.05 | GCTA | KING | PLINK 2 |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 5.9 s (0.7 s) | 24 s (2 s) | 569 s (78 s) | 296 s (20 s) | 208 s (14 s) |
| 20,000 | 20 s (2 s) | 73 s (6 s) | 1,608 s (282 s) | 1,162 s (76 s) | 827 s (57 s) |
| 50,000 | 120 s (9 s) | 370 s (29 s) | not run | 2.0 h (8 min) | 1.4 h (6 min) |
| 100,000 | 462 s (32 s) | 1,352 s (103 s) | not run | 7.9 h (31 min) | 5.6 h (24 min) |

GCTA's full matrix was not made beyond 20,000 people (its memory and time grow with the square of the people times the markers). Peak memory at 100,000 people: saige_fast 0.8 GB (2.2 GB with the cut-off of 0.05, which lets many more candidates through the first stage), KING 2.7 GB, PLINK 2 98 GB.

Pairs found, of those the simulated pedigree holds:

| people | program | duplicates | first degree | second degree | first cousins | pairs outside the pedigree |
|---:|---|---:|---:|---:|---:|---:|
| 10,000 | in the pedigree | 10 | 2,250 | 1,500 | 250 | 0 |
| 10,000 | saige_fast, cut-off 0.125 | 10 | 2,250 | 1,500 | 38 | 0 |
| 10,000 | saige_fast, cut-off 0.05 | 10 | 2,250 | 1,500 | 250 | 0 |
| 10,000 | GCTA, sparse 0.05 | 10 | 2,250 | 1,500 | 250 | 0 |
| 10,000 | KING --kinship, third degree and closer | 10 | 2,250 | 1,500 | 250 | 0 |
| 10,000 | PLINK 2 --make-king-table, 0.0442 | 10 | 2,250 | 1,500 | 250 | 0 |
| 20,000 | in the pedigree | 20 | 4,500 | 3,000 | 500 | 0 |
| 20,000 | saige_fast, cut-off 0.125 | 20 | 4,500 | 3,000 | 105 | 0 |
| 20,000 | saige_fast, cut-off 0.05 | 20 | 4,500 | 3,000 | 499 | 0 |
| 20,000 | GCTA, sparse 0.05 | 20 | 4,500 | 3,000 | 500 | 0 |
| 20,000 | KING --kinship, third degree and closer | 20 | 4,500 | 3,000 | 500 | 0 |
| 20,000 | PLINK 2 --make-king-table, 0.0442 | 20 | 4,500 | 3,000 | 500 | 0 |
| 50,000 | in the pedigree | 50 | 11,250 | 7,500 | 1,250 | 0 |
| 50,000 | saige_fast, cut-off 0.125 | 50 | 11,250 | 7,500 | 254 | 0 |
| 50,000 | saige_fast, cut-off 0.05 | 50 | 11,250 | 7,500 | 1,250 | 0 |
| 50,000 | KING --kinship, third degree and closer | 50 | 11,250 | 7,500 | 1,250 | 0 |
| 50,000 | PLINK 2 --make-king-table, 0.0442 | 50 | 11,250 | 7,500 | 1,250 | 0 |
| 100,000 | in the pedigree | 100 | 22,500 | 15,000 | 2,500 | 0 |
| 100,000 | saige_fast, cut-off 0.125 | 100 | 22,500 | 15,000 | 484 | 0 |
| 100,000 | saige_fast, cut-off 0.05 | 100 | 22,500 | 15,000 | 2,498 | 0 |
| 100,000 | KING --kinship, third degree and closer | 100 | 22,500 | 15,000 | 2,500 | 0 |
| 100,000 | PLINK 2 --make-king-table, 0.0442 | 100 | 22,500 | 15,000 | 2,500 | 0 |

All five ways find every duplicate, every pair of the first and second degree, and no pair
outside the pedigree, at every size. First cousins have an expected value of 0.125, which is
SAIGE's default cut-off: with it saige_fast (like SAIGE) keeps about a fifth of them; with
0.05, the cut-off of GCTA and GRAB, all but one or two of them.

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
array's for the segments, as FastSparseGRM's documentation asks. On the Europeans alone
FastSparseGRM stopped in its principal components, as its documentation says it does when a
marker does not vary among the unrelated people (the markers were chosen for the whole
panel); it is reported for the whole panel.

| data | program | what | CPU, s | wall, s | memory |
|---|---|---|---:|---:|---:|
| `kg_EUR` | saige_fast | cut-off 0.125 | 0.6 | 0.1 | 24 MB |
| `kg_EUR` | saige_fast | cut-off 0.05 | 1.0 | 0.2 | 27 MB |
| `kg_EUR` | GCTA | full matrix (--make-grm) | 28.0 | 2.1 | 219 MB |
| `kg_EUR` | GCTA | sparse from full (--make-bK-sparse 0.05) | 0.0 | 0.0 | 126 MB |
| `kg_EUR` | KING | --kinship --degree 3 | 7.8 | 0.8 | 56 MB |
| `kg_EUR` | KING | --ibdseg --degree 4, dense markers | 31.1 | 3.6 | 387 MB |
| `kg_EUR` | PLINK 2 | --make-king-table, filter 0.0442 | 3.2 | 0.3 | 113 MB |
| `kg_all` | saige_fast | cut-off 0.125 | 11.4 | 1.6 | 76 MB |
| `kg_all` | saige_fast | cut-off 0.05 | 27.8 | 3.3 | 94 MB |
| `kg_all` | GCTA | full matrix (--make-grm) | 197.9 | 13.0 | 331 MB |
| `kg_all` | GCTA | sparse from full (--make-bK-sparse 0.05) | 3.6 | 3.6 | 175 MB |
| `kg_all` | KING | --kinship --degree 3 | 121.3 | 12.5 | 420 MB |
| `kg_all` | KING | --ibdseg --degree 4, dense markers | 403.6 | 34.4 | 844 MB |
| `kg_all` | PLINK 2 | --make-king-table, filter 0.0442 | 36.6 | 2.5 | 289 MB |
| `kg_all` | FastSparseGRM | whole pipeline (runPipeline_wrapper.R) | 1,050.6 | 101.4 | 2546 MB |

| data | program | pairs reported | parent and child pairs of the sample table found | pairs of one population | pairs of two populations |
|---|---|---:|---:|---:|---:|
| `kg_EUR` | saige_fast (SAIGE's matrix), cut-off 0.125 | 219 | 214 of 214 | 219 | 0 |
| `kg_EUR` | saige_fast (SAIGE's matrix), cut-off 0.05 | 225 | 214 of 214 | 225 | 0 |
| `kg_EUR` | GCTA, sparse 0.05 | 224 | 214 of 214 | 224 | 0 |
| `kg_EUR` | KING --kinship, third degree and closer | 222 | 214 of 214 | 222 | 0 |
| `kg_EUR` | KING --ibdseg, fourth degree and closer | 265 | 214 of 214 | 265 | 0 |
| `kg_EUR` | PLINK 2 --make-king-table, 0.0442 | 221 | 214 of 214 | 221 | 0 |
| `kg_all` | saige_fast (SAIGE's matrix), cut-off 0.125 | 214,825 | 1,206 of 1,206 | 47,691 | 167,134 |
| `kg_all` | saige_fast (SAIGE's matrix), cut-off 0.05 | 724,535 | 1,206 of 1,206 | 141,607 | 582,928 |
| `kg_all` | GCTA, sparse 0.05 | 842,411 | 1,206 of 1,206 | 165,242 | 677,169 |
| `kg_all` | KING --kinship, third degree and closer | 1,336 | 1,206 of 1,206 | 1,332 | 4 |
| `kg_all` | KING --ibdseg, fourth degree and closer | 5,794 | 1,206 of 1,206 | 5,121 | 673 |
| `kg_all` | PLINK 2 --make-king-table, 0.0442 | 1,328 | 1,206 of 1,206 | 1,326 | 2 |
| `kg_all` | FastSparseGRM (adjusted for ancestry) | 7,937 | 1,206 of 1,206 | 7,935 | 2 |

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

## 8. Steps 1 and 2 (against SAIGE 1.5.3)

**All numbers of this section are from simulated cohorts.** They support claims about time
and memory; the claim of identity with SAIGE rests on its example data and the bundled key
(VALIDATION.md, section 6).

Measured as above (CPU time is user plus system from `/usr/bin/time`), on the cloud machine
(AMD EPYC), both programs in SAIGE's image (`validation/bench_step12.sh`). Data: four cohorts
of 5,000 to 800,000 people made by `validation/synthetic/simulate.py` with one setting each
for everything but the size (one population, a fifth of the people in families of eight,
0.1% duplicates, 0.5% missing genotypes, 100,000 common markers of which 99,005 pass the
filters of the relationship matrix; two traits with half of their variance from 2,000 causal
markers, two covariates, 10% cases for the binary trait). The command, the numpy version and
the hashes of every cohort are in `validation/synthetic/cohorts.tsv`; anyone can make them
again and check the hashes. Step 2 tests all 100,000 markers with the model just fitted,
without leaving chromosomes out. SAIGE is held to one thread through the environment except
where its threads are named; its step 2 always ran on one thread, because with `--nThreads=8`
it ended without a result file at 50,000 people.

**Machines.** Up to 50,000 people both programs ran one after the other in one container
(8 cores, Zen 3), so their ratios are clean. At 400,000 and 800,000 people each program had
its own container of 32 cores, run at the same time, and the two landed on different
processor generations: at 400,000 saige_fast on Zen 4 and SAIGE on Zen 3, at 800,000 the
other way round. The same run differs by roughly ten per cent or more between the two, so
the ratios at these sizes lean towards whichever program had the newer processor; the two
sizes bracket the true ratio.

### Step 1, the null model

| People | Threads | Trait | SAIGE: CPU | wall | peak | saige_fast: CPU | wall | peak | CPU ratio |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 5,000 | 1 | quantitative | 569 s | 578 s | 0.46 GB | 112 s | 114 s | 0.14 GB | 5.1 |
| 5,000 | 1 | binary | 175 s | 178 s | 0.47 GB | 33 s | 34 s | 0.14 GB | 5.3 |
| 50,000 | 8 | quantitative | 2.16 h | 18 min | 1.7 GB | 0.48 h | 4.3 min | 2.5 GB | 4.5 |
| 50,000 | 8 | binary | 1.17 h | 10 min | 1.7 GB | 0.26 h | 2.3 min | 2.5 GB | 4.6 |
| 400,000 | 32 | quantitative | 42.5 h | 92 min | 12.3 GB | 7.4 h | 19 min | 19.7 GB | 5.8 * |
| 400,000 | 32 | binary | 22.1 h | 52 min | 12.3 GB | 3.5 h | 10 min | 19.7 GB | 6.2 * |
| 800,000 | 32 | quantitative | 80.8 h | 2 h 52 min | 24.2 GB | 24.5 h | 58 min | 39.4 GB | 3.3 * |
| 800,000 | 32 | binary | 56.8 h | 2 h 6 min | 24.3 GB | 15.9 h | 37 min | 39.4 GB | 3.6 * |

\* Different processors, see "Machines". At 5,000 people the uncompressed model streams
and both variance ratio files matched. With 8 threads at 5,000 people saige_fast took 38 s
and 12 s of wall time with the same files. For the larger cohorts SAIGE used several
threads and the full-matrix models were left out of the comparison. At 50,000 people
one variance ratio was 1.28226735 in SAIGE with 8 threads and 1.28226734 in saige_fast
([validation, section 6](VALIDATION.md#6-steps-1-and-2-saige-153)).

**Memory.** saige_fast on several threads holds a second copy of the packed genotypes (one
piece per thread), so it needs more memory than SAIGE at scale: about 1.6 times as much at
400,000 and 800,000 people. On one thread it needs a third of SAIGE's.

### Step 2, the single-variant tests (100,000 tests)

| People | Trait | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | saige_fast, more threads: CPU | wall | peak |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5,000 | quantitative | 21.5 s | 22 s | 0.38 GB | 9.6 s | 12 s | 10.3 s (8) | 3.4 s | 0.04 GB |
| 5,000 | binary | 27.7 s | 28 s | 0.40 GB | 14.4 s | 19 s | 15.1 s (8) | 4.4 s | 0.04 GB |
| 50,000 | quantitative | 109 s | 111 s | 0.40 GB | 89 s | 94 s | 91 s (8) | 14 s | 0.13 GB |
| 50,000 | binary | 157 s | 159 s | 0.43 GB | 127 s | 133 s | 128 s (8) | 23 s | 0.14 GB |
| 400,000 | quantitative | 935 s | 16 min | 0.57 GB | | | 678 s (32) | 27 s | 2.1 GB |
| 400,000 | binary | 1,176 s | 20 min | 0.89 GB | | | 717 s (32) | 36 s | 2.1 GB |
| 800,000 | quantitative | 1,456 s | 25 min | 0.73 GB | | | 2,582 s (32) | 112 s | 3.6 GB |
| 800,000 | binary | 1,766 s | 30 min | 1.44 GB | | | 2,426 s (32) | 113 s | 3.7 GB |

At every size step 2 of saige_fast with SAIGE's own model gave SAIGE's result file byte for
byte (at 50,000 on one thread, at 400,000 and 800,000 on 32 threads). At 400,000 and 800,000
saige_fast was not run on one thread, and SAIGE ran on the other processor (see
"Machines"): those rows show wall time against wall time, not CPU against CPU.

### Step 2 on the other genotype formats

**Simulated cohorts**, as everything in this section. The cohorts of 400,000 and 800,000
people of `validation/synthetic/cohorts.tsv` were written in the other formats with
`validation/synthetic/make_formats.sh` (PLINK 2 2.0.0-a.7.8 for the PLINK 2 fileset, the
BGEN file with 8 bits and zlib, and the VCF file with `GT`; bgenix 1.1.7 for the BGEN index;
bcftools 1.25 for the CSI index; the SAV file from the VCF with savvy 2.2.0 of SAIGE's
image). The PLINK, PGEN and BGEN files hold the 100,000 markers; the VCF and SAV files hold
5,000 of them (drawn with `--thin-count 5000 --seed 1` of PLINK 2), so their rows are not
comparable with the other three. The hashes of the genotype files of every cohort are in
`validation/synthetic/cohorts_formats.tsv`.

Measured with `validation/bench_formats.sh`: one tool, one format and one model per run,
timed alone with `/usr/bin/time`, the two tools in separate containers of SAIGE's image.
Every marker is tested with SAIGE's model of the cohort, without leaving chromosomes out
(`--LOCO=FALSE --minMAF=0 --minMAC=0.5`; `--vcfField=GT` for VCF and SAV). SAIGE runs on one
thread, as everywhere in step 2; saige_fast on one thread and on several. Because the two
tools ran in separate containers, they can land on different processors (see "Machines").

| People | Trait | Format | Markers | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | saige_fast, more threads: CPU | wall | peak | Result file |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | quantitative | PLINK | 100,000 | 934 s | 958 s | 0.54 GB | 691 s | 706 s | 785 s (32) | 32.5 s | 1.65 GB | same bytes |
| 400,000 | quantitative | PGEN | 100,000 | 1,016 s | 1,044 s | 0.52 GB | 793 s | 808 s | 923 s (32) | 39.9 s | 1.66 GB | same bytes |
| 400,000 | quantitative | BGEN | 100,000 | 1,200 s | 1,236 s | 0.49 GB | 984 s | 1,003 s | 1,411 s (32) | 56.6 s | 1.76 GB | same bytes |
| 400,000 | quantitative | VCF | 5,000 | 936 s | 962 s | 0.59 GB | 124 s | 127 s | 172 s (32) | 17.6 s | 2.34 GB | same bytes |
| 400,000 | quantitative | SAV | 5,000 | 761 s | 784 s | 0.59 GB | 69.2 s | 71.6 s | 120 s (32) | 18.4 s | 2.07 GB | same bytes |
| 400,000 | binary | PLINK | 100,000 | 1,101 s | 1,129 s | 0.86 GB | 787 s | 803 s | 938 s (32) | 46.4 s | 1.91 GB | same bytes |
| 400,000 | binary | PGEN | 100,000 | 1,180 s | 1,213 s | 0.81 GB | 949 s | 966 s | 1,713 s (32) | 77.3 s | 2.05 GB | same bytes |
| 400,000 | binary | BGEN | 100,000 | 1,470 s | 1,508 s | 0.87 GB | 1,159 s | 1,181 s | 2,049 s (32) | 83.7 s | 2.10 GB | same bytes |
| 400,000 | binary | VCF | 5,000 | 860 s | 883 s | 0.87 GB | 133 s | 137 s | 181 s (32) | 20.2 s | 2.59 GB | same bytes |
| 400,000 | binary | SAV | 5,000 | 689 s | 707 s | 0.87 GB | 75.1 s | 77.3 s | 140 s (32) | 22.5 s | 2.32 GB | same bytes |
| 800,000 | quantitative | PLINK | 100,000 | 1,960 s | 2,008 s | 0.69 GB | 1,203 s | 1,228 s | 2,216 s (32) | 85.2 s | 3.32 GB | same bytes |
| 800,000 | quantitative | PGEN | 100,000 | 1,894 s | 1,955 s | 0.70 GB | 1,608 s | 1,641 s | 2,412 s (32) | 111 s | 3.35 GB | same bytes |
| 800,000 | quantitative | BGEN | 100,000 | 2,616 s | 2,681 s | 0.66 GB | 1,935 s | 1,983 s | 3,007 s (32) | 127 s | 3.52 GB | same bytes |
| 800,000 | quantitative | VCF | 5,000 | 2,664 s | 2,725 s | 0.84 GB | 264 s | 270 s | 385 s (32) | 33.7 s | 4.47 GB | same bytes |
| 800,000 | quantitative | SAV | 5,000 | 2,742 s | 2,806 s | 0.84 GB | 150 s | 154 s | 307 s (32) | 38.6 s | 4.01 GB | same bytes |
| 800,000 | binary | PLINK | 100,000 | 2,320 s | 2,376 s | 1.37 GB | 1,302 s | 1,330 s | 2,316 s (32) | 96.1 s | 3.75 GB | same bytes |
| 800,000 | binary | PGEN | 100,000 | 2,244 s | 2,297 s | 1.39 GB | 1,870 s | 1,909 s | 3,859 s (32) | 175 s | 4.13 GB | same bytes |
| 800,000 | binary | BGEN | 100,000 | 2,933 s | 3,003 s | 1.36 GB | 1,952 s | 2,002 s | 3,716 s (32) | 156 s | 4.23 GB | same bytes |
| 800,000 | binary | VCF | 5,000 | 2,335 s | 2,377 s | 1.32 GB | 285 s | 293 s | 484 s (32) | 40.9 s | 5.00 GB | same bytes |
| 800,000 | binary | SAV | 5,000 | 2,575 s | 2,624 s | 1.32 GB | 165 s | 170 s | 357 s (32) | 43.8 s | 4.53 GB | same bytes |

In all 20 rows the result file of saige_fast is SAIGE's byte for byte, on one thread and on
32. All runs landed on the same processor generation (Zen 3) except saige_fast on the PLINK
fileset of 800,000 people (Zen 4), so that row's ratio leans towards saige_fast. On one
thread saige_fast needs 1.2 to 1.4 times less CPU time than SAIGE for PLINK, PGEN and BGEN
at 400,000 people and 1.2 to 1.5 times less at 800,000 (1.6 to 1.8 for the PLINK row on the
newer processor): there the time is the tests, which are the same arithmetic. For VCF it is
6.5 to 10 times less and for SAV 9 to 18 times less, because SAIGE spends most of its time
reading these two formats. With 32 threads the wall time is 13 to 30 times shorter than
SAIGE's for PLINK, PGEN and BGEN, 44 to 81 times for VCF and 31 to 73 times for SAV. The 32
threads together use 1.1 to 2.2 times the CPU time of one thread (they share the memory
bandwidth of the machine). Peak memory on one thread is 0.36 to 0.75 GB, at or below
SAIGE's; with 32 threads it is 1.7 to 5.2 GB, 2.2 to 5.4 times SAIGE's (each thread holds
the markers of its part of a batch as one 8-byte value per person).

What the threads can do differs by format, whatever the numbers: for BGEN the threads
decompress and decode the markers; for PGEN one thread reads the records in order and the threads decode them; for VCF one thread cuts the
file into records, the columns of the samples are parsed on the worker threads and the BGZF
blocks are inflated ahead in parallel; for SAV the zstd frames are decoded in order and the
vectors of a record are expanded in the workers.

### Step 1 with a sparse relationship matrix, 50,000 people

The matrix of `createSparseGRM` of the same cohort (19,054 related pairs above 0.125), one
thread each, the two programs one after the other in one container:

| | SAIGE: CPU s | wall s | peak GB | saige_fast: CPU s | wall s | peak GB | CPU ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Quantitative | 81.1 | 82.3 | 1.68 | 12.7 | 13.1 | 1.36 | 6.4 |
| Binary | 81.5 | 82.8 | 1.67 | 13.0 | 14.0 | 1.36 | 6.3 |

The models and the variance ratios are SAIGE's byte for byte. This route is cheap in both
programs: most of what remains is reading the fileset, which both do because the variance
ratios need its markers.

### Step 2 with a sparse relationship matrix

The 100,000 markers of the cohort tested with the sparse matrix of `createSparseGRM`
(`--sparseGRMFile`, `--LOCO=FALSE --minMAF=0 --minMAC=0.5`), with three kinds of model, each
for both traits:

* **sparse fit:** a model fitted by SAIGE on the sparse matrix (`--useSparseGRMtoFitNULL=TRUE
  --skipVarianceRatioEstimation=TRUE`), without a variance ratio file;
* **full fit:** the model fitted on the full matrix, with the variance ratio file that has
  the rows `sparse` (`--useSparseGRMforVarRatio=TRUE`);
* **fast test:** the same with `--is_fastTest=TRUE`: every marker is tested without the
  matrix first, and again with it when its p-value is below 0.05.

Every marker of the first two kinds is solved with the sparse covariance matrix by
conjugate gradients, the most of the time in both programs. SAIGE runs on one thread.

**50,000 people**, both programs one after the other in one container (8 cores, Zen 3):

| Model | Trait | SAIGE: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 8 threads: CPU | wall | CPU ratio, 1 thread |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sparse fit | quantitative | 291 s | 297 s | 0.39 GB | 188 s | 195 s | 0.07 GB | 190 s | 29.8 s | 1.5 |
| sparse fit | binary | 273 s | 278 s | 0.40 GB | 206 s | 215 s | 0.07 GB | 209 s | 36.1 s | 1.3 |
| full fit | quantitative | 242 s | 248 s | 0.39 GB | 140 s | 146 s | 0.07 GB | 141 s | 23.1 s | 1.7 |
| full fit | binary | 251 s | 257 s | 0.39 GB | 161 s | 169 s | 0.07 GB | 166 s | 30.3 s | 1.6 |
| fast test | quantitative | 112 s | 112 s | 0.39 GB | 68 s | 72 s | 0.07 GB | 70 s | 13.1 s | 1.6 |
| fast test | binary | 197 s | 201 s | 0.39 GB | 166 s | 174 s | 0.07 GB | 166 s | 32.4 s | 1.2 |

All 12 result files of saige_fast are SAIGE's byte for byte. saige_fast needs 1.2 to 1.7
times less CPU time on one thread for the same sums in the same order, and with 8 threads the wall
time is 6 to 11 times shorter than SAIGE's. Peak memory is a fifth of SAIGE's.

**400,000 and 800,000 people**, each program in containers of its own (SAIGE and
saige_fast on one thread in containers of 2 cores, saige_fast on 32 threads in one of 32
cores); the sparse matrices were made by `saige_fast createSparseGRM` (the same bytes as
SAIGE's script), the models by SAIGE (the variance ratios with the rows `sparse` on 32
threads, `--skipModelFitting=TRUE` on the full-matrix models of section "Step 1"):

| People | Model | Trait | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 32 threads: CPU | wall | peak | Result file |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | sparse fit | quantitative | 2,523 s | 2,570 s | 0.63 GB | 1,674 s | 1,702 s | 0.39 GB | 1,628 s | 61.4 s | 1.34 GB | same bytes |
| 400,000 | sparse fit | binary | 2,514 s | 2,557 s | 0.91 GB | 1,799 s | 1,829 s | 0.39 GB | 1,949 s | 87.4 s | 1.56 GB | same bytes |
| 400,000 | full fit | quantitative | 2,263 s | 2,301 s | 0.63 GB | 1,420 s | 1,444 s | 0.38 GB | 1,898 s | 75.3 s | 1.34 GB | same bytes |
| 400,000 | full fit | binary | 2,306 s | 2,345 s | 0.90 GB | 1,290 s | 1,311 s | 0.38 GB | 1,593 s | 68.8 s | 1.55 GB | same bytes |
| 400,000 | fast test | quantitative | 909 s | 924 s | 0.63 GB | 570 s | 579 s | 0.39 GB | 532 s | 21.3 s | 1.64 GB | same bytes |
| 400,000 | fast test | binary | 1,275 s | 1,296 s | 0.90 GB | 871 s | 886 s | 0.40 GB | 868 s | 51.7 s | 1.90 GB | same bytes |
| 800,000 | sparse fit | quantitative | 6,643 s | 6,790 s | 0.94 GB | 5,249 s | 5,347 s | 0.76 GB | 8,429 s | 337 s | 2.68 GB | same bytes |
| 800,000 | sparse fit | binary | 5,593 s | 5,714 s | 1.44 GB | 4,366 s | 4,448 s | 0.78 GB | 4,309 s | 188 s | 3.05 GB | same bytes |
| 800,000 | full fit | quantitative | 6,786 s | 6,937 s | 0.88 GB | 5,025 s | 5,125 s | 0.72 GB | 5,209 s | 217 s | 2.69 GB | same bytes |
| 800,000 | full fit | binary | 5,718 s | 5,835 s | 1.29 GB | 4,383 s | 4,468 s | 0.74 GB | 5,723 s | 234 s | 2.96 GB | same bytes |
| 800,000 | fast test | quantitative | 1,929 s | 1,975 s | 0.88 GB | 1,281 s | 1,307 s | 0.75 GB | 1,142 s | 46.5 s | 3.31 GB | same bytes |
| 800,000 | fast test | binary | 2,292 s | 2,336 s | 1.29 GB | 1,749 s | 1,788 s | 0.76 GB | 2,221 s | 107 s | 3.78 GB | same bytes |

All 24 result files of saige_fast are SAIGE's byte for byte, on one thread and on 32. SAIGE
and saige_fast on one thread ran on AMD Zen 3 (family 25, model 1), saige_fast on 32 threads
on AMD Zen 4 (family 25, model 17). On one thread saige_fast needs 1.4 to 1.8 times less CPU
time than SAIGE at 400,000 people and 1.3 to 1.5 times less at 800,000, for the same solves
in the same order. On 32 threads its wall time is 20 to 43 times shorter than SAIGE's on one
thread: 21 seconds to 6 minutes where SAIGE needs 15 minutes to 2 hours. Its CPU time on 32 threads is
0.9 to 1.6 times its CPU time on one thread (another processor, and threads that wait for
each other). Peak memory on one thread is 0.4 to 0.9 of SAIGE's; on 32 threads it is 1.3 to
3.8 GB, 1.7 to 3.8 times SAIGE's, because every thread holds its own vectors over all
samples.

### Step 1 with the sparse variance ratios, 400,000 people

`saige_fast fitNULLGLMM --useSparseGRMforVarRatio=TRUE` with the sparse matrix above, on 32
threads in a container of 32 cores (Zen 3): the whole step 1, the fit with the full matrix and
the variance ratios with both matrices.

| Trait | CPU | wall | peak |
|---|---:|---:|---:|
| quantitative | 9.8 h | 24.9 min | 18.9 GB |
| binary | 5.2 h | 13.7 min | 18.9 GB |

SAIGE was not run this way at this size. Its parts, on 32 threads: the fit with the full
matrix took 92 and 52 minutes (section "Step 1", Zen 3), and the variance ratios alone with
the rows `sparse` (`--skipModelFitting=TRUE` on those models, Zen 4) another 21 and 16 minutes
(6.6 and 3.6 CPU hours, 12.0 and 11.5 GB). The ratios of the two programs agree to four
digits (1.62156 against 1.62163 for the rows `sparse` of the quantitative trait) and not more,
because SAIGE's models here come from its 32 threads, which give another model than one
thread (section "Step 1"); at the sizes where SAIGE ran on one thread the files are the same
bytes (VALIDATION.md, section 6).

### The set tests of SAIGE-GENE+, 400,000 and 800,000 people

Cohorts with a sequencing spectrum (`validation/synthetic/simulate.py --m 50000 --spectrum
sequencing --missing 0.005 --related 0.2`) with the sample IDs of the cohorts above, so that
their models apply, and 500 genes made by `validation/synthetic/make_groups.py` (484 of them
hold markers; of the 50,000 markers about 18,000 fall in the genes and pass the filters). Options: `--LOCO=FALSE --annotation_in_groupTest=lof,missense:lof,missense:lof:synonymous
--maxMAF_in_groupTest=0.0001,0.001,0.01`; the models are the full-matrix models of the
previous section, whose variance ratio files have the rows `sparse`, and SKAT-O is also run
with the sparse matrix. Each program in containers of its own: SAIGE and saige_fast on one
thread in containers of 2 cores, saige_fast on 32 threads in containers of 32 cores. The
numbers of saige_fast are those of 0.6.1.

| People | Test | Trait | Sparse matrix | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 32 threads: CPU | wall | peak | Files |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | BURDEN | quantitative | no | 187 s | 200 s | 0.62 GB | 15 s | 15 s | 0.37 GB | 40 s | 9 s | 0.97 GB | same bytes |
| 400,000 | BURDEN | binary | no | 206 s | 212 s | 0.88 GB | 30 s | 31 s | 0.39 GB | 43 s | 9 s | 1.15 GB | same bytes |
| 400,000 | SKAT-O | quantitative | no | 936 s | 960 s | 2.19 GB | 685 s | 696 s | 0.65 GB | 862 s | 63 s | 2.72 GB | same bytes |
| 400,000 | SKAT-O | binary | no | 1,145 s | 1,170 s | 2.33 GB | 749 s | 762 s | 0.65 GB | 936 s | 64 s | 2.85 GB | same bytes |
| 400,000 | SKAT-O | quantitative | yes | 1,039 s | 1,062 s | 2.24 GB | 688 s | 701 s | 0.68 GB | 959 s | 74 s | 3.26 GB | same bytes |
| 400,000 | SKAT-O | binary | yes | 1,450 s | 1,495 s | 2.40 GB | 758 s | 771 s | 0.69 GB | 1,115 s | 90 s | 3.40 GB | same bytes |
| 800,000 | BURDEN | quantitative | no | 414 s | 430 s | 0.81 GB | 28 s | 29 s | 0.74 GB | 52 s | 14 s | 1.90 GB | same bytes |
| 800,000 | BURDEN | binary | no | 449 s | 463 s | 1.42 GB | 37 s | 38 s | 0.76 GB | 59 s | 15 s | 2.21 GB | same bytes |
| 800,000 | SKAT-O | quantitative | no | 1,524 s | 1,559 s | 3.85 GB | 895 s | 910 s | 1.31 GB | 1,523 s | 113 s | 5.23 GB | same bytes |
| 800,000 | SKAT-O | binary | no | 1,801 s | 1,852 s | 4.23 GB | 1,037 s | 1,054 s | 1.32 GB | 1,577 s | 120 s | 5.55 GB | same bytes |
| 800,000 | SKAT-O | quantitative | yes | 1,402 s | 1,431 s | 3.92 GB | 951 s | 968 s | 1.39 GB | 1,573 s | 132 s | 6.26 GB | same bytes |
| 800,000 | SKAT-O | binary | yes | 1,737 s | 1,772 s | 4.15 GB | 1,128 s | 1,148 s | 1.39 GB | 1,695 s | 146 s | 6.56 GB | same bytes |

Every file of saige_fast (the region file, `.singleAssoc.txt` for SKAT-O, `.index`) is
SAIGE's byte for byte, on one thread and on 32. All runs of saige_fast and most of SAIGE's
were on AMD Zen 3 (family 25, model 1); the others: SAIGE's 400,000 BURDEN runs on AMD Zen 4
(family 25, model 17) and its 400,000 binary SKAT-O with the sparse matrix on Intel (family
6, model 85).

On one thread saige_fast needs 7 to 15 times less CPU time than SAIGE for BURDEN and 1.4 to
1.9 times less for SKAT-O (the ratios at 400,000 people lean towards SAIGE for BURDEN, which
it ran on the newer Zen 4, and away from it for binary SKAT-O with the sparse matrix, which it
ran on Intel), and a third of its memory for SKAT-O. On 32 threads BURDEN takes 9 to 15 s,
23 to 32 times less wall time than SAIGE on one thread, and SKAT-O 1 to 2.4 minutes, 11 to
18 times less.

Since 0.6.1 the markers of a region run on the threads: they are taken from the file in
SAIGE's order on one thread, read, decoded, filtered, weighted and tested on the others, and
taken back in the order of the markers, where every sum over the markers is made as before.
The pseudo-markers of the ultra-rare variants and the BURDEN tests of the cells run on the
threads in the same way. A PLINK marker is counted through a table of its bytes and decoded
over its carriers only, which is most of the gain on one thread. A run with timers (400,000
people, binary trait, AMD Zen 3, 32 cores; wall time of each step):

| Step | BURDEN, 1 thread | BURDEN, 32 threads | SKAT-O (first 120 genes), 1 thread | 32 threads |
|---|---:|---:|---:|---:|
| The markers: taken from the file, read, decoded and tested on the threads, added to the sets in order | 6.3 s | 2.2 s | 27.3 s | 3.2 s |
| The columns of the cells over all people (made and zeroed on the threads) | 2.1 s | 1.1 s | 0.7 s | 0.3 s |
| The pseudo-markers of the ultra-rare variants | 5.2 s | 1.7 s | 7.3 s | 1.5 s |
| The covariance of the markers | – | – | 48.7 s | 6.7 s |
| The SKAT-O p-values | – | – | 109.2 s | 7.7 s |
| The BURDEN tests of the cells and their text | 5.2 s | 3.1 s | – | – |
| Model, group file, writing | 1.4 s | 1.1 s | 0.9 s | 1.3 s |
| **Wall** | **20.0 s** | **9.1 s** | **194 s** | **20.6 s** |
| Wall in 0.6.0 (32 threads in a container of 16 cores) | 144 s | 140 s | 244 s | 96 s |

What still runs on one thread: the regions come one after the other, and within a region the
sums over its markers, its text, and the cells, of which there are at most as many as
annotations times cut-offs (9 here). On 32 threads BURDEN used about 4 cores' worth of CPU
time and SKAT-O 12 to 15. The threads also hold more at once: on 32 threads the peak memory
of BURDEN is 2.6 to 2.9 times that of 0.6.0 (up to 2.2 GB at 800,000 people) and that of
SKAT-O 1.1 to 1.4 times (up to 6.6 GB).

**SAIGE on AMD Zen 4.** SAIGE's SKAT-O crashed with a segmentation fault in 7 of 7 runs at
400,000 and 800,000 people on AMD Zen 4 (family 25, model 17), in OpenBLAS's
`dgemm_kernel_HASWELL` under `OPENBLAS_CORETYPE=Haswell` (the setting that holds SAIGE's
results to the answer key), and in none of its runs on other processors. Whether it crashes
there without that setting was not tested. SAIGE's SKAT-O also writes scratch files of about
300 MB beside its output (`_P1Mat_Chunk_*.bin`), which saige_fast does not write.

### The Firth estimate, 400,000 and 800,000 people

The binary trait of the cohorts of "Step 2, the single-variant tests" with its full-matrix
model, `--LOCO=FALSE --is_Firth_beta=TRUE`: the first 8,000 markers at the default cut-off
(0.01; 65 and 70 markers get the estimate), the first 1,000 markers with
`--pCutoffforFirth=1` (every marker gets it), and at 400,000 people BURDEN on the cohort of
the set tests (4,506 rows, 34 of them at p ≤ 0.01). Each program in a container of its own,
under `/usr/bin/time`, with the inputs copied to local disk first: SAIGE and saige_fast on one
thread in containers of 2 cores, saige_fast on 32 threads in containers of 32 cores.

| People | Run | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 32 threads: CPU | wall | peak | Files |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | 8,000 markers, default cut-off | 109 s | 111 s | 0.88 GB | 68 s | 69 s | 0.41 GB | 110 s | 7.7 s | 2.22 GB | same bytes |
| 400,000 | 1,000 markers, all fitted | 98 s | 99 s | 0.88 GB | 79 s | 81 s | 0.39 GB | 248 s | 11.3 s | 2.60 GB | same bytes |
| 400,000 | BURDEN, 484 genes | 256 s | 260 s | 0.87 GB | 24 s | 24 s | 0.39 GB | 46 s | 11.7 s | 1.14 GB | same bytes |
| 800,000 | 8,000 markers, default cut-off | 185 s | 189 s | 1.42 GB | 129 s | 132 s | 0.81 GB | 281 s | 15.0 s | 4.24 GB | same bytes |
| 800,000 | 1,000 markers, all fitted | 170 s | 173 s | 1.42 GB | 161 s | 164 s | 0.76 GB | 470 s | 18.9 s | 5.03 GB | same bytes |

All runs on AMD Zen 3 (family 25, model 1); saige_fast 0.7.0 with fast_core 0.23.0. Every file
is SAIGE's (the result file and the `.index`), and so is the count line of the single-variant
runs. BURDEN runs on the threads of 0.6.1: the estimate of a marker or of a cell is made where
its p-value is, on a worker thread; a build of 0.7.0 on 0.6.0 took 123 s on one thread and
144 s on 32.

**A fit costs about what it costs SAIGE.** From the two kinds of run above, one fit takes
saige_fast about 0.07 s on one thread at 400,000 people against about 0.09 s for SAIGE, and
0.15 s for both at 800,000; a run with timers gives 0.09 s for a fit of 6 or 7 steps at
400,000. In the QR decomposition of each step OpenBLAS's `dnrm2` sums its squares on the x87
unit in 80-bit arithmetic; fast_core 0.23.0 runs that sum on the processor's x87 unit as
well (0.3 ms for 400,000 numbers), with the same bits as its portable integer version, which
took 17 ms and made a fit about three times slower than SAIGE's in the first build of 0.7.0
(0.25 s). With every marker fitted saige_fast now needs a little less CPU time than SAIGE
on one thread, and 11 to 19 s on 32 threads where SAIGE needs 99 to 173 s. At the default
cut-off, where about one marker in a hundred gets the estimate, the fits hardly matter.

### Conditioning on markers, 400,000 and 800,000 people

The cohorts of "Step 2, the single-variant tests" with their full-matrix models,
`--LOCO=FALSE --minMAF=0 --minMAC=0.5`, the first 4,000 markers, conditioned on the first
causal marker of the trait among them (1 marker) and on the first five (5 markers), binary
and quantitative. To reach the rows that saige_fast corrects (SAIGE_NOTES.md, 14.2), which
need markers of the exact test, also the first 4,000 markers of the cohorts with a
sequencing spectrum of "The set tests of SAIGE-GENE+" (the binary trait, conditioned on the
marker of largest minor allele count among them and on the five largest). Each program in a
container of its own, under `/usr/bin/time`, with the inputs copied to local disk first:
SAIGE and saige_fast on one thread in containers of 2 cores, saige_fast on 32 threads in
containers of 32 cores. CPU is user plus system time.

| People | Markers | Trait | Conditioning markers | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 32 threads: CPU | wall | peak | Files |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | common | binary | 1 | 74 s | 75 s | 0.88 GB | 50 s | 51 s | 0.40 GB | 125 s | 6.5 s | 1.97 GB | same bytes |
| 400,000 | common | binary | 5 | 82 s | 82 s | 0.88 GB | 53 s | 54 s | 0.41 GB | 132 s | 6.4 s | 1.98 GB | same bytes |
| 400,000 | common | quantitative | 1 | 58 s | 60 s | 0.53 GB | 39 s | 40 s | 0.40 GB | 106 s | 6.0 s | 1.92 GB | same bytes |
| 400,000 | common | quantitative | 5 | 64 s | 64 s | 0.58 GB | 46 s | 47 s | 0.41 GB | 133 s | 6.1 s | 1.94 GB | same bytes |
| 800,000 | common | binary | 1 | 143 s | 146 s | 1.42 GB | 82 s | 84 s | 0.77 GB | 293 s | 13.8 s | 3.90 GB | same bytes |
| 800,000 | common | binary | 5 | 151 s | 153 s | 1.42 GB | 102 s | 103 s | 0.81 GB | 329 s | 14.0 s | 3.96 GB | same bytes |
| 800,000 | common | quantitative | 1 | 117 s | 120 s | 0.73 GB | 70 s | 72 s | 0.75 GB | 274 s | 12.5 s | 3.84 GB | same bytes |
| 800,000 | common | quantitative | 5 | 120 s | 121 s | 0.82 GB | 83 s | 84 s | 0.81 GB | 318 s | 13.4 s | 3.90 GB | same bytes |
| 400,000 | rare | binary | 1 | 54 s | 54 s | 0.89 GB | 15 s | 15 s | 0.39 GB | 44 s | 3.2 s | 1.84 GB | same bytes except 4 corrected rows |
| 400,000 | rare | binary | 5 | 52 s | 53 s | 0.89 GB | 20 s | 20 s | 0.42 GB | 52 s | 3.4 s | 1.87 GB | same bytes except 4 corrected rows |
| 800,000 | rare | binary | 1 | 67 s | 68 s | 1.42 GB | 38 s | 39 s | 0.77 GB | 103 s | 6.5 s | 3.54 GB | same bytes except 6 corrected rows |
| 800,000 | rare | binary | 5 | 68 s | 69 s | 1.42 GB | 39 s | 39 s | 0.83 GB | 127 s | 6.7 s | 3.60 GB | same bytes except 5 corrected rows |

All runs on AMD Zen 3 (family 25, model 1); saige_fast 0.8.0. "Same bytes" is the result
file and the `.index`, on 1 and on 32 threads. In the runs on the cohorts with common markers
no row is corrected (none of their markers takes the exact test). On the cohorts with a
sequencing spectrum (2,519 to 2,623 markers pass the filters, about 140 of them with at most
four copies of the allele) 19 rows are corrected over the four runs, each announced by a line
`Note:`, and every other row and the `.index` are SAIGE's. 17 of the 19 corrected rows are
SAIGE's bytes too: there saige_fast's approximation does not converge (one or two copies of the allele)
and it prints the chi-squared p-value, which is what SAIGE printed as well; 2 (the marker with
three copies, at 800,000 people) differ. As in every PLINK run with conditioning (SAIGE_NOTES.md, 14.1), the row of the first marker of the fileset holds
the genotypes of the marker after the last conditioning marker, in both programs (at
400,000 people the row `s1` of the run with `s8` has the allele count of `s9`).

Conditioning adds little: going from 1 to 5 markers costs SAIGE 3 to 8 s and saige_fast 3 to
20 s on one thread, for the products of each marker with the matrices of the conditioning
markers. The rest is the score test, as without conditioning.

### The set tests conditioned on markers, 400,000 and 800,000 people

The cohorts with a sequencing spectrum and the 500 genes of "The set tests of SAIGE-GENE+",
with the same options and the full-matrix models, conditioned on the marker of largest minor
allele count among the markers of the genes (1 marker) and on the five largest (5 markers);
at 800,000 people only the 5 markers. Each program in a container of its own, under
`/usr/bin/time`, with the fileset copied to local disk first: SAIGE and saige_fast on one
thread in containers of 2 cores, saige_fast on 32 threads in containers of 32 cores. CPU is
user plus system time. saige_fast 0.9.0, AMD Zen 3 (family 25, model 1).
These simulated runs predate the `Phi_cond` correction of 0.11.0. The binary SKAT-O
comparisons below apply to 0.9.0.

SAIGE cannot run the quantitative SKAT-O test with conditioning on these group files: for a
cell of one marker it builds an identity matrix of order `Phi` (SAIGE_NOTES.md, 14.3), and 50
of the 378 such cells at 400,000 people (72 of 359 at 800,000) would need more than 1 TB. Its
run of the full group file was killed at the 19th region (630 GB) on a machine of the cloud.
So SAIGE ran quantitative SKAT-O on the group file without the regions that hold a cell of
one marker of order above 16,000 (2 GB): 346 of the 484 regions at 400,000 people, 353 at
800,000 (rows "SKAT-O, reduced"). saige_fast ran that file as well, and the full one.

| People | Test | Trait | Conditioning markers | SAIGE, 1 thread: CPU | wall | peak | saige_fast, 1 thread: CPU | wall | peak | saige_fast, 32 threads: CPU | wall | peak | Files |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 400,000 | BURDEN | binary | 1 | 259 s | 265 s | 0.87 GB | 32 s | 33 s | 0.39 GB | 52 s | 12 s | 1.12 GB | same bytes except 1 corrected test |
| 400,000 | BURDEN | binary | 5 | 253 s | 257 s | 0.89 GB | 41 s | 42 s | 0.39 GB | 58 s | 12 s | 1.20 GB | same bytes except 1 corrected test |
| 400,000 | BURDEN | quantitative | 1 | 257 s | 262 s | 0.65 GB | 20 s | 21 s | 0.38 GB | 41 s | 12 s | 1.16 GB | same bytes |
| 400,000 | BURDEN | quantitative | 5 | 237 s | 239 s | 0.66 GB | 28 s | 29 s | 0.38 GB | 41 s | 8 s | 1.11 GB | same bytes |
| 400,000 | SKAT-O | binary | 1 | 1,417 s | 1,442 s | 2.36 GB | 1,143 s | 1,164 s | 0.66 GB | 1,321 s | 90 s | 2.88 GB | same bytes except 22 corrected rows |
| 400,000 | SKAT-O | binary | 5 | 1,562 s | 1,594 s | 2.39 GB | 1,192 s | 1,213 s | 0.68 GB | 1,348 s | 92 s | 2.91 GB | same bytes except 22 corrected rows |
| 400,000 | SKAT-O, reduced | quantitative | 1 | 1,065 s | 1,083 s | 2.86 GB | 995 s | 1,013 s | 0.66 GB | 944 s | 64 s | 2.75 GB | same bytes except 149 corrected tests; `--exact`: same bytes |
| 400,000 | SKAT-O, reduced | quantitative | 5 | 1,020 s | 1,036 s | 2.87 GB | 860 s | 877 s | 0.68 GB | 956 s | 65 s | 2.77 GB | same bytes except 149 corrected tests; `--exact`: same bytes |
| 400,000 | SKAT-O | quantitative | 1 | – | – | – | – | – | – | 1,212 s | 83 s | 2.74 GB | SAIGE cannot run it; 378 corrected tests |
| 400,000 | SKAT-O | quantitative | 5 | – | – | – | – | – | – | 1,208 s | 82 s | 2.74 GB | SAIGE cannot run it; 378 corrected tests |
| 800,000 | BURDEN | binary | 5 | 423 s | 430 s | 1.42 GB | 66 s | 67 s | 0.76 GB | 121 s | 24 s | 2.21 GB | same bytes |
| 800,000 | BURDEN | quantitative | 5 | 440 s | 447 s | 0.85 GB | 54 s | 56 s | 0.75 GB | 99 s | 20 s | 2.09 GB | same bytes |
| 800,000 | SKAT-O | binary | 5 | 1,897 s | 1,932 s | 4.25 GB | 1,660 s | 1,690 s | 1.36 GB | 2,303 s | 176 s | 5.57 GB | same bytes except 37 corrected rows |
| 800,000 | SKAT-O, reduced | quantitative | 5 | 1,386 s | 1,417 s | 4.20 GB | 1,147 s | 1,167 s | 1.35 GB | 1,641 s | 119 s | 5.33 GB | same bytes except 134 corrected tests; `--exact`: same bytes |
| 800,000 | SKAT-O | quantitative | 5 | – | – | – | – | – | – | 2,098 s | 152 s | 5.30 GB | SAIGE cannot run it; 359 corrected tests |

"Same bytes" is the region file, `.singleAssoc.txt` and `.index`, on 1 and on 32 threads.
"Corrected" are the tests named by a line `Note:`: in the binary runs conditional saddlepoint
approximations from values SAIGE never set (SAIGE_NOTES.md, 14.2), in rows of
`.singleAssoc.txt` for SKAT-O (8 and 25 of them differ from SAIGE's lines; the others are
SAIGE's bytes too, where saige_fast's approximation does not converge and both print the
chi-squared p-value) and in one BURDEN test at 400,000 people (its line and the region's
Cauchy line); in the quantitative runs the BURDEN effect of SKAT-O tests of one marker (14.3).
Every line that differs is named by a line `Note:`, and every other line is SAIGE's. With
`--exact` the binary runs stop at the first corrected marker or BURDEN test with the start of
SAIGE's files, the quantitative runs on the reduced group file give SAIGE's files byte for
byte, and those on the full one stop at the first cell whose identity matrix would need
more than 64 GiB (`cannot allocate vector of size 586.6 Gb` at 400,000 people, `868.0 Gb` at
800,000). The group files have no weights, so the weight of the ultra-rare markers (14.3) is
not reached.

Against the runs without conditioning of the previous section, conditioning adds 5 to 35 %
to SAIGE's CPU time. saige_fast's BURDEN test
stays at 20 to 66 s on one thread; its SKAT-O test, whose time is the R code it reproduces
(the eigenvalues of each cell, done again for the conditional test), needs 0.75 to 0.95 of
SAIGE's CPU time on one thread, and 1.5 to 3 minutes on 32 threads where SAIGE needs 17 to
32 minutes.

### What this says

* **Step 1** is where the time of an analysis goes, and it grows with people times markers
  times iterations. saige_fast needs about 4.5 to 5 times less CPU time where the two ran on
  one machine, and between 3.3 and 6.2 times at 400,000 and 800,000 simulated people on
  different processors. The full-matrix model comparison covered 5,000 people only.
  At 800,000 people with 32 threads, saige_fast took 58 minutes against SAIGE's 2 hours 52
  for a quantitative trait, and 37 minutes against 2 hours 6 for a binary one.
* **Step 2** costs on one thread nearly what SAIGE's costs once the cohort is large (1.2
  times less CPU at 50,000 people): both programs spend the time on the same sums over the
  carriers of each marker, and SAIGE's C++ does that well. What saige_fast adds is that the
  tests run on many threads with the same result: two minutes at 800,000 people where SAIGE
  needs 25 to 30. On 32 threads it then uses more CPU time in total than SAIGE on one.
* **Memory** is the cost of the threads in step 1: 39 GB at 800,000 people against SAIGE's
  24 GB.
* Not measured: cohorts with more population structure, with linkage disequilibrium, or with
  many more markers in the relationship matrix; real biobank data.

### Called from R

`fitNULLGLMM_fast()` and `SPAGMMATtest_fast()` start the program and return nothing, as
SAIGE's functions do. On the bundled data set (240 people) step 1 took 0.3 to 0.5 s against
1.1 to 1.9 s for `SAIGE::fitNULLGLMM()`, and step 2 0.1 to 0.2 s against 2.1 to 4.8 s
(`validation/step12_from_r.R`); step 2 conditioned on two markers (its sixth case, 0.8.0)
under 0.1 s against 3.9 s. For real cohorts the times are those of the tables above.
