# Held-out set for conditioning in the single-variant tests of saige_fast (`--condition`, SAIGE 1.5.3 step 2)

Made by an independent reviewer before the port's sources, tests and validation were read. Synthetic data only.
The data and the null models are those of the Firth set (`../saige_fast_firth`): a cohort of 1503 people with families,
1800 rare markers on three chromosomes with hand-made edges, binary traits of 10 %, 3 % and 1.5 % cases, a quantitative trait,
17 null models (offset or fitted covariates, with and without leave-one-chromosome-out, no covariates, a model without offset,
the sparse matrix). Added here: lists of marker IDs and ranges (`scripts/make_extra.py`).

## What is in it

* `scripts/make_calls.py` (seed 20261213, reads `ex.markers.tsv`, a table of the cohort's markers): 154 calls, `calls.tsv`.
  * 136 compared calls, 7 refusals, 11 `--exact` calls (10 binary, 1 quantitative).
  * Number of conditioning markers: 1, 2, 3, 5, 10, 25 on three traits; 26 (refused).
  * Kinds of markers: common (MAC 1493), rare causal (MAC 7), an exact copy of a rare marker (strong LD with a tested marker, and
    the pair together), separated markers (carriers all cases), a marker carried by all cases, a marker with 15 % missing genotypes,
    carriers among controls only, monomorphic (both alleles), a singleton, a homozygote, a marker on another chromosome,
    markers on three chromosomes, one not in the file (alone and among others), the same marker twice, other orders, an empty list.
  * All 14 models; `--is_Firth_beta` with the default cut-off, 1, 0.2; the sparse matrix with and without `--is_fastTest`;
    `--minMAC`, `--minMAF`, `--SPAcutoff` 0.5, 1, 3, `--max_MAC_for_ER` 0, 2, 12, `--is_output_moreDetails`, `--is_noadjCov`,
    `--impute_method`, `--markers_per_chunk=1000`, `--maxMissing`; LOCO on and off.
  * Formats: PLINK 1, PLINK 2, VCF (in the file's order, in another order, on two chromosomes, `GT`), BGEN (SAIGE fails);
    include lists and ranges for PLINK 1 and VCF.
  * Refused: 26 markers (two traits), `--groupFile`, `--vcfFilters`, `--max_MAC_for_ER=20`, `--subSampleFile`, `--is_overwrite_output=FALSE`.
  * `--exact`: the same call with `--exact` and `--markers_per_chunk=1000`; SAIGE was run on it without `--exact`.
* `scripts/run_expected.py`, `job_expected.sh`, `gate.sh`: SAIGE 1.5.3 in the pinned image, one thread
  (`RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell`), only on AMD family 25 model 1 or family 23 model 49
  (the job stops on any other; 3 attempts of the first full run landed on Intel and AMD Zen 4 and were repeated).
* `scripts/build_manifest.py`: the manifest. **A call enters when SAIGE's two runs agree in exit status and files; if they differ only in
  some rows of `res.txt` (same header, same number of lines, same MarkerID per line) the call is kept and the MarkerIDs of those rows are
  written in column 9 as "SAIGE not repeatable".**
* `scripts/predict.py`: my prediction of the rows SAIGE's code leaves unset, from SAIGE's own result file (below).
* `scripts/run_port.py`, `scripts/compare.py`.

## What is compared (fixed before the manifest hash was posted)

* Exit status (zero or not); the set of files next to `--SAIGEOutputFile` (`res.txt`, `res.txt.index`); every file byte for byte.
* Rows of `res.txt` named in a `Note: marker <id>:` line of the port (standard error): listed and counted, and counted again
  when they have SAIGE's bytes anyway; they are compared with my prediction. A row SAIGE did not repeat that the port does not name is a difference.
* `--exact`: must exit non-zero iff a row is unset, keep what was written before, and write no unset row. Calls without such a row
  must be SAIGE's bytes. Refusals: non-zero exit only.
* Standard output and error are not compared.

Manifest SHA-256: `3762a77e8e7ac5f88e2781051e16765c082b4c8ff41c7188153f6ffb8503ee2b` (issue 86 of fast-genetics/skills, before the port was run).
All 154 calls entered: 0 excluded; 28 calls have 50 rows that SAIGE did not repeat; SAIGE itself stops (exit 1) in 18 calls
(monomorphic marker, marker not in the file, a marker on another chromosome than the file, BGEN x4 (empty table of markers),
VCF/PLINK with an include list or range that leaves out a conditioning marker, `--max_MAC_for_ER=20`, `--subSampleFile`).

## My prediction of the rows SAIGE's code leaves unset

In `getMarkerPval` the variables `m1`, `NAmu`, `NAsigma`, `gNA`, `gNB`, `muNA`, `muNB`, `tol1`, `p_iIndexComVecSize` are set only inside the
marker's own saddlepoint branch (own statistic above `SPAcutoff`, not NaN, not given to the exact test, which takes `MAC <= max_MAC_for_ER`).
The conditional approximation runs when `Tstat_c^2/var_c > SPAcutoff^2` for a binary trait. So a row is affected iff
`Tstat_c^2/var_c > SPAcutoff^2` and (`|Tstat|/sqrt(var)` is NaN or at most `SPAcutoff`, or `MAC <= max_MAC_for_ER`), with
`MAC = min(AC, 2N - AC)`. The rule is computed from SAIGE's file alone (`predict.py`), with the call's `--SPAcutoff` and `--max_MAC_for_ER`.

## Result of the first run (saige_fast static binary, SHA-256 f5e3dac3...2712, build 7bee4a7 as given to me)

* **154 of 154 calls identical, on 1 thread and on 8 threads.** No call differs in exit status (136 compared, 7 refused, 11 `--exact`).
  All files, including `.index` and the rows of the 18 stops, are SAIGE's bytes except the rows the port names.
* Processors: SAIGE (two full runs, the probe) AMD family 25 model 1; saige_fast AMD family 25 model 1.
* **Rows named in a Note: 2138 rows in 96 calls. My prediction: 2138 rows. The two sets are equal in every call: 0 named but not predicted,
  0 predicted but not named.** (Calls with unset rows have about 1 to 85 of about 1250 rows, 2 % in a typical call; the 85 is `--SPAcutoff=1`.)
* Of the 2138 named rows, 49 have SAIGE's bytes anyway. The 50 rows SAIGE itself did not repeat (45 in compared calls, 5 in `--exact`
  calls) are all among the named, and all among the predicted. So SAIGE's own two runs agree on about 98 % of the rows with unset values:
  what it reads is mostly deterministic stale memory, not random (the README says its values "changed between two runs"; true for 2 % of the rows here).
* Plausibility of the corrected values, 1 thread, sample of rows where the conditioning left statistic and variance unchanged (992 rows):
  port `|log10 p_c - log10 p|` median 0.54, 89 % within one order of magnitude of the unconditional p-value; SAIGE's values: median 1.13, 45 % within one.
  (The unconditional p of the rarest markers comes from the exact test, which differs from a saddlepoint p.) SAIGE's values in such rows are
  sometimes wild (for example `p.value_c` 1.4e-68 where the port has 0.017 and the normal approximation 0.035, call `F_sp_n5_b3_sp`).
  I did not recompute the saddlepoint approximation independently.
* `--exact`: 10 binary calls exit 1 at the first unset row (row 2 to 24 of about 1250), no row written, because the first chunk is unfinished;
  the quantitative `--exact` call is SAIGE's bytes (exit 0). Probe after the verdict (`calls_extra.tsv`, not in the manifest; an include
  list so that the first unset row (row 782) lies on chromosome 2, `--markers_per_chunk=1000`; SAIGE splits chunks at chromosome changes):
  the port exits 1 and keeps the chunk of chromosome 1, 413 rows, each equal to SAIGE's bytes, without any predicted row.
* Negative control: one digit of one row not named in a Note was changed in a copy of the port's result; `compare.py` reports the row.

## Missing or wrong in the port's documents

* Nothing found in AGENTS.md / README on the rule of the affected rows: the description (own test ran no approximation: the exact test, or
  a statistic at most the cut-off; conditional statistic above `SPAcutoff^2`) matches my prediction exactly on 96 calls.
* README: "two runs of SAIGE ... gave different values in such rows" is true of a few rows only (50 of the 2138 named rows); the claim "no rule" remains
  correct but SAIGE is mostly repeatable in them.
* README says 2 of 70 markers in SAIGE's example data; here about 2 % of the rows of a typical binary call.

## Run again

Container jobs (adapt `scripts/env.sh`): `job_data.sh`, `make_calls.py`, `job_expected.sh run1` and `run2` (SAIGE image), `job_manifest.sh`,
`job_port.sh`, `python3 scripts/compare.py manifest.tsv <port result> <expected root holding run1 and run2> [--list]`.

## The copy in this repository, and the results

The set is the reviewer's copy for committing, unchanged. In it the paths of the jobs on the
cloud volume are replaced by `$VOLDIR` and `$BINARY`. `expected/run1` holds SAIGE's files of
the first run. `expected/run2` holds only the files of the 28 calls where SAIGE's second run
differed (column 9 of the manifest). Every file under `expected/` is compressed with gzip
(level 9, without name or time; 34 MB of text become 12 MB): `gunzip -k -r expected` gives the
bytes back, and `python3 scripts/check_expected.py` checks that each file of `expected/run1`
decompresses to the SHA-256 the manifest records for it (274 files). `compare.py` reads both
runs for every call, so it needs the full `expected/` that `job_expected.sh run1` and `run2`
make. `manifest.tsv` is the file
whose SHA-256 is in `MANIFEST_SHA256.txt`. The data are not here: `scripts/job_data.sh` makes
them again.

`results/` was added. `first_t1.txt` and `first_t8.txt` are `compare.py manifest.tsv <port
result> <expected root> --list`, run on the port's files of the run above (saige_fast 0.8.0,
commit 7bee4a7) as the reviewer left them, with the scripts of this copy, on AMD family 25
model 1:

* **154 of 154 identical**, on 1 thread and on 8; the two files are the same.
* 96 calls name 2,138 rows, the same rows as the prediction in every call (per call:
  named, predicted, both). 49 of the named rows have SAIGE's bytes anyway. The 45 rows of the
  compared calls that SAIGE did not repeat are all named.
* **How common corrected rows are.** Every one of the 96 binary calls with conditioning and
  a result file has some: 2,138 of 100,498 rows (2.1 %), 0.24 % to 9.5 % per call, median
  2.1 %. The most are with `--SPAcutoff=0.5` (118 of 1,246 rows, `F_spa05`), `--SPAcutoff=1`
  (85) and `--max_MAC_for_ER=12` (58). These counts come from the list in `first_t1.txt`
  and the row counts of SAIGE's files in `expected/run1`.
