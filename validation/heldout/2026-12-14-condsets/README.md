# Held-out set for conditioning in the set tests of saige_fast (`--condition` with `--groupFile`, BURDEN and SKAT-O, SAIGE 1.5.3)

Made by an independent reviewer before the port's sources, tests and validation were read. Synthetic data only.
The cohort, the null models and the genotype files are those of the Firth and conditioning sets (1503 people with families, 1800 rare
markers with hand-made edges, 14 null models used here, PLINK 1 / PLINK 2 / VCF / BGEN). New here: group files with weights and genes
of one, two and three markers (`scripts/make_groups.py`).

## What is in it

* `scripts/make_calls.py` (seed 20261214, `ex.markers.tsv`): 151 calls, `calls.tsv`: 132 compared, 3 refusals, 16 `--exact`.
  * 1, 2, 3, 5, 10, 25 conditioning markers (26 refused), BURDEN and SKAT-O, binary and quantitative traits.
  * Markers: in the gene (rare, separated), outside it (common, rare), the exact copy of a rare marker (strong LD with a tested
    marker; the pair together), monomorphic, one marker on another chromosome, three chromosomes, absent, the same marker twice.
  * Models: 3 %, 1.5 % binary, no covariates, no offset, quantitative; the sparse matrix with and without `--is_fastTest`; Firth
    (`--pCutoffforFirth=1`); LOCO (chromosome 2). Formats: PLINK 1, PLINK 2, VCF (also out of the file's order, weights), BGEN (SAIGE fails).
  * Weights: group files with and without a weight line, `--weights_for_condition=1,2,3`, `--is_no_weight_in_groupTest`,
    `--weights.beta`, `--MACCutoff_to_CollapseUltraRare` 0, 30 (and the default 10).
  * Genes of one marker (MAC above 10), of one ultra-rare marker, of two and three markers; masks that leave one marker (`--maxMAF_in_groupTest`,
    `--maxMAC_in_groupTest`); annotation masks; chunks; `--is_single_in_groupTest=FALSE`; `--max_MAC_for_ER`; `--SPAcutoff`; `--is_noadjCov`.
  * `--exact`: 5 binary and 11 quantitative calls; SAIGE was run on them without `--exact`.
* `scripts/run_expected.py`, `job_expected.sh`, `gate.sh`: SAIGE 1.5.3 in the pinned image, one thread, only on AMD family 25 model 1 or family
  23 model 49 (both full runs: family 25 model 1).
* `scripts/build_manifest.py`: a call enters when SAIGE's two runs agree; if only some rows of `res.txt` or `res.txt.singleAssoc.txt` differ (same header,
  same keys) the call is kept and those rows are recorded in column 9 ("SAIGE not repeatable").
* `scripts/predict_sets.py`, `scripts/compare.py`.

## My prediction of the affected tests (from SAIGE's code and files, before the port was run)

1. **Unset values of the conditional saddlepoint approximation** (binary): as in the single-variant review, for the rows of `.singleAssoc.txt`
   (`Tstat_c^2/var_c > SPAcutoff^2` and the marker's own test ran no approximation: `|Tstat|/sqrt(var)` at most `SPAcutoff` or `MAC <= max_MAC_for_ER`); the same rule for a
   BURDEN cell (`--r.corr=1`), made as a marker of the summed genotypes (the region file has no `Tstat`; approximated with BETA/SE).
2. **Weight of the ultra-rare pseudo-marker** (`double w0;` declared in the ultra-rare block of `mainRegionInCPP` and set only without a weight line):
   every SKAT-O cell of a weighted group file with `Number_ultra_rare > 0`, and the Cauchy line of its gene.
3. **One-marker quantitative SKAT-O** (`Phi_cond = wadjVarSMat_cond[tempPos, tempPos]` without `drop = FALSE` becomes a number; `sum(diag(number))` is
   `floor(number)`): quantitative, `--r.corr=0`, cells with `Number_rare + (Number_ultra_rare > 0) == 1`.

## What is compared (fixed before the manifest hash was posted)

* Exit status; the set of files (`res.txt`, `.index`, `.singleAssoc.txt`, `.markerList.txt`); every file byte for byte, except the tests named in a `Note:` line of the port.
  A row that differs from SAIGE and is not named is a difference.
* Named tests: listed, counted, counted again when they have SAIGE's bytes, compared with the prediction. `--exact`: exit non-zero iff a test of correction 1 exists
  (and what was written is SAIGE's); otherwise SAIGE's bytes (corrections 2 and 3 give SAIGE's values). Refusals: non-zero exit.

Manifest SHA-256: `73206b2f3bdb5008148b4637057d44011c2066e959d44ad7ee60cc65626c4dfb` (issue 86 of fast-genetics/skills, before the port was run).
All 151 calls entered (0 excluded). 3 calls hold 5 rows SAIGE did not repeat (the pseudo-marker rows `C1_sep2:*:0.01` and marker `1:1999`);
SAIGE stops (exit 1) in 8 compared calls (a monomorphic conditioning marker, 2; an absent one, 2; `--is_no_weight_in_groupTest` with a weight line, 1;
VCF with the binary 3 % model, 2; BGEN, 1) and in 1 refusal call; the port stops in the same calls.

## Result of the first run (saige_fast static binary, SHA-256 6654dbb6...0605, as given to me)

* **138 of 151 calls identical, on 1 thread and on 8 threads (the same 13 differ).** Exit statuses all agree; all `.index` files and all other files are SAIGE's bytes.
* Processors: SAIGE (two runs) AMD family 25 model 1; saige_fast AMD family 25 model 1.
* Named tests and prediction (1 thread):

  | Correction | named by the port | predicted by me | both | named, not predicted | predicted, not named | named with SAIGE's bytes anyway |
  |---|---:|---:|---:|---:|---:|---:|
  | 1, `.singleAssoc.txt` rows (38 rows, incl. 4 pseudo-markers) | 38 | 38 | 38 | 0 | 0 | 0 |
  | 1, BURDEN cells | 0 | 0 | 0 | 0 | 0 | not reached by this data |
  | 2, SKAT-O cells (without Cauchy lines) | 234 | 240 | 234 | 0 | 6 | 0 |
  | 3, one-marker quantitative cells | 399 | 405 | 399 | 0 | 6 | 6 |

  The 5 rows SAIGE did not repeat are all among the named rows.
* **The 13 differing calls, first difference and reading:**
  1. **12 calls, 68 Cauchy lines** (`D_gw_*`, `D_wcond_*_w_*`, `D_ultra30_*`, `E_*_one_w_*`, `F_vcf_w_*`, `F_pgen_w_*`; first difference: `<gene>|Cauchy|NA`, columns
     `Pvalue_cond`, `Pvalue_Burden_cond`, `Pvalue_SKAT_cond`, for example `0.0809...` against SAIGE `0.2399...`). The Cauchy line combines the p-values of the cells of a gene; the
     cells with the corrected weight (correction 2) are named, but the Cauchy line they change is not. Every Cauchy line I predicted differs from SAIGE's bytes (68 of 68).
  2. **3 calls** (`D_gw_full_b3_off0_skato`, `D_gw_full_q_fit0_skato`, `D_full_q_fit0_skato`, 9 cells): the cells `C1_single|*|0.01` are corrected (correction 2 and/or 3) and differ from SAIGE,
     but have no Note: the same cell at the max_MAF level 0.001 is named, the identical cell at 0.01 is not (e.g. SAIGE `BETA_Burden_cond` 0.106528554674579, port 0.106104344576318 for `D_full_q_fit0_skato`).
  `compare.py` stops at the first difference of a call; the totals above are from the prediction.
* Plausibility, correction 3: in all 303 named rows that have the same conditional p-value as SAIGE (the other 96 also have correction 2, or SAIGE has `Inf` or `NA`), SAIGE's `BETA_Burden_cond` and `SE_Burden_cond` equal the port's times `Phi/floor(Phi)` with
  `Phi = 1/SE_port^2` (the unconditional-style scale), to 1e-7, with `floor(Phi)` from 1 to 7176: the port's value is `Score/Phi`. (Rows where the SAIGE value is `Inf`: `floor(Phi)` is 0.)
  The other named rows are those that also have correction 2, where the p-values differ.
* Plausibility, correction 2: for 231 cells, SAIGE's `Pvalue_cond` is the unconditional p-value (median |log10 ratio| 0.000: the pseudo-marker is left out of the
  conditioning, as the variable reads 0); the port's differs from it (median 0.37, 137 of 231 within one order of magnitude), because the pseudo-marker is conditioned.
  Where the conditioning marker is in the gene (`C1_mono`, which holds the separated marker `1:1111`, conditioned on in the call), the port's conditional test is `NA` (nothing left to test) where SAIGE's is
  the unconditional 5e-4: consistent with the correction.
* `--exact`: 16 calls: the port exits non-zero in exactly the 2 calls where I predict a test of correction 1 (`H_exact_A_n3_b3_off0_skato` 1 row, `H_exact_D_gw_b3_off0_skato` 2 rows; it
  wrote 7 of 30 rows of `.singleAssoc.txt` and no region row, all SAIGE's bytes), and exits 0 with SAIGE's bytes in the other 14, including all 11 quantitative calls (corrections 2 and 3, SAIGE's values).
  No call of this set made SAIGE's identity matrix larger than memory (`floor(Phi)` at most 7176), so the stop `cannot allocate vector` was not reached.
* Not reached: a BURDEN cell of correction 1 (no such cell in the data, in SAIGE's files or in the port's Notes).
* Negative control: `compare.py` reports a changed byte of an un-named row (the same code that reports the 13 differences).

## Missing or wrong in the port's documents

* The README and AGENTS.md say that every corrected test gets a `Note:` line; the Cauchy lines changed by correction 2 (68 lines in 12 calls) and the cells that repeat at a second max_MAF level
  (`C1_single` at 0.01, 9 cells in 3 calls) do not.
* The `Note:` line prints max_MAF to 6 decimals (0.001691 for 0.0016914749661705); the cell is identifiable, but not by a string match.
* Nothing found against the three corrections as described: my prediction of the affected tests agrees with the port's Notes everywhere except the two points above.

## Run again

Container jobs (adapt `scripts/env.sh`): `job_data.sh`, `make_calls.py`, `job_expected.sh run1` and `run2`, `job_manifest.sh`, `job_port.sh`,
`python3 scripts/compare.py manifest.tsv <port result> <expected root with run1 and run2> [--list]`. In the commit copy the expected files are gzipped (`gunzip -r expected`).

## The copy in this repository, and the results

The set is the reviewer's copy for committing, unchanged; `results/` was added. Every file under `expected/` is compressed
with gzip (`gunzip -k -r expected` gives SAIGE's bytes back). The data are not here: `scripts/job_data.sh` makes them again.

* `results/first_t1.txt`, `first_t8.txt`: `compare.py manifest.tsv <port result> <expected root> --list` on the port's files of
  the first run above (saige_fast 0.9.0 as reviewed, commit b3853bd), as the reviewer left them, with the scripts of this copy,
  on AMD family 25 model 1: **138 of 151 identical**, on 1 thread and on 8 (the two files are the same). The 13 calls that differ
  are the two findings above: the Cauchy lines changed by the weight of the ultra-rare markers, and the cells `C1_single|*|0.01`
  that repeat the test of the cut-off below them, were changed without a line `Note:`.
* The fix: every line of the region file that the default mode changes is now named by a line `Note:` of its own. A cell that
  repeats a corrected test (R, and SAIGE's C++ code for BURDEN, fill a cut-off above the largest frequency of an annotation with
  the result of the cell before) gets the Note of that test, and the Cauchy line of a region that combines a corrected test gets
  `Note: the SKAT-O test of <region> Cauchy NA: ...` (or `the BURDEN test of`). The cut-off in a Note is the text of the region
  file (`0.0016914749661705`, not `0.001691`). The values did not change.
* `results/rerun_t1.txt`, `rerun_t8.txt`: the same comparison on a new static build of the fix (SHA-256 `f61c6fc8...f821`), run
  with `scripts/run_port.py` on 1 and on 8 threads on AMD family 25 model 1: **151 of 151 identical**, the two reports the same.
  The tests named are exactly those predicted: 38 rows of `.singleAssoc.txt`, 308 tests of the weight of the ultra-rare markers
  (240 cells and their 68 Cauchy lines), 405 SKAT-O tests of one marker; the 5 rows SAIGE did not repeat are named. With
  `--exact` the 2 binary calls with a row of correction 1 stop with SAIGE's lines before it, and the other 14 give SAIGE's bytes.
* Not reached by this set: correction 1 in a BURDEN test (no such test in its data). That correction is covered only by the port's own
  cases: 10 BURDEN tests in `validation/step2/cases_sets_cond.txt` and one in each binary BURDEN run of the simulated cohort of
  400,000 people (`docs/VALIDATION.md`, section 11).
