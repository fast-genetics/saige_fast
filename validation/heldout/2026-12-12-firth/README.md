# Held-out set for the Firth estimate of saige_fast step 2 (`--is_Firth_beta`, `--pCutoffforFirth`)

Made by an independent reviewer before the port's sources, tests and validation were read. Synthetic data only.
Single-variant tests and the set tests of SAIGE-GENE+ (BURDEN and SKAT-O, with the `.singleAssoc.txt` rows).

## What is in it

* `scripts/make_data.py` (with `scripts/simulate.py` of fast-genetics/skills): a cohort of 1503 people (four
  subpopulations, 30 % in families of eight, a few duplicates); 1800 rare markers on three chromosomes
  (`--spectrum sequencing`, 0.4 % missing genotypes); 2000 common markers for the null models; the same people as
  PLINK 1 (all chromosomes, and one file per chromosome), PLINK 2, BGEN (+ bgenix index) and bgzip VCF (CSI index).
* Traits: one quantitative; three binary with 10 %, 3 % and 1.5 % cases (150, 46 and 22 cases after 25 missing values);
  covariates age, sex, pc1, pc2. 135 causal rare markers (MAC 3 to 40, log-odds about 1.4) give many p-values under 0.01.
* Hand-made markers on every chromosome (25 of the first 28 positions): complete separation (carriers all cases, MAC 4 to
  20), quasi-complete separation (one or two control carriers), carriers among controls only (monomorphic among cases),
  one carrier, a homozygote, monomorphic markers, 3 % to 25 % missing genotypes (also among the carriers), and markers
  carried by all cases of a trait (the most significant tests, p of about 1e-72). `ex.markers.tsv` lists them.
* Group files (BURDEN and SKAT-O): causal genes, the separated markers, the monomorphic ones, ultra-rare, mixed, a gene
  of markers in no file, a gene of a single marker.
* Null models (SAIGE step 1, one thread; 17 fits, `scripts/job_models.sh`): covariates as offset (`--isCovariateOffset=TRUE`)
  or fitted (`FALSE`), each with and without leave-one-chromosome-out; traits of 3 %, 10 % and 1.5 %; no covariates at all
  (SAIGE then saves no offset: ncol(X) = 1); categorical variance ratios; the sparse matrix (`--useSparseGRMtoFitNULL`,
  and sparse variance ratios only); a quantitative trait. Models without offset as an older step 1 saved them
  (`scripts/edit_models.R` takes the offset away: `b3_nooff0`, `b3_nooff1`, `b10_nooff1`; ReadModel then fits `glm()`), and four
  of them with a covariate named `y`, twice, with a space, or collinear (for the refusals).
* `scripts/make_calls.py` (seed 20261212): 208 calls, `calls.tsv`: single-variant tests of every model with the default
  cut-off, 1, 0 and in between (0.2, 0.05, 0.001, 1e-6, 0.5), the options of step 2, PLINK / PLINK 2 / BGEN / VCF; the set tests
  (BURDEN and SKAT-O, 1 and 8 threads of the port) with the same cut-offs, models and formats and the group options; the
  quantitative trait; edges (cut-off below 0 / above 1 / text, a model made for LOCO used without it, a missing `--chrom`, a
  sparse model without the matrix, groups made only of separated markers); 11 calls the port says it refuses.
* `scripts/run_expected.py`, `scripts/job_expected.sh`: SAIGE 1.5.3 in the pinned image, one thread
  (`RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell`), on AMD family 25 model 1 only
  (`scripts/gate.sh` stops the job on any other processor; none had to be retried).
* `scripts/build_manifest.py`: `manifest.tsv` (SHA-256 of every input and every expected output, expected exit status).
* `scripts/run_port.py`, `scripts/compare.py`: run the tool under review, compare with the manifest (first difference of
  every call with its position).

## What is compared (fixed before the manifest hash was posted)

* The exit status: zero or not zero.
* The set of files SAIGE writes next to `--SAIGEOutputFile` (`res.txt`, `.index`, `.singleAssoc.txt`, `.markerList.txt`), except
  its scratch files; every such file byte for byte, and whether it exists. Standard output and error are not compared.
* Calls of kind `refuse`: only that the port exits non-zero.
* A call is in the manifest only if SAIGE gave the same exit status and bytes in two separate runs: 197 compared calls and
  10 refusals; `R_condition` was left out (SAIGE's two runs differed).
* 7 of the compared calls end with a stop of SAIGE (exit 1): cut-off text, `--is_Firth_beta=maybe`, `--markers_per_chunk=1`, a ranges
  file, a variance-ratio file of the wrong kind, `--chrom` missing, a wrong chromosome. SAIGE did not reach its Firth stop ("index out of bounds")
  nor a fit that does not converge on this data (every "Firth approx was applied to m markers. m sucessfully converged." line
  has m = m).
* Changed after the first expected runs, before the manifest: five calls (VCF with leave-one-chromosome-out named `--chrom`
  twice; `--markers_per_chunk=50`, which SAIGE refuses) were corrected and run twice again (`scripts/merge_patch.py`).

Manifest SHA-256: `3a02552f153676661d5f5357653a03485fc9be8e6f143ca62e6b239a1720c142`, posted on issue 86 of
fast-genetics/skills before the port was run.

## Run again

Container jobs (adapt the paths of `scripts/env.sh`): `job_data.sh` (generic image) makes the data, `job_models.sh` (SAIGE image)
the sparse matrix and the models, `python3 scripts/make_calls.py calls.tsv`, `job_expected.sh run1` and `run2` (SAIGE image),
`job_manifest.sh`, then `job_port.sh` and `python3 scripts/compare.py manifest.tsv <result dir> expected/run1`.

## Result of the first run (saige_fast static binary of commit d1cd701, SHA-256 c9d55745...5ab3)

* 207 calls in the manifest: **identical 104, different 103**, the same 103 on 1 and on 8 threads. No call differs in exit status.
* Processors: SAIGE (run1, run2, the five repeated calls, the null models): AMD family 25 model 1, all jobs. saige_fast: AMD
  family 25 model 1 as well.
* Every differing call, first difference, reading:
  1. **101 single-variant calls** (all calls without `--groupFile` that SAIGE ends with exit 0: S1 46, S2 13, S3 14, S4 22, E 6): the
     port does not write `res.txt.index`; `res.txt` is identical in all of them (this includes every Firth BETA and SE). SAIGE writes
     `.index` for the single-variant tests (text "This is the output index file ... Marker level analysis. nEachChunk = 10000 ...").
     The port's AGENTS.md says the `.index` file is not written only in the sentence on the refused `--is_overwrite_output=FALSE`; the
     README promises the same files. This is a missing file, not a numerical difference, and has nothing to do with the Firth option.
  2. **`T2_skato_b3_nocov0_cdef` and `T2_skato_b3_nocov0_c1`** (SKAT-O, model without covariates): `res.txt` line 10, field 4
     (`Pvalue`, SKAT-O of gene `C2_causal2`, `lof`): SAIGE `0.768779789322191`, port `0.76877978932219`; the same gene also differs in the
     last digit of other SKAT-O columns (lines 10, 12, 13, differences of about 1e-15). `.singleAssoc.txt` (where the Firth BETA is) and `.index` are identical.
     Probe after the verdict (`calls_extra.tsv`, not in the manifest): the same call without `--is_Firth_beta` differs in the same way,
     and SKAT-O of the model with covariates (`b3_off0`) is identical, so this is a SKAT-O sum for a model without covariates, not the Firth estimate.
* Negative control: `compare.py` reports the changed bytes with position; the missing-file and the changed-byte cases above are the controls.
* Not reached by this set: the Firth stop of SAIGE ("Mat::operator(): index out of bounds") and a Firth fit that does not
  converge, so the port's behaviour there is not tested here.

## Rerun after the fixes (saige_fast 0.7.0 static binary, SHA-256 7a9be4c3...01736)

* saige_fast 0.7.0 is built on 0.6.1, which fixed the SKAT-O sums of a model without covariates, writes SAIGE's `.index`
  for the single-variant tests, and uses fast_core 0.23.0 (`dnrm2` of the fit on the processor's x87 unit, the same bits).
  Same manifest, same scripts (`run_port.py`, 8 calls at a time).
* **207 of 207 identical, on 1 thread and on 8** (`results/rerun_t1.txt`, `results/rerun_t8.txt`), among them
  `T2_skato_b3_nocov0_cdef` and `T2_skato_b3_nocov0_c1`. A build on 0.6.0 with the `.index` fix gave 205 of 207: those two
  calls differed as in the first run.
* Processor: AMD family 25 model 1.
* `results/first_t1.txt` and `results/first_t8.txt`: `compare.py` on the files of the first run, as the reviewer found them.

## The copy in this repository

The set is the reviewer's copy for committing, unchanged: in it the paths of the jobs on the cloud volume are replaced by
`$VOLDIR` and `$BINARY`, and `expected/run1` holds SAIGE's files of the first run (the directories of calls where SAIGE
wrote no file are not kept, so `compare.py --selftest` needs the full `expected/run1` that `job_expected.sh` makes).
`results/` was added. `manifest.tsv` is the file whose SHA-256 is in `MANIFEST_SHA256.txt`. The data are not here:
`scripts/make_data.py` makes them again.

