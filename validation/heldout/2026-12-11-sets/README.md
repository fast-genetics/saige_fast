# Held-out set for the set tests of saige_fast (SAIGE-GENE+: BURDEN and SKAT-O)

Made by an independent reviewer before the port's tests and sources were read. Synthetic data only.

## What is in it

* `scripts/make_data.py` (with `scripts/simulate.py` of fast-genetics/skills): a cohort of 1003 people
  (four subpopulations, 30 % of them in families of eight, two copies), a rare-variant file of 1500 markers on
  three chromosomes (`--spectrum sequencing`, 0.4 % missing genotypes, hand-made edge markers: 20 % and 60 % missing,
  monomorphic, first allele the major one, singleton, one homozygote), common markers for the null models, the phenotypes
  (one quantitative, two binary: 10 % and 3 % cases, with 25 missing values each), and the same people as PLINK 1, PLINK 2,
  BGEN (+ bgenix index), bgzip VCF (CSI index; chromosome 1 is called `chr1`, the others `2`, `3`), and SAV (+ s1r).
  Also: the people in another order (`exP`), five people missing (`exS`), imputed-like dosages (`exD`), group files.
* `scripts/job_models.sh`, `scripts/step1_one.sh`: SAV conversion, `createSparseGRM.R`, and SAIGE step 1 for all models
  (full matrix with and without leave-one-chromosome-out, categorical variance ratios, `--useSparseGRMforVarRatio`,
  `--useSparseGRMtoFitNULL`, four MAC categories), all with one thread.
* `scripts/make_calls.py` (seed 20261211): the list of calls, `calls.tsv`.
* `scripts/run_expected.py`, `scripts/job_expected.sh`: SAIGE 1.5.3 in the pinned image on every call, one thread.
* `scripts/build_manifest.py`: `manifest.tsv` (SHA-256 of every input and every expected output, expected exit status).
* `scripts/run_port.py`, `scripts/compare.py`: run the tool under review, and compare with the manifest (first
  difference of every call, with its position; `--selftest` shows that a changed byte is reported).

## What is compared (fixed before the manifest hash was posted)

* The exit status: zero or not zero. The message texts are not compared.
* The set of files SAIGE writes next to `--SAIGEOutputFile` (the region file, `.singleAssoc.txt`, `.markerList.txt`,
  `.index`), except its scratch files `_P1Mat_Chunk_*.bin`, `_P2Mat_Chunk_*.bin`, `.singleAssoc.txt_temp`; every such
  file byte for byte, and whether it exists.
* Standard output and standard error are not compared and not hashed.
* Calls of kind `refuse` (options the port says it refuses together with `--groupFile`): only that the port exits non-zero.
* A call is in the manifest only if SAIGE gave the same exit status and the same bytes in two separate runs.

## Run again

In container jobs (the paths are those of the reviewer's storage, `$VOLDIR`; adapt `scripts/env.sh`):

1. `scripts/job_data.sh` (generic image with micromamba) makes the data; `scripts/job_models.sh` (SAIGE image) the SAV
   files, the sparse matrix and the null models.
2. `python3 scripts/make_calls.py calls.tsv`
3. `scripts/job_expected.sh run1` and `run2` (SAIGE image), then `python3 scripts/build_manifest.py <data> expected manifest.tsv`.
4. The tool: `python3 scripts/run_port.py <binary> <result> <threads> <data>` (1 and several threads), then
   `python3 scripts/compare.py manifest.tsv <result> expected/run1`.

## Result of the first run (saige_fast built from commit aebf9c9, SHA-256 5a37e7b6...4924)

* 217 calls (210 compared with SAIGE, 7 refusals): identical on 1 thread 217, on 8 threads 217; no call differed.
* SAIGE: AMD family 25 model 1 (two full runs, identical). saige_fast: AMD family 23 model 49 (a different processor).
* Negative control (`compare.py --selftest`, and a byte changed in the port's own result): reported with its position.
* Extra probe after the verdict, not in the manifest (`calls_extra.tsv`, binary and quantitative SKAT-O on genes with
  common variants, maxMAF up to 0.5; SAIGE and saige_fast on the same Intel family 6 model 106 machine with AVX-512):
  12 of 12 identical on 1 and on 8 threads.

## Rerun after the beta weights moved to the processor's x87 instructions (fast_core 0.20.0)

* saige_fast built from commit d7bff5d: 217 of 217 calls identical on 1 thread and on 8, against the same manifest.

## The copy in this repository

The set is the reviewer's, unchanged, except that the name of the cloud service the jobs ran on was replaced by
"container job" in this README and in the docstrings of `scripts/make_data.py` and `scripts/run_port.py`.
`manifest.tsv` is the file whose SHA-256 is in `MANIFEST_SHA256.txt`. The data (14 MB) are not here:
`scripts/make_data.py` makes them again.
