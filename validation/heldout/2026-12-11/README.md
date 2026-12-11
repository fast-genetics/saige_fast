# Held-out set: saige_fast with a sparse relationship matrix (step 2 and step 1)

The reviewer's own set for `saige_fast SPAtests --sparseGRMFile ...` (any of the five genotype formats; models
fitted on the sparse matrix or on the full matrix with "sparse" variance-ratio rows; the fast test) and for
`saige_fast fitNULLGLMM --useSparseGRMforVarRatio=TRUE`. Made before the port's tests, validation files, docs or source
were read; the SHA-256 of `manifest.tsv` (`MANIFEST_SHA256.txt`) was fixed before the port was run on it.

## What is here

| File | What |
|---|---|
| `gen/simulate.py` | the simulator of fast-genetics/skills (`port-tool/references/simulate.py`), unchanged |
| `gen/make_inputs.py` | every input from the simulated cohorts: three PLINK filesets for step 1 (common markers; the same people in another order; 60 people left out; a sequencing spectrum for the categorical ratios), phenotypes, the step 2 genotype files (VCF text, BGEN by an own writer, PLINK 1 hard calls), id and range lists |
| `gen/jobA.sh` | job A (generic image): simulate (1000 people, 40 % of them in families of eight), `make_inputs.py`, bgzip + CSI index, plink2 to PLINK 2, bgenix indexes |
| `gen/calls1.py` -> `calls1.tsv` | the step 1 calls (38) |
| `gen/calls.py` -> `calls.tsv` | the step 2 calls (id, model, ratio file, arguments, src) |
| `gen/jobB1.sh` | job B1 (SAIGE 1.5.3's pinned image): SAV file, the five sparse matrices with `createSparseGRM.R`, the step 1 calls with SAIGE, 13 of them twice |
| `gen/derive_inputs.py`, `gen/jobB2.sh` | job B2: derived ratio files and damaged matrix files, the step 2 calls with SAIGE (expected output), 20 of them twice |
| `gen/run_step1.sh`, `gen/run_calls.sh` | run all step 1 / step 2 calls with SAIGE (`saige`) or with saige_fast (`port`) |
| `gen/jobH.sh` | SHA-256 of every input, model and expected output |
| `gen/make_manifest.py` | writes `manifest.tsv` and `manifest_files.sha256` |
| `gen/compare.py`, `gen/compare1.py`, `gen/compare_rda.R`, `gen/rda_report.sh` | the comparisons (step 2 result files; step 1 ratio files and model files, the model also object by object) |
| `gen/jobC.sh` | the verdict: saige_fast with 1 and 8 threads, step 1 then step 2 chained, the comparisons, negative controls (`SAIGE_FAST_BIN` names the binary) |
| `gen/jobD.sh`, `gen/jobE.sh`, `gen/jobG.sh` | made after the manifest was fixed, not in it: D keeps the port's files and logs of the calls that differed; E runs 25 neighbouring inputs (a duplicated ID elsewhere, matrices cut at other places, blank lines elsewhere, CRLF, no final newline) through SAIGE and the binary; G is the secret scan (gitleaks) of the manifest and scripts |

## What is compared

Step 2, per call: the result file (`--SAIGEOutputFile`) byte for byte, and whether it exists; the exit status, zero
against non-zero. Step 1, per call: the exit status; `<prefix>.varianceRatio.txt` byte for byte (or its absence);
`<prefix>.rda`: the gunzipped serialization byte for byte, and where that differs the objects one by one with
`compare_rda.R` (bit for bit, environments by content). Not compared: error messages, logs, standard output, any other
file written, SAIGE's `.index` file.

The expected output is SAIGE 1.5.3 in the image pinned by `container/original/saige_1.5.3.def`, one thread
(`RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell`, `--nThreads=1`). The calls marked
`src=chain` read the model and ratio file that saige_fast's own step 1 wrote (the expected output is SAIGE's step 2 on
SAIGE's step 1).

## Results of the review (binary built from the commits named in the report)

| Binary | Step 2 identical | Step 1 identical | Differences |
|---|---|---|---|
| first run | 366 of 373 (1 and 8 threads alike) | 32 of 42 | 7 documented refusals in step 1, 2 in step 2; duplicated IDs, a matrix cut inside a line and a blank line in the ID file handled differently; SAIGE's crash on a ratio file with only "sparse" rows, and the empty files SAIGE leaves when step 1 stops on a missing matrix |
| after the fixes | 369 of 373 (1 and 8 threads alike) | 35 of 42 | the 7 refusals of step 1, `--max_MAC_for_ER=20`, the chained call that needs a refused model, and the two calls on a ratio file with only "sparse" rows (SAIGE crashes in C++ after writing the header; saige_fast refuses first and writes no file) |

The model file (`.rda`) agrees as its gunzipped serialization (bytes of the gzip container differ), as the port's
documents say.

## How to run it again

The jobs ran in containers on a cloud machine; any machine with Apptainer and the two images works the same way.
Every job script takes `REVIEW_ROOT`, a directory that holds `set/` (made by job A) and the binary under review as
`saige_fast`; the jobs ran with `REVIEW_ROOT` set to a directory of that machine (the scripts as run had that path
written out; it is the only change):

1. `REVIEW_ROOT=... bash gen/jobA.sh` in an image with curl (micromamba fetches plink2, bgenix 1.1.7, bcftools, htslib, numpy) -> `set/in`
2. `bash gen/jobB1.sh` in SAIGE's image -> `set/{in (matrices, SAV), exp1, exp1_repeat}`
3. `bash gen/jobB2.sh` in SAIGE's image -> `set/{model, exp2, exp2_repeat}`
4. `bash gen/jobH.sh` -> hashes; `python3 gen/make_manifest.py set.sha256 results1_saige.tsv results1_saige_repeat.tsv
   results_saige.tsv results_saige_repeat.tsv` -> `manifest.tsv`. A rebuilt set will not have every hash of this
   manifest: the bgenix indexes hold the time they were made, and the other files depend on the numpy, plink2 and sav
   versions (recorded in the job logs). To rerun the verdict on *this* set, use the files themselves
   (`set_small.tgz`: in/, model/, exp1/, exp2/; synthetic, 38 MB, attached to the release v0.5.0 of saige_fast on
   GitHub rather than kept in the repository), which `jobC.sh` checks against `manifest_files.sha256`.
5. `bash gen/jobC.sh` with the binary under review -> the verdict

