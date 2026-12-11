# Held-out set: saige_fast step 2 on BGEN, PLINK 2, VCF and SAV

The reviewer's own set for `saige_fast SPAtests` with the genotype formats added in 0.4.0
(BGEN, PGEN, VCF, SAV). Made before the port's tests, validation files, docs or source were read;
the SHA-256 of `manifest.tsv` was fixed (`MANIFEST_SHA256.txt`) before the port was run on it.

## What is here

| File | What |
|---|---|
| `gen/simulate.py` | the simulator of fast-genetics/skills (`port-tool/references/simulate.py`), unchanged |
| `gen/make_inputs.py` | every input of the set from the simulated cohorts: phenotypes, VCF text, BGEN files (own writer, layout 2 and odd variants), PLINK 1 files for plink2, id and range lists, sample files |
| `gen/jobA.sh` | job A (generic image): simulate, `make_inputs.py`, bgzip + `bcftools index -c`, plink2 conversions to PGEN (and BGEN 1.1), bgenix indexes, truncated copies |
| `gen/jobB.sh` | job B (SAIGE 1.5.3's pinned image): SAV files with `sav import`, the two null models with `step1_fitNULLGLMM.R`, the expected output of every call with `step2_SPAtests.R`, one thread; seven calls run twice |
| `gen/calls.py` -> `calls.tsv` | the calls: id, null model, arguments (the runner adds the model, the output file and the threads) |
| `gen/run_calls.sh` | runs all calls with SAIGE or with saige_fast |
| `gen/jobH.sh` | SHA-256 of every input, model and expected output |
| `gen/jobC.sh` | the verdict: saige_fast with 1 and 8 threads, `compare.py`, and a negative control |
| `gen/compare.py` | the comparison |
| `manifest.tsv` | every call with its expected exit status and the SHA-256 of its expected result file, and the SHA-256 of every input and model |

## What is compared

Per call: the result file (`--SAIGEOutputFile`) byte for byte, and whether it exists; the exit
status, zero against non-zero. Error messages, logs and SAIGE's `.index` file are not compared.
The expected output is SAIGE 1.5.3 in the image pinned by `container/original/saige_1.5.3.def`,
one thread (`RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell`,
`--nThreads=1`). saige_fast is run with `--nThreads=1` and `--nThreads=8`; both are compared
with the same expected output.

## How to run it again

The jobs ran in containers on a cloud machine; any machine with Apptainer and the two images
works the same way. The scripts take the directory of the set from `SET_DIR` (an absolute
path), the binary under review from `SAIGE_FAST_BIN` (default: `saige_fast` on the PATH) and
leave their small results in `OUT` (default: the current directory):

1. `bash gen/jobA.sh` in an image with curl (micromamba fetches plink2, bgenix 1.1.7, bcftools,
   htslib, numpy, zstandard) -> `$SET_DIR/in`
2. `bash gen/jobB.sh` in SAIGE's image -> `$SET_DIR/{model,expected,expected_repeat}`
3. `bash gen/jobH.sh` -> hashes; `python3 gen/make_manifest.py set.sha256 results_saige.tsv
   results_saige_repeat.tsv` -> `manifest.tsv`. A rebuilt set will not have every hash of this
   manifest: the bgenix indexes hold the time they were made, and the other files depend on
   the numpy, plink2 and sav versions (recorded in the job logs). To rerun the verdict on
   *this* set, use the files themselves (`set_small.tgz`: in/, model/, expected/, 14 MB,
   synthetic; unpack it into `$SET_DIR`), which `jobC.sh` checks against
   `manifest_files.sha256` before it runs.
   `gen/check_argranges.sh` is a follow-up check made after the verdict, not part of the set.
4. `bash gen/jobC.sh` with the binary under review -> the verdict

## What differs here from the set as it was reviewed

* `manifest.tsv`, `MANIFEST_SHA256.txt`, `manifest_files.sha256` and `calls.tsv` are the
  files of the review, byte for byte.
* In the job scripts of `gen/` the paths of the machine the review ran on are replaced by
  the variables above; nothing else in them is changed. The `script` rows of `manifest.tsv`
  hold the hashes of the scripts as they ran, so the shell scripts with a replaced path no
  longer have the hash of their row. The Python scripts are unchanged.
* `set_small.tgz` holds the 336 files of `manifest_files.sha256` (every input, model and
  expected result file) and nothing else: the logs of SAIGE's runs that the archive of the
  review also held are left out. Every file in it has the hash of the manifest.
* The logs of the jobs and the intermediate hash lists (`set.sha256`, `results_saige.tsv`,
  `results_saige_repeat.tsv`, the inputs of `make_manifest.py`) are not in the repository.

The result of the review is in `docs/VALIDATION.md`, "Held-out review".
