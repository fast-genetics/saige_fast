# saige_fast (notes for people, scripts and AI agents)

saige_fast does three steps of SAIGE and writes SAIGE's files: the sparse genetic
relationship matrix of `createSparseGRM.R` (SAIGE 1.5.1), the null model and the variance
ratios of `step1_fitNULLGLMM.R` with the full or a sparse relationship matrix, and the single-variant
tests and the set tests of SAIGE-GENE+ (BURDEN and SKAT-O) of `step2_SPAtests.R` for a PLINK 1
or PLINK 2 fileset, a BGEN, VCF or SAV file (both SAIGE 1.5.3), for binary and quantitative
traits, with SAIGE's approximate Firth estimate of the effect and with the single-variant
tests and the set tests conditioned on markers. It also writes the sparse matrix in the
formats of other programs. Not here: survival traits, the LD matrices of SAIGE-GENE+. Part 1 is how to use it, part 2 how to work on this repository.

# Part 1: using the tool

## What of the original is here, and what is not

saige_fast holds three commands of SAIGE: the sparse relationship matrix (SAIGE 1.5.1), the
null model, and the single-variant and set tests (SAIGE 1.5.3).

| Here | As |
|---|---|
| `createSparseGRM.R`, with its options, and `SAIGE::createSparseGRM()` | `createSparseGRM`, `createSparseGRM_fast()` in R |
| The matrix in the formats of GCTA fastGWA and GRAB, and read into R for GMMAT, STAAR and GENESIS | `--export`, `exportSparseGRM`, `read_sparse_grm()` |
| `step1_fitNULLGLMM.R` and `SAIGE::fitNULLGLMM()` for binary and quantitative traits, with the full relationship matrix or a sparse one | `fitNULLGLMM`, `fitNULLGLMM_fast()` in R |
| `step2_SPAtests.R` and `SAIGE::SPAGMMATtest()`: the single-variant tests, with the saddlepoint approximation and the exact test of the rarest variants, on the genotype files SAIGE reads: PLINK 1 (`--bedFile`), PLINK 2 (`--pgenPrefix`), BGEN (`--bgenFile`), VCF (`--vcfFile`) and SAV (`--savFile`); with the full relationship matrix (through the variance ratios) or with a sparse one (`--sparseGRMFile`), and the fast test (`--is_fastTest`) | `SPAtests`, `SPAGMMATtest_fast()` in R |
| The set tests of SAIGE-GENE+ in `step2_SPAtests.R` (`--groupFile`): BURDEN (`--r.corr=1`) and SKAT-O (`--r.corr=0`), with a sparse matrix and `--is_fastTest` | `SPAtests --groupFile=...` |
| The approximate Firth estimate of the effect of step 2 for binary traits (`--is_Firth_beta=TRUE`, `--pCutoffforFirth`), in the single-variant tests and the set tests | `SPAtests --is_Firth_beta=TRUE` |
| The single-variant tests conditioned on up to 25 markers (`--condition`, `--weights_for_condition`): the columns `BETA_c` to `p.value.NA_c`, on PLINK 1, PLINK 2, VCF and SAV, binary and quantitative traits, with the full or a sparse matrix, with the Firth estimate | `SPAtests --condition=...`, `condition =` in R |
| The set tests conditioned on the same markers (`--condition` with `--groupFile`): the columns `_c` of `.singleAssoc.txt`, the conditional BURDEN and SKAT-O tests of the region file | `SPAtests --groupFile=... --condition=...` |

| Not here | Why |
|---|---|
| Survival traits, the sex-specific options, the low-memory leave-one-chromosome-out of step 1, the sparse variance ratios together with a fit on the sparse matrix | not ported yet; refused with a message |
| More than 25 conditioning markers, `--vcfFilters`, BCF files and VCF files that are not compressed with bgzip | not ported yet; refused with a message |
| Conditioning on the markers of a BGEN file | SAIGE 1.5.3 fails there (its table of markers is empty for this format); saige_fast stops with SAIGE's message |
| SAIGE-QTL, RareEffect, the LD matrices of SAIGE-GENE+ (step 3) | not ported |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of SAIGE is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## When to use it, and when SAIGE is fine

* **Before SAIGE, SAIGE-GENE+ or SAIGE-QTL with a sparse matrix** (`--sparseGRMFile`,
  `--useSparseGRMtoFitNULL=TRUE`, `--useSparseGRMforVarRatio=TRUE`): run
  `saige_fast createSparseGRM` in place of `createSparseGRM.R`, with the same options. The
  files have SAIGE's names and SAIGE's bytes.
* **A sparse matrix for GCTA fastGWA, GRAB, GMMAT, STAAR or GENESIS:** the same command with
  `--export`, or `read_sparse_grm()` in R. See "For other programs" for what this matrix is
  and is not.
* **A few thousand people:** SAIGE itself needs under a minute when it is held to one thread
  (see "Do not"); little is gained, except that the result does not depend on the threads.
* **Tens of thousands to a biobank:** the cost grows with the square of the number of people.
  Numbers for both programs: `docs/BENCHMARKS.md`.
* **A sample of several ancestries:** SAIGE's matrix is not adjusted for ancestry, so people
  of one population pass the cut-off with each other and the "sparse" matrix has dense
  blocks. saige_fast reproduces that. For such a sample a matrix from KING's IBD segments or
  from FastSparseGRM is the better choice (`docs/BENCHMARKS.md`, "Other programs").

## Get it

```bash
curl -L -o saige_fast https://github.com/fast-genetics/saige_fast/releases/latest/download/saige_fast-x86_64-linux
chmod +x saige_fast && ./saige_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is released.
Build from source, which needs a Rust toolchain, and run `selftest`:

```bash
git clone https://github.com/fast-genetics/saige_fast && cd saige_fast
cargo build --release && target/release/saige_fast selftest
```

Containers: `ghcr.io/fast-genetics/saige_fast:X.Y.Z` and `saige_fast-X.Y.Z-x86_64.sif` on
the release page.

## The two modes

* **Default:** SAIGE's matrix, with one correction: SAIGE never compares one pair of samples
  (the two in the middle of the sample file when the number of samples is even; see the
  README, "Errors of SAIGE that are fixed here"). When that pair is related it is in the
  matrix here, and a line starting with `Note:` says so. Every other number is SAIGE's.
* **`--exact`:** SAIGE 1.5.1 exactly, without that pair. Use it to reproduce an existing
  analysis.

Both modes give the same file with any number of threads and on any processor. SAIGE itself
does not always: on processors with AVX-512 a few of its runs differed from its other runs
in one or two values, by less than 1e-4 (`docs/SAIGE_NOTES.md`, 3.3).

## `createSparseGRM`

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --nThreads=16
#   out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx
#   out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt
```

* Input: a PLINK fileset in variant-major mode, by its prefix (`--plinkFile`) or as three
  files (`--bedFile`, `--bimFile`, `--famFile`). Use what you would give SAIGE: common
  variants, pruned.
* Options, with SAIGE's names, meanings and defaults: `--numRandomMarkerforSparseKin=2000`
  (markers drawn at random to find the candidate pairs), `--relatednessCutoff=0.125` (pairs
  below it are left out), `--minMAFforGRM=0.01`, `--maxMissingRateforGRM=0.15`,
  `--isDiagofKinSetAsOne=FALSE`, `--nThreads` (default here: all; the result does not depend
  on it), `--memoryChunk` (accepted, not used). `--name=value` or `--name value`.
* Of its own: `--exact`; `--seed=N` (R's seed before the markers are drawn; 1, as SAIGE's
  script sets it); `--export=gcta,grab` (see below).
* Output: SAIGE's two files. The matrix is a Matrix Market file, symmetric, lower triangle
  with the diagonal, samples numbered from 1 in the order of the sample file; values are
  twice the kinship coefficient (0.5 for parent and child), the diagonal is about 1.
* The log (standard error) gives the samples, the markers, how many pass the filters, the
  candidate pairs and the pairs kept. Memory: the fileset is not held in memory; about
  8 kB per sample for the first stage (3.3 GB at 400,000 samples).

## `fitNULLGLMM` (step 1)

```bash
saige_fast fitNULLGLMM --plinkFile=grm_markers --phenoFile=pheno.txt --phenoCol=y --traitType=binary \
    --covarColList=age,sex,pc1,pc2 --qCovarColList=sex --sampleIDColinphenoFile=IID --outputPrefix=out --nThreads=16
# writes out.rda (the null model) and out.varianceRatio.txt, the two files step 2 takes
```

The phenotype file has a header and uses spaces, tabs or commas as separators. Quote
fields that contain the separator. In character covariates a blank is a level, while
an unquoted `NA` marks missing data. A binary phenotype must contain both 0 and 1 and
no other values among the people retained for the fit.

The options are those of `step1_fitNULLGLMM.R` under the same names and with the same
defaults (`saige_fast --help` lists them). The result is SAIGE 1.5.3's on one thread, with
any `--nThreads`: SAIGE's own result changes with its threads from about the seventh digit.
Time is spent in the passes over all markers and samples; it grows with their product and
with the number of iterations, which is larger for a binary trait. With several threads a
second copy of the packed genotypes is held (samples x markers / 4 bytes each).

With a sparse relationship matrix (the files of `createSparseGRM`), as in SAIGE:

```bash
saige_fast fitNULLGLMM --useSparseGRMtoFitNULL=TRUE --sparseGRMFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx \
    --sparseGRMSampleIDFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt \
    --plinkFile=grm_markers --phenoFile=pheno.txt --phenoCol=y --traitType=binary --covarColList=age,sex --sampleIDColinphenoFile=IID --outputPrefix=out
```

Only the samples of the matrix are analysed, no chromosome is left out, and the run uses one
thread, all as in SAIGE; it takes seconds to minutes where the full matrix takes hours. The
fileset is still needed, for the markers of the variance ratios. Every solve factorises the
sparse covariance matrix anew, as SAIGE does (SuperLU's order of operations is reproduced).

With `--useSparseGRMforVarRatio=TRUE` and the files of a sparse matrix the model is fitted with
the full matrix, and the variance ratio file gets the rows `sparse` that step 2 with
`--sparseGRMFile` needs: for every marker of the ratios, the variance with the sparse
covariance matrix from the sparse Cholesky factorisation R's Matrix package makes (CHOLMOD,
reproduced in fast_core). Only the samples of the sparse matrix are analysed.

As SAIGE does, step 1 first creates `<prefix>.rda` (empty, also over one that is there) and
`<prefix>.varianceRatio.txt` (when none is there), then checks the files and options; a stop
after that leaves the two files empty, and a stop in the variance ratios leaves the model
written. Damaged files of the sparse matrix (cut short, an entry that is there more than once,
blank lines or a repeated ID in the file of IDs, no ID among the samples of the model) are read
as R reads them and give SAIGE's result or stop (`docs/SAIGE_NOTES.md`, section 11).

Refused with a message: `--traitType=survival` and the other trait types,
`--useSparseGRMforVarRatio=TRUE` together with `--useSparseGRMtoFitNULL=TRUE`, a matrix for
which R would leave the Cholesky factorisation for another route (a pivot that is exactly
zero, the ordering of METIS), `--sparseGRMFile` without either option,
`--usePCGwithSparseGRM=TRUE`, `--skipVarianceRatioEstimation=TRUE` with a fit on the sparse matrix, `--isLowMemLOCO=TRUE`, `--skipModelFitting=TRUE`, the
sex-specific options, more than 32 covariates fitted in the mixed model
(`--isCovariateOffset=FALSE`), sample IDs outside printable ASCII, files of the sparse matrix that R reads by rules not ported here: a file of sample IDs that `fread()` could read as several columns or with quotes (a comma, `|`, `;`, a tab, a quote or a space within an ID), or with control characters or a carriage return within a line, and a matrix file with hexadecimal numbers, quotes in its header or control characters.

## `SPAtests` (step 2)

```bash
saige_fast SPAtests --bedFile=chr1.bed --bimFile=chr1.bim --famFile=chr1.fam --chrom=1 --LOCO=TRUE \
    --GMMATmodelFile=out.rda --varianceRatioFile=out.varianceRatio.txt --SAIGEOutputFile=chr1.txt --nThreads=16
# writes chr1.txt: CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 MissingRate BETA SE Tstat var p.value ...
```

The options are those of `step2_SPAtests.R`. The model may come from SAIGE or from
saige_fast, and SAIGE's step 2 reads a model of saige_fast. The result file is SAIGE's byte
for byte, with any number of threads. For a binary trait the columns `p.value.NA`, `Is.SPA`,
`AF_case`, `AF_ctrl`, `N_case`, `N_ctrl` follow, with `--is_output_moreDetails=TRUE` the four
genotype counts; for a quantitative trait `N`. `AlleleOrder` is `alt-first` by default, as in
SAIGE: the first allele of the marker table is the one tested (`Allele2` of the output).

Per CPU second step 2 costs what SAIGE's costs: both spend it on the same sums over the
carriers of each marker. What is gained is threads, memory and the start-up of R.

With a sparse relationship matrix, as in SAIGE (any genotype format):

```bash
saige_fast SPAtests --bedFile=chr1.bed --bimFile=chr1.bim --famFile=chr1.fam --LOCO=FALSE \
    --sparseGRMFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx \
    --sparseGRMSampleIDFile=out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt \
    --GMMATmodelFile=out.rda --varianceRatioFile=out.varianceRatio.txt --SAIGEOutputFile=chr1.txt [--is_fastTest=TRUE]
```

* The model is either one fitted on the sparse matrix (`--useSparseGRMtoFitNULL=TRUE`), then
  without `--varianceRatioFile` (its ratio file has no rows `sparse`, and SAIGE stops on it),
  or one fitted on the full matrix whose ratio file has the rows `sparse` (step 1 with
  `--useSparseGRMforVarRatio=TRUE`), from SAIGE or from saige_fast.
* Each marker's variance comes from a solve with the sparse covariance matrix by conjugate
  gradients, stopped where SAIGE stops it (a squared residual of at most 0.02, or 100
  steps); the p-values rest on that accuracy, in both programs.
* `--is_fastTest=TRUE` tests every marker without the matrix first, and again with it only
  when the p-value is below 0.05 (`--pval_cutoff_for_fastTest`, an argument of SAIGE's
  function that its script does not take; the script's value is 0.05). SAIGE switches the
  fast test off without a message in some cases (no variance ratio file, a cut-off of 0);
  so does saige_fast.
* Damaged files of the sparse matrix are read as R reads them: a matrix file cut short
  gives NaN results where R reads a value as NA, an entry that is there more than once is
  added up as R adds it, a blank line in the file of IDs is an ID (the IDs after it move by
  one), and an ID that is there twice pairs the rows as R's `merge()` does; where SAIGE stops, saige_fast stops (`docs/SAIGE_NOTES.md`, section 11).
* A variance ratio file of one column stops, with or without the matrix, as in SAIGE 1.5.3.
  Up to 0.4.0 saige_fast read such a file when no matrix was given.
* The result file is SAIGE's byte for byte, with any number of threads. Here the solves take
  most of the time, and saige_fast needs less CPU time than SAIGE for them
  (`docs/BENCHMARKS.md`).

The genotype file is given as SAIGE takes it; the rest of the command stays the same:

```bash
--bedFile=chr1.bed --bimFile=chr1.bim --famFile=chr1.fam                                   # PLINK 1
--pgenPrefix=chr1 --AlleleOrder=ref-first                                                  # PLINK 2: chr1.pgen, chr1.pvar, chr1.psam
--bgenFile=chr1.bgen --bgenFileIndex=chr1.bgen.bgi --sampleFile=ids.txt --AlleleOrder=ref-first   # BGEN with the index of bgenix
--vcfFile=chr1.vcf.gz --vcfFileIndex=chr1.vcf.gz.csi --vcfField=DS --chrom=1               # VCF, bgzip, CSI index
--savFile=chr1.sav --savFileIndex=chr1.sav.s1r --vcfField=DS --chrom=1                     # SAV with its S1R index
```

Supply one genotype source. If several are present the order of precedence is BGEN,
VCF, SAV, PLINK 1 and PLINK 2. See `docs/SAIGE_NOTES.md`, section 10.

* **PLINK 1:** use a variant-major BED. A sample-major BED must be converted first.
  Give `--idstoIncludeFile` one ID per line. Double quotes around an ID are allowed.
  A range file alone selects no markers. With both files SAIGE uses the ID list.
* **PLINK 2:** `--AlleleOrder=ref-first` is needed (the default `alt-first` is an error for
  this format in SAIGE). The `.pvar` must be there uncompressed (a `.pvar.zst` is not
  found). The first column of the `.psam` is taken as the sample ID, whatever it is. The
  markers are tested in order of chromosome and position, also when the file is not sorted.
  A variant of several alleles is read as one of two (any alternative allele counts);
  several alleles together with phase or dosages anywhere in the file are refused, as in
  SAIGE. `--idstoIncludeFile` and `--rangestoIncludeFile` select nothing for this format:
  the run stops with a result file that holds the header only.
* **BGEN:** layout 2, zlib or zstd, two alleles, diploid, unphased, 8 bits per probability.
  Usual files need `--AlleleOrder=ref-first`. A file without sample identifiers needs
  `--sampleFile` (one ID per line, or the four-column sample file). The markers come in the
  order of the bgenix index: chromosome as text, then position. Of a
  `--rangestoIncludeFile` only the first line is used. `--dosage_zerod_cutoff` and
  `--dosage_zerod_MAC_cutoff` are honoured.
* **VCF and SAV:** `--chrom` is required and must be the name the file uses (`chr1` is not
  `1`). The index must be `<file>.csi` (for SAV `<file>.s1r`); a `.tbi` index stops.
  `--vcfField` is `GT` or `DS` (default `DS`); if the field is not in the file and `HDS`
  is, `HDS` is used without a word, and if neither is there the run ends with exit status 0
  and a result file that holds the header only. A sample with any missing value in the
  field is missing. `--idstoIncludeFile` matches `CHROM:POS:REF:ALT` built from the record,
  not the ID column, and the list must be in order of position; `--rangestoIncludeFile`
  always stops for these formats. Of a record with several alternative alleles the first is
  used; a VCF record without one (ALT `.`) is tested like any other and has `.` as
  `Allele2`. A truncated file can produce partial results and exit 0. An incomplete VCF
  sample row can print an error on standard error or a warning in R. Verify the file
  and the last expected marker before using the results. SAV versions 1 and 2 are read.
* **Threads:** the result is the same with any number. BGEN: the threads decompress and
  decode the markers. PLINK 2: one thread reads the records in order and the others decode them. VCF: one thread cuts the file into
  records, the columns of the samples are parsed on the worker threads, and the BGZF blocks
  are inflated ahead in parallel. SAV: the zstd frames are decoded in order, and the vectors
  of a record are expanded in the workers. A batch of VCF or SAV records holds at most
  256 MB.
* **Damaged files.** A VCF or SAV file that lost its end is not an error for SAIGE, and not
  here: the records before the cut are tested and the exit status is 0, so check the number
  of lines of the result. A BGEN file that is cut short, has a variant of more than two
  alleles, or is of layout 1 stops saige_fast with a message and a non-zero exit status; on
  such files SAIGE itself crashed in the held-out review (a segmentation fault or an abort).
* **A run that stops at a marker** (a BGEN marker with a haploid sample, for instance) ends
  with a non-zero exit status in both programs and leaves the same result file: for these
  formats saige_fast writes a chunk of markers (`--markers_per_chunk`) at a time, as SAIGE
  does, so the chunks that were finished are in the file and the lines of the chunk with
  the stop are not (the header only when the stop is in the first chunk). Where SAIGE
  crashes instead of stopping, what it leaves is not reproduced. Since 0.7.0 a PLINK 1
  fileset is written per chunk too.
* **SAIGE's `<output>.index` file** is written as SAIGE writes it, for every format: after
  each chunk of markers, once its lines are in the result file, a line `Have completed the
  analysis of chunk <i>`, the three lines of its head before the first, and `Have completed
  the analyses of all chunks.` after the last. The chunks are SAIGE's: per chromosome for
  PLINK 1 and PLINK 2 filesets, those of the queries of the bgenix index for BGEN (with one
  chunk, `nEachChunk` is the number of markers), and `--markers_per_chunk` records for VCF
  and SAV. A run that stops has the lines of the chunks finished before the stop; a stop
  before the first chunk leaves no index file (and one that is there as it was). Up to 0.6.1
  saige_fast wrote this file for the set tests only.

Stops as in SAIGE, before anything is read, for every genotype format: an option value
outside SAIGE's range (`--maxMissing` 0 to 1, `--minMAC` at least 0.5, `--minMAF` 0 to 0.5,
`--minInfo` 0 to 1, `--SPAcutoff` at least 0.5, `--dosage_zerod_cutoff` 0 to 0.5,
`--dosage_zerod_MAC_cutoff` from `--dosage_zerod_cutoff` to 100, `--max_MAC_for_ER` at
least 0), `--markers_per_chunk` below 1000. Refused: a `--markers_per_chunk` that is not a
whole number (SAIGE's chunks would then leave markers out).

The set tests (`--groupFile`, with SAIGE's options for them, `saige_fast --help`) write
SAIGE's region file and, where SAIGE writes them, `.singleAssoc.txt`, `.markerList.txt` and
`.index`, byte for byte, with any number of threads. The scratch files SAIGE leaves behind
(`_P1Mat_Chunk_*.bin`, `.singleAssoc.txt_temp`) are not written. What SAIGE does there, and
what is copied: `docs/SAIGE_NOTES.md`, section 12.

With `--is_Firth_beta=TRUE` (binary traits; a quantitative trait ignores it) `BETA` of every
marker whose p-value is at most `--pCutoffforFirth` (0.01) is SAIGE's approximate Firth
estimate, and `SE` is `|BETA|` divided by the normal quantile of half the p-value; the
p-value and the other columns are those of the score test. That holds for the single-variant
file, for `.singleAssoc.txt` and for the region file of BURDEN (`--r.corr=1`); the region file
of SKAT-O keeps its own BURDEN effect, as in SAIGE. The offset of the fit is the one step 1
saved (per chromosome left out, with `--isCovariateOffset=FALSE`); a model without one (from
an older step 1) gets SAIGE's `glm()` of the trait on the covariates. At the end of each chunk
of markers the line `Firth approx was applied to <m> markers. <m> sucessfully converged.`
goes to standard output, as SAIGE prints it. Where the fit meets a Fisher matrix that is
not positive definite (adjusted genotypes that are one value for everybody), SAIGE stops with
`Mat::operator(): index out of bounds`; saige_fast stops there too and leaves the chunks
finished before. On one thread a fit costs saige_fast about what it costs SAIGE (0.07 s
against 0.09 s at 400,000 people, 0.15 s for both at 800,000; the 80-bit sums of OpenBLAS's
`dnrm2` run on the processor's x87 unit, fast_core 0.23.0), and the fits run on the threads
(`docs/BENCHMARKS.md`, section 8): the fit is made in `marker_pval` of `src/step2/mod.rs`,
which the set tests call from `Tester::test` on their workers. What SAIGE does, and what is copied:
`docs/SAIGE_NOTES.md`, section 13.

With `--condition=<id>,<id>,...` (at most 25 markers) every tested marker gets the columns
`BETA_c`, `SE_c`, `Tstat_c`, `var_c`, `p.value_c` and, for a binary trait, `p.value.NA_c`,
conditioned on those markers, as SAIGE computes them; the other columns stay those of the
unconditional test. The IDs are those of the `.bim` for PLINK 1, and `CHROM:POS:REF:ALT` for
PLINK 2, VCF and SAV. What to know (`docs/SAIGE_NOTES.md`, section 14):

* **VCF and SAV:** give the markers in the order of the file. SAIGE reads them with one pass
  of the file's iterator; a marker out of that order, and every marker after it, is lost
  without a message, and the result is that of conditioning on fewer markers. Reproduced.
  With `--idstoIncludeFile` SAIGE stops (`No markers are left in VCF`), as saige_fast does.
* **PLINK 1:** the marker stored first in the fileset is read by SAIGE wherever its reader
  stands, which after the conditioning markers is the marker after the last of them: its row
  then holds that marker's genotypes under the first marker's name. Reproduced.
* **BGEN:** SAIGE stops; saige_fast stops with its message, without a result file.
* **The correction.** For a binary trait, where the conditional statistic is above
  `SPAcutoff^2` while the marker's own test ran no saddlepoint approximation (the exact test
  of the rarest variants, or a statistic at most the cut-off), SAIGE computes the conditional
  approximation from values it never set for that marker. That is stale memory, mostly the
  same from run to run (50 of 2,138 such rows differed between two runs of SAIGE in the
  held-out review), but not the approximation the code means. saige_fast computes it from the
  marker's own values and writes one line `Note: marker <id>: ...` on standard error per
  such row; every other row is SAIGE's. `--exact` stops at the first such marker instead,
  with the chunks finished before written. How common: every binary call with conditioning
  in the held-out review had such rows, 2.1 % of its rows (0.24 % to 9.5 % per call); 2 of
  70 markers in most binary cases of SAIGE's example data; 0.18 % of the rows in the
  simulated biobank runs on a cohort with a sequencing spectrum, none on common markers.
* `--weights_for_condition` is checked as SAIGE checks it and weights the set tests only.
  `--is_fastTest=TRUE` is switched off with conditioning, with SAIGE's message.
* **The set tests** (`--groupFile` with `--condition`) are conditioned as SAIGE conditions
  them: the rows of `.singleAssoc.txt`, the BURDEN tests and the SKAT-O tests. The correction
  above reaches the rows of `.singleAssoc.txt` and the BURDEN tests of a binary trait (`Note:
  the BURDEN test of <region> <group> <cut-off>: ...`). Three more of SAIGE's errors are
  corrected there, each with a line `Note:` per SKAT-O test (also for a cell that repeats a
  corrected test, and for the Cauchy line of a region that combines one) and a count at the end
  (`docs/SAIGE_NOTES.md`, 14.3): with the weights of a group file SAIGE gives the
  pseudo-marker of the ultra-rare markers the weight 0 in the conditioning (a variable never
  set; saige_fast gives 1), and for a quantitative SKAT-O test of one marker SAIGE divides
  `BETA_Burden_cond` and `SE_Burden_cond` by the integer part of `Phi` (it builds the identity
  matrix `diag(Phi)`, of `8 Phi^2` bytes, which on biobank data needs up to petabytes;
  saige_fast divides by `Phi`), and for a binary SKAT-O test of more than one marker SAIGE
  1.5.3 subtracts the diagonal of `VarMatAdjCond`, recycled down the columns, from `Phi`
  (saige_fast subtracts the whole matrix, as SAIGE 1.5.4 does, saigegit/SAIGE#219). `--exact`
  gives SAIGE 1.5.3's values for all three, stops at the first
  corrected marker or BURDEN test, and stops with R's message `cannot allocate vector of
  size ... Gb` where SAIGE's identity matrix would need more than 64 GiB; SAIGE's own limit is
  the memory of its machine.

**The exact test of 13 to 20 carriers** (binary traits, `docs/SAIGE_NOTES.md`, section 9).
SAIGE 1.5.3 counts the configurations of its exact test with factorials in `int`, which
overflow from 13 carriers on, and stops (`vector::_M_range_check: __n (which is 2538) ...`)
or crashes (saigegit/SAIGE#133). With dosages this happens at the default settings: a
dosage of at most 0.2 is zeroed after the allele count is taken, so a count of 4 can have up
to 19 carriers. The default mode counts them exactly, up to 20 carriers, and writes one line
`Note: marker <id>: the exact test of <k> carriers ...` per such test (also for a conditioning
marker, a pseudo-marker or a BURDEN test of the set tests) and a count at the end; the values
are SAIGE 1.5.3's with only the count corrected. `--exact` stops at the first such marker with
the chunks SAIGE finished before it. Tell the user when such Notes appear: SAIGE itself would
not have finished that file.

Refused with a message: BCF files, VCF files that are not compressed with bgzip, `--vcfFilters`,
more than 25 conditioning markers, `--condition` on a
PLINK 1 fileset whose marker IDs are all numbers or with `--weights.beta` of fewer than two
values, `--subSampleFile`, the X chromosome rewrite for males,
`--is_overwrite_output=FALSE` (no restart from SAIGE's `.index` file; the result file is
always written anew), `--max_MAC_for_ER` above 20 (SAIGE resamples at random there), with `--is_Firth_beta=TRUE` a model of at most
two people and a model without offset whose covariates are named in a way SAIGE's formula
would read otherwise (not a syntactic R name, `y`, or a name given twice) or are collinear, files of the sparse matrix that R reads by rules not ported here: a file of sample IDs that `fread()` could read as several columns or with quotes (a comma, `|`, `;`, a tab, a quote or a space within an ID), or with control characters or a carriage return within a line, and a matrix file with hexadecimal numbers, quotes in its header or control characters.

## For other programs

```bash
saige_fast createSparseGRM --plinkFile=mydata --outputPrefix=out --relatednessCutoff=0.05 --export=gcta,grab
saige_fast exportSparseGRM --sparseGRMFile=out_....sparseGRM.mtx --format=gcta [--famFile=<sample file>] [--outputPrefix=p]
```

| Program | What it reads | Made by |
|---|---|---|
| SAIGE, SAIGE-GENE+ | `.mtx` and `.mtx.sampleIDs.txt` | `createSparseGRM` |
| GCTA fastGWA (`--grm-sparse p`) | `p.grm.sp`, `p.grm.id` | `--export=gcta` or `exportSparseGRM --format=gcta` |
| GRAB (`SparseGRMFile`) | `p.SparseGRM.txt` (`ID1 ID2 Value`) | `--export=grab` or `--format=grab` |
| GMMAT `glmmkin(kins = )`, STAAR `fit_null_glmmkin(kins = , use_sparse = TRUE)`, GENESIS | a sparse matrix in R with sample IDs as names | `read_sparse_grm("out_....mtx")` of `r/saige_fast.R` |

`exportSparseGRM` works on a matrix made by SAIGE as well. The numbers in every format are
the ones of the `.mtx` file. Each route was run through the real program
(`docs/VALIDATION.md`, "Other programs"). What to know:

* This is SAIGE's estimator: all markers that pass the filters, each standardised by its
  frequency in the whole sample, missing genotypes filled with the most likely genotype.
  GCTA's own matrix differs from it in the third decimal (it skips missing genotypes pair by
  pair).
* GCTA and GRAB make their sparse matrices with a cut-off of 0.05; SAIGE's default is 0.125,
  which keeps relatives up to the second degree and only some pairs of first cousins, whose
  expected value is the cut-off itself. Give `--relatednessCutoff=0.05` for a matrix like
  theirs.
* Not adjusted for ancestry (see "When to use it").

## From R

```r
source("r/saige_fast.R")                    # needs the program on the PATH, and the package Matrix
res <- createSparseGRM_fast(bedFile = b, bimFile = m, famFile = f, outputPrefix = "out", nThreads = 8)
res$sparseGRM; res$sparseGRMSampleID         # as SAIGE::createSparseGRM() returns them
K <- read_sparse_grm("out_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx")   # with names, for GMMAT and STAAR
export_sparse_grm("out_....mtx", format = "gcta")
```

`createSparseGRM_fast()` has the arguments of `SAIGE::createSparseGRM()` (note its default of
1,000 random markers, where the script has 2,000) plus `exact` and `program`. With
`exact = TRUE` the value is `identical()` to SAIGE's, the files are the same bytes, the
function stops with SAIGE's message where SAIGE stops, and R's random number generator is
left as SAIGE leaves it: like SAIGE's function, it draws the markers from the state of the
session (call `set.seed(1)` first for the script's result). It can be called any number of
times in a session; SAIGE's function cannot (`docs/SAIGE_NOTES.md`).

### Steps 1 and 2 from R

```r
source("r/saige_fast.R")
set.seed(1)   # step1_fitNULLGLMM.R does this before it calls fitNULLGLMM()
fitNULLGLMM_fast(plinkFile = "grm_markers", phenoFile = "pheno.txt", phenoCol = "y", traitType = "binary",
                 covarColList = c("age", "sex"), sampleIDColinphenoFile = "IID", outputPrefix = "out", nThreads = 8)
SPAGMMATtest_fast(bedFile = "chr1.bed", bimFile = "chr1.bim", famFile = "chr1.fam", chrom = "1",
                  GMMATmodelFile = "out.rda", varianceRatioFile = "out.varianceRatio.txt", SAIGEOutputFile = "chr1.txt")
```

The arguments and defaults are those of `SAIGE::fitNULLGLMM()` and `SAIGE::SPAGMMATtest()`
(which differ from the scripts' defaults in places: `isCovariateOffset` is FALSE in the
function and TRUE in the script). Like SAIGE's function, `fitNULLGLMM_fast()` draws from the
session's random generator and leaves it in the state SAIGE leaves it in.
`SPAGMMATtest_fast()` takes the other genotype files under SAIGE's arguments: `pgenPrefix`;
`bgenFile`, `bgenFileIndex`, `sampleFile`; `vcfFile`, `vcfFileIndex`, `vcfField`; `savFile`,
`savFileIndex`.

## Exit status, warnings, errors

* 0: done. 1: stopped, with `Error: <message>` on standard error. Where SAIGE stops (fewer
  markers pass the filters than are to be drawn), the message is SAIGE's.
* `Note:` on standard error: the pair SAIGE does not compare was related and was added
  (`createSparseGRM`); a conditional test was corrected (`SPAtests --condition`, one line per
  marker or test and a count at the end).
* As with SAIGE, the file of sample IDs is written before the markers are read, so it exists
  after a stop.

## Do not

* Do not give `--numRandomMarkerforSparseKin` more markers than pass the filters: the program
  stops, as SAIGE does.
* Do not conclude from one differing file of SAIGE that the port is off: on processors with
  AVX-512 SAIGE now and then differs from itself in a value or two. Run SAIGE again
  (`validation/repeat_saige.sh`). To run SAIGE cheaply, hold it to one thread:
  `RCPP_PARALLEL_NUM_THREADS=1 createSparseGRM.R ...` (`--nThreads=1` alone does not hold it).
* Do not use the matrix as a full relationship matrix: pairs below the cut-off are absent.
* Do not pass an unpruned sequencing fileset: it works, but SAIGE's method is meant for
  common, pruned markers, and the time of the second stage grows with the markers.
* Do not compare a model of step 1 with one SAIGE fitted on several threads, or without
  `RCPP_PARALLEL_NUM_THREADS=1`: SAIGE's own models differ between numbers of threads. Compare
  with SAIGE on one thread.
* Do not expect step 2 without a sparse matrix to need less CPU time than SAIGE's: it needs
  the same. Use the threads. (With `--sparseGRMFile` it needs less: `docs/BENCHMARKS.md`.)
* Do not expect the set tests to keep every thread busy: the markers of a region, its
  pseudo-markers and its BURDEN tests run on the threads, but the regions come one after the
  other and the sums of a region are made on one thread. On 32 threads at 400,000 and 800,000
  people BURDEN used about 4 cores' worth of CPU time and SKAT-O 12 to 15
  (`docs/BENCHMARKS.md`, section 8).
* saige_fast reads no table of statistics and no p-value: nothing here depends on one.

# Part 2: improving this repository

## Build and test

```bash
./build.sh                      # cargo build --release, then selftest
cargo test --release            # the bundled answer key (tests/key): 66 cases from SAIGE, every byte, with and without vector instructions
```

No R and no SAIGE are needed for the tests. The key is rebuilt inside the container of the
original (`container/original/saige_original.def`) with `bash tests/key/make_key.sh`; nothing
in `tests/key/cases` or `tests/key/sets` is edited by hand. A new case is a line in
`tests/key/cases.tsv` (and, for new data, a line in `SETS` of `tests/key/make_sets.py`).

## Which file holds what

| File | Holds |
|---|---|
| `src/geno.rs` | the fileset as SAIGE loads it: counts per marker, frequency, the fill for missing genotypes, the filters, the standardised values, all in SAIGE's `float` arithmetic |
| `src/sparse.rs` | the method: the markers R draws (`sample()` after `set.seed(1)`), the first stage (every pair on the drawn markers, through `arma::dot`, that is OpenBLAS's `sdot`), the pair SAIGE's loop leaves out, the cut-off |
| `src/refine.rs` | the second stage: every candidate pair and the diagonal on all markers, a `float` sum in the order of the markers, sixteen pairs at a time |
| `src/export.rs` | SAIGE's file read back; the files for GCTA and GRAB |
| `src/main.rs` | the commands, the options, `selftest` |
| `r/saige_fast.R` | the functions for R |
| `tests/key.rs`, `tests/key/` | the answer key and what makes it |
| `validation/` | `campaign.sh` (SAIGE and saige_fast back to back), `call_from_r.R`, `consumers/` (the matrix in GCTA fastGWA, GMMAT, STAAR, GRAB), `makers/` and `public/makers.sh` (GCTA, KING, PLINK 2, FastSparseGRM on the same people), `public/` (the 1000 Genomes campaign), `synthetic/` (simulated cohorts) |
| `container/` | the images of the tool; `container/original/` the recipes of SAIGE and of the other programs |
| `docs/` | VALIDATION, BENCHMARKS, SAIGE_NOTES (what the result rests on, the errors of SAIGE); `releases/vX.Y.Z.md` |

From [fast_core](https://github.com/fast-genetics/fast_core): `fast_openblas` (OpenBLAS's
`sdot` in the order of its kernel, for many pairs at once), `fast_rlib` (R's `set.seed` and
`sample`), `fast_rstats` (`matrixmarket`: the file `Matrix::writeMM` writes; numbers as R
pastes them into the file name).

Steps 1 and 2:

| Path | Holds |
|---|---|
| `src/step1/frame.rs`, `prep.rs` | the phenotype table as R builds it; the transform of the covariates and the fits without the relationship matrix |
| `src/step1/geno1.rs`, `kernel.rs`, `solver.rs` | the packed genotypes; the two inner loops with AVX2 and FMA; the product with the relationship matrix and the conjugate-gradient solve, on one or several threads |
| `src/rsparse.rs` | the two files of a sparse matrix as R reads them in steps 1 and 2, also when they are damaged, through fast_core: `readMM` (`fast_cholmod::matrix176::read_mm_scan`), `fread` of the IDs (`fast_base::fread::one_character_column`), `merge` (`fast_rstats::text::merge_rows_with_repeats`) |
| `src/step1/sparse_grm.rs` | the sparse relationship matrix cut to the samples of the model, its product with a vector and the solve through `fast_superlu` |
| `src/step1/fit.rs`, `varratio.rs`, `model.rs` | the average-information fit, the variance ratios (with `--useSparseGRMforVarRatio=TRUE` also those with the sparse matrix, through `fast_cholmod`), the model as R saves it |
| `src/step1/arma.rs`, `cli.rs` | Armadillo's operations on floats; the options of step 1 |
| `src/step2/mod.rs` | the model, the order of the markers, the score tests, the result file, the options; the PLINK 1 fileset |
| `src/step2/spa.rs`, `er.rs`, `num.rs` | the saddlepoint approximation; the exact test; printing, sums and tails |
| `src/step2/cond.rs` | the conditioning (`--condition`): the lookup of the markers per format, their own tests and `pinv()` of their matrix, the conditional block of every tested marker, and the correction of 14.2 (`--exact`); the position of SAIGE's PLINK 1 reader is followed in `mod.rs` (`plink_seek`, `plink_read`) |
| `validation/step2/cases_cond.txt`, `cases_small_cond.txt`, `make_cond_inputs.sh`, `corrected_rows.py`, `corrected_rows_cond.tsv`, `corrected_rows_small_cond.tsv`, `check_corrected_spa.R` | the conditioning cases (SAIGE's example files; the bundled key, `tests/key/step12/s2c`), their inputs, the rows the default mode corrects (found from SAIGE's files; the tests require exactly these), and the corrected values against an independent computation (`--features cond_dump`) |
| `src/step2/firth.rs` | the Firth estimate (`fast_logistf_fit_simple`), every Armadillo expression as it reaches OpenBLAS and LAPACK (`fast_openblas::v0334::lapack`); where it is made and the offset are in `mod.rs` |
| `validation/step2/cases_firth.txt`, `cases_small_firth.txt`, `make_small_firth.py`, `make_firth_models.R`, `make_firth_fits.R`, `make_strong_markers.R` | the Firth cases (SAIGE's example files; the bundled key, `tests/key/step12/s2fi`), the fileset of hard markers and the one that stops (`tests/key/step12/firth`), models without offset, the fit by itself against SAIGE's `fast_logistf_fit()` (`firth/fits`), markers whose p-values underflow |
| `src/step2/source.rs` | the other genotype formats: the trait `Source` (a reader hands over one marker after the other, as SAIGE's `Unified_getOneMarker` does), which reader is opened, the loop over the markers and its threads |
| `src/step2/bgen.rs` | BGEN as SAIGE's own parser reads it (layout 2, zlib or zstd); the sample file; the bgenix index, read as the SQLite file it is, in the order SQLite returns its rows |
| `src/step2/pgen.rs` | PLINK 2: the variant and sample tables as SAIGE reads them, the records of the genotype file as pgenlib decodes one variant (the record types, the lists of differences, records that refer to an earlier variant, dosages) |
| `src/step2/vcf.rs` | VCF and SAV as SAIGE reads them through savvy: the CSI index and which records a query of a region returns, the text of a record, a FORMAT field as numbers, what SAIGE computes from them; opens SAV files through `sav.rs` |
| `src/step2/bgzf.rs` | a bgzip-compressed file block by block, with the virtual offsets the index is compared with |
| `src/step2/region.rs` | the set tests (`SAIGE.Region()` with `mainRegionInCPP()`; the markers of a region on worker threads, `Pool`, their sums in SAIGE's order), on fast_core's `fast_boost::v190` (Boost's beta density in `long double` on the processor's own x87 instructions, `v190::native`, and the Cauchy distribution), `fast_rlib::nmath::r452` (`dbeta`, `qchisq(log.p = TRUE)`), `fast_base::fwrite` and `fast_rstats::text::as_numeric` |
| `validation/step2/cases_sets_cond.txt`, `cases_small_sets_cond.txt`, `corrected_rows_sets.py`, `corrected_rows_sets_cond.tsv`, `corrected_rows_small_sets_cond.tsv` | the set tests conditioned on markers (SAIGE's example files; the bundled key, `tests/key/step12/s2gc`) and the tests the default mode corrects there: rows of `.singleAssoc.txt` and BURDEN tests (14.2), SKAT-O tests (`skato`: the weight of the ultra-rare markers; `skatobeta`: the BURDEN effect of one marker; `skatophi`: `Phi_cond` of a binary test of more than one marker), and the Cauchy lines that combine them (`skatocauchy`, `burdencauchy`): every changed line is named, and the list is checked against SAIGE's files in both directions; the tests require exactly these |
| `validation/step2/cases_sets.txt`, `cases_small_sets.txt`, `make_set_inputs.sh`, `validation/synthetic/make_groups.py` | the set-test cases (SAIGE's example files; the bundled key, `tests/key/step12/s2g`) and their group files |
| `validation/step2/known_differences_small_sets.tsv` | the values of SAIGE's bundled set-test files that saige_fast writes otherwise on targets without x87 instructions, with both texts (a beta weight that the processor's x87 instructions do not round correctly; `docs/SAIGE_NOTES.md`, section 12); the test requires exactly this list there, and every byte on x86-64 |
| `src/step2/sav.rs` | SAV: the zstd frames, the S1R index, the records of format versions 1 and 2 (sparse vectors, the positional Burrows-Wheeler transform undone) |
| `tests/step12.rs`, `tests/key/step12/` | the bundled answer key of both steps (SAIGE 1.5.3 on 240 simulated people); `fmt/` the same fileset in the other formats, `s2f/` SAIGE's results on them |
| `validation/step2/cases_formats.txt`, `cases_small_formats.txt` | the step 2 cases on the other formats (SAIGE's example files; the bundled key) |
| `validation/step2/cases_small_er.txt`, `make_small_er.py`, `saige_er_count.diff` | the exact test of 13 to 20 carriers (the bundled key, `tests/key/step12/er`): a VCF of dosages and the PLINK fileset, SAIGE 1.5.3's files and those of SAIGE 1.5.3 with only the count corrected (the patch) |
| `validation/step2/cases_small_cut.txt`, `make_small_cut.py` | the cases on VCF and SAV files that were cut short and on a record with ALT `.`, and what makes their files |
| `validation/heldout/2026-12-14-condsets/` | the held-out set of the review of conditioning in the set tests (151 calls on simulated data, with its manifest, SAIGE's files, the reviewer's prediction of the corrected tests, `scripts/predict_sets.py`, and `results/`: the first run, 138 of 151, and the rerun after the fix, 151 of 151; `docs/VALIDATION.md`, "Held-out review of conditioning in the set tests"); not to be changed, except its results section |
| `validation/heldout/2026-12-13-cond/` | the held-out set of the review of conditioning (154 calls on simulated data, with its manifest, SAIGE's files and the reviewer's prediction of the corrected rows, `scripts/predict.py`; `docs/VALIDATION.md`, "Held-out review of conditioning"); not to be changed, except its results section |
| `validation/heldout/2026-12-12-firth/` | the held-out set of the review of the Firth estimate (207 calls on simulated data, with its manifest and SAIGE's files; `docs/VALIDATION.md`, "Held-out review of the Firth estimate"); not to be changed, except its results section |
| `validation/heldout/2026-12-10/` | the held-out set of the review of the genotype formats (128 calls on simulated data, with its manifest; `docs/VALIDATION.md`, "Held-out review"); not to be changed |
| `validation/step2/make_pgen_inputs.sh`, `make_pgen_more.R`, `pgen_add_allele_counts.R`, `pgen_contents.sh` | the PLINK 2 filesets of the cases, and which record types they hold |
| `validation/step2/make_small_formats.sh`, `make_small_sav.sh`, `add_dosage.py` | the files of `tests/key/step12/fmt` |
| `validation/bench_formats.sh`, `validation/synthetic/make_formats.sh` | the benchmark of step 2 on the formats; a simulated cohort in the formats (`cohorts_formats.tsv`: the hashes of those files) |
| `tests/step1_record.rs`, `validation/step1/record.R` | every intermediate result of SAIGE's step 1, recorded and replayed (needs the records) |
| `validation/step1/`, `validation/step2/` | the case lists and `run_cases.sh` (SAIGE or saige_fast over the cases) |
| `validation/bench_step12.sh`, `validation/step12_from_r.R` | the benchmark of both steps; the calls from R against SAIGE's functions |
| `examples/sim_fileset.rs`, `examples/sim_pheno.rs` | the small simulated fileset and its phenotypes of the bundled key |
| `validation/synthetic/simulate.py`, `cohorts.tsv` | the reference simulator of the port-tool skill (with `--mixed-model-table` for the phenotype table of a mixed model) and the cohorts of the benchmarks with their hashes |

## Rules for a change

* **A change to a code path that affects results comes with the validation rerun:** `cargo
  test --release`, and for `src/geno.rs`, `src/sparse.rs` and `src/refine.rs` the public
  campaign (`docs/VALIDATION.md`, "Running it"). The exact mode must stay identical; do not
  loosen a comparison.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* **Everything is `float` arithmetic in a fixed order.** The first stage is OpenBLAS's
  kernel: four running sums of eight lanes with fused multiply-adds, folded in its order,
  the last elements in double. The second stage is a product rounded to `float`, then a sum
  rounded to `float`, marker after marker; never a fused multiply-add there. Tiles, threads
  and vectors may change which pair is computed when, never the order within a pair.
* **A correction** goes into the default mode only, is reported in a `Note:` line, has its
  case in the key (`tests/key.rs` checks that the default mode differs from the exact mode by
  nothing else) and its paragraph in `docs/SAIGE_NOTES.md` and in the README's folded section. Every error written down in
  `docs/SAIGE_NOTES.md`, corrected or not, gets its mark in its section "What is reported to
  SAIGE's maintainers" (report it to SAIGE's maintainers or not, and why), by the rule of the
  `port-tool` skill, step 7; no agent files a report on its own.
* **Never call a function of the system's maths library in code that produces results**
  (`sqrt` and `mul_add` are exact and allowed). Use fast_core's.
* **Vector instructions sit behind `#[cfg(target_arch = "x86_64")]` and a run-time check**,
  with the plain path beside them, which the tests run on every machine (`SAIGE_FAST_PLAIN=1`).
  Check the other targets before pushing: `cargo check --release --tests --target
  aarch64-apple-darwin` (and `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`). That is
  weaker than running the tests there.
* **A change to a reader of a genotype format** (`src/step2/{source,bgen,pgen,vcf,bgzf,sav}.rs`)
  comes with the format cases rerun against SAIGE's files (`docs/VALIDATION.md`, section 7):
  the result file must stay the same bytes, and where SAIGE stops the exit status and the
  state of the result file must stay the same. The readers link no library of the formats;
  keep it so.
* **Steps 1 and 2 have one mode:** SAIGE 1.5.3 on one thread, except for SAIGE's bugs. The
  rule for those: the default mode fixes the bug and names every corrected value in a `Note:`
  line (with a count at the end); `--exact` reproduces SAIGE's bytes, or stops with a message
  where they cannot be reproduced. The corrected values have a list made from SAIGE's files
  and a test that requires exactly that list. So far they are in the conditioning
  (`docs/SAIGE_NOTES.md`, 14.2 and 14.3) and the exact test of 13 to 20 carriers (section 9,
  whose list is the `Note:` lines of `the_exact_test_of_more_than_12_carriers_...` in
  `tests/step12.rs`). A speed-up must keep every sum in SAIGE's order (the
  tests replay SAIGE's files byte for byte); a change of the arithmetic would be a second,
  named mode with its own validation, not a change of this one.
* **The threads of step 1** split the markers for the dot products and the samples for the
  sums, never a sum; `the_vector_forms_give_the_bits_of_the_plain_path` in `tests/step12.rs`
  holds the vector forms and the threads to the plain path.
* **The threads of the set tests** (`Pool` in `src/step2/region.rs`): the markers of a region
  are taken from the genotype file in SAIGE's order on one thread, handled on the workers
  (`Tester::marker`: read, filled in, flipped, filtered, weighted, tested) and taken back in
  the order of the markers, where every sum over markers and what SAIGE carries from one
  marker to the next are made. A worker's job must not depend on another marker. A step of a
  test after its p-value belongs in `Tester::test`, which the markers, the pseudo-markers of
  the ultra-rare variants and the BURDEN tests of the cells all call on the workers.
* **A new export format** is added in `src/export.rs`, and is not announced before the real
  program has read it in `validation/consumers/`.
* **Releasing:** raise `version` in `Cargo.toml` and add `docs/releases/vX.Y.Z.md` in a pull
  request; the release is made when it is merged. See
  [CONTRIBUTING.md](CONTRIBUTING.md) and the organisation's rules linked there.

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
