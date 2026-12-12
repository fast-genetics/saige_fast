# Third-party work this tool is built on

saige_fast is distributed under the GNU General Public License, version 3 or (at your
option) any later version (see `LICENSE`). It follows the code of the original operation for
operation. This file lists, per source file, what was followed.

## SAIGE 1.5.1 (GPL (>= 2), Wei Zhou and the SAIGE authors)

https://github.com/saigegit/SAIGE, version 1.5.1, as in the image
`wzhou88/saige@sha256:3ddcae781a74ceac3406ff2058fdd1fa4ba3df91ae00545359ffbb401d7a7a01`.
The method of the sparse relationship matrix: Zhou W, Zhao Z, Nielsen JB, et al. Scalable
generalized linear mixed model for region-based association tests in large biobanks and
cohorts. Nature Genetics 52: 634-639 (2020). doi:10.1038/s41588-020-0621-6

* `src/geno.rs`: the loading of the fileset in `src/SAIGE_fitGLMM_fast.cpp` (`setGenoObj`,
  `Get_OneSNP_Geno_atBeginning`: the counts, the frequency, the fill for missing genotypes,
  the two filters, the standardisation).
* `src/sparse.rs`: `createSparseGRM()` of `R/SAIGE_createSparseGRM.R` (the markers that may
  be drawn, the draw, the message when there are too few), `createSparseKinParallel()` of
  `R/SAIGE_fitGLMM_fast.R`, and in `src/SAIGE_fitGLMM_fast.cpp`
  `Get_MultiMarkersBySample_StdGeno_Mat` and `findIndiceRelatedSample` with its loop over the
  pairs (the first stage).
* `src/refine.rs`: `refineKin`, `setSparseKinLookUpArr`, `parallelcalsparseGRM`,
  `Get_Diagof_StdGeno` and `get_DiagofKin` of `src/SAIGE_fitGLMM_fast.cpp` (the second stage
  and the diagonal).
* `src/main.rs`: the options of `extdata/createSparseGRM.R` and the names of its output files.
* `r/saige_fast.R`: the argument list of `createSparseGRM()`.
* `tests/key/saige_example/example.*`: SAIGE's example fileset
  `extdata/input/plinkforGRM_1000samples_10kMarkers`, unchanged, under another name.
* `tests/key/cases/`: what SAIGE 1.5.1 wrote for the cases of `tests/key/cases.tsv`.

## SAIGE 1.5.3 (GPL (>= 2), Wei Zhou and the SAIGE authors)

https://github.com/saigegit/SAIGE, tag v1.5.3, as in the image pinned in
`container/original/saige_1.5.3.def`. The methods: the two papers above and in the README
(Zhou et al. 2018 for the mixed model with the saddlepoint approximation, Zhou et al. 2020).

* `src/step1/frame.rs`, `prep.rs`, `fit.rs`, `varratio.rs`, `model.rs`, `mod.rs`, `cli.rs`:
  `extdata/step1_fitNULLGLMM.R` and, of `R/SAIGE_fitGLMM_fast.R`, `fitNULLGLMM()`,
  `Covariate_Transform()`, `checkPerfectSep()`, `glmmkin.ai_PCG_Rcpp_Binary()`,
  `glmmkin.ai_PCG_Rcpp_Quantitative()`, `Get_Coef()`, `ScoreTest_NULL_Model()`,
  `extractVarianceRatio()`.
* `src/step1/geno1.rs`, `solver.rs`, `kernel.rs`: of `src/SAIGE_fitGLMM_fast.cpp`, the
  genotype object for step 1 (`setgeno`, the markers set aside for the variance ratios),
  `parallelCrossProd` and its leave-one-chromosome-out form, `getPCG1ofSigmaAndVector`,
  `getDiagOfSigma`, `GetTrace`, `getAIScore`, `fitglmmaiRPCG` and their forms for a
  quantitative trait, `getSigma_X`, `getSigma_G`.
* `src/step2/mod.rs`: `extdata/step2_SPAtests.R`, `SPAGMMATtest()` of `R/SAIGE_Test_main.R`,
  `ReadModel()` and `Get_Variance_Ratio()` of `R/readInGLMM.R`, `setGenoInput()` of
  `R/Geno.R`, `SAIGE.Marker()` of `R/SAIGE_SPATest_Marker.R`, and of the C++ code
  `mainMarkerInCPP` and the writer of the result file (`src/Main.cpp`), `PlinkClass`
  (`src/PLINK.cpp`), `imputeGenoAndFlip` (`src/UTIL.cpp`), `scoreTestFast`,
  `scoreTestFast_noadjCov`, `getadjGFast`, `getMarkerPval` and `assignVarianceRatio`
  (`src/SAIGE_test.cpp`).
* `src/step2/spa.rs`: `src/SPA.cpp` and `src/SPA_binary.cpp`.
* `src/step2/firth.rs`: `fast_logistf_fit_simple` (`src/SAIGE_test.cpp`); in
  `src/step2/mod.rs` the Firth part of `getMarkerPval` (`src/SAIGE_test.cpp`) and of
  `ReadModel()` (`R/readInGLMM.R`: the offset, the `glm()` of the trait on the covariates),
  and the notes `SPAGMMATtest()` prints for SKAT-O. The test `the_firth_fit_gives_the_bits_of_saige`
  compares the fit with `fast_logistf_fit` (`src/Main.cpp`).
* `src/step2/er.rs`: `src/ER_binary_func.cpp`, `src/Binary_HyperGeo.cpp`,
  `src/Binary_ComputeExact.cpp`, which SAIGE took from the R package SKAT (Seunggeun Lee and
  the SKAT authors, GPL (>= 2)).
* `src/step2/source.rs`: `Unified_getOneMarker` and the loop over the markers of
  `mainMarkerInCPP` (`src/Main.cpp`) for the genotype formats other than PLINK 1.
* `src/step2/bgen.rs`: SAIGE's own BGEN parser in `src/BGEN.cpp` (`setBgenObj`,
  `setPosSampleInBgen`, `getOneMarker`, `Parse2`), the BGEN parts of `setGenoInput()`
  (`R/Geno.R`) and of `SAIGE.Marker()` (`R/SAIGE_SPATest_Marker.R`).
* `src/step2/pgen.rs`: `PgenClass` of `src/PGEN.cpp` and the PGEN parts of `checkGenoInput()`
  and `setGenoInput()` (`R/Geno.R`).
* `src/step2/vcf.rs`, `sav.rs`: `VcfClass` of `src/VCF.cpp` and the iterator of
  `src/variant_group_iterator.hpp`.
* `r/saige_fast.R`: the argument lists of `fitNULLGLMM()` and `SPAGMMATtest()`.
* `tests/key/step12/s1`, `s2`, `s2f`, `s2fi`: what SAIGE 1.5.3 wrote for the cases of
  `validation/step1/cases_small.txt`, `validation/step2/cases_small.txt`,
  `validation/step2/cases_small_formats.txt` and `validation/step2/cases_small_firth.txt`;
  `tests/key/step12/firth`: simulated filesets made by `validation/step2/make_small_firth.py`,
  two models of SAIGE without offset (`make_firth_models.R`) and the fits of SAIGE's
  `fast_logistf_fit` (`make_firth_fits.R`).
* `validation/step1/cases.txt`, `validation/step2/cases.txt` and
  `validation/step2/cases_formats.txt` name files of SAIGE's example data (`extdata/input`),
  which are not copied here.

## Through fast_core

The routines of other libraries that SAIGE's result rests on are reproduced in
[fast_core](https://github.com/fast-genetics/fast_core), with their own answer keys and
notices (`THIRD_PARTY.md` there):

* OpenBLAS 0.3.30 (BSD 3-Clause): `sdot` with the kernel for processors with AVX2 and FMA
  (`kernel/x86_64/sdot.c`, `sdot_microk_haswell-2.c`), in `fast_openblas`.
* Armadillo 15 (Apache-2.0): `arma::dot` of two float vectors (its own loop up to 32
  elements, the BLAS beyond), in `fast_openblas`.
* R 4.4 (GPL-2 or later): `set.seed()` and `sample()` (`fast_rlib`), a number as
  `paste0()` writes it (`fast_rstats::text`).
* For steps 1 and 2 (fast_core 0.12.0): OpenBLAS 0.3.34 (level 1, `gemv`, `gemm`, the small
  Cholesky routines; `fast_openblas::v0334`), R 4.5.2 (`glm.fit`, `lm.fit`, `qr`, `solve`,
  matrix products over that BLAS: `fast_r_openblas`; the format of `save()`:
  `fast_rstats::serialize`; `pnorm`, `qnorm`, `pchisq`, `lbeta`: `fast_rlib`; the order of
  text: `fast_rstats::text`), data.table 1.18.6 (`fread`'s reading of numbers: `fast_base`),
  glibc (`exp`, `log`, `pow`: `fast_libm`). Armadillo 15.6 (Apache-2.0): which products go to
  the BLAS and how sums are accumulated, in `src/step1/arma.rs` and `src/step2/num.rs`.
  `lchoose` of R (`src/nmath/choose.c`) is in `src/step2/num.rs`.
* SuperLU 7.0.1 (BSD-3-Clause, the Regents of the University of California through Lawrence
  Berkeley National Laboratory) with its copy of COLAMD (Timothy A. Davis and Stefan
  Larimore): `dgssv` as Armadillo's `spsolve()` calls it, in `fast_superlu` (fast_core
  0.14.0), for step 1 with a sparse relationship matrix (`src/step1/sparse_grm.rs`, which
  follows `gen_sp_Sigma`, `gen_spsolve_v4`, `getCrossprodMatAndKin` of
  `src/SAIGE_fitGLMM_fast.cpp` and `getsubGRM()` of `R/SAIGE_fitGLMM_fast.R`).
* The R package Matrix 1.7-6 (GPL-2 or later; Douglas Bates, Martin Maechler, Mikael Jagan)
  with the CHOLMOD 5.2.0 (LGPL-2.1 or later and GPL-2 or later, Timothy A. Davis) and AMD
  3.3.1 (BSD-3-Clause; Timothy A. Davis, Patrick R. Amestoy, Iain S. Duff) it bundles:
  `readMM`, the subset, `diag<-` and `solve(<dsCMatrix>, b, sparse = TRUE)`, in
  `fast_cholmod` (fast_core 0.17.0), for the variance ratios of step 1 with
  `--useSparseGRMforVarRatio=TRUE` (`src/step1/varratio.rs`, which follows `getSparseSigma()`
  and `extractVarianceRatio()` of `R/SAIGE_fitGLMM_fast.R`).
* Boost 1.90 (Boost Software License): for the single-variant tests no code was followed;
  the two functions SAIGE takes from it there (the upper tail of the chi-square distribution
  with one degree of freedom, the normal quantile) are computed from their definitions in
  `src/step2/num.rs`. For the set tests (fast_core 0.19.0) the density of the beta
  distribution and the Cauchy distribution follow Boost's code as the R package BH 1.90.0-1
  holds it (`fast_boost::v190`), on the `long double` functions of glibc 2.31 (LGPL-2.1 or
  later; `fast_libm::v231::x87`); with them R 4.5.2's `dbeta`, `qchisq(log.p = TRUE)` and
  `as.numeric()` (`fast_rlib::nmath::r452`, `fast_rstats::text`) and data.table 1.18.6.1's
  `fwrite()` of a number (MPL-2.0; `fast_base::fwrite`).
* For the Firth estimate of step 2 (fast_core 0.22.0, `dnrm2` on the x87 unit since 0.23.0): the LAPACK routines `dgeqrf`,
  `dorgqr`, `dpotrf` and `dpotri` (modified BSD; the University of Tennessee and the LAPACK
  authors) as OpenBLAS 0.3.34 builds them, with its `dsyrk`, `dgemv` and `dnrm2`, in
  `fast_openblas::v0334::lapack`; R 4.5.2's `glm()` for the offset of a model without one
  (`fast_r_openblas::glm`).
* The R package Matrix 1.7-4 with SuiteSparse CHOLMOD (the Check module, LGPL-2.1 or later):
  the file `writeMM()` writes for a symmetric sparse matrix (`fast_rstats::matrixmarket`).

## The genotype formats of step 2

SAIGE reads BGEN files with its own parser, PLINK 2 filesets through pgenlib, and VCF and
SAV files through savvy. saige_fast links none of these libraries and contains no code of
them: the readers in `src/step2/` are written in Rust from the published descriptions of the
formats and from what SAIGE's readers do with a file. Where the result depends on how a
library behaves, that behaviour was read from the library's source and is reproduced:

* pgenlib of plink-ng 2.0.0-a.6.16 (Christopher Chang; LGPL-3.0 or later), as SAIGE uses it:
  what `PgrGet1D()` and `Dosage16ToDoubles()` give for one variant (the record types, the
  lists of differences, records that refer to an earlier variant and the cache of that
  variant, the dosage track), and its error codes as SAIGE prints them, in
  `src/step2/pgen.rs`. The format: the PGEN specification of plink-ng.
* savvy 2.2.0 with its bgzip reader of shrinkwrap (Jonathon LeFaive; both MPL-2.0), as SAIGE
  uses it: which records a query of a region returns from a CSI or an S1R index and in which
  order, how the text of a VCF record becomes values, where reading ends, and the records of
  SAV format versions 1 and 2, in `src/step2/vcf.rs`, `bgzf.rs` and `sav.rs`. The formats:
  the VCF, BGZF and CSI specifications of hts-specs, and savvy's description of SAV.
* The bgen library (Gavin Band; Boost Software License): SAIGE parses a BGEN file with code
  of its own (listed above), and no code of the library was followed here. Its program
  bgenix writes the `.bgi` index, an SQLite file, which
  `src/step2/bgen.rs` reads directly from the documented file format of SQLite, in the order
  SQLite returns the rows of the table. The format: the BGEN specification, version 1.2.
* `tests/key/step12/fmt`: the bundled simulated fileset written in these formats by PLINK 2,
  bgenix, bcftools and the `sav` program of savvy (`validation/step2/make_small_formats.sh`,
  `make_small_sav.sh`); simulated data, no data of others.

Crates that are compiled into the program for decompression (each with the crates it
depends on, as `Cargo.lock` lists them):

* [flate2](https://crates.io/crates/flate2) 1.1 (MIT OR Apache-2.0): zlib and gzip streams
  (the blocks of BGEN, the blocks of a bgzip-compressed VCF; it was already used through
  fast_core). With it miniz_oxide (MIT OR Zlib OR Apache-2.0), zlib-rs (Zlib), crc32fast
  (MIT OR Apache-2.0), adler2 (0BSD OR MIT OR Apache-2.0), simd-adler32 (MIT) and cfg-if
  (MIT OR Apache-2.0).
* [ruzstd](https://crates.io/crates/ruzstd) 0.8 (MIT): a zstd decoder written in Rust (the
  blocks of BGEN with zstd, the frames of SAV). With it
  [twox-hash](https://crates.io/crates/twox-hash) 2.1 (MIT).

## File formats of other programs

`src/export.rs` writes files that GCTA (`.grm.sp`, `.grm.id`; Yang Lab, Westlake University)
and the R package GRAB (`SparseGRMFile`; Wenjian Bi and the GRAB authors, GPL (>= 2)) read.
No code of either was followed: the formats are as their documentation and example files
have them, and the files were checked by running the programs
(`validation/consumers/`).

## Validation only

`validation/` runs, and does not contain, SAIGE, GCTA 1.95.4, KING 2.3.2, PLINK 2, and the R
packages GMMAT, STAAR, GRAB, GENESIS and FastSparseGRM (recipes in `container/original/`).
`validation/synthetic/simulate.py` is the reference script of the organisation's
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/references/simulate.py)
(first written for popkin_fast), and `validation/public/merge_chr.py` comes from
[popkin_fast](https://github.com/fast-genetics/popkin_fast) of this organisation.
