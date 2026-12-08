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
* The R package Matrix 1.7-4 with SuiteSparse CHOLMOD (the Check module, LGPL-2.1 or later):
  the file `writeMM()` writes for a symmetric sparse matrix (`fast_rstats::matrixmarket`).

## File formats of other programs

`src/export.rs` writes files that GCTA (`.grm.sp`, `.grm.id`; Yang Lab, Westlake University)
and the R package GRAB (`SparseGRMFile`; Wenjian Bi and the GRAB authors, GPL (>= 2)) read.
No code of either was followed: the formats are as their documentation and example files
have them, and the files were checked by running the programs
(`validation/consumers/`).

## Validation only

`validation/` runs, and does not contain, SAIGE, GCTA 1.95.4, KING 2.3.2, PLINK 2, and the R
packages GMMAT, STAAR, GRAB, GENESIS and FastSparseGRM (recipes in `container/original/`).
`validation/synthetic/simulate.py` and `validation/public/merge_chr.py` come from
[popkin_fast](https://github.com/fast-genetics/popkin_fast) of this organisation.
