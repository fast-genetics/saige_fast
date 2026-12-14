# SPDX-License-Identifier: GPL-3.0-or-later
# Steps 1 and 2 called from R: fitNULLGLMM_fast() and SPAGMMATtest_fast() of r/saige_fast.R
# against SAIGE::fitNULLGLMM() and SAIGE::SPAGMMATtest(), one call per R process.
#
#   Rscript validation/step12_from_r.R run <case number> <saige|fast> <saige_fast program> <tests/key/step12> <out directory>
#   Rscript validation/step12_from_r.R compare <out directory> <number of cases>
#
# `run` saves the model (as R loads it), the bytes of the variance ratio file, the name of the
# result file of step 2, the state of the random generator after step 1, and the times;
# `compare` says for every case whether SAIGE and saige_fast left the same.
args <- commandArgs(trailingOnly = TRUE)
# the sparse matrix SAIGE made of the bundled fileset (case 5)
g <- if (length(args) >= 5) file.path(args[5], "sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx") else ""
cases <- list(
    list(name = "binary, the defaults of the function", seed = 1, s1 = list(phenoCol = "y_binary", traitType = "binary", covarColList = c("x1", "x2"), qCovarCol = "x2"), s2 = list(chrom = "1")),
    list(name = "binary, covariates as offset, after draws", seed = 7, draws = 3, s1 = list(phenoCol = "y_binary", traitType = "binary", covarColList = c("x1", "x2"), isCovariateOffset = TRUE), s2 = list(chrom = "2", is_output_moreDetails = TRUE)),
    list(name = "quantitative", seed = 1, s1 = list(phenoCol = "y_quantitative", traitType = "quantitative", invNormalize = TRUE, covarColList = c("x1", "x2")), s2 = list(chrom = "3", min_MAC = 5)),
    list(name = "quantitative, no LOCO, categorical ratios", seed = 42, s1 = list(phenoCol = "y_quantitative", traitType = "quantitative", invNormalize = TRUE, covarColList = "x1", LOCO = FALSE, isCateVarianceRatio = TRUE), s2 = list(LOCO = FALSE)),
    list(name = "binary, sparse ratios, the fast test", seed = 1, s1 = list(phenoCol = "y_binary", traitType = "binary", covarColList = c("x1", "x2"),
         useSparseGRMforVarRatio = TRUE, sparseGRMFile = g, sparseGRMSampleIDFile = paste0(g, ".sampleIDs.txt")),
         s2 = list(chrom = "4", sparseGRMFile = g, sparseGRMSampleIDFile = paste0(g, ".sampleIDs.txt"), is_fastTest = TRUE)),
    list(name = "quantitative, conditioned on two markers", seed = 1, s1 = list(phenoCol = "y_quantitative", traitType = "quantitative", invNormalize = TRUE, covarColList = c("x1", "x2")),
         s2 = list(chrom = "1", condition = "rs1_20,rs1_60")),
    list(name = "binary, set tests (SKAT-O) conditioned", seed = 1, s1 = list(phenoCol = "y_binary", traitType = "binary", covarColList = c("x1", "x2")),
         s2 = list(chrom = "1", groupFile = file.path(args[5], "s2g", "groups", "small.txt"), condition = "rs1_51")))
if (args[1] == "compare") {
    dir <- args[2]; bad <- 0
    for (k in seq_len(as.integer(args[3]))) {
        a <- readRDS(file.path(dir, paste0("saige_", k, ".rds"))); b <- readRDS(file.path(dir, paste0("fast_", k, ".rds")))
        # the result files of step 2 are read here: SAIGE closes its file only when its R process ends
        bytes <- function(f) readBin(f, "raw", file.size(f))
        same <- c(model = identical(a$model, b$model), ratios = identical(a$vr, b$vr), generator = identical(a$seed, b$seed), step2 = identical(bytes(a$out), bytes(b$out)))
        cat(sprintf("%-45s model %-5s ratios %-5s generator %-5s step 2 %-5s | step 1: SAIGE %.1f s, saige_fast %.1f s; step 2: %.1f s, %.1f s\n",
                    a$name, same["model"], same["ratios"], same["generator"], same["step2"], a$t1, b$t1, a$t2, b$t2))
        if (!all(same)) bad <- bad + 1
    }
    quit(status = if (bad == 0) 0 else 1)
}
k <- as.integer(args[2]); which <- args[3]; program <- args[4]; key <- args[5]; dir <- args[6]
c0 <- cases[[k]]
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
prefix <- file.path(dir, paste0(which, "_", k))
set.seed(c0$seed)
if (!is.null(c0$draws)) invisible(runif(c0$draws))
s1 <- c(list(plinkFile = file.path(key, "small"), phenoFile = file.path(key, "pheno.txt"), sampleIDColinphenoFile = "IID", outputPrefix = prefix, IsOverwriteVarianceRatioFile = TRUE), c0$s1)
s2 <- c(list(bedFile = file.path(key, "small.bed"), bimFile = file.path(key, "small.bim"), famFile = file.path(key, "small.fam"), GMMATmodelFile = paste0(prefix, ".rda"),
             varianceRatioFile = paste0(prefix, ".varianceRatio.txt"), SAIGEOutputFile = paste0(prefix, ".step2.txt"), min_MAF = 0, min_MAC = 0.5), c0$s2)
s2 <- s2[!duplicated(names(s2), fromLast = TRUE)]
if (which == "saige") {
    suppressPackageStartupMessages(library(SAIGE))
    t1 <- system.time(invisible(capture.output(do.call(fitNULLGLMM, s1))))[["elapsed"]]
    seed <- .Random.seed
    t2 <- system.time(invisible(capture.output(do.call(SPAGMMATtest, s2))))[["elapsed"]]
} else {
    source(file.path(dirname(key), "..", "..", "r", "saige_fast.R"))
    options(saige_fast.program = program)
    t1 <- system.time(do.call(fitNULLGLMM_fast, s1))[["elapsed"]]
    seed <- .Random.seed
    t2 <- system.time(do.call(SPAGMMATtest_fast, s2))[["elapsed"]]
}
bytes <- function(f) readBin(f, "raw", file.size(f))
load(paste0(prefix, ".rda"))
saveRDS(list(name = c0$name, model = modglmm, vr = bytes(paste0(prefix, ".varianceRatio.txt")), seed = seed, out = paste0(prefix, ".step2.txt"), t1 = t1, t2 = t2),
        file.path(dir, paste0(which, "_", k, ".rds")))
