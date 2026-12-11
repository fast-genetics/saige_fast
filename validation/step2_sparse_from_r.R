# SPDX-License-Identifier: GPL-3.0-or-later
# Step 2 with a sparse relationship matrix and the fast test, called from R: SPAGMMATtest_fast()
# of r/saige_fast.R against SAIGE::SPAGMMATtest(), on SAIGE's models of the bundled key
# (validation/step2/models_small_sparse.txt), one call per R process.
#
#   Rscript validation/step2_sparse_from_r.R run <case number> <saige|fast> <saige_fast program> <tests/key/step12> <out directory>
#   Rscript validation/step2_sparse_from_r.R compare <out directory>
args <- commandArgs(trailingOnly = TRUE)
# the model file of svb is the one of sb_default (the same bytes); only the variance ratios differ
cases <- list(
    list(name = "binary, the sparse matrix", rda = "sb_default", vr = "svb", s2 = list(chrom = "1", is_output_moreDetails = TRUE)),
    list(name = "binary, the fast test with its cut-off", rda = "sb_default", vr = "svb", s2 = list(chrom = "2", is_fastTest = TRUE, pval_cutoff_for_fastTest = 0.2)),
    list(name = "quantitative, fast test, no adjustment, relatednessCutoff", rda = "svq_cate", vr = "svq_cate",
         s2 = list(chrom = "5", LOCO = FALSE, is_fastTest = TRUE, is_noadjCov = TRUE, pval_cutoff_for_fastTest = 0.3, relatednessCutoff = 0.3)))
if (args[1] == "compare") {
    dir <- args[2]; bad <- 0
    bytes <- function(f) if (file.exists(f)) readBin(f, "raw", file.size(f)) else NULL
    for (k in seq_along(cases)) {
        a <- bytes(file.path(dir, paste0("saige_", k, ".txt"))); b <- bytes(file.path(dir, paste0("fast_", k, ".txt")))
        same <- !is.null(a) && identical(a, b)
        cat(sprintf("%-60s step 2 %s (%d bytes)\n", cases[[k]]$name, if (same) "the same bytes" else "DIFFERENT", length(a)))
        if (!same) bad <- bad + 1
    }
    quit(status = if (bad == 0) 0 else 1)
}
k <- as.integer(args[2]); which <- args[3]; program <- args[4]; key <- args[5]; dir <- args[6]
c0 <- cases[[k]]
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
g <- file.path(key, "sparse_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx")
s2 <- c(list(bedFile = file.path(key, "small.bed"), bimFile = file.path(key, "small.bim"), famFile = file.path(key, "small.fam"),
             GMMATmodelFile = file.path(key, "s1", paste0(c0$rda, ".rda")), varianceRatioFile = file.path(key, "s1", paste0(c0$vr, ".varianceRatio.txt")),
             sparseGRMFile = g, sparseGRMSampleIDFile = paste0(g, ".sampleIDs.txt"),
             SAIGEOutputFile = file.path(dir, paste0(which, "_", k, ".txt")), min_MAF = 0, min_MAC = 0.5), c0$s2)
if (which == "saige") {
    suppressPackageStartupMessages(library(SAIGE))
    invisible(capture.output(do.call(SPAGMMATtest, s2)))
} else {
    source(file.path(dirname(key), "..", "..", "r", "saige_fast.R"))
    options(saige_fast.program = program)
    do.call(SPAGMMATtest_fast, s2)
}
