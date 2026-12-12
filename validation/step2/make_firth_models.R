# SPDX-License-Identifier: GPL-3.0-or-later
# Copies of step 1 models without the offset, as a step 1 older than the offset wrote them:
# with --is_Firth_beta=TRUE, ReadModel() (readInGLMM.R) then makes the offset itself, from a
# glm() of the trait on the covariates (zeros without covariates). For the Firth cases:
#   Rscript make_firth_models.R <output directory> <model prefix> [<model prefix> ...]
# writes <output directory>/<name>_nooff.rda and <name>_nooff.varianceRatio.txt.
args <- commandArgs(TRUE)
out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (p in args[-1]) {
  load(paste0(p, ".rda"))
  modglmm$offset <- NULL
  name <- paste0(basename(p), "_nooff")
  save(modglmm, file = file.path(out, paste0(name, ".rda")))
  invisible(file.copy(paste0(p, ".varianceRatio.txt"), file.path(out, paste0(name, ".varianceRatio.txt")), overwrite = TRUE))
  cat(name, ": X has", ncol(modglmm$X), "columns:", colnames(modglmm$X), "\n")
}
