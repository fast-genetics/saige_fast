# models as an older step 1 saved them (no offset), and models with odd covariate names (for the refusals)
D <- Sys.getenv("D"); M <- paste0(D, "/models")
strip <- function(src, dst) {
  dir.create(paste0(M, "/", dst), showWarnings = FALSE)
  load(paste0(M, "/", src, "/", src, ".rda"))
  modglmm$offset <- NULL
  if (!is.null(modglmm$LOCOResult)) for (j in seq_along(modglmm$LOCOResult)) if (!is.null(modglmm$LOCOResult[[j]])) modglmm$LOCOResult[[j]]$offset <- NULL
  save(modglmm, file = paste0(M, "/", dst, "/", dst, ".rda"))
  file.copy(paste0(M, "/", src, "/", src, ".varianceRatio.txt"), paste0(M, "/", dst, "/", dst, ".varianceRatio.txt"))
  cat(dst, "offset is.null:", is.null(modglmm$offset), " X cols:", colnames(modglmm$X), "\n")
  invisible(modglmm)
}
strip("b3_fit0", "b3_nooff0"); strip("b3_fit1", "b3_nooff1"); strip("b10_fit1", "b10_nooff1")
# a model with the offset taken away and an odd covariate name
oddname <- function(dst, fun) {
  dir.create(paste0(M, "/", dst), showWarnings = FALSE)
  load(paste0(M, "/b3_nooff0/b3_nooff0.rda"))
  modglmm$X <- fun(modglmm$X)
  save(modglmm, file = paste0(M, "/", dst, "/", dst, ".rda"))
  file.copy(paste0(M, "/b3_nooff0/b3_nooff0.varianceRatio.txt"), paste0(M, "/", dst, "/", dst, ".varianceRatio.txt"))
  cat(dst, colnames(modglmm$X), "\n")
}
oddname("b3_nooff_yname", function(X) { colnames(X)[2] <- "y"; X })
oddname("b3_nooff_dupname", function(X) { colnames(X)[3] <- colnames(X)[2]; X })
oddname("b3_nooff_badname", function(X) { colnames(X)[2] <- "age (years)"; X })
oddname("b3_nooff_collinear", function(X) { Y <- cbind(X, X[, 2] * 2); colnames(Y)[ncol(Y)] <- "age2"; Y })
