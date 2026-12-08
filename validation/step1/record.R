# SPDX-License-Identifier: GPL-3.0-or-later
# SAIGE's step 1 with a recorder around its inner functions: every call of the functions
# listed below is kept with its arguments and its result, in the order of the calls, and
# written to one file of saveRDS(). The run itself is SAIGE's own script, unchanged, and
# writes the files it always writes. Used to check the port piece by piece
# (tests/key/step1/) and to find the first number that differs when a whole run does.
#
#   RECORD_OUT=<record.rds> Rscript record.R <options of step1_fitNULLGLMM.R ...>
#
# Run inside the image of container/original/saige_1.5.3.def (cd /app && pixi run Rscript ...).
suppressMessages(library(SAIGE))
.rec <- new.env()
.rec$calls <- list()
.rec$file <- Sys.getenv("RECORD_OUT", "record.rds")

# what is kept must be data: functions, environments, formulas and calls are dropped
.plain <- function(x, depth = 0) {
    if (is.function(x) || is.environment(x) || is.language(x) || inherits(x, "externalptr")) return(NULL)
    if (isS4(x)) {
        if (is(x, "sparseMatrix")) { s <- Matrix::summary(as(x, "generalMatrix")); return(list(sparse = TRUE, dim = dim(x), i = s$i, j = s$j, x = s$x, class = class(x)[1])) }
        return(NULL)
    }
    a <- attributes(x)
    if (is.list(x)) {
        cls <- oldClass(x); isdf <- is.data.frame(x)
        y <- lapply(unclass(x), .plain, depth + 1)
        keep <- a[setdiff(names(a), c("terms", ".Environment", "formula"))]
        if (!isdf) keep <- keep[setdiff(names(keep), "row.names")]
        attributes(y) <- lapply(keep, .plain)
        if (!is.null(cls)) oldClass(y) <- cls
        return(y)
    }
    if (!is.null(a)) for (n in names(a)) if (is.function(a[[n]]) || is.environment(a[[n]]) || is.language(a[[n]])) attr(x, n) <- NULL
    x
}
.wrap <- function(f) {
    orig <- get(f, envir = asNamespace("SAIGE"))
    new <- function(...) {
        args <- .plain(list(...))
        res <- orig(...)
        .rec$calls[[length(.rec$calls) + 1L]] <- list(f = f, args = args, res = .plain(res))
        res
    }
    utils::assignInNamespace(f, new, ns = "SAIGE")
}
for (f in c("Covariate_Transform", "checkPerfectSep", "getsubGRM", "setupSparseGRM", "setgeno", "setminMAC_VarianceRatio", "setminMAFforGRM", "setmaxMissingRateforGRM",
            "glmmkin.ai_PCG_Rcpp_Binary", "glmmkin.ai_PCG_Rcpp_Quantitative", "Get_Coef", "getCoefficients", "getAIScore", "getAIScore_q",
            "fitglmmaiRPCG", "fitglmmaiRPCG_q", "ScoreTest_NULL_Model", "Covariate_Transform_Back", "getSigma_X", "getSigma_G", "extractVarianceRatio",
            "gettotalMarker", "getMACVec", "getIsVarRatioGeno", "getMACVec_forVarRatio", "getIndexVec_forVarRatio", "getAlleleFreqVec",
            "Get_OneSNP_Geno", "Get_OneSNP_Geno_forVarRatio", "innerProduct", "calCV", "getQCdMarkerIndex", "updateChrStartEndIndexVec",
            "Get_Coef_LOCO", "getCoefficients_LOCO", "setStartEndIndex", "set_Diagof_StdGeno_LOCO", "getSigma_X_LOCO", "getSigma_G_LOCO"))
    if (exists(f, envir = asNamespace("SAIGE"), inherits = FALSE)) .wrap(f)

.ok <- try(source(Sys.which("step1_fitNULLGLMM.R"), local = FALSE))
saveRDS(list(calls = .rec$calls, failed = inherits(.ok, "try-error"), message = if (inherits(.ok, "try-error")) as.character(.ok) else ""), .rec$file)
cat("recorded", length(.rec$calls), "calls in", .rec$file, "\n")
