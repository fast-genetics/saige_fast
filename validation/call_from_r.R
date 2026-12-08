# SPDX-License-Identifier: GPL-3.0-or-later
# The call from R: createSparseGRM_fast() of r/saige_fast.R against SAIGE::createSparseGRM(),
# one case per R process (SAIGE keeps values between calls of one session).
#
#   Rscript validation/call_from_r.R <case number> <saige_fast program> <directory of tests/key> <which: saige|fast> <out.rds>
#   Rscript validation/call_from_r.R compare <a.rds> <b.rds>
#
# A case is run once with SAIGE and once with saige_fast (two processes, the same seed), each
# saving the value, the state of the generator afterwards, the bytes of the files and the
# time; `compare` says whether the two are identical().
args <- commandArgs(trailingOnly = TRUE)
if (args[1] == "compare") {
    a <- readRDS(args[2]); b <- readRDS(args[3])
    same <- c(value = identical(a$value, b$value), generator = identical(a$seed, b$seed), files = identical(a$files, b$files), error = identical(a$error, b$error))
    cat(sprintf("%-22s value %-5s generator %-5s files %-5s error %-5s | SAIGE %.2f s, saige_fast %.2f s\n", a$name, same["value"], same["generator"], same["files"], same["error"], a$time, b$time))
    if (!is.null(a$error) && !same["error"]) { cat("SAIGE:      ", a$error, "\nsaige_fast: ", b$error, "\n") }
    quit(status = if (all(same)) 0 else 1)
}
k <- as.integer(args[1]); program <- args[2]; key <- args[3]; which <- args[4]; out <- args[5]
set <- function(s) if (s == "example") file.path(key, "saige_example", "example") else file.path(key, "sets", s)
cases <- list(
    list(name = "n101 defaults", set = "n101", seed = 1, a = list()),
    list(name = "n101 after draws", set = "n101", seed = 7, draws = 5, a = list(numRandomMarkerforSparseKin = 500)),
    list(name = "n600 2000 markers", set = "n600", seed = 1, a = list(numRandomMarkerforSparseKin = 2000, nThreads = 4)),
    list(name = "n600 cutoff 0.05", set = "n600", seed = 99, a = list(relatednessCutoff = 0.05, nThreads = 2)),
    list(name = "n257 diagonal one", set = "n257", seed = 3, a = list(isDiagofKinSetAsOne = TRUE)),
    list(name = "n50 no files", set = "n50", seed = 11, a = list(numRandomMarkerforSparseKin = 500, isWritetoFiles = FALSE)),
    list(name = "n50 pattern", set = "n50", seed = 11, a = list(numRandomMarkerforSparseKin = 500, isDiagofKinSetAsOne = TRUE, relatednessCutoff = 5)),
    list(name = "n50 too many", set = "n50", seed = 1, a = list(numRandomMarkerforSparseKin = 5000)),
    list(name = "n50 maf 0", set = "n50", seed = 5, a = list(numRandomMarkerforSparseKin = 500, minMAFforGRM = 0)),
    list(name = "n100 cutoff 1e-5", set = "n100", seed = 2, a = list(relatednessCutoff = 1e-5, maxMissingRateforGRM = 0.02)),
    list(name = "example", set = "example", seed = 1, a = list(nThreads = 4)),
    list(name = "example 2000", set = "example", seed = 1, a = list(numRandomMarkerforSparseKin = 2000, nThreads = 4))
)
if (k > length(cases)) quit(status = 9)
case <- cases[[k]]
p <- set(case$set)
dir <- tempfile("call_"); dir.create(dir)
a <- c(list(bedFile = paste0(p, ".bed"), bimFile = paste0(p, ".bim"), famFile = paste0(p, ".fam"), outputPrefix = file.path(dir, "o")), case$a)
if (which == "saige") { suppressMessages(library(SAIGE)); f <- SAIGE::createSparseGRM
} else { source(file.path(dirname(key), "..", "r", "saige_fast.R")); f <- function(...) createSparseGRM_fast(..., exact = TRUE, program = program) }
set.seed(case$seed)
if (!is.null(case$draws)) invisible(runif(case$draws))
err <- NULL
t0 <- proc.time()[["elapsed"]]
sink(nullfile())
value <- tryCatch(do.call(f, a), error = function(e) { err <<- conditionMessage(e); NULL })
sink()
time <- proc.time()[["elapsed"]] - t0
files <- sapply(sort(list.files(dir)), function(x) unname(tools::md5sum(file.path(dir, x))))
saveRDS(list(name = case$name, value = value, seed = .Random.seed, files = files, error = err, time = time), out)
