# SPDX-License-Identifier: GPL-3.0-or-later
# A phenotype for the checks of validation/consumers/run.sh.
#   Rscript phenotype.R weights <list of markers> <out>      weights of the polygenic part
#   Rscript phenotype.R phenotype <score file of PLINK> <out prefix>
# The phenotype is half polygenic score (so relatives resemble each other), half noise, with
# two covariates; it is written as a table and in the files GCTA wants.
args <- commandArgs(trailingOnly = TRUE)
set.seed(20261207)
if (args[1] == "weights") {
    ids <- readLines(args[2])
    write.table(data.frame(ids, "A", round(rnorm(length(ids)), 6)), args[3], quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
} else {
    s <- read.table(args[2], header = TRUE, comment.char = "", check.names = FALSE, colClasses = "character")
    names(s)[1:2] <- c("FID", "IID")
    g <- as.numeric(scale(as.numeric(s[[ncol(s)]])))
    n <- nrow(s)
    age <- round(runif(n, 40, 70)); sex <- rbinom(n, 1, 0.5)
    quant <- sqrt(0.5) * g + 0.02 * (age - 55) + 0.2 * sex + sqrt(0.5) * rnorm(n)
    liab <- sqrt(0.5) * g + 0.01 * (age - 55) + sqrt(0.5) * rnorm(n)
    bin <- as.integer(liab > qnorm(0.8))
    ord <- as.integer(cut(liab, c(-Inf, qnorm(c(0.5, 0.8, 0.95)), Inf))) - 1L
    d <- data.frame(FID = s$FID, IID = s$IID, quant = round(quant, 6), bin = bin, ord = ord, age = age, sex = sex)
    write.table(d, paste0(args[3], ".tsv"), quote = FALSE, row.names = FALSE, sep = "\t")
    write.table(d[, c("FID", "IID", "quant")], paste0(args[3], ".gcta_quant.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
    write.table(d[, c("FID", "IID", "bin")], paste0(args[3], ".gcta_bin.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
    write.table(d[, c("FID", "IID", "age", "sex")], paste0(args[3], ".gcta_qcovar.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
}
