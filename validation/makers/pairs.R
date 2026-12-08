# SPDX-License-Identifier: GPL-3.0-or-later
# The pairs each program of validation/makers/run.sh reports, against the pedigree:
#   Rscript pairs.R <work directory> <name of the data>
# A table: for each program, how many of the pairs of each expected relationship it reports,
# and how many pairs it reports that the pedigree does not hold.
args <- commandArgs(trailingOnly = TRUE)
W <- args[1]; name <- args[2]
num <- function(id) as.numeric(sub("^id", "", id))
key <- function(a, b) { x <- num(a); y <- num(b); paste(pmin(x, y), pmax(x, y)) }
truth <- read.table(file.path(W, "truth.tsv"), header = TRUE, colClasses = c("character", "character", "numeric"))
truth$k <- key(truth$id1, truth$id2)
classes <- c("1" = "copies (1)", "0.5" = "first degree (0.5)", "0.25" = "second degree (0.25)", "0.125" = "first cousins (0.125)")
found <- list()
f <- function(p) file.path(W, p)
grab <- function(file) { d <- data.table::fread(file, colClasses = list(character = c("ID1", "ID2"))); d <- d[d$ID1 != d$ID2, ]; key(d$ID1, d$ID2) }
if (file.exists(f("sf_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.SparseGRM.txt"))) found[["saige_fast, cut-off 0.125"]] <- grab(f("sf_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.SparseGRM.txt"))
if (file.exists(f("sf_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.SparseGRM.txt"))) found[["saige_fast, cut-off 0.05"]] <- grab(f("sf_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.SparseGRM.txt"))
if (file.exists(f("gcta_sp.grm.sp"))) {
    s <- read.table(f("gcta_sp.grm.sp"), colClasses = c("integer", "integer", "numeric")); id <- read.table(f("gcta_sp.grm.id"), colClasses = "character")[[2]]
    s <- s[s[[1]] != s[[2]], ]
    found[["GCTA, sparse 0.05"]] <- key(id[s[[1]] + 1L], id[s[[2]] + 1L])
}
if (file.exists(f("king.kin0"))) {
    k <- data.table::fread(f("king.kin0"), colClasses = list(character = c("ID1", "ID2")))
    k <- k[k$Kinship >= 0.0442, ]
    found[["KING --kinship, third degree and closer"]] <- key(k$ID1, k$ID2)
}
if (file.exists(f("plink.kin0"))) {
    k <- data.table::fread(f("plink.kin0"), colClasses = "character")
    found[["PLINK 2 --make-king-table, 0.0442"]] <- key(k$IID1, k$IID2)
}
cat("data", "program", unname(classes), "reported pairs outside the pedigree", sep = "\t"); cat("\n")
cat(name, "in the pedigree", sapply(names(classes), function(v) sum(abs(truth$expected - as.numeric(v)) < 1e-9)), 0, sep = "\t"); cat("\n")
for (p in names(found)) {
    cat(name, p, sapply(names(classes), function(v) sum(truth$k[abs(truth$expected - as.numeric(v)) < 1e-9] %in% found[[p]])), sum(!found[[p]] %in% truth$k), sep = "\t"); cat("\n")
}
