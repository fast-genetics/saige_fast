# SPDX-License-Identifier: GPL-3.0-or-later
# The pairs each program of validation/public/makers.sh reports on a 1000 Genomes fileset:
#   Rscript pairs.R <work directory> <name of the data> <sample table>
# For each program: the pairs it reports, how many of the parent and child pairs of the
# sample table are among them, and how many reported pairs are of two people of the same
# population or of different populations (a pair of different populations cannot be a
# close relative here; many of them means the program reports ancestry, not relatedness).
args <- commandArgs(trailingOnly = TRUE)
W <- args[1]; name <- args[2]
tab <- read.table(args[3], header = TRUE, colClasses = "character", comment.char = "")
fam <- readLines(file.path(W, "sf_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt"))
tab <- tab[tab[[2]] %in% fam, ]
key <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
po <- unique(c(key(tab[[2]], tab[[3]])[tab[[3]] %in% fam], key(tab[[2]], tab[[4]])[tab[[4]] %in% fam]))
pop <- setNames(tab[[6]], tab[[2]])
found <- list()
f <- function(p) file.path(W, p)
grab <- function(file) { d <- data.table::fread(file, colClasses = list(character = c("ID1", "ID2"))); d[d$ID1 != d$ID2, c("ID1", "ID2")] }
for (c in c("0.125", "0.05")) {
    p <- f(sprintf("sf_relatednessCutoff_%s_2000_randomMarkersUsed.sparseGRM.SparseGRM.txt", c))
    if (file.exists(p)) found[[paste("saige_fast (SAIGE's matrix), cut-off", c)]] <- grab(p)
}
if (file.exists(f("gcta_sp.grm.sp"))) {
    s <- read.table(f("gcta_sp.grm.sp"), colClasses = c("integer", "integer", "numeric")); id <- read.table(f("gcta_sp.grm.id"), colClasses = "character")[[2]]
    s <- s[s[[1]] != s[[2]], ]
    found[["GCTA, sparse 0.05"]] <- data.frame(ID1 = id[s[[1]] + 1L], ID2 = id[s[[2]] + 1L])
}
king <- function(file, min) { k <- as.data.frame(data.table::fread(file, colClasses = list(character = c("ID1", "ID2")))); if (!is.null(min)) k <- k[k$Kinship >= min, ]; k[, c("ID1", "ID2")] }
for (e in c("king.kin0", "king.kin")) if (file.exists(f(e)) && file.info(f(e))$size > 0) found[[paste("KING --kinship, third degree and closer,", e)]] <- king(f(e), 0.0442)
if (file.exists(f("kingseg.seg"))) {
    k <- as.data.frame(data.table::fread(f("kingseg.seg"), colClasses = list(character = c("ID1", "ID2"))))
    found[["KING --ibdseg, fourth degree and closer"]] <- k[k$InfType != "UN", c("ID1", "ID2")]
}
if (file.exists(f("plink.kin0"))) { k <- as.data.frame(data.table::fread(f("plink.kin0"), colClasses = "character")); found[["PLINK 2 --make-king-table, 0.0442"]] <- data.frame(ID1 = k$IID1, ID2 = k$IID2) }
if (file.exists(f("fsg/out.kins"))) { k <- as.data.frame(data.table::fread(f("fsg/out.kins"), colClasses = "character")); k <- k[k[[2]] != k[[4]], ]; found[["FastSparseGRM (adjusted for ancestry)"]] <- data.frame(ID1 = k[[2]], ID2 = k[[4]]) }
cat("data", "program", "pairs reported", "parent and child pairs found", "of", "pairs of one population", "pairs of two populations", sep = "\t"); cat("\n")
for (p in names(found)) {
    d <- found[[p]]; same <- pop[d$ID1] == pop[d$ID2]
    cat(name, p, nrow(d), sum(po %in% key(d$ID1, d$ID2)), length(po), sum(same, na.rm = TRUE), sum(!same, na.rm = TRUE), sep = "\t"); cat("\n")
}
