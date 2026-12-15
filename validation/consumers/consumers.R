# SPDX-License-Identifier: GPL-3.0-or-later
# The R side of validation/consumers/run.sh: the matrix of saige_fast read into R, compared
# with GCTA's sparse matrix of the same people, and given to GMMAT, STAAR and GRAB.
#   Rscript consumers.R <r/saige_fast.R> <saige_fast> <prefix of the matrix> <work directory> <threads>
# Lines that start with RESULT are the table.
args <- commandArgs(trailingOnly = TRUE)
source(args[1]); program <- args[2]; M <- args[3]; W <- args[4]; threads <- as.integer(args[5])
suppressMessages(library(Matrix))
res <- function(prog, check, value) cat("RESULT", prog, check, value, sep = "\t", fill = FALSE, "\n")
timed <- function(expr) { t <- system.time(v <- expr); list(v = v, t = sprintf("%.1f s CPU, %.1f s wall", t[["user.self"]] + t[["sys.self"]] + t[["user.child"]] + t[["sys.child"]], t[["elapsed"]])) }
fmt <- function(x) format(x, digits = 6)

# ---- the matrix in R
mtx <- paste0(M, ".mtx")
K <- read_sparse_grm(mtx)
res("R", "read_sparse_grm(): class and size", paste(class(K)[1], nrow(K), "samples,", length(K@x), "stored values"))
ref <- as(Matrix::readMM(mtx), "CsparseMatrix")
same <- Matrix::nnzero(Matrix::drop0(unname(K) - ref)) == 0 && Matrix::nnzero(K) == Matrix::nnzero(ref)
res("R", "same numbers as Matrix::readMM() of the file", same)
if (!isTRUE(same)) stop("read_sparse_grm() disagrees with Matrix::readMM()")
ids <- rownames(K)

# ---- the exports read back
sp <- read.table(paste0(M, ".grm.sp"), colClasses = c("integer", "integer", "numeric"))
id <- read.table(paste0(M, ".grm.id"), colClasses = "character")
back <- sparseMatrix(i = pmin(sp[[1]], sp[[2]]) + 1L, j = pmax(sp[[1]], sp[[2]]) + 1L, x = sp[[3]], dims = dim(K), symmetric = TRUE)
res("export gcta", "the files hold the matrix exactly", identical(back@x, K@x) && identical(back@i, K@i) && identical(id[[2]], ids))
gr <- data.table::fread(paste0(M, ".SparseGRM.txt"), colClasses = list(character = c("ID1", "ID2")))
back <- sparseMatrix(i = pmin(match(gr$ID1, ids), match(gr$ID2, ids)), j = pmax(match(gr$ID1, ids), match(gr$ID2, ids)), x = gr$Value, dims = dim(K), symmetric = TRUE)
res("export grab", "the file holds the matrix exactly", identical(back@x, K@x) && identical(back@i, K@i))

# ---- next to GCTA's sparse matrix of the same people
gs <- read.table(file.path(W, "gcta_sp.grm.sp"), colClasses = c("integer", "integer", "numeric"))
gi <- read.table(file.path(W, "gcta_sp.grm.id"), colClasses = "character")
stopifnot(identical(gi[[2]], ids))
G <- sparseMatrix(i = pmin(gs[[1]], gs[[2]]) + 1L, j = pmax(gs[[1]], gs[[2]]) + 1L, x = gs[[3]], dims = dim(K), symmetric = TRUE, dimnames = list(ids, ids))
key <- function(A) { T <- as(as(A, "generalMatrix"), "TsparseMatrix"); off <- T@i < T@j; data.frame(k = paste(T@i[off], T@j[off]), x = T@x[off]) }
a <- key(K); b <- key(G)
both <- merge(a, b, by = "k")
res("GCTA", "related pairs: in both / only saige_fast / only GCTA", paste(nrow(both), sum(!a$k %in% b$k), sum(!b$k %in% a$k), sep = " / "))
res("GCTA", "pairs in both: largest difference, correlation", paste(fmt(max(abs(both$x.x - both$x.y))), fmt(cor(both$x.x, both$x.y)), sep = ", "))
only <- c(a$x[!a$k %in% b$k], b$x[!b$k %in% a$k])
res("GCTA", "pairs in one only: range of their values", if (length(only)) paste(fmt(range(only)), collapse = " to ") else "none")
res("GCTA", "diagonal: largest difference, correlation", paste(fmt(max(abs(diag(K) - diag(G)))), fmt(cor(diag(K), diag(G))), sep = ", "))

# ---- fastGWA with the two matrices
f1 <- read.table(file.path(W, "fg_sf_quant.fastGWA"), header = TRUE); f2 <- read.table(file.path(W, "fg_gc_quant.fastGWA"), header = TRUE)
stopifnot(identical(f1$SNP, f2$SNP))
res("GCTA fastGWA", "markers tested; correlation of BETA and of -log10 P between the two matrices", paste(nrow(f1), fmt(cor(f1$BETA, f2$BETA)), fmt(cor(-log10(f1$P), -log10(f2$P))), sep = ", "))
res("GCTA fastGWA", "largest difference of -log10 P", fmt(max(abs(log10(f1$P) - log10(f2$P)))))

# ---- GMMAT
d <- read.table(file.path(W, "pheno.tsv"), header = TRUE, colClasses = c("character", "character", "numeric", "integer", "integer", "numeric", "integer"))
stopifnot(identical(d$IID, ids))
suppressMessages(library(GMMAT))
m1 <- timed(glmmkin(quant ~ age + sex, data = d, kins = K, id = "IID", family = gaussian(link = "identity")))
res("GMMAT glmmkin", "fits with the matrix of saige_fast (quantitative)", m1$t)
m2 <- timed(glmmkin(quant ~ age + sex, data = d, kins = G, id = "IID", family = gaussian(link = "identity")))
res("GMMAT glmmkin", "variance components (residual, genetic): saige_fast | GCTA matrix", paste(paste(fmt(m1$v$theta), collapse = ", "), "|", paste(fmt(m2$v$theta), collapse = ", ")))
b1 <- timed(glmmkin(bin ~ age + sex, data = d, kins = K, id = "IID", family = binomial(link = "logit")))
b2 <- glmmkin(bin ~ age + sex, data = d, kins = G, id = "IID", family = binomial(link = "logit"))
res("GMMAT glmmkin", "binary trait, genetic variance: saige_fast | GCTA matrix", paste(fmt(b1$v$theta[2]), "|", fmt(b2$theta[2]), "(", b1$t, ")"))
s1 <- timed(glmm.score(m1$v, infile = file.path(W, "test"), outfile = file.path(W, "gmmat_sf.txt")))
invisible(glmm.score(m2$v, infile = file.path(W, "test"), outfile = file.path(W, "gmmat_gc.txt")))
g1 <- read.table(file.path(W, "gmmat_sf.txt"), header = TRUE); g2 <- read.table(file.path(W, "gmmat_gc.txt"), header = TRUE)
res("GMMAT glmm.score", "markers; correlation of -log10 P between the two matrices; largest difference", paste(nrow(g1), fmt(cor(-log10(g1$PVAL), -log10(g2$PVAL))), fmt(max(abs(log10(g1$PVAL) - log10(g2$PVAL)))), sep = ", "))
res("GMMAT vs fastGWA", "correlation of -log10 P (both with the matrix of saige_fast)", fmt(cor(-log10(g1$PVAL), -log10(f1$P[match(g1$SNP, f1$SNP)]))))

# ---- STAAR
suppressMessages(library(STAAR))
st <- timed(fit_null_glmmkin(quant ~ age + sex, data = d, kins = K, use_sparse = TRUE, id = "IID", family = gaussian(link = "identity")))
res("STAAR fit_null_glmmkin", "fits with the matrix of saige_fast (sparse)", st$t)
res("STAAR fit_null_glmmkin", "variance components equal GMMAT's", isTRUE(all.equal(as.numeric(st$v$theta), as.numeric(m1$v$theta), tolerance = 1e-6)))
ok <- tryCatch({
    system2("plink2", c("--bfile", file.path(W, "test"), "--thin-count", "40", "--seed", "3", "--export", "A", "--out", file.path(W, "set40")), stdout = FALSE)
    raw <- read.table(file.path(W, "set40.raw"), header = TRUE, check.names = FALSE)
    Gm <- as.matrix(raw[, -(1:6)]); Gm[is.na(Gm)] <- 0
    r <- STAAR(genotype = Gm, obj_nullmodel = st$v, rare_maf_cutoff = 0.51, rv_num_cutoff = 2)
    paste("a set of", r$num_variant, "markers: STAAR-O p =", fmt(r$results_STAAR_O))
}, error = function(e) paste("STAAR() stopped:", conditionMessage(e)))
res("STAAR", "the set test runs on the null model", ok)

# ---- GRAB (POLMM, an ordinal trait)
suppressMessages(library(GRAB))
d$ordf <- factor(d$ord, levels = 0:3)
gb <- tryCatch({
    o1 <- timed(GRAB.NullModel(ordf ~ age + sex, data = d, subjIDcol = "IID", method = "POLMM", traitType = "ordinal", GenoFile = file.path(W, "test.bed"), SparseGRMFile = paste0(M, ".SparseGRM.txt")))
    res("GRAB POLMM", "null model fits with the file of saige_fast", o1$t)
    GRAB.Marker(o1$v, file.path(W, "test.bed"), file.path(W, "grab_sf.txt"))
    # GRAB's own route: its file made from GCTA's sparse matrix
    gg <- data.frame(ID1 = ids[gs[[1]] + 1L], ID2 = ids[gs[[2]] + 1L], Value = gs[[3]])
    write.table(gg, file.path(W, "grab_gcta.txt"), quote = FALSE, row.names = FALSE, sep = "\t")
    o2 <- GRAB.NullModel(ordf ~ age + sex, data = d, subjIDcol = "IID", method = "POLMM", traitType = "ordinal", GenoFile = file.path(W, "test.bed"), SparseGRMFile = file.path(W, "grab_gcta.txt"))
    GRAB.Marker(o2, file.path(W, "test.bed"), file.path(W, "grab_gc.txt"))
    r1 <- data.table::fread(file.path(W, "grab_sf.txt")); r2 <- data.table::fread(file.path(W, "grab_gc.txt"))
    paste(nrow(r1), fmt(cor(-log10(r1$Pvalue), -log10(r2$Pvalue), use = "complete.obs")), fmt(max(abs(log10(r1$Pvalue) - log10(r2$Pvalue)), na.rm = TRUE)), sep = ", ")
}, error = function(e) paste("GRAB stopped:", conditionMessage(e)))
res("GRAB POLMM", "markers; correlation of -log10 P between the two matrices; largest difference", gb)
