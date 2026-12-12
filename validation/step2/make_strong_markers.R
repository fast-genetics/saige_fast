# SPDX-License-Identifier: GPL-3.0-or-later
# A PLINK fileset of markers made from the binary trait of a step 1 model, for the Firth cases
# whose score test p-value underflows (SAIGE then works with log p-values; it needs tens of
# thousands of people): the trait itself, twice the trait, the trait with 1, 5 and 20 per
# cent of the people flipped, its complement, carriers among the cases only, and two markers
# without association. All on chromosome 1.
#   Rscript make_strong_markers.R <model .rda> <output prefix>
args <- commandArgs(TRUE)
load(args[1])
out <- args[2]
y <- as.integer(round(modglmm$y))
ids <- modglmm$sampleID
n <- length(y)
set.seed(20261212)
flip <- function(p) { z <- y; k <- runif(n) < p; z[k] <- 1L - z[k]; z }
cases <- which(y == 1L)
carriers <- function(idx, d = 1L) { g <- integer(n); g[idx] <- d; g }
markers <- list(
  st_y = y, st_2y = 2L * y, st_flip01 = flip(0.01), st_flip05 = flip(0.05), st_flip20 = flip(0.2),
  st_1my = 1L - y, st_case20 = carriers(cases[1:20]), st_case200 = carriers(cases[1:200]),
  st_casehom50 = carriers(cases[1:50], 2L), st_null = rbinom(n, 2, 0.3), st_rare3 = carriers(sample(n, 3)))
# the dosage counts the first allele of the marker table: 2 -> 00, 1 -> 10, 0 -> 11
con <- file(paste0(out, ".bed"), "wb")
writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
pad <- (4 - n %% 4) %% 4
for (g in markers) {
  code <- c(3L, 2L, 0L)[g + 1L]
  m <- matrix(c(code, integer(pad)), nrow = 4)
  writeBin(as.raw(m[1, ] + 4L * m[2, ] + 16L * m[3, ] + 64L * m[4, ]), con)
}
close(con)
write.table(data.frame(1, names(markers), 0, 1000 * seq_along(markers), "A", "G"), paste0(out, ".bim"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(ids, ids, 0, 0, 0, -9), paste0(out, ".fam"), sep = " ", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(n, "samples,", sum(y), "cases,", length(markers), "markers\n")
