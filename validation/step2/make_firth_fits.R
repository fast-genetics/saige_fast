# SPDX-License-Identifier: GPL-3.0-or-later
# The Firth fit by itself against SAIGE's C++ code (inside the image of
# container/original/saige_1.5.3.def): SAIGE:::fast_logistf_fit() with unit weights does what
# fast_logistf_fit_simple() of step 2 does, operation for operation, for finite numbers (the
# weights multiply by one; it returns both coefficients, and where inv_sympd fails it returns
# them as they are instead of stopping). For tests/step12.rs:
#   Rscript make_firth_fits.R <output directory> [largest n to write, 1000]
# writes <name>.bin for each draw: n, then the second column of x, y and the offset, then
# SAIGE's two coefficients, all as little-endian doubles.
suppressMessages(library(SAIGE))
args <- commandArgs(TRUE)
out <- args[1]
largest <- if (length(args) > 1) as.numeric(args[2]) else 1000
dir.create(out, showWarnings = FALSE, recursive = TRUE)
one <- function(name, g, y, offset) {
  n <- length(g)
  x <- cbind(1, as.double(g))
  conv <- FALSE
  r <- SAIGE:::fast_logistf_fit(x, as.double(y), rep(1, n), as.double(offset), TRUE, 0:1, c(0, 0), 50L, 15L, 15L, 1e-5, 1e-5, 1e-5, conv)
  if (n <= largest) {
    con <- file(file.path(out, paste0(name, ".bin")), "wb")
    writeBin(as.double(c(n, g, y, offset, r)), con, endian = "little")
    close(con)
  }
  cat(sprintf("%-14s n=%-6d %s\n", name, n, paste(sprintf("%a", as.numeric(r)), collapse = " ")))
}
# the draws of the probe of the scoping note (section 8.6), in its order
set.seed(20261212)
for (n in c(50, 1000, 100000)) {
  g <- rbinom(n, 2, 0.2); cov1 <- rnorm(n)
  x2 <- g + 0.3 * cov1 + rnorm(n, sd = 0.2)
  eta <- -2 + 0.4 * x2 + 0.5 * cov1
  y <- rbinom(n, 1, 1 / (1 + exp(-eta)))
  one(paste0("probe_", n), x2, y, 0.5 * cov1)
}
# more sizes: Armadillo's own loop for A'A up to 24 rows, dsyrk above
set.seed(1)
for (n in c(3, 10, 24, 25, 49, 200, 5000)) {
  cov1 <- rnorm(n); g <- rbinom(n, 2, 0.3) + 0.5 * cov1
  y <- rbinom(n, 1, 1 / (1 + exp(1.5 - 0.6 * g)))
  one(paste0("size_", n), g, y, 0.3 * cov1)
}
n <- 400
cov1 <- rnorm(n)
y <- rbinom(n, 1, 0.2)
one("constant", rep(1, n), y, 0.3 * cov1)                          # [1, 1]: inv_sympd fails at once
one("tiny", 1e-9 * rnorm(n), y, 0.3 * cov1)                         # the 2 x 2 formula fails (det < eps); dpotrf
one("huge", 1e6 * rnorm(n), y, 0.3 * cov1)                          # det > 1/eps; dpotrf
one("separated", as.double(y), y, rep(0, n))                        # complete separation: a finite estimate (10 steps)
one("rare", c(1, rep(0, n - 1)), y, 0.3 * cov1)                     # one carrier
one("offset_big", rbinom(n, 2, 0.3), y, 8 * cov1)                   # probabilities near 0 and 1
