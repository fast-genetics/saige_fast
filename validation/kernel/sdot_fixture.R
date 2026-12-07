# The answer key of the dot product SAIGE's related-sample search rests on: arma::dot of two
# columns of a float matrix (RcppArmadillo, which calls sdot of OpenBLAS for more than 32
# elements), as the pinned image computes it. Which kernel OpenBLAS uses depends on the
# processor; the environment variable OPENBLAS_CORETYPE (Haswell, SkylakeX, ...) forces one.
#   Rscript sdot_fixture.R OUT.tsv
# A line: the length, x and y as hexadecimal bits of floats, and the result's bits.
suppressMessages(library(Rcpp))
out <- commandArgs(TRUE)[1]
sourceCpp(code = '
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// [[Rcpp::export]]
Rcpp::NumericVector dotf(Rcpp::NumericVector x, Rcpp::NumericVector y) {
  int n = x.size();
  arma::fmat M(n, 2);
  for (int i = 0; i < n; i++) { M(i, 0) = (float) x[i]; M(i, 1) = (float) y[i]; }
  float d = arma::dot(M.col(0), M.col(1));
  return Rcpp::NumericVector::create((double) d);
}
extern "C" char* openblas_get_corename(void);
// [[Rcpp::export]]
std::string core() { return std::string(openblas_get_corename()); }
')
cat("OpenBLAS core:", core(), "\n")
bits <- function(v) { r <- matrix(as.character(writeBin(as.numeric(v), raw(), size = 4, endian = "little")), nrow = 4); paste(apply(r[4:1, , drop = FALSE], 2, paste, collapse = ""), collapse = " ") }
fl <- function(v) readBin(writeBin(as.numeric(v), raw(), size = 4), "numeric", length(v), size = 4)
set.seed(20261207)
con <- file(out, "w")
writeLines(paste("# core", core()), con)
for (n in c(1:70, 95, 96, 97, 127, 128, 129, 191, 192, 193, 500, 1000, 1984, 1999, 2000, 2001, 2047, 2048, 5000)) {
  for (rep in 1:(if (n <= 70) 3 else 8)) {
    # standardised genotypes of a marker: (g - 2p) / sqrt(2 p (1 - p)), as floats
    p <- runif(n, 0.01, 0.5); g <- rbinom(n, 2, p); h <- rbinom(n, 2, p)
    x <- fl((g - 2 * p) / sqrt(2 * p * (1 - p))); y <- fl((h - 2 * p) / sqrt(2 * p * (1 - p)))
    if (rep %% 4 == 0) { x <- fl(rnorm(n) * 10^sample(-3:3, 1)); y <- fl(rnorm(n) * 10^sample(-3:3, 1)) }
    writeLines(paste(n, bits(x), bits(y), bits(dotf(x, y)), sep = "\t"), con)
  }
}
close(con)
cat("lines:", length(readLines(out)), "\n")
