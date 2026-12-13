# SPDX-License-Identifier: GPL-3.0-or-later
# The corrected conditional saddlepoint approximations of saige_fast against an independent
# computation (docs/SAIGE_NOTES.md, 14.2; docs/VALIDATION.md, section 10):
#
#   SAIGE_FAST_COND_DUMP=<dir> saige_fast SPAtests ... --condition=...   # built with --features cond_dump
#   Rscript validation/step2/check_corrected_spa.R <dir> [<dir> ...]
#
# Each file <dir>/<marker>.txt holds the line "tstat_c var_c var2 carriers fast_form p.value_c"
# of a corrected marker, then "mu gtilde carrier" for every sample. Here the approximation is
# computed again from mu and gtilde alone, in R: q = tstat_c / sqrt(var_c / var2) + m1 with
# m1 = sum(mu gtilde), qinv its mirror around m1, the saddle point of each found by uniroot()
# to 1e-12, and the Lugannani-Rice tail of SPAtest, p = P(S >= q) + P(S <= qinv). The
# cumulant generating function is the one SAIGE uses for the marker:
#   full form: K(t) = sum over all samples of log(1 - mu + mu exp(gtilde t));
#   fast form (most samples without the allele, no sparse matrix): the same sum over the
#     carriers, plus NAmu t + NAsigma t^2 / 2 for the others, NAmu = m1 - sum over the
#     carriers of mu gtilde, NAsigma = var2 - sum over the carriers of mu (1 - mu) gtilde^2.
# SAIGE prints half of p as p.value_c of every conditional row that gets the approximation (p
# itself where the chi-squared p-value underflows and it works with logarithms). saige_fast
# finds the saddle point by SAIGE's Newton steps, to SAIGE's tolerance (DBL_EPSILON^0.25), so
# the two agree to a few digits, not to the bit. Printed per marker: saige_fast's value, R's
# in the same form, their relative difference, and R's value in the other form; then the
# largest relative difference per form.

ex <- function(x) exp(pmin(x, 700))
cgf <- function(mu, g, NAmu = 0, NAsigma = 0) {
  list(K = function(t) {
         a <- g * t
         sum(ifelse(a > 0, a + log(mu + (1 - mu) * ex(-a)), log(1 - mu + mu * ex(a)))) + NAmu * t + NAsigma * t^2 / 2
       },
       K1 = function(t) sum(mu * g / ((1 - mu) * ex(-g * t) + mu)) + NAmu + NAsigma * t,
       K2 = function(t) {
         e <- ex(-g * t)
         sum((1 - mu) * mu * g^2 * e / ((1 - mu) * e + mu)^2) + NAsigma
       })
}

# the log of the tail beyond q, in the direction of q from the mean; NA where q lies beyond
# what the distribution can reach (no saddle point)
log_tail <- function(q, k) {
  f <- function(t) k$K1(t) - q
  lo <- -1; hi <- 1
  while (f(lo) > 0 && lo > -1e12) lo <- lo * 2
  while (f(hi) < 0 && hi < 1e12) hi <- hi * 2
  if (f(lo) > 0 || f(hi) < 0) return(NA)
  z <- uniroot(f, c(lo, hi), tol = 1e-12, maxiter = 10000)$root
  w <- sign(z) * sqrt(2 * (z * q - k$K(z)))
  v <- z * sqrt(k$K2(z))
  pnorm(-abs(w + log(v / w) / w), log.p = TRUE)
}

# log10 of a printed p-value, also below the range of a double ("1.2e-400")
log10_of <- function(s) {
  x <- suppressWarnings(as.numeric(s))
  if (!is.na(x) && x > 0) return(log10(x))
  p <- strsplit(tolower(s), "e")[[1]]
  log10(as.numeric(p[1])) + as.numeric(p[2])
}

dirs <- commandArgs(TRUE)
worst <- c(fast = 0, full = 0)
nonconv <- 0
noroot <- 0
count <- c(fast = 0, full = 0)
spread <- 0
for (d in dirs) for (f in sort(list.files(d, pattern = "\\.txt$", full.names = TRUE))) {
  h <- strsplit(readLines(f, n = 1), " ")[[1]]
  x <- read.table(f, skip = 1, col.names = c("mu", "g", "carrier"))
  tstat <- as.numeric(h[1]); var_c <- as.numeric(h[2]); var2 <- as.numeric(h[3])
  fast <- h[5] == "1"
  m1 <- sum(x$mu * x$g)
  q <- tstat / sqrt(var_c / var2) + m1
  qinv <- m1 - (q - m1)
  nb <- x$carrier == 1
  forms <- list(full = cgf(x$mu, x$g),
                fast = cgf(x$mu[nb], x$g[nb], m1 - sum(x$g[nb] * x$mu[nb]), var2 - sum(x$mu[nb] * (1 - x$mu[nb]) * x$g[nb]^2)))
  # SAIGE prints half the sum, unless the chi-squared p-value underflows: then the sum, from its log
  half <- pchisq(tstat^2 / var_c, 1, lower.tail = FALSE) > 0
  lp <- sapply(forms, function(k) {
    l1 <- log_tail(q, k); l2 <- log_tail(qinv, k)
    max(l1, l2) + log1p(exp(-abs(l1 - l2))) - if (half) log(2) else 0
  })
  form <- if (fast) "fast" else "full"
  other <- if (fast) "full" else "fast"
  got <- log10_of(h[6])
  # where saige_fast's approximation did not converge it keeps the chi-squared p-value, as SAIGE does
  pna <- pchisq(tstat^2 / var_c, 1, lower.tail = FALSE, log.p = TRUE) / log(10)
  if (abs(got - pna) < 1e-6) {
    nonconv <- nonconv + 1
    cat(sprintf("%s\t%s\tcarriers %s\t%s form\tsaige_fast %s\tnot converged: the chi-squared p-value\tR %.6e\n",
                basename(d), sub("\\.txt$", "", basename(f)), h[4], form, h[6], exp(lp[[form]])))
    next
  }
  if (is.na(lp[[form]])) {
    noroot <- noroot + 1
    cat(sprintf("%s\t%s\tcarriers %s\t%s form\tsaige_fast %s\tR: no saddle point\n", basename(d), sub("\\.txt$", "", basename(f)), h[4], form, h[6]))
    next
  }
  rel <- abs(10^(got - lp[[form]] / log(10)) - 1)
  worst[form] <- max(worst[form], rel)
  count[form] <- count[form] + 1
  if (!anyNA(lp)) spread <- max(spread, abs(exp(lp[["fast"]] - lp[["full"]]) - 1))
  cat(sprintf("%s\t%s\tcarriers %s\t%s form\tsaige_fast %s\tR %.6e\trelative difference %.2e\tR in the %s form %.6e\n",
              basename(d), sub("\\.txt$", "", basename(f)), h[4], form, h[6], exp(lp[[form]]), rel, other, exp(lp[[other]])))
}
cat(sprintf("%d corrected markers: %d where saige_fast's approximation did not converge (the chi-squared p-value, as in SAIGE); %d without a saddle point in R; %d in the fast form, largest relative difference %.2e; %d in the full form, largest relative difference %.2e; the two forms differ by up to %.2e\n",
            sum(count) + nonconv + noroot, nonconv, noroot, count[["fast"]], worst[["fast"]], count[["full"]], worst[["full"]], spread))
