# Simulated VCF files for the PGEN cases that SAIGE's example data does not reach: variants
# that PLINK 2 stores as differences to an earlier variant, with the other genotype as the
# common one, mostly missing ones, real dosages (few, many, all samples), phased genotypes,
# and variants with three to 25 alleles.
#   Rscript make_pgen_more.R <.fam file with the samples of the models> <output directory>
# Writes ld.vcf, ldshuf.vcf (the same variants, positions not in the order of the file),
# ds.vcf, multi.vcf and multi_chr2.vcf (the variants of multi.vcf, all on chromosome 2). Everything is drawn from the seed below.
args <- commandArgs(TRUE)
ids <- read.table(args[1], stringsAsFactors = FALSE, colClasses = "character")[[2]]
out <- args[2]
n <- length(ids)
set.seed(20261210)

header <- c("##fileformat=VCFv4.2",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
            "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dosage\">",
            paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"))

# a variant: the text of every sample, the alternative alleles, the FORMAT field
variant <- function(calls, alt, format = "GT") list(calls = calls, alt = alt, format = format)

write_vcf <- function(vars, file, chr, pos, prefix = "v") {
  lines <- character(length(vars))
  for (i in seq_along(vars)) {
    v <- vars[[i]]
    lines[i] <- paste(c(chr[i], pos[i], paste0(prefix, i), "A", v$alt, ".", ".", ".", v$format, v$calls), collapse = "\t")
  }
  writeLines(c(header, lines), file)
}

# positions in steps of 100; now and then a variant shares the position of the one before
# it, when its alternative allele differs (SAIGE orders those by the alleles)
positions <- function(vars) {
  pos <- numeric(length(vars))
  p <- 0
  for (i in seq_along(vars)) {
    share <- i > 1 && i %% 7 == 0 && vars[[i]]$alt != vars[[i - 1]]$alt
    if (!share) p <- p + 100
    pos[i] <- p
  }
  pos
}

gt_text <- function(g) ifelse(is.na(g), "./.", c("0/0", "0/1", "1/1")[g + 1])
draw <- function(p, miss = 0) {
  g <- rbinom(n, 2, p)
  if (miss > 0) g[runif(n) < miss] <- NA
  g
}

# ---- hard calls: variants close to the one before them, or to its mirror image ----
ld <- list()
alts <- c("C", "G", "T")
for (p in c(0.02, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 0.995)) {
  for (r in 1:6) {
    g0 <- draw(p, if (r %% 2 == 0) 0.01 else 0)
    ld[[length(ld) + 1]] <- variant(gt_text(g0), sample(alts, 1))
    for (f in seq_len(sample(1:3, 1))) {
      g <- if (runif(1) < 0.5) g0 else 2 - g0
      k <- sample(0:8, 1)
      if (k > 0) g[sample(n, k)] <- sample(c(0, 1, 2, NA), k, replace = TRUE)
      ld[[length(ld) + 1]] <- variant(gt_text(g), sample(alts, 1))
    }
  }
}
# mostly missing, all missing, nobody with the allele, everybody with two
for (m in c(0.9, 0.95, 0.97)) ld[[length(ld) + 1]] <- variant(gt_text(draw(0.3, m)), "C")
ld[[length(ld) + 1]] <- variant(gt_text(rep(NA, n)), "G")
ld[[length(ld) + 1]] <- variant(gt_text(rep(0, n)), "T")
ld[[length(ld) + 1]] <- variant(gt_text(rep(2, n)), "C")
n_ld <- length(ld)
chr <- rep("1", n_ld)
chr[(n_ld - 20):n_ld] <- "2"
write_vcf(ld, file.path(out, "ld.vcf"), chr, positions(ld))
# the same on one chromosome with the positions in another order than the file
pos <- sample(n_ld) * 100
tie <- seq(5, n_ld, by = 9)
tie <- tie[sapply(tie, function(i) ld[[i]]$alt != ld[[i - 1]]$alt)]
pos[tie] <- pos[tie - 1]
write_vcf(ld, file.path(out, "ldshuf.vcf"), rep("1", n_ld), pos)

# ---- dosages: a share of the samples with a dosage that is not a whole number ----
ds_variant <- function(p, share, miss, phase) {
  d <- draw(p)
  k <- round(share * n)
  if (k > 0) {
    who <- if (k == n) seq_len(n) else sample(n, k)
    d[who] <- pmin(pmax(round(d[who] + runif(k, -0.45, 0.45), 4), 0.0001), 1.9999)
  }
  h <- round(d)
  sep <- switch(phase, none = rep("/", n), all = rep("|", n), some = ifelse(runif(n) < 0.5, "|", "/"))
  first <- ifelse(h == 2, 1, ifelse(h == 1 & runif(n) < 0.5, 1, 0))
  second <- h - first
  calls <- paste0(first, sep, second, ":", format(d, trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
  if (miss > 0) calls[runif(n) < miss] <- "./.:."
  variant(calls, sample(alts, 1), "GT:DS")
}
ds <- list()
for (share in c(0, 0.005, 0.02, 0.05, 0.1, 0.105, 0.115, 0.13, 0.2, 0.5, 0.9, 0.99, 1)) {
  for (p in c(0.05, 0.3, 0.8)) {
    for (phase in c("none", "all", "some")) {
      ds[[length(ds) + 1]] <- ds_variant(p, share, if (share < 1 && runif(1) < 0.5) 0.02 else 0, phase)
    }
  }
}
ds <- ds[sample(length(ds))]
# behind every third variant one that differs from it in a few samples, so that PLINK 2
# stores the genotypes of a variant with dosages as differences to the variant before it
with_copies <- list()
for (i in seq_along(ds)) {
  with_copies[[length(with_copies) + 1]] <- ds[[i]]
  if (i %% 3 == 0) {
    v <- ds[[i]]
    k <- sample(0:6, 1)
    if (k > 0) v$calls[sample(n, k)] <- sample(c("0/0:0", "0|1:1", "1/1:2", "./.:.", "0/1:0.7"), k, replace = TRUE)
    v$alt <- sample(alts, 1)
    with_copies[[length(with_copies) + 1]] <- v
  }
}
ds <- with_copies
chr <- rep("1", length(ds))
chr[(length(ds) - 15):length(ds)] <- "2"
write_vcf(ds, file.path(out, "ds.vcf"), chr, positions(ds))

# ---- three to 25 alleles ----
pool <- c("C", "G", "T")
for (a in c("A", "C", "G", "T")) pool <- c(pool, paste0(a, c("A", "C", "G", "T")))
pool <- c(pool, paste0("TT", c("A", "C", "G", "T")), paste0("GG", c("A", "C", "G", "T")))
multi_variant <- function(k, freq, miss, phased) {
  a <- sample(0:(k - 1), n, replace = TRUE, prob = freq)
  b <- sample(0:(k - 1), n, replace = TRUE, prob = freq)
  calls <- if (phased) paste0(a, "|", b) else paste0(pmin(a, b), "/", pmax(a, b))
  if (miss > 0) calls[runif(n) < miss] <- if (phased) ".|." else "./."
  variant(calls, paste(pool[seq_len(k - 1)], collapse = ","))
}
multi <- list()
for (k in c(3, 3, 4, 5, 6, 7, 10, 17, 18, 19, 25)) {
  rest <- k - 2
  patterns <- list(c(0.6, 0.3, rep(0.1 / rest, rest)),          # some of the other alleles
                   c(0.9, 0.09, rep(0.01 / rest, rest)),        # few of them
                   c(0.2, 0.2, rep(0.6 / rest, rest)),          # most of them
                   c(0.05, 0.9, rep(0.05 / rest, rest)),        # the first alternative allele is the common one
                   c(0.97, 0.02, rep(0.01 / rest, rest)),       # rare
                   rep(1 / k, k))
  for (i in seq_along(patterns)) {
    multi[[length(multi) + 1]] <- multi_variant(k, patterns[[i]], if (i %% 2 == 0) 0.02 else 0, phased = (length(multi) %% 4 == 3))
  }
}
# variants of two alleles between them
for (p in c(0.01, 0.2, 0.6)) multi[[length(multi) + 1]] <- variant(gt_text(draw(p)), "C")
multi <- multi[sample(length(multi))]
chr <- rep("1", length(multi))
chr[(length(multi) - 9):length(multi)] <- "2"
write_vcf(multi, file.path(out, "multi.vcf"), chr, positions(multi))

# ---- for a fileset with dosages and several alleles: PLINK 2 does not import the two from
# one file and joins filesets only end to end, so the variants of several alleles once more,
# all on chromosome 2, to follow the dosages of chromosome 1 ----
write_vcf(multi, file.path(out, "multi_chr2.vcf"), rep("2", length(multi)), positions(multi), prefix = "m")
cat("variants: ld", length(ld), "ds", length(ds), "multi", length(multi), "; samples", n, "\n")
