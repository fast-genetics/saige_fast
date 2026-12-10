# A copy of a PGEN fileset whose genotype file counts the alleles of every variant in its
# header. PLINK 2 does not write these counts (pgenlib's writer leaves them out), pgenlib reads
# them, and SAIGE treats a variant as one of several alleles only when they are there: this
# is the only way to a file on which SAIGE reads the tracks of the further alleles.
#   Rscript pgen_add_allele_counts.R <prefix of the fileset> <prefix of the copy>
# Only the header changes: a bit of its twelfth byte, one byte per variant behind the record
# lengths, and the place of the first record. For filesets of at most 65,536 variants written
# by PLINK 2 (storage mode 0x10).
args <- commandArgs(TRUE)
inp <- args[1]
out <- args[2]
pv <- readLines(paste0(inp, ".pvar"))
pv <- pv[!startsWith(pv, "##")]
alt_col <- which(strsplit(pv[1], "\t")[[1]] == "ALT")
alt <- sapply(strsplit(pv[-1], "\t"), `[`, alt_col)
allele_ct <- lengths(strsplit(alt, ",", fixed = TRUE)) + 1

file <- paste0(inp, ".pgen")
b <- readBin(file, "raw", file.size(file))
u32 <- function(x) sum(as.numeric(x) * 256^(0:3))
stopifnot(b[1] == 0x6c, b[2] == 0x1b, b[3] == 0x10)
m <- u32(b[4:7])
ctrl <- as.integer(b[12])
stopifnot(m == length(allele_ct), m <= 65536, bitwAnd(ctrl, 0x30) == 0, bitwAnd(ctrl, 8) == 0, max(allele_ct) <= 255)
storage <- bitwAnd(ctrl, 15)
type_bytes <- if (storage < 4) ceiling(m / 2) else m
len_bytes <- m * (1 + bitwAnd(storage, 3))
end_of_lengths <- 12 + 8 + type_bytes + len_bytes
first_record <- sum(as.numeric(b[13:20]) * 256^(0:7)) + m
new <- c(b[1:11], as.raw(bitwOr(ctrl, 0x10)), as.raw((first_record %/% 256^(0:7)) %% 256),
         b[21:end_of_lengths], as.raw(allele_ct), b[(end_of_lengths + 1):length(b)])
writeBin(new, paste0(out, ".pgen"))
invisible(file.copy(paste0(inp, c(".pvar", ".psam")), paste0(out, c(".pvar", ".psam")), overwrite = TRUE))
cat(out, ":", m, "variants,", sum(allele_ct > 2), "of more than two alleles (up to", max(allele_ct), "), header", length(new) - length(b), "bytes longer\n")
