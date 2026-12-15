# saige_fast from R: the arguments and the value of SAIGE::createSparseGRM().
#
#   source("r/saige_fast.R")
#   res <- createSparseGRM_fast(bedFile = "d.bed", bimFile = "d.bim", famFile = "d.fam",
#                               outputPrefix = "out", nThreads = 8)
#   res$sparseGRM           # a symmetric sparse matrix (dsCMatrix), as SAIGE returns it
#   res$sparseGRMSampleID   # the sample IDs
#
# With exact = TRUE the value is identical() to that of SAIGE 1.5.1's createSparseGRM(), the
# files are the same bytes, and R's random number generator is left in the same state: like
# SAIGE, the function draws the markers with sample() from the state of the session (the
# script createSparseGRM.R calls set.seed(1) first; do the same for its result). Without
# exact, the one related pair that SAIGE never compares is in the matrix when it is related.
#
# For other programs:
#   K <- read_sparse_grm("out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx")
#        a dsCMatrix with the sample IDs as row and column names: the `kins` of
#        GMMAT::glmmkin() and STAAR::fit_null_glmmkin(), the `cov.mat` of GENESIS::fitNullModel()
#   export_sparse_grm(mtx, format = "gcta")   files for GCTA fastGWA; format = "grab" for GRAB
#
# Needs the program saige_fast on the PATH, or its path in `program` or in
# options(saige_fast.program = ), and the R package Matrix (as SAIGE does).
# `memoryChunk` is accepted and not used. `isSetGeno = FALSE` (genotypes already loaded into
# SAIGE's memory by an earlier call) has no meaning here and stops.

.saige_fast_program <- function(program) {
    if (!file.exists(program) && !nzchar(Sys.which(program)))
        stop("saige_fast: the program '", program, "' was not found; put it on the PATH or give its path in `program`")
    program
}

.saige_fast_run <- function(program, args) {
    log <- suppressWarnings(system2(program, shQuote(args), stdout = TRUE, stderr = TRUE))
    status <- attr(log, "status")
    if (!is.null(status) && status != 0) {
        at <- grep("^Error: ", log)
        msg <- if (length(at)) paste(sub("^Error: ", "", log[at[1L]:length(log)]), collapse = "\n") else paste(c("saige_fast failed:", log), collapse = "\n")
        stop(msg, call. = FALSE)
    }
    # A malformed VCF can end a scan early with a successful exit status.
    for (diagnostic in grep("^Error: ", log, value = TRUE)) warning(diagnostic, call. = FALSE)
    for (line in grep("^Firth approx was applied to ", log, value = TRUE)) cat(line, "\n", sep = "")
    for (note in sub("^Note: ", "", grep("^Note: ", log, value = TRUE))) message("saige_fast: ", note)
    invisible(log)
}

# SAIGE's file as the matrix SAIGE holds in memory: sparseMatrix(i, j, x, symmetric = TRUE)
# with the pairs above the diagonal.
.saige_fast_read <- function(mtx) {
    head <- readLines(mtx, n = 2L)
    kind <- strsplit(head[1L], " +")[[1L]][4L]
    n <- as.integer(strsplit(head[2L], " +")[[1L]][1L])
    what <- if (kind == "pattern") list(0L, 0L) else list(0L, 0L, 0)
    v <- scan(mtx, what = what, skip = 2L, quiet = TRUE)
    x <- if (kind == "pattern") rep(1, length(v[[1L]])) else as.numeric(v[[3L]])
    # the file holds row >= column; in memory the pairs are (smaller, larger)
    Matrix::sparseMatrix(i = v[[2L]], j = v[[1L]], x = x, dims = c(n, n), symmetric = TRUE)
}

createSparseGRM_fast <- function(bedFile = "", bimFile = "", famFile = "", outputPrefix = "",
                                 numRandomMarkerforSparseKin = 1000, relatednessCutoff = 0.125,
                                 memoryChunk = 2, isDiagofKinSetAsOne = FALSE, nThreads = 1,
                                 minMAFforGRM = 0.01, maxMissingRateforGRM = 0.15,
                                 isSetGeno = TRUE, isWritetoFiles = TRUE, exact = FALSE,
                                 program = getOption("saige_fast.program", "saige_fast")) {
    program <- .saige_fast_program(program)
    if (!isSetGeno) stop("saige_fast: isSetGeno = FALSE (genotypes kept in SAIGE's memory from an earlier call) is not ported")
    tmp <- tempfile("saige_fast_")
    on.exit(unlink(Sys.glob(paste0(tmp, "*"))), add = TRUE)
    prefix <- if (isWritetoFiles) path.expand(outputPrefix) else tmp
    # the state sample() would draw from; a session that has not drawn yet has none
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    writeLines(as.character(seed), paste0(tmp, ".seed"))
    num <- function(x) format(x, digits = 17, scientific = FALSE, trim = TRUE)
    args <- c("createSparseGRM", paste0("--bedFile=", path.expand(bedFile)), paste0("--bimFile=", path.expand(bimFile)),
              paste0("--famFile=", path.expand(famFile)), paste0("--outputPrefix=", prefix),
              paste0("--numRandomMarkerforSparseKin=", num(numRandomMarkerforSparseKin)),
              paste0("--relatednessCutoff=", num(relatednessCutoff)),
              paste0("--isDiagofKinSetAsOne=", if (isDiagofKinSetAsOne) "TRUE" else "FALSE"),
              paste0("--nThreads=", as.integer(nThreads)), paste0("--minMAFforGRM=", num(minMAFforGRM)),
              paste0("--maxMissingRateforGRM=", num(maxMissingRateforGRM)),
              paste0("--randomSeedFile=", tmp, ".seed"), paste0("--info=", tmp, ".info"),
              paste0("--fileTail=_relatednessCutoff_", relatednessCutoff, "_", numRandomMarkerforSparseKin, "_randomMarkersUsed.sparseGRM.mtx"))
    if (exact) args <- c(args, "--exact")
    .saige_fast_run(program, args)
    info <- utils::read.table(paste0(tmp, ".info"), sep = "\t", colClasses = "character", quote = "", comment.char = "")
    info <- stats::setNames(info[[2L]], info[[1L]])
    # leave the generator where SAIGE's sample(MAFindex, size, replace = FALSE) leaves it
    invisible(sample.int(as.integer(info[["draw_n"]]), size = numRandomMarkerforSparseKin, replace = FALSE))
    ids <- readLines(info[["sample_ids"]])
    list(sparseGRMSampleID = ids, sparseGRM = .saige_fast_read(info[["matrix"]]))
}

# The matrix of a .mtx file of SAIGE or saige_fast with its sample IDs as names.
read_sparse_grm <- function(sparseGRMFile, sparseGRMSampleIDFile = paste0(sparseGRMFile, ".sampleIDs.txt")) {
    K <- .saige_fast_read(sparseGRMFile)
    ids <- readLines(sparseGRMSampleIDFile)
    if (length(ids) != nrow(K)) stop("saige_fast: ", sparseGRMFile, " has ", nrow(K), " samples and ", sparseGRMSampleIDFile, " has ", length(ids))
    dimnames(K) <- list(ids, ids)
    K
}

# The files other programs read, from a .mtx file of SAIGE or saige_fast; the value is the
# output prefix. format "gcta": <prefix>.grm.sp and <prefix>.grm.id; "grab": <prefix>.SparseGRM.txt.
export_sparse_grm <- function(sparseGRMFile, format = c("gcta", "grab"), outputPrefix = sub("\\.mtx$", "", sparseGRMFile),
                              sparseGRMSampleIDFile = paste0(sparseGRMFile, ".sampleIDs.txt"), famFile = NULL,
                              program = getOption("saige_fast.program", "saige_fast")) {
    program <- .saige_fast_program(program)
    format <- match.arg(format)
    args <- c("exportSparseGRM", paste0("--sparseGRMFile=", path.expand(sparseGRMFile)),
              paste0("--sparseGRMSampleIDFile=", path.expand(sparseGRMSampleIDFile)),
              paste0("--format=", format), paste0("--outputPrefix=", path.expand(outputPrefix)))
    if (!is.null(famFile)) args <- c(args, paste0("--famFile=", path.expand(famFile)))
    .saige_fast_run(program, args)
    invisible(outputPrefix)
}

# ---------------------------------------------------------------------------------------
# Steps 1 and 2: the arguments of SAIGE::fitNULLGLMM() and SAIGE::SPAGMMATtest() (SAIGE 1.5.3).
#
#   fitNULLGLMM_fast(plinkFile = "d", phenoFile = "pheno.txt", phenoCol = "y", traitType = "binary",
#                    covarColList = c("age", "sex"), sampleIDColinphenoFile = "IID", outputPrefix = "out")
#   SPAGMMATtest_fast(bedFile = "g.bed", bimFile = "g.bim", famFile = "g.fam", chrom = "1",
#                     GMMATmodelFile = "out.rda", varianceRatioFile = "out.varianceRatio.txt",
#                     SAIGEOutputFile = "chr1.txt")
#
# SPAGMMATtest_fast() takes the genotype files SAIGE's function takes, under the same arguments:
# a PLINK 1 fileset (bedFile, bimFile, famFile), a PLINK 2 fileset (pgenPrefix, with
# AlleleOrder = "ref-first"), BGEN (bgenFile, bgenFileIndex, sampleFile), VCF (vcfFile,
# vcfFileIndex, vcfField, with chrom) and SAV (savFile, savFileIndex, vcfField, with chrom):
#
#   SPAGMMATtest_fast(bgenFile = "g.bgen", bgenFileIndex = "g.bgen.bgi", sampleFile = "g.ids",
#                     AlleleOrder = "ref-first", chrom = "1", GMMATmodelFile = "out.rda",
#                     varianceRatioFile = "out.varianceRatio.txt", SAIGEOutputFile = "chr1.txt")
#
# Both write the files SAIGE's functions write and return nothing, as SAIGE's do. The defaults
# are those of SAIGE's R functions, which differ from the defaults of its scripts in places
# (isCovariateOffset is FALSE here and TRUE in step1_fitNULLGLMM.R). Like SAIGE's function,
# fitNULLGLMM_fast() draws its markers from the state of the session's random generator and
# leaves the generator where SAIGE leaves it (step1_fitNULLGLMM.R calls set.seed(1) first; do
# the same for its result). What is not ported stops with a message (see the README).

.saige_fast_args <- function(command, values) {
    num <- function(x) format(x, digits = 17, scientific = FALSE, trim = TRUE)
    one <- function(v) if (is.logical(v)) (if (isTRUE(v)) "TRUE" else "FALSE") else if (is.numeric(v)) paste(num(v), collapse = ",") else paste(as.character(v), collapse = ",")
    values <- values[!vapply(values, is.null, logical(1))]
    c(command, paste0("--", names(values), "=", vapply(values, one, character(1))))
}

fitNULLGLMM_fast <- function(plinkFile = "", bedFile = "", bimFile = "", famFile = "", phenoFile = "", phenoCol = "",
                             eventTimeCol = "", traitType = "binary", invNormalize = FALSE, covarColList = NULL, qCovarCol = NULL,
                             sampleIDColinphenoFile = "", tol = 0.02, maxiter = 20, tolPCG = 1e-5, maxiterPCG = 500, nThreads = 1,
                             SPAcutoff = 2, numMarkersForVarRatio = 30, skipModelFitting = FALSE, memoryChunk = 2, tauInit = c(0, 0),
                             LOCO = TRUE, isLowMemLOCO = FALSE, traceCVcutoff = 0.0025, ratioCVcutoff = 0.001, outputPrefix = "",
                             outputPrefix_varRatio = "", IsOverwriteVarianceRatioFile = FALSE, sparseGRMFile = "", sparseGRMSampleIDFile = "",
                             isCateVarianceRatio = FALSE, cateVarRatioMinMACVecExclude = c(10, 20.5), cateVarRatioMaxMACVecInclude = c(20.5),
                             isCovariateTransform = TRUE, isDiagofKinSetAsOne = FALSE, minCovariateCount = -1, minMAFforGRM = 0.01,
                             maxMissingRateforGRM = 0.15, useSparseGRMtoFitNULL = FALSE, usePCGwithSparseGRM = FALSE,
                             useSparseGRMforVarRatio = FALSE, includeNonautoMarkersforVarRatio = FALSE, sexCol = "", FemaleOnly = FALSE,
                             MaleOnly = FALSE, SampleIDIncludeFile = "", isCovariateOffset = FALSE, skipVarianceRatioEstimation = FALSE,
                             nrun = 30, program = getOption("saige_fast.program", "saige_fast")) {
    program <- .saige_fast_program(program)
    tmp <- tempfile("saige_fast_")
    on.exit(unlink(Sys.glob(paste0(tmp, "*"))), add = TRUE)
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    writeLines(as.character(get(".Random.seed", envir = globalenv(), inherits = FALSE)), paste0(tmp, ".seed"))
    files <- if (nzchar(plinkFile)) list(plinkFile = path.expand(plinkFile)) else list(bedFile = path.expand(bedFile), bimFile = path.expand(bimFile), famFile = path.expand(famFile))
    values <- c(files, list(phenoFile = path.expand(phenoFile), phenoCol = phenoCol, eventTimeCol = eventTimeCol, traitType = traitType,
        invNormalize = invNormalize, covarColList = if (length(covarColList)) covarColList, qCovarColList = if (length(qCovarCol)) qCovarCol,
        sampleIDColinphenoFile = sampleIDColinphenoFile, tol = tol, maxiter = maxiter, tolPCG = tolPCG, maxiterPCG = maxiterPCG,
        nThreads = as.integer(nThreads), numRandomMarkerforVarianceRatio = numMarkersForVarRatio, skipModelFitting = skipModelFitting,
        tauInit = tauInit, LOCO = LOCO, isLowMemLOCO = isLowMemLOCO, traceCVcutoff = traceCVcutoff, ratioCVcutoff = ratioCVcutoff,
        outputPrefix = path.expand(outputPrefix), outputPrefix_varRatio = if (nzchar(outputPrefix_varRatio)) path.expand(outputPrefix_varRatio),
        IsOverwriteVarianceRatioFile = IsOverwriteVarianceRatioFile, sparseGRMFile = sparseGRMFile, sparseGRMSampleIDFile = sparseGRMSampleIDFile,
        isCateVarianceRatio = isCateVarianceRatio, cateVarRatioMinMACVecExclude = cateVarRatioMinMACVecExclude,
        cateVarRatioMaxMACVecInclude = cateVarRatioMaxMACVecInclude, isCovariateTransform = isCovariateTransform,
        isDiagofKinSetAsOne = isDiagofKinSetAsOne, minCovariateCount = minCovariateCount, minMAFforGRM = minMAFforGRM,
        maxMissingRateforGRM = maxMissingRateforGRM, useSparseGRMtoFitNULL = useSparseGRMtoFitNULL, usePCGwithSparseGRM = usePCGwithSparseGRM,
        useSparseGRMforVarRatio = useSparseGRMforVarRatio, includeNonautoMarkersforVarRatio = includeNonautoMarkersforVarRatio,
        sexCol = sexCol, FemaleOnly = FemaleOnly, MaleOnly = MaleOnly, SampleIDIncludeFile = if (nzchar(SampleIDIncludeFile)) path.expand(SampleIDIncludeFile),
        isCovariateOffset = isCovariateOffset, skipVarianceRatioEstimation = skipVarianceRatioEstimation, nrun = nrun,
        randomSeedFile = paste0(tmp, ".seed"), randomSeedOut = paste0(tmp, ".seedout")))
    .saige_fast_run(program, .saige_fast_args("fitNULLGLMM", values))
    # leave the generator where SAIGE's function leaves it
    assign(".Random.seed", as.integer(readLines(paste0(tmp, ".seedout"))), envir = globalenv())
    invisible(NULL)
}

SPAGMMATtest_fast <- function(bgenFile = "", bgenFileIndex = "", sampleFile = "", vcfFile = "", vcfFileIndex = "", vcfField = "DS",
                              savFile = "", savFileIndex = "",
                              bedFile = "", bimFile = "", famFile = "", pgenPrefix = "", AlleleOrder = "alt-first", idstoIncludeFile = "",
                              rangestoIncludeFile = "", chrom = "", max_missing = 0.15, impute_method = "best_guess", min_MAC = 0.5, min_MAF = 0,
                              min_Info = 0, is_imputed_data = FALSE, GMMATmodelFile = "", LOCO = TRUE, varianceRatioFile = "",
                              cateVarRatioMinMACVecExclude = c(10.5, 20.5), cateVarRatioMaxMACVecInclude = c(20.5), SPAcutoff = 2,
                              SAIGEOutputFile = "", markers_per_chunk = 10000, condition = "", sparseGRMFile = "", sparseGRMSampleIDFile = "", relatednessCutoff = 0,
                              groupFile = "", dosage_zerod_cutoff = 0.2, dosage_zerod_MAC_cutoff = 10, is_output_moreDetails = FALSE,
                              is_rewrite_XnonPAR_forMales = FALSE, is_Firth_beta = FALSE, is_overwrite_output = TRUE, is_fastTest = FALSE, pval_cutoff_for_fastTest = 0.05,
                              max_MAC_use_ER = 4, subSampleFile = "", is_noadjCov = FALSE, nThreads = 1,
                              weights_for_condition = NULL, exact = FALSE,
                              groups_per_chunk = 100, markers_per_chunk_in_groupTest = 100, weights.beta = c(1, 25), r.corr = 0,
                              MACCutoff_to_CollapseUltraRare = 10, annotation_in_groupTest = c("lof", "missense;lof", "missense;lof;synonymous"),
                              maxMAF_in_groupTest = c(0.01), maxMAC_in_groupTest = c(0), minGroupMAC_in_BurdenTest = 5, pCutoffforFirth = 0.01,
                              is_single_in_groupTest = TRUE, is_no_weight_in_groupTest = FALSE, is_output_markerList_in_groupTest = FALSE,
                              program = getOption("saige_fast.program", "saige_fast")) {
    program <- .saige_fast_program(program)
    ex <- function(f) if (nzchar(f)) path.expand(f) else f
    values <- list(bgenFile = ex(bgenFile), bgenFileIndex = ex(bgenFileIndex), sampleFile = ex(sampleFile), vcfFile = ex(vcfFile), vcfFileIndex = ex(vcfFileIndex),
        vcfField = vcfField, savFile = ex(savFile), savFileIndex = ex(savFileIndex), bedFile = ex(bedFile), bimFile = ex(bimFile), famFile = ex(famFile), pgenPrefix = ex(pgenPrefix),
        AlleleOrder = AlleleOrder, idstoIncludeFile = ex(idstoIncludeFile), rangestoIncludeFile = ex(rangestoIncludeFile), chrom = as.character(chrom),
        maxMissing = max_missing, impute_method = impute_method, minMAC = min_MAC, minMAF = min_MAF, minInfo = min_Info, is_imputed_data = is_imputed_data,
        GMMATmodelFile = ex(GMMATmodelFile), LOCO = LOCO, varianceRatioFile = ex(varianceRatioFile),
        cateVarRatioMinMACVecExclude = cateVarRatioMinMACVecExclude, cateVarRatioMaxMACVecInclude = cateVarRatioMaxMACVecInclude, SPAcutoff = SPAcutoff,
        SAIGEOutputFile = ex(SAIGEOutputFile), markers_per_chunk = markers_per_chunk, condition = condition, sparseGRMFile = ex(sparseGRMFile),
        sparseGRMSampleIDFile = ex(sparseGRMSampleIDFile), relatednessCutoff = relatednessCutoff, groupFile = groupFile, dosage_zerod_cutoff = dosage_zerod_cutoff,
        dosage_zerod_MAC_cutoff = dosage_zerod_MAC_cutoff, is_output_moreDetails = is_output_moreDetails,
        is_rewrite_XnonPAR_forMales = is_rewrite_XnonPAR_forMales, is_Firth_beta = is_Firth_beta, is_overwrite_output = is_overwrite_output,
        is_fastTest = is_fastTest, pval_cutoff_for_fastTest = pval_cutoff_for_fastTest, max_MAC_for_ER = max_MAC_use_ER, subSampleFile = subSampleFile, is_noadjCov = is_noadjCov, nThreads = as.integer(nThreads),
        weights_for_condition = if (is.null(weights_for_condition)) "" else paste(as.character(weights_for_condition), collapse = ","),
        exact = exact, pCutoffforFirth = pCutoffforFirth)
    # the set tests, with the defaults of SAIGE's function (not those of its script)
    if (nzchar(groupFile)) values <- c(values, list(groups_per_chunk = groups_per_chunk, markers_per_chunk_in_groupTest = markers_per_chunk_in_groupTest,
        weights.beta = weights.beta, r.corr = r.corr, MACCutoff_to_CollapseUltraRare = MACCutoff_to_CollapseUltraRare,
        annotation_in_groupTest = annotation_in_groupTest, maxMAF_in_groupTest = maxMAF_in_groupTest, maxMAC_in_groupTest = maxMAC_in_groupTest,
        minGroupMAC_in_BurdenTest = minGroupMAC_in_BurdenTest, is_single_in_groupTest = is_single_in_groupTest,
        is_no_weight_in_groupTest = is_no_weight_in_groupTest, is_output_markerList_in_groupTest = is_output_markerList_in_groupTest))
    values <- values[!vapply(values, function(v) is.character(v) && length(v) == 1L && !nzchar(v), logical(1))]
    .saige_fast_run(program, .saige_fast_args("SPAtests", values))
    invisible(NULL)
}
