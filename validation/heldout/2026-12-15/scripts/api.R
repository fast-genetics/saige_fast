args <- commandArgs(TRUE)
root <- args[1]; n <- args[2]; d <- file.path(root,n)
original <- root=="ref"
library(Matrix)
if (original) {
  library(SAIGE)
  fit <- SAIGE::fitNULLGLMM
  test <- SAIGE::SPAGMMATtest
} else {
  source("/review/rwrap.R")
  fit <- fitNULLGLMM_fast
  test <- SPAGMMATtest_fast
}
set.seed(281031)
outfile <- file.path(d,"out")
if(n %in% c("Rfit","RfitQ","RfitSkip")) {
  binary <- n=="Rfit"
  a <- list(plinkFile="in/base",phenoFile="in/trait",sampleIDColinphenoFile="IID",phenoCol=if(binary)"b" else "q",
    traitType=if(binary)"binary" else "quantitative",covarColList=c("age","sex"),LOCO=FALSE,
    skipVarianceRatioEstimation=n=="RfitSkip",outputPrefix=outfile,nThreads=1L)
  ret <- do.call(fit,a)
  writeLines(as.character(.Random.seed),file.path(d,"out.rng"))
  writeLines(c(typeof(ret),class(ret)),file.path(d,"out.class"))
} else if(n=="Rread") {
  m <- "ref/Gbase/out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx"
  if(original){
    x <- Matrix::readMM(m)
    ids <- readLines(paste0(m,".sampleIDs.txt"))
    dimnames(x)<-list(ids,ids)
  } else x <- read_sparse_grm(m)
  writeLines(c(rownames(x),colnames(x),sprintf("%a",as.vector(as.matrix(x)))),outfile)
} else if(n=="Rgrm") {
  set.seed(1)
  if(original){
    b <- "ref/Gbase/out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx"
    file.copy(b,paste0(outfile,substring(b,nchar("ref/Gbase/out")+1)))
    file.copy(paste0(b,".sampleIDs.txt"),paste0(outfile,substring(b,nchar("ref/Gbase/out")+1),".sampleIDs.txt"))
    x <- Matrix::readMM(b)
    ids <- readLines(paste0(b,".sampleIDs.txt"))
  } else {
    z <- createSparseGRM_fast(bedFile="in/base.bed",bimFile="in/base.bim",famFile="in/base.fam",numRandomMarkerforSparseKin=2000,outputPrefix=outfile,nThreads=1L,exact=(root=="exact"))
    x <- z$sparseGRM
    ids <- z$sparseGRMSampleID
  }
  writeLines(c(ids,sprintf("%a",as.vector(as.matrix(x)))),paste0(outfile,".values"))
} else {
  model <- if(n=="Rfast") "Mbv" else "Mq"
  model <- paste0("ref/",model,"/out")
  a <- list(bedFile="in/mini.bed",bimFile="in/mini.bim",famFile="in/mini.fam",chrom="7",
            GMMATmodelFile=paste0(model,".rda"),varianceRatioFile=paste0(model,".varianceRatio.txt"),LOCO=FALSE,SAIGEOutputFile=outfile)
  if(n=="Rfast") {
    a$sparseGRMFile <- "ref/Gbase/out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx"
    a$sparseGRMSampleIDFile <- paste0(a$sparseGRMFile,".sampleIDs.txt")
    a$is_fastTest <- TRUE
    a$pval_cutoff_for_fastTest <- 0.35
    a$is_Firth_beta <- TRUE
    a$pCutoffforFirth <- 0.25
  }
  if(n=="Rcondition")a$condition<-"7:49755389:CC:C"
  if(n=="Rgroup"){
    a$groupFile="in/gr"
    a$r.corr=1
    a$annotation_in_groupTest=c("miss","miss;stop")
    a$maxMAF_in_groupTest=c(0.015,0.05)
  }
  if(n=="Rbad")a$min_MAC <- -1
  if(!original && "exact" %in% names(formals(test)))a$exact <- root=="exact"
  ret <- do.call(test,a)
}
