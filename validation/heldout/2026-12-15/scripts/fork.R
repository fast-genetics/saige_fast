options(stringsAsFactors=FALSE)
library(SAIGE)
library(RhpcBLASctl)
library(optparse)
library(data.table)
library(methods)
library(parallel)
dyn.load("scripts/fork.so")
for (line in readLines(commandArgs(TRUE)[1])) {
  spec <- strsplit(line,"\t",fixed=TRUE)[[1]]
  dest <- spec[1]
  startTime <- proc.time()[[3]]
  ret <- .C("startchild",as.character(dest),integer(1))[[2]]
  if (ret == -1L) {
    parse_args <- function(...) optparse::parse_args(...,args=spec[-1])
    sys.source("/usr/local/bin/step2_SPAtests.R",envir=.GlobalEnv)
    quit(save="no",status=0,runLast=FALSE)
  }
  writeLines(as.character(ret),paste0(dest,"/rc"))
  cat(dest, ret,proc.time()[[3]]-startTime,"\n")
  flush(stdout())
}
