strict <- function(x,y) identical(x,y,num.eq=FALSE,single.NA=FALSE,attrib.as.set=FALSE,ignore.bytecode=FALSE,ignore.environment=FALSE)
obj <- function(p) {
  e <- new.env(parent=emptyenv())
  n <- load(p,envir=e)
  mget(n,envir=e,inherits=FALSE)
}
first <- function(x,y,prefix="") {
  if (strict(x,y)) return("")
  if (!identical(typeof(x),typeof(y))) return(paste(prefix,typeof(x),"->",typeof(y)))
  if (length(x)!=length(y)) return(paste(prefix,"length",length(x),"->",length(y)))
  if (!strict(attributes(x),attributes(y))) {
    if (!identical(names(attributes(x)),names(attributes(y)))) return(paste(prefix,"attributes",paste(names(attributes(x)),collapse=","),"->",paste(names(attributes(y)),collapse=",")))
    return(first(attributes(x),attributes(y),paste0(prefix,".attributes")))
  }
  for (i in seq_along(x)) {
    if (!strict(x[[i]],y[[i]])) {
      nm <- if (!is.null(names(x))) paste0("$",names(x)[i]) else paste0("[",i,"]")
      if (is.list(x))return(first(x[[i]],y[[i]],paste0(prefix,nm)))
      val <- function(z) if(is.double(z))sprintf("%a",z) else as.character(z)
      return(paste(paste0(prefix,nm),val(x[[i]]),"->",val(y[[i]])))
    }
  }
  return(paste(prefix,"binary values differ"))
}
args<-commandArgs(TRUE)
if(length(args)) {
  p <- 'ref/Mb/out.rda'
  x <- obj(p); y <- obj(p); stopifnot(strict(x,y))
  y$modglmm$theta[1]<-1+.Machine$double.eps
  stopifnot(!strict(x,y))
  print(first(x,y))
  quit(status=0)
}
for (p in Sys.glob("ref/*/out.rda")) {
  for (root in c("exact","default")) {
    q <- sub("^ref/",paste0(root,"/"),p)
    comp <- tryCatch({
      if(!file.exists(q))"missing"
      else if(!file.size(q) || !file.size(p)) if(file.size(p)==file.size(q))"both empty" else "one empty"
      else {x<-obj(p);y<-obj(q);if (strict(x,y))"identical" else first(x,y)}
    }, error=function(e) conditionMessage(e))
    cat(root,basename(dirname(p)),comp,sep="\t");cat("\n")
  }
}
