# compare_rda.R <expected.rda> <got.rda>
# Loads both model files and compares every object, element by element, bit for bit
# (identical(num.eq=FALSE, single.NA=FALSE)); environments are compared by content, not by address.
# Prints "SAME" or the path of the first difference and exits with status 0 / 1.
args <- commandArgs(TRUE)
a <- new.env(); b <- new.env()
load(args[1], a); load(args[2], b)
seen <- new.env()
first <- NULL
note <- function(path, why) { if (is.null(first)) first <<- paste0(path, ": ", why); FALSE }
strict <- function(x, y) identical(x, y, num.eq = FALSE, single.NA = FALSE, attrib.as.set = FALSE)
cmp <- function(x, y, path) {
  if (!is.null(first)) return(FALSE)
  if (is.environment(x) || is.environment(y)) {
    if (!(is.environment(x) && is.environment(y))) return(note(path, "one is an environment"))
    if (identical(x, globalenv()) || identical(x, baseenv()) || identical(x, emptyenv()) || isNamespace(x)) return(TRUE)
    key <- paste(format(x), format(y))
    if (!is.null(seen[[key]])) return(TRUE)
    assign(key, TRUE, envir = seen)
    nx <- sort(ls(x, all.names = TRUE)); ny <- sort(ls(y, all.names = TRUE))
    if (!strict(nx, ny)) return(note(path, "environments differ in their names"))
    for (n in nx) if (!cmp(get(n, x), get(n, y), paste0(path, "$", n))) return(FALSE)
    return(TRUE)
  }
  if (is.function(x) || is.function(y)) {
    if (!(is.function(x) && is.function(y))) return(note(path, "one is a function"))
    if (!strict(deparse(x), deparse(y))) return(note(path, "function bodies differ"))
    return(TRUE)
  }
  if (typeof(x) != typeof(y)) return(note(path, paste("types", typeof(x), typeof(y))))
  if (is.language(x)) { if (!strict(deparse(x), deparse(y))) return(note(path, "language differs")); }
  ax <- attributes(x); ay <- attributes(y)
  if (!is.null(ax) || !is.null(ay)) {
    if (!strict(sort(names(ax)), sort(names(ay)))) return(note(path, "attribute names differ"))
    for (n in names(ax)) if (!cmp(ax[[n]], ay[[n]], paste0(path, "@", n))) return(FALSE)
  }
  if (is.list(x)) {
    if (length(x) != length(y)) return(note(path, paste("lengths", length(x), length(y))))
    for (i in seq_along(x)) if (!cmp(x[[i]], y[[i]], paste0(path, "[[", i, "]]"))) return(FALSE)
    return(TRUE)
  }
  if (is.language(x)) return(TRUE)
  xx <- x; yy <- y; attributes(xx) <- NULL; attributes(yy) <- NULL
  if (!strict(xx, yy)) {
    d <- if (is.numeric(xx) && length(xx) == length(yy)) which(!(xx == yy | (is.na(xx) & is.na(yy))))[1] else NA
    return(note(path, paste0("values differ", if (!is.na(d)) paste0(" first at element ", d, " (", format(xx[d], digits = 17), " vs ", format(yy[d], digits = 17), ")") else "")))
  }
  TRUE
}
na <- sort(ls(a, all.names = TRUE)); nb <- sort(ls(b, all.names = TRUE))
if (!identical(na, nb)) { cat("DIFF objects differ:", paste(na, collapse = ","), "vs", paste(nb, collapse = ","), "\n"); quit(status = 1) }
for (n in na) { cmp(get(n, a), get(n, b), n); if (!is.null(first)) break }
if (is.null(first)) { cat("SAME\n"); quit(status = 0) } else { cat("DIFF", first, "\n"); quit(status = 1) }
