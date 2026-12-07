# popkin_fast called from R against popkin called from R: the value (identical(), names
# included), and the message where popkin stops.
#   Rscript validation/call_from_r.R PROGRAM [BFILE LABS]     (in the image of container/original)
# Uses the bundled cases of tests/key/cases, and a public fileset when one is given.
suppressMessages({library(popkin); library(BEDMatrix)})
a <- commandArgs(TRUE)
source("r/popkin_fast.R")
options(popkin_fast.program = a[1])
ok <- 0L; bad <- character()
both <- function(tag, ...) {
    args <- list(...)
    X <- args[[1]]
    Xo <- if (is.character(X)) suppressMessages(BEDMatrix(X)) else X
    want <- tryCatch(suppressWarnings(do.call(popkin, c(list(Xo), args[-1]))), error = function(e) paste("ERROR:", conditionMessage(e)))
    got <- tryCatch(suppressMessages(do.call(popkin_fast, c(args, list(exact = TRUE, threads = 2)))), error = function(e) paste("ERROR:", conditionMessage(e)))
    if (identical(want, got)) ok <<- ok + 1L else bad <<- c(bad, tag)
}
root <- "tests/key/cases"
for (case in readLines(file.path(root, "CASES"))) {
    d <- file.path(root, case)
    if (file.exists(file.path(d, "subset.txt"))) next          # popkin-suite's option, not an argument of popkin()
    cfg <- read.table(file.path(d, "case.tsv"), sep = "\t", col.names = c("key", "value"))
    val <- function(k) cfg$value[cfg$key == k]
    labs <- if (file.exists(file.path(d, "labs.txt"))) readLines(file.path(d, "labs.txt")) else NULL
    mor <- val("mor") == 1; chunk <- val("chunk"); bf <- file.path(d, "in")
    both(paste(case, "path"), bf, labs, mean_of_ratios = mor, m_chunk_max = chunk)
    X <- suppressMessages(BEDMatrix(bf))
    both(paste(case, "BEDMatrix want_M"), X, labs, mean_of_ratios = mor, m_chunk_max = chunk, want_M = TRUE)
    if (val("big") == 0) {
        Xm <- X[, , drop = FALSE]                               # individuals in rows, with BEDMatrix's names
        both(paste(case, "matrix loci_on_cols"), Xm, labs, loci_on_cols = TRUE, mean_of_ratios = mor, m_chunk_max = chunk)
        Xt <- t(Xm); storage.mode(Xt) <- "double"
        both(paste(case, "matrix double"), Xt, labs, mean_of_ratios = mor, m_chunk_max = chunk, want_M = TRUE)
        dimnames(Xt) <- NULL
        both(paste(case, "matrix no names"), Xt, labs, mean_of_ratios = mor, m_chunk_max = chunk)
    }
}
both("wrong number of labels", file.path(root, "n33_m101_rom", "in"), c("a", "b"))
both("labels and n disagree", file.path(root, "n33_m101_rom", "in"), rep(c("a", "b", "c"), 11), n = 5)
if (length(a) >= 3) {
    labs <- readLines(a[3])
    both("public fileset", a[2], labs)
    both("public fileset, mean of ratios, want_M", a[2], labs, mean_of_ratios = TRUE, want_M = TRUE)
    both("public fileset, no labels", a[2])
}
cat("calls identical to popkin():", ok, " different:", length(bad), "\n")
if (length(bad)) { cat(bad, sep = "\n"); quit(status = 1) }
