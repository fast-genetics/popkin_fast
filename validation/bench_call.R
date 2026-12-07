# The time of one call from an R session: popkin() against popkin_fast() of r/popkin_fast.R,
# for a fileset on disk and for a matrix in memory (which popkin_fast() first writes to a
# temporary fileset).
#   Rscript validation/bench_call.R PROGRAM OUT.tsv NAME=BFILE[:LABS] ...
# CPU seconds include the program that popkin_fast() starts (the children of the R process).
suppressMessages({library(popkin); library(BEDMatrix)})
a <- commandArgs(TRUE)
source("r/popkin_fast.R")
options(popkin_fast.program = a[1])
rows <- list()
timed <- function(expr) { gc(FALSE); t <- system.time(v <- expr); list(value = v, wall = t[["elapsed"]], cpu = sum(t[c("user.self", "sys.self", "user.child", "sys.child")], na.rm = TRUE)) }
for (spec in a[-(1:2)]) {
    name <- sub("=.*", "", spec); rest <- strsplit(sub("^[^=]*=", "", spec), ":")[[1]]
    bfile <- rest[1]; labs <- if (length(rest) > 1) readLines(rest[2]) else NULL
    X <- suppressMessages(BEDMatrix(bfile))
    o <- timed(popkin(X, labs)); f <- timed(popkin_fast(X, labs, exact = TRUE, threads = 1))
    rows[[length(rows) + 1]] <- data.frame(input = name, kind = "fileset (BEDMatrix)", individuals = nrow(X), loci = ncol(X), popkin_wall_s = o$wall, popkin_cpu_s = o$cpu,
                                           popkin_fast_wall_s = f$wall, popkin_fast_cpu_s = f$cpu, identical = identical(o$value, f$value))
    if (as.double(nrow(X)) * ncol(X) <= 2e8) {
        M <- t(X[, , drop = FALSE])                # loci in rows, as popkin's vignette has it
        o <- timed(popkin(M, labs)); f <- timed(popkin_fast(M, labs, exact = TRUE, threads = 1))
        rows[[length(rows) + 1]] <- data.frame(input = name, kind = "matrix in memory", individuals = ncol(M), loci = nrow(M), popkin_wall_s = o$wall, popkin_cpu_s = o$cpu,
                                               popkin_fast_wall_s = f$wall, popkin_fast_cpu_s = f$cpu, identical = identical(o$value, f$value))
    }
}
res <- do.call(rbind, rows)
for (col in grep("_s$", names(res))) res[[col]] <- round(res[[col]], 3)
write.table(res, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
