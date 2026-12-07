# The functions of popkin on a finished kinship matrix, as users call them.
#   Rscript orig_stats.R KINSHIP.f64 LABS|- OUT_PREFIX
# Writes OUT_PREFIXinbr.f64, OUT_PREFIXpwfst.f64 and OUT_PREFIXfst.f64 (fst with
# weights_subpops when there are labels).
suppressMessages(library(popkin))
a <- commandArgs(TRUE)
x <- readBin(a[1], "double", file.size(a[1]) / 8, endian = "little")
n <- sqrt(length(x)); k <- matrix(x, n, n)
subpops <- if (a[2] != "-") readLines(a[2]) else NULL
wf64 <- function(x, file) writeBin(as.vector(as.double(x)), file, size = 8, endian = "little")
wf64(inbr(k), paste0(a[3], "inbr.f64"))
wf64(pwfst(k), paste0(a[3], "pwfst.f64"))
wf64(if (is.null(subpops)) fst(k) else fst(k, weights_subpops(subpops)), paste0(a[3], "fst.f64"))
