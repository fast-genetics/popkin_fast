# The example of popkin's own vignette as files: the sample data `hgdp_subset` of the popkin
# package (5,000 loci of 159 individuals of the Human Genome Diversity Project, 7 regions) as a
# PLINK fileset, and what popkin 1.3.23 returns for it.
#   Rscript examples/make_example.R examples        (in the image of container/original)
suppressMessages({library(popkin); library(genio); library(BEDMatrix)})
out <- commandArgs(TRUE)[1]
X <- hgdp_subset                                   # loci in rows, individuals in columns
subpops <- colnames(X)
n <- ncol(X)
fam <- make_fam(tibble::tibble(fam = subpops, id = paste0("ind", seq_len(n))))
write_plink(file.path(out, "hgdp_subset"), unname(X), fam = fam, verbose = FALSE)
writeLines(subpops, file.path(out, "hgdp_subset.labs.txt"))
dir.create(file.path(out, "expected"), showWarnings = FALSE)
wf64 <- function(x, file) writeBin(as.vector(as.double(x)), file.path(out, "expected", file), size = 8, endian = "little")
Xb <- suppressMessages(BEDMatrix(file.path(out, "hgdp_subset")))
kinship <- popkin(Xb, subpops)
stopifnot(identical(unname(kinship), unname(popkin(X, subpops))))     # the fileset is the vignette's matrix
wf64(kinship, "kinship.f64")
wf64(inbr(kinship), "inbr.f64")
wf64(pwfst(kinship), "pwfst.f64")
w <- weights_subpops(subpops)
writeLines(c(sprintf("fst(kinship, weights_subpops(subpops))\t%.17g", fst(kinship, w)), sprintf("fst(kinship)\t%.17g", fst(kinship)),
             sprintf("mean_kinship(kinship, weights)\t%.17g", mean_kinship(kinship, w))), file.path(out, "expected", "values.tsv"))
write_grm(file.path(out, "expected", "hgdp_subset"), kinship, M = popkin(Xb, subpops, want_M = TRUE)$M, fam = fam, verbose = FALSE)
cat(readLines(file.path(out, "expected", "values.tsv")), sep = "\n")
