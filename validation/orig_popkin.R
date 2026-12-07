# popkin as its users call it, from a PLINK fileset to the files popkin_fast writes.
#   Rscript orig_popkin.R BFILE OUT [labs=FILE] [mor=1] [loci=M] [stats=1] [grm=1]
# Writes OUT.kinship.f64 and OUT.M.f64 (the doubles of popkin(X, subpops, want_M = TRUE)),
# with stats=1 also OUT.inbr.f64, OUT.pwfst.f64 and OUT.fst.f64 (fst with weights_subpops when
# there are labels), with grm=1 the GRM files through genio::write_grm.
suppressMessages({library(popkin); library(BEDMatrix)})
a <- commandArgs(TRUE)
opt <- function(key, default = NULL) { v <- sub(paste0("^", key, "="), "", grep(paste0("^", key, "="), a, value = TRUE)); if (length(v)) v[1] else default }
bfile <- a[1]; out <- a[2]
wf64 <- function(x, file) writeBin(as.vector(as.double(x)), file, size = 8, endian = "little")
X <- suppressMessages(BEDMatrix(bfile))
subpops <- if (!is.null(opt("labs"))) readLines(opt("labs")) else NULL
mor <- identical(opt("mor"), "1")
t0 <- proc.time()
if (!is.null(opt("loci"))) {
    # the first loci only, read into memory first
    X <- X[, seq_len(as.integer(opt("loci")))]
    obj <- popkin(X, subpops, loci_on_cols = TRUE, mean_of_ratios = mor, want_M = TRUE)
} else {
    obj <- popkin(X, subpops, mean_of_ratios = mor, want_M = TRUE)
}
t1 <- proc.time()
wf64(obj$kinship, paste0(out, ".kinship.f64")); wf64(obj$M, paste0(out, ".M.f64"))
if (identical(opt("stats"), "1")) {
    k <- obj$kinship
    wf64(inbr(k), paste0(out, ".inbr.f64"))
    wf64(pwfst(k), paste0(out, ".pwfst.f64"))
    wf64(if (is.null(subpops)) fst(k) else fst(k, weights_subpops(subpops)), paste0(out, ".fst.f64"))
}
if (identical(opt("grm"), "1")) {
    fam <- genio::read_fam(bfile, verbose = FALSE)
    genio::write_grm(out, obj$kinship, M = obj$M, fam = fam, verbose = FALSE)
}
cat(sprintf("popkin: %d individuals; popkin() %.1f s CPU; BLAS %s\n", nrow(obj$kinship), sum((t1 - t0)[1:2]), extSoftVersion()[["BLAS"]]))
