# popkin_fast from R: the arguments and the value of popkin::popkin().
#
#   source("r/popkin_fast.R")
#   kinship <- popkin_fast("mydata", subpops)              # the PLINK fileset mydata.bed/.bim/.fam
#   kinship <- popkin_fast(BEDMatrix("mydata"), subpops)   # as popkin(BEDMatrix("mydata"), subpops)
#   kinship <- popkin_fast(X, subpops)                     # a matrix of 0, 1, 2 and NA, loci in rows
#
# The value is what popkin(X, subpops, ...) returns: the kinship matrix with the names popkin
# gives it, or with want_M = TRUE the list of `kinship` and `M`. With exact = TRUE it is
# identical() to popkin 1.3.23's, and stops where popkin stops, with popkin's message.
# Everything else of popkin (fst(), inbr(), pwfst(), the plots) works on the result as before.
#
# Needs the program popkin_fast on the PATH, or its path in `program` or in
# options(popkin_fast.program = ). Base R only; BEDMatrix is not needed.
# `mem_factor` and `mem_lim` are accepted and not used: the program needs no such limit.

popkin_fast <- function(X, subpops = NULL, n = NA, loci_on_cols = FALSE, mean_of_ratios = FALSE,
                        mem_factor = 0.7, mem_lim = NA, want_M = FALSE, m_chunk_max = 1000,
                        exact = FALSE, threads = NULL,
                        program = getOption("popkin_fast.program", "popkin_fast")) {
    if (missing(X)) stop("Genotype matrix `X` is required!")
    if (is.function(X)) stop("popkin_fast: genotypes given as a function are not ported; give a PLINK fileset, a BEDMatrix or a matrix")
    if (!nzchar(Sys.which(program)) && !file.exists(program))
        stop("popkin_fast: the program '", program, "' was not found; put it on the PATH or give its path in `program`")
    tmp <- tempfile("popkin_fast_")
    on.exit(unlink(Sys.glob(paste0(tmp, "*"))), add = TRUE)
    # popkin's own checks of `subpops` against `n`, with its messages
    if (!is.null(subpops)) {
        if (anyNA(subpops)) stop("popkin_fast: `subpops` cannot contain NA")
        if (is.na(n)) n <- length(subpops)
        else if (n != length(subpops)) stop("the length of `subpops` (", length(subpops), ") disagreed with the input `n` (", n, ")")
    }
    if (is.character(X) && length(X) == 1L) {
        bfile <- sub("\\.bed$", "", X)
        fam <- utils::read.table(paste0(bfile, ".fam"), colClasses = "character", comment.char = "", quote = "")
        names_X <- paste0(fam[[1L]], "_", fam[[2L]])   # the names BEDMatrix(path) gives
        n2 <- length(names_X)
    } else if ("BEDMatrix" %in% class(X)) {
        bfile <- sub("\\.bed$", "", X@path)
        names_X <- rownames(X)
        n2 <- nrow(X)
    } else if (is.matrix(X)) {
        if (!loci_on_cols) { n2 <- ncol(X); names_X <- colnames(X) } else { n2 <- nrow(X); names_X <- rownames(X) }
        bfile <- tmp
        .popkin_fast_write_bed(X, loci_on_cols, bfile)
    } else stop("genotype matrix `X` has unsupported class: ", toString(class(X)))
    if (!is.null(subpops) && n != n2)
        stop("the length of `subpops` (", n, ") disagrees with the number of individuals in the genotype matrix (", n2, ")")
    args <- c("popkin", "-i", bfile, "-o", tmp, "--f64", "--no-grm", "--overwrite", "-q", "--m-chunk", format(m_chunk_max, scientific = FALSE))
    if (!is.null(subpops)) { writeLines(as.character(subpops), paste0(tmp, ".labs")); args <- c(args, "-l", paste0(tmp, ".labs")) }
    if (mean_of_ratios) args <- c(args, "--mean-of-ratios")
    if (exact) args <- c(args, "--exact")
    if (!is.null(threads)) args <- c(args, "-t", as.integer(threads))
    log <- suppressWarnings(system2(program, shQuote(args), stdout = TRUE, stderr = TRUE))
    status <- attr(log, "status")
    if (!is.null(status) && status != 0) {
        msg <- sub("^Error: ", "", grep("^Error: ", log, value = TRUE))
        stop(if (length(msg)) msg[1L] else paste(c("popkin_fast failed:", log), collapse = "\n"), call. = FALSE)
    }
    for (note in sub("^Note: ", "", grep("^Note: ", log, value = TRUE))) message("popkin_fast: ", note)
    kinship <- matrix(readBin(paste0(tmp, ".kinship.f64"), "double", n2 * n2, endian = "little"), n2, n2)
    if (!is.null(names_X)) dimnames(kinship) <- list(names_X, names_X)
    if (!want_M) return(kinship)
    M <- matrix(readBin(paste0(tmp, ".M.f64"), "double", n2 * n2, endian = "little"), n2, n2)
    # popkin's M has the names only when a genotype was missing (it is then a sum with a cross product)
    info <- utils::read.table(paste0(tmp, ".info.tsv"), sep = "\t", col.names = c("key", "value"))
    if (!is.null(names_X) && info$value[info$key == "M_named"] == 1) dimnames(M) <- list(names_X, names_X)
    list(kinship = kinship, M = M)
}

# A matrix of genotypes (0, 1, 2, NA: the dosage BEDMatrix returns) as a PLINK fileset.
.popkin_fast_write_bed <- function(X, loci_on_cols, bfile) {
    if (!is.numeric(X) && !is.logical(X)) stop("popkin_fast: the genotype matrix must be numeric")
    if (loci_on_cols) { n <- nrow(X); m <- ncol(X) } else { n <- ncol(X); m <- nrow(X) }
    con <- file(paste0(bfile, ".bed"), "wb")
    on.exit(close(con), add = TRUE)
    writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
    code <- c(3L, 2L, 0L)             # dosage 0, 1, 2 as the two bits of the .bed file; 1 is missing
    pad <- (4L - n %% 4L) %% 4L
    step <- max(1L, as.integer(2e6 %/% n))
    for (from in seq.int(1L, m, by = step)) {
        idx <- from:min(m, from + step - 1L)
        x <- if (loci_on_cols) X[, idx, drop = FALSE] else t(X[idx, , drop = FALSE])   # individuals in rows
        if (any(!is.na(x) & x != 0 & x != 1 & x != 2)) stop("popkin_fast: the genotype matrix must hold 0, 1, 2 or NA")
        g <- code[x + 1L]; g[is.na(g)] <- 1L
        g <- matrix(g, nrow = n)
        if (pad) g <- rbind(g, matrix(0L, pad, ncol(g)))
        dim(g) <- c(4L, length(g) %/% 4L)
        writeBin(as.raw(g[1L, ] + 4L * g[2L, ] + 16L * g[3L, ] + 64L * g[4L, ]), con)
    }
    ids <- seq_len(n)
    writeLines(paste(ids, ids, 0, 0, 0, -9), paste0(bfile, ".fam"))
    writeLines(paste(1, seq_len(m), 0, seq_len(m), 1, 2), paste0(bfile, ".bim"))
    invisible(NULL)
}
