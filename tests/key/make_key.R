# The bundled answer key of popkin_fast: small synthetic PLINK filesets and what popkin 1.3.23
# (R 4.3.3, reference BLAS, BEDMatrix 2.0.4, genio 1.1.2) returns for them.
#
#   Rscript tests/key/make_key.R tests/key/cases        (in the image of container/original)
#
# Every case is one directory: in.bed/.bim/.fam, labs.txt (one label per individual, when the
# case has labels), sublabs.txt, subset.txt (0-based indexes, as popkin-suite reads them),
# case.tsv (the options) and the results: matrices as raw little-endian doubles in R's order
# (column-major, which is also row-major: they are symmetric), scalars.tsv/.f64, or error.txt
# when popkin stops. Deterministic: R's generator with a seed per case.
suppressMessages({library(popkin); library(BEDMatrix); library(genio)})
out_root <- commandArgs(TRUE)[1]
stopifnot(packageVersion("popkin") == "1.3.23", getRversion() == "4.3.3", grepl("/blas/libblas", extSoftVersion()[["BLAS"]]))

cases <- list()
add <- function(name, n, m, miss = 0, K = 0, flavour = "plain", mor = FALSE, chunk = 1000, subset = FALSE, big = FALSE, maf_lo = 0.05)
    cases[[length(cases) + 1]] <<- list(name = name, n = n, m = m, miss = miss, K = K, flavour = flavour, mor = mor, chunk = chunk, subset = subset, big = big, maf_lo = maf_lo)

# sizes around the word, tile and chunk boundaries of the port, complete data, both estimators
for (mor in c(FALSE, TRUE)) {
    s <- if (mor) "mor" else "rom"
    add(paste0("n2_m50_", s), 2, 50, mor = mor)
    add(paste0("n3_m1_", s), 3, 1, mor = mor)
    add(paste0("n5_m2_", s), 5, 2, mor = mor)
    add(paste0("n33_m101_", s), 33, 101, K = 3, mor = mor)
    add(paste0("n33_m101_miss_", s), 33, 101, miss = 0.1, K = 3, mor = mor)
    add(paste0("n63_m999_", s), 63, 999, K = 4, mor = mor)
    add(paste0("n64_m1000_", s), 64, 1000, K = 2, mor = mor)
    add(paste0("n65_m1001_miss_", s), 65, 1001, miss = 0.02, K = 5, mor = mor)
    add(paste0("n40_m2500_", s), 40, 2500, K = 4, mor = mor)
    add(paste0("n40_m2500_miss_", s), 40, 2500, miss = 0.05, K = 4, mor = mor)
    add(paste0("n40_m2500_nolabs_", s), 40, 2500, miss = 0.01, mor = mor)
    add(paste0("n20_m9000_", s), 20, 9000, miss = 0.003, K = 2, mor = mor)
    add(paste0("n130_m700_miss_", s), 130, 700, miss = 0.01, K = 6, mor = mor)
    add(paste0("n129_m3100_", s), 129, 3100, K = 3, mor = mor, big = TRUE)
    add(paste0("n260_m1500_miss_", s), 260, 1500, miss = 0.004, K = 7, mor = mor, big = TRUE)
    # rare variants: many loci are fixed at this size
    add(paste0("n12_m3000_rare_", s), 12, 3000, miss = 0.02, K = 2, mor = mor, maf_lo = 0.002)
    # the cases of popkin-suite's own test: a fixed locus, one fully missing, one fixed but for a missing value
    add(paste0("trouble_", s), 33, 101, miss = 0.1, K = 3, flavour = "trouble", mor = mor)
    add(paste0("hetonly_", s), 30, 60, K = 2, flavour = "hetonly", mor = mor)
    add(paste0("highmiss_", s), 50, 1200, miss = 0.4, K = 2, mor = mor)
    add(paste0("mixedmiss_", s), 70, 2200, miss = 0.01, K = 3, flavour = "mixedmiss", mor = mor)
    add(paste0("neverjoint_", s), 10, 40, K = 2, flavour = "neverjoint", mor = mor)
    add(paste0("allfixed_", s), 8, 30, K = 2, flavour = "allfixed", mor = mor)
    add(paste0("allna_nofixed_", s), 16, 1500, K = 2, flavour = "allna_nofixed", mor = mor)
    add(paste0("allna_withfixed_", s), 16, 1500, K = 2, flavour = "allna_withfixed", mor = mor)
    add(paste0("oneleft_", s), 16, 1002, K = 2, flavour = "oneleft", mor = mor)
    add(paste0("oneleft_first_", s), 16, 2, K = 2, flavour = "oneleft", mor = mor)
    add(paste0("singletons_", s), 21, 400, miss = 0.03, K = 9, flavour = "singletons", mor = mor)
    add(paste0("onepop_", s), 15, 300, K = 1, mor = mor)
    add(paste0("subset_", s), 33, 1400, miss = 0.05, K = 3, subset = TRUE, mor = mor)
    add(paste0("subset_nolabs_", s), 33, 1400, miss = 0.05, subset = TRUE, mor = mor)
}
add("chunk300_mor", 40, 2500, miss = 0.05, K = 4, mor = TRUE, chunk = 300)
add("chunk300_rom", 40, 2500, miss = 0.05, K = 4, mor = FALSE, chunk = 300)
add("chunk7_mor", 25, 100, miss = 0.05, K = 2, mor = TRUE, chunk = 7)
# one individual is not a case: popkin fails on it in several ways, popkin_fast asks for two
# many rare variants at sizes where the port takes them pair by pair
add("n130_m2000_rare_rom", 130, 2000, K = 3, maf_lo = 0.002)
add("n260_m1200_rare_miss_rom", 260, 1200, miss = 0.004, K = 4, maf_lo = 0.001, big = TRUE)
add("n200_m900_rare_miss_mor", 200, 900, miss = 0.004, K = 4, mor = TRUE, maf_lo = 0.001, big = TRUE)
add("subset_rare_rom", 150, 1300, miss = 0.01, K = 3, subset = TRUE, maf_lo = 0.002)
add("n97_m5000_rare_nolabs_rom", 97, 5000, miss = 0.002, maf_lo = 0.001)
# a subset that names individuals twice
add("subset_twice_rom", 60, 1300, miss = 0.01, K = 3, subset = TRUE, flavour = "twice", maf_lo = 0.01)
add("subset_twice_mor", 60, 1300, miss = 0.01, K = 3, subset = TRUE, flavour = "twice", mor = TRUE)

wf64 <- function(x, file) writeBin(as.vector(as.double(x)), file, size = 8, endian = "little")

make_data <- function(cs, seed) {
    set.seed(seed)
    n <- cs$n; m <- cs$m; K <- max(cs$K, 1)
    labs <- if (cs$flavour == "singletons") c(paste0("S", 1:(K - 2)), rep(c("A", "B"), length.out = n - (K - 2)))
            else sort(rep(paste0("P", 1:K), length.out = n))
    p_anc <- runif(m, cs$maf_lo, 1 - cs$maf_lo)
    f <- 0.15
    X <- matrix(0L, m, n)
    for (k in unique(labs)) {
        pk <- rbeta(m, p_anc * (1 - f) / f, (1 - p_anc) * (1 - f) / f)
        j <- which(labs == k)
        X[, j] <- matrix(rbinom(m * length(j), 2L, pk), m)
    }
    if (cs$miss > 0) X[runif(m * n) < cs$miss] <- NA
    fl <- cs$flavour
    if (fl == "trouble") { X[1, ] <- 0L; X[2, ] <- NA; X[3, ] <- 0L; X[3, 1] <- NA }
    if (fl == "hetonly") { X[5, ] <- 1L; X[6, ] <- 1L; X[6, 2] <- NA; X[7, ] <- 2L }
    if (fl == "mixedmiss") { for (l in seq(10, m, by = 37)) X[l, runif(n) < 0.6] <- NA }
    if (fl == "neverjoint") { X[1:20, 1] <- NA; X[21:40, 2] <- NA }
    if (fl == "allfixed") { X[] <- 0L; X[seq(1, m, 2), ] <- 2L; X[3, 1] <- NA }
    if (fl == "allna_nofixed") { X[X %in% NA] <- 1L; for (l in 1001:m) if (length(unique(X[l, ])) == 1) X[l, 1:2] <- c(0L, 2L); X[1200, ] <- NA }
    if (fl == "allna_withfixed") { for (l in 1001:m) if (length(unique(X[l, ])) == 1) X[l, 1:2] <- c(0L, 2L); X[1200, ] <- NA; X[1300, ] <- 2L }
    if (fl == "oneleft") { X[m - 1, ] <- 0L; X[m, ] <- rep(c(0L, 1L, 2L), length.out = n) }
    list(X = X, labs = if (cs$K > 0) labs else NULL)
}

run_case <- function(cs, seed) {
    dir <- file.path(out_root, cs$name); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    unlink(list.files(dir, full.names = TRUE))
    d <- make_data(cs, seed); n <- cs$n; m <- cs$m
    fam <- make_fam(tibble::tibble(fam = paste0("F", (seq_len(n) + 2) %/% 3), id = paste0("I", seq_len(n))))
    write_plink(file.path(dir, "in"), d$X, fam = fam, verbose = FALSE)
    labs <- d$labs
    if (!is.null(labs)) writeLines(labs, file.path(dir, "labs.txt"))
    subset <- NULL
    if (cs$subset) {
        subset <- sample(n, round(0.4 * n))
        if (cs$flavour == "twice") subset <- c(subset, subset[c(2, 5, 2)])
        writeLines(as.character(subset - 1L), file.path(dir, "subset.txt"))
    }
    write.table(data.frame(key = c("n", "m", "mor", "chunk", "big"), value = c(n, m, as.integer(cs$mor), cs$chunk, as.integer(cs$big))),
                file.path(dir, "case.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    X <- suppressMessages(BEDMatrix(file.path(dir, "in")))
    warn <- character()
    res <- withCallingHandlers(tryCatch({
        obj <- popkin_A(X, mean_of_ratios = cs$mor, m_chunk_max = cs$chunk)
        A <- obj$A; M <- obj$M
        if (!is.null(subset)) {            # as popkin-suite's reference script does it
            A <- A[subset, subset]; M <- M[subset, subset]; labs <- labs[subset]; fam <- fam[subset, ]
            A_min <- popkin_A_min_subpops(A, labs)
            kinship <- 1 - A / A_min
        } else {
            o2 <- popkin(X, labs, mean_of_ratios = cs$mor, want_M = TRUE, m_chunk_max = cs$chunk)
            kinship <- o2$kinship
            stopifnot(identical(o2$M, M))
            A_min <- popkin_A_min_subpops(A, labs)
            stopifnot(identical(kinship, 1 - A / A_min))
        }
        list(A = A, M = M, A_min = A_min, kinship = kinship)
    }, error = function(e) conditionMessage(e)), warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
    if (length(warn)) writeLines(warn, file.path(dir, "warnings.txt"))
    if (is.character(res)) { writeLines(res, file.path(dir, "error.txt")); return(invisible()) }
    k <- res$kinship; ns <- nrow(k)
    wf64(k, file.path(dir, "kinship.f64")); wf64(res$M, file.path(dir, "M.f64"))
    sc <- c(A_min = res$A_min)
    step <- function(name, expr) {
        v <- tryCatch(expr, error = function(e) { cat(name, "\t", conditionMessage(e), "\n", sep = "", file = file.path(dir, "errors_derived.tsv"), append = TRUE); NULL })
        v
    }
    if (!cs$big) {
        wf64(res$A, file.path(dir, "A.f64"))
        v <- step("inbr", inbr(k)); if (!is.null(v)) wf64(v, file.path(dir, "inbr.f64"))
        v <- step("inbr_diag", inbr_diag(k)); if (!is.null(v)) wf64(v, file.path(dir, "inbr_diag.f64"))
        v <- step("pwfst", pwfst(k)); if (!is.null(v)) wf64(v, file.path(dir, "pwfst.f64"))
        v <- step("rescale_null", rescale_popkin(k)); if (!is.null(v)) wf64(v, file.path(dir, "rescale_null.f64"))
        v <- step("rescale_min", rescale_popkin(k, min_kinship = 0.0123)); if (!is.null(v)) wf64(v, file.path(dir, "rescale_min.f64"))
        v <- step("fst", fst(k)); if (!is.null(v)) sc["fst"] <- v
        v <- step("mean_kinship", mean_kinship(k)); if (!is.null(v)) sc["mean_kinship"] <- v
        v <- step("a_min_null", popkin_A_min_subpops(k)); if (!is.null(v)) sc["a_min_null"] <- v
        set.seed(seed + 7L); w0 <- runif(ns); wf64(w0, file.path(dir, "weights_in.f64"))
        v <- step("mean_kinship_w", mean_kinship(k, w0)); if (!is.null(v)) sc["mean_kinship_w"] <- v
        v <- step("fst_w0", fst(k, w0 / sum(w0))); if (!is.null(v)) sc["fst_w0"] <- v
        if (!is.null(labs)) {
            w <- step("weights", weights_subpops(labs)); if (!is.null(w)) wf64(w, file.path(dir, "weights.f64"))
            sub <- paste0(labs, "_", seq_along(labs) %% 2L); writeLines(sub, file.path(dir, "sublabs.txt"))
            w2 <- step("weights_sub", weights_subpops(labs, sub)); if (!is.null(w2)) wf64(w2, file.path(dir, "weights_sub.f64"))
            v <- step("fst_w", fst(k, w)); if (!is.null(v)) sc["fst_w"] <- v
            v <- step("fst_w2", fst(k, w2)); if (!is.null(v)) sc["fst_w2"] <- v
            kl <- step("rescale_labs", rescale_popkin(k, labs)); if (!is.null(kl)) wf64(kl, file.path(dir, "rescale_labs.f64"))
            # a "local" kinship for fst(x_local = ): the kinship rescaled within the first two labels' means
            if (!is.null(kl)) { v <- step("fst_local", fst(k, w, x_local = kl / 2)); if (!is.null(v)) sc["fst_local"] <- v }
            v <- step("avg_kinship_subpops", avg_kinship_subpops(k, labs)); if (!is.null(v)) wf64(v, file.path(dir, "avg_kinship_subpops.f64"))
            v <- step("a_min_labs", popkin_A_min_subpops(k, labs)); if (!is.null(v)) sc["a_min_labs"] <- v
        }
    }
    writeLines(names(sc), file.path(dir, "scalars.names")); wf64(sc, file.path(dir, "scalars.f64"))
    # GRM files as popkin-suite's reference script writes them: kinship, coancestry (-c), doubled (-d)
    g <- function(tag, kk) tryCatch(write_grm(file.path(dir, tag), kk, M = res$M, fam = fam, verbose = FALSE), error = function(e) writeLines(conditionMessage(e), file.path(dir, paste0(tag, ".grm.error"))))
    if (!cs$big) {
        g("grm", k); g("grm_coanc", tryCatch(inbr_diag(k), error = function(e) k)); g("grm_double", 2 * k)
        writeLines(as.character(signif(res$A_min)), file.path(dir, "Amin.txt"))
    }
}

names_all <- vapply(cases, function(x) x$name, "")
stopifnot(!anyDuplicated(names_all))
for (i in seq_along(cases)) { cat(cases[[i]]$name, "\n"); run_case(cases[[i]], 1000L + i) }
writeLines(names_all, file.path(out_root, "CASES"))
cat("cases:", length(cases), " with error:", sum(file.exists(file.path(out_root, names_all, "error.txt"))), "\n")
for (nm in names_all) { f <- file.path(out_root, nm, "error.txt"); if (file.exists(f)) cat(sprintf("%-28s %s\n", nm, readLines(f)[1])) }
for (nm in names_all) { f <- file.path(out_root, nm, "errors_derived.tsv"); if (file.exists(f)) cat(sprintf("%-28s %s\n", nm, paste(readLines(f), collapse = " | "))) }
for (nm in names_all) { f <- file.path(out_root, nm, "warnings.txt"); if (file.exists(f)) cat(sprintf("%-28s WARN %s\n", nm, readLines(f)[1])) }
