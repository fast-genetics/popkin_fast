# In the pinned original image, from the repository root:
# Rscript validation/check_wrapper.R /path/to/popkin_fast [wrapper.R]
args <- commandArgs(TRUE)
source(if (length(args) > 1) args[2] else "r/popkin_fast.R")
options(popkin_fast.program = args[1])
stopifnot(packageVersion("popkin") == "1.3.23")

# Keep warnings and errors as well as the returned object.
capture <- function(expr) {
    warnings <- messages <- character()
    result <- withCallingHandlers(
        tryCatch(expr, error = function(e) list(error = conditionMessage(e))),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    list(result = result, warnings = warnings, messages = messages)
}

bad <- character()
count <- 0L
check <- function(name, ok) {
    count <<- count + 1L
    if (!ok) bad <<- c(bad, name)
}
both <- function(tag, X, ...) {
    original <- if (is.character(X)) suppressMessages(BEDMatrix::BEDMatrix(X)) else X
    expected <- capture(popkin::popkin(original, ...))
    for (exact in c(TRUE, FALSE)) {
        got <- capture(popkin_fast(X, ..., exact = exact))
        check(paste(tag, "exact =", exact), identical(got, expected, num.eq = FALSE, single.NA = FALSE))
    }
}

set.seed(8901)
x <- matrix(sample(0:2, 310, TRUE), 31)
for (limit in c(1e-6, 5e-6, 1e-5)) {
    both(paste("mem_lim", limit), x, mean_of_ratios = TRUE, mem_lim = limit, want_M = TRUE)
}
both("transpose and chunk cap", t(x), loci_on_cols = TRUE, mem_lim = 5e-6,
     m_chunk_max = 7, mean_of_ratios = TRUE)
both("bad mem_lim", x, mem_lim = -5)
both("zero factor", x, mem_factor = 0)
both("large factor", x, mem_factor = 1.1)
both("factor ignored with explicit limit", x, mem_factor = 1.1, mem_lim = 1)
both("n mismatch", x, n = 9)
both("n correct", x, n = 10)
both("no loci", x[FALSE, ])
both("no samples", x[, FALSE])
bf <- "tests/key/cases/n33_m101_rom/in"
both("from path", bf, mean_of_ratios = TRUE, mem_lim = 2e-5)
both("BEDMatrix", suppressMessages(BEDMatrix::BEDMatrix(bf)), mean_of_ratios = TRUE, mem_lim = 2e-5)

# A correction must be visible, and ordinary progress must stay quiet.
corrected <- capture(popkin_fast(rbind(x, NA)))
check("all-missing row", identical(corrected$result, popkin::popkin(x)) &&
      length(corrected$messages) == 1L && startsWith(corrected$messages, "Note: ") &&
      grepl("missing value where TRUE/FALSE needed", corrected$messages, fixed = TRUE))
single <- capture(popkin_fast(rbind(x[1, ], 0)))
check("single remaining row", identical(single$result, popkin::popkin(x[1, , drop = FALSE])) &&
      length(single$messages) == 1L && startsWith(single$messages, "Note: ") &&
      grepl("non-conformable arrays", single$messages, fixed = TRUE))
cat(count, "wrapper checks,", length(bad), "failed\n")
if (length(bad)) stop(paste(bad, collapse = "\n"))
