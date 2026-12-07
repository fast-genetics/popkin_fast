# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R <results directory> <output directory>
# The results directory holds docs/results: identity_runs.tsv, scaling_runs.tsv, threads_runs.tsv
# (the tables campaign.py writes). Times are CPU seconds (user plus system) unless a chart says wall.
a <- commandArgs(trailingOnly = TRUE)
res <- a[1]; out <- a[2]
rd <- function(f) { p <- file.path(res, f); if (file.exists(p)) read.delim(p, stringsAsFactors = FALSE) else NULL }
ident <- rd("identity_runs.tsv"); scal <- rd("scaling_runs.tsv"); thr <- rd("threads_runs.tsv")
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", est = "#c4c2bc", suite = "#c98a2b", fast = "#2a78d6"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", est = "#55534e", suite = "#b9802b", fast = "#3987e5"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")
font <- "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI','Noto Sans',Helvetica,Arial,sans-serif\""

# Line chart with both axes on a log scale. series: list of list(name, colour key, x, y).
line_chart <- function(name, title, subtitle, series, xlab, unit, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 380; x0 <- 70; x1 <- 730; y0 <- 324; y1 <- 84
    lx <- range(log10(xs)); ly <- c(floor(min(log10(ys))), ceiling(max(log10(ys))))
    if (diff(lx) == 0) lx <- lx + c(-0.5, 0.5)
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" %s>', W, H, W, H, alt, font)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0
        for (q in series) {
            s <- c(s, sprintf('<rect x="%.0f" y="58" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="69" font-size="13" fill="%s">%s</text>', lxpos, t[[q$col]], lxpos + 18, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq(ly[1], ly[2])) {
            y <- py(10^e)
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, fmt(10^e), unit))
        }
        for (x in sort(unique(xs))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            dash <- if (isTRUE(q$dash)) ' stroke-dasharray="5 4"' else ""
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2"%s points="%s"/>', t[[q$col]], dash, paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        # the last value of each line, written above its point; labels that would collide are moved below
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 14 && abs(ex[o[i]] - ex[o[i - 1]]) < 60) ey[o[i]] <- py(ev[o[i]]) + 18
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', ex, ey, t$text, fmt(ev), unit))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
fmt_big <- function(v) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else if (v >= 10) sprintf("%.0f s", v) else sprintf("%.1f s", v)
# Bars: per row popkin in R, popkin-suite (when it was run) and popkin_fast.
bar_chart <- function(name, rows, alt) {
    W <- 760; x1 <- 440; hrow <- 100
    H <- hrow * length(rows)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" %s>', W, H, W, H, alt, font),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) {
            r <- rows[[i]]; y <- 6 + (i - 1) * hrow
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$what),
                   sprintf('<rect x="0" y="%d" width="%d" height="16" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">popkin in R, %s</text>', y + 20, x1, t$stock, x1 + 8, y + 32, t$sub, fmt_big(r$stock)))
            yy <- y + 40
            if (!is.na(r$suite)) {
                w <- max(3, x1 * r$suite / r$stock)
                s <- c(s, sprintf('<rect x="0" y="%d" width="%.1f" height="16" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">popkin-suite (C++), %s</text>', yy, w, t$suite, w + 8, yy + 12, t$sub, fmt_big(r$suite)))
                yy <- yy + 20
            }
            w <- max(3, x1 * r$fast / r$stock)
            s <- c(s, sprintf('<rect x="0" y="%d" width="%.1f" height="16" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">popkin_fast, %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s× less than R</text>',
                               yy, w, t$fast, w + 8, yy + 12, t$text, fmt_big(r$fast), W, yy + 12, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2, big.mark = ",")))
        }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
cpu <- function(d, id, program, col = "cpu_s") { v <- d[d$id == id & d$program == program, col]; if (length(v)) v[1] else NA }

# 1: the public campaign, four of its runs
if (!is.null(ident)) {
    sets <- list(c("common22_pop", "Chromosome 22, variants above 0.5% (3,202 people, 313 thousand variants)"),
                 c("wgs22_pop", "Chromosome 22, every variant (3,202 people, 1.07 million variants)"),
                 c("wgs22_EUR", "One continent, every variant (633 Europeans, 1.07 million variants)"),
                 c("common22_pop_mor", "mean_of_ratios = TRUE (3,202 people, 60 thousand variants)"))
    sets <- sets[vapply(sets, function(s) !is.na(cpu(ident, s[1], "R")) && !is.na(cpu(ident, s[1], "default")), TRUE)]
    rows <- lapply(sets, function(s) list(name = s[2], what = "CPU time, one thread", stock = cpu(ident, s[1], "R"), suite = cpu(ident, s[1], "suite"), fast = cpu(ident, s[1], "default")))
    bar_chart("speedup", rows, sprintf("CPU time of popkin in R, of popkin-suite and of popkin_fast on 1000 Genomes data: %s",
                                       paste(vapply(rows, function(r) sprintf("%s: %.0f s, %s, %.1f s", r$name, r$stock, if (is.na(r$suite)) "not run" else sprintf("%.0f s", r$suite), r$fast), ""), collapse = "; ")))
    cat(vapply(rows, function(r) sprintf("speedup chart: %s: R %.1f s, suite %.1f s, popkin_fast %.2f s: %.0f times less than R\n", r$name, r$stock, r$suite, r$fast, r$stock / r$fast), ""))
}
# 2: scaling with the number of individuals; popkin in R is measured on fewer loci from 10,000 individuals on, and scaled
if (!is.null(scal)) {
    for (sp in list(c("common", "common variants (a genotyping array)"), c("seq", "the frequencies of sequencing (most variants rare)"))) {
        k <- scal[grepl(sprintf("^%s_n[0-9]+(_R)?$", sp[1]), scal$id), ]
        k$n <- as.numeric(sub("_R$", "", sub(".*_n", "", k$id)))
        part <- grepl("_R$", k$id)
        full <- function(prog, col) { q <- k[!part & k$program == prog, ]; list(x = q$n, y = q[[col]]) }
        rf <- full("R", "cpu_s"); sf <- full("suite", "cpu_s"); ff <- full("default", "cpu_s")
        q <- k[part & k$program == "R", ]
        est <- list(x = q$n, y = q$cpu_s * 100000 / q$loci)
        if (length(rf$x)) { last <- which.max(rf$x); est$x <- c(rf$x[last], est$x); est$y <- c(rf$y[last], est$y) }
        line_chart(sprintf("bench_n_%s_time", sp[1]), "CPU time as the number of individuals grows", sprintf("CPU seconds, one thread, 100,000 loci; %s", sp[2]),
                   list(list(name = "popkin in R", col = "stock", x = rf$x, y = rf$y), list(name = "popkin in R, from fewer loci", col = "est", x = est$x, y = est$y, dash = TRUE),
                        list(name = "popkin-suite", col = "suite", x = sf$x, y = sf$y), list(name = "popkin_fast", col = "fast", x = ff$x, y = ff$y)),
                   "individuals", "s", sprintf("CPU time by number of individuals (100,000 loci, %s): popkin in R, popkin-suite and popkin_fast", sp[2]))
        rm_ <- full("R", "peak_mb"); sm <- full("suite", "peak_mb"); fm <- full("default", "peak_mb")
        q <- k[part & k$program == "R", ]
        line_chart(sprintf("bench_n_%s_memory", sp[1]), "Peak memory as the number of individuals grows", sprintf("MB; 100,000 loci (popkin in R from 10,000 individuals on: fewer loci, same memory); %s", sp[2]),
                   list(list(name = "popkin in R", col = "stock", x = c(rm_$x, q$n), y = c(rm_$y, q$peak_mb)), list(name = "popkin-suite", col = "suite", x = sm$x, y = sm$y), list(name = "popkin_fast", col = "fast", x = fm$x, y = fm$y)),
                   "individuals", "MB", sprintf("Peak memory by number of individuals (%s): popkin in R, popkin-suite and popkin_fast", sp[2]))
    }
    # 3: scaling with the number of loci, 5,000 individuals
    ids <- c(seq_n5000_m10k = 10000, seq_n5000 = 100000, seq_n5000_m1M = 1000000)
    k <- scal[scal$id %in% names(ids), ]; k$m <- ids[k$id]
    ser <- function(prog, nm, col) { q <- k[k$program == prog, ]; list(name = nm, col = col, x = q$m, y = q$cpu_s) }
    line_chart("bench_m_time", "CPU time as the number of loci grows", "CPU seconds, one thread, 5,000 individuals, the frequencies of sequencing",
               list(ser("R", "popkin in R", "stock"), ser("suite", "popkin-suite", "suite"), ser("default", "popkin_fast", "fast")), "loci", "s",
               "CPU time by number of loci (5,000 individuals): popkin in R, popkin-suite and popkin_fast")
    # 4: missing genotypes, 5,000 individuals, 100,000 common loci
    ids <- c(common_n5000 = 1e-4, common_n5000_miss0.001 = 0.001, common_n5000_miss0.01 = 0.01, common_n5000_miss0.05 = 0.05)
    k <- scal[scal$id %in% names(ids), ]; k$r <- ids[k$id] * 100
    ser <- function(prog, nm, col) { q <- k[k$program == prog, ]; list(name = nm, col = col, x = q$r, y = q$cpu_s) }
    line_chart("bench_missing_time", "CPU time as the share of missing genotypes grows", "CPU seconds, one thread, 5,000 individuals, 100,000 common loci (the first point is no missing genotype)",
               list(ser("R", "popkin in R", "stock"), ser("suite", "popkin-suite", "suite"), ser("default", "popkin_fast", "fast")), "missing genotypes, percent", "s",
               "CPU time by share of missing genotypes: popkin in R, popkin-suite and popkin_fast")
}
# 5: threads, 10,000 individuals, 100,000 common loci: wall time
if (!is.null(thr)) {
    k <- thr[grepl("^common_n10000_t", thr$id), ]; k$t <- as.numeric(sub(".*_t", "", k$id))
    ser <- function(prog, nm, col) { q <- k[k$program == prog, ]; list(name = nm, col = col, x = q$t, y = q$wall_s) }
    line_chart("bench_threads_wall", "Wall time as the number of threads grows", "seconds of wall time, 10,000 individuals, 100,000 common loci, each run alone on 8 cores",
               list(ser("suite", "popkin-suite", "suite"), ser("default", "popkin_fast", "fast")), "threads", "s", "Wall time by number of threads: popkin-suite and popkin_fast")
}
