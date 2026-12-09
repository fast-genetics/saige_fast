# SPDX-License-Identifier: GPL-3.0-or-later
# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
#   Rscript validation/plot_bench.R docs/results docs/img
# Reads the tables of docs/results: scaling_one_thread.tsv and scaling_threads.tsv (written by
# validation/campaign.sh), large.tsv (saige_fast alone), makers.tsv (the other programs).
# Times are CPU seconds (user plus system) unless a chart says wall.
a <- commandArgs(trailingOnly = TRUE)
res <- a[1]; out <- a[2]
rd <- function(f) { p <- file.path(res, f); if (file.exists(p)) read.delim(p, stringsAsFactors = FALSE, check.names = FALSE) else NULL }
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", est = "#c4c2bc", other1 = "#c98a2b", other2 = "#8a63d2", other3 = "#3a9e7d", fast = "#2a78d6"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", est = "#55534e", other1 = "#b9802b", other2 = "#9d7be0", other3 = "#3fae8a", fast = "#3987e5"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")
fmt_big <- function(v) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else if (v >= 10) sprintf("%.0f s", v) else sprintf("%.1f s", v)
font <- "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI','Noto Sans',Helvetica,Arial,sans-serif\""

# Line chart with both axes on a log scale. series: list of list(name, col, x, y, dash).
line_chart <- function(name, title, subtitle, series, xlab, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 400; x0 <- 70; x1 <- 700; y0 <- 344; y1 <- 104
    # ticks a person reads: seconds, minutes, hours
    ticks <- c(0.01, 0.1, 1, 10, 60, 600, 3600, 36000, 360000); tlab <- c("0.01 s", "0.1 s", "1 s", "10 s", "1 min", "10 min", "1 h", "10 h", "100 h")
    lo <- max(which(ticks <= min(ys))); hi <- min(which(ticks >= max(ys)))
    ticks <- ticks[lo:hi]; tlab <- tlab[lo:hi]
    lx <- range(log10(xs)); ly <- log10(range(ticks))
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" %s>', W, H, W, H, alt, font)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0; lypos <- 58
        for (q in series) {
            if (lxpos + 34 + 7.2 * nchar(q$name) > W) { lxpos <- 0; lypos <- lypos + 18 }
            s <- c(s, sprintf('<rect x="%.0f" y="%d" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="%d" font-size="13" fill="%s">%s</text>', lxpos, lypos, t[[q$col]], lxpos + 18, lypos + 11, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq_along(ticks)) {
            y <- py(ticks[e])
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, tlab[e]))
        }
        for (x in sort(unique(xs))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            dash <- if (isTRUE(q$dash)) ' stroke-dasharray="5 4"' else ""
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2"%s points="%s"/>', t[[q$col]], dash, paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 16) ey[o[i]] <- ey[o[i - 1]] + 16
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s</text>', pmin(ex + 52, W - 2), ey + 12, t$text, vapply(ev, fmt_big, "")))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
# Bars: per row SAIGE and saige_fast. rows: list of list(name, note, stock, fast, est).
bar_chart <- function(name, rows, alt, stock_name = "SAIGE") {
    W <- 760; x1 <- 440; hrow <- 78
    H <- hrow * length(rows)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" %s>', W, H, W, H, alt, font),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) {
            r <- rows[[i]]; y <- 6 + (i - 1) * hrow
            w <- max(3, x1 * r$fast / r$stock)
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$note),
                   sprintf('<rect x="0" y="%d" width="%d" height="16" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">%s, %s%s</text>', y + 20, x1, if (isTRUE(r$est)) t$est else t$stock, x1 + 8, y + 32, t$sub, stock_name, fmt_big(r$stock), if (isTRUE(r$est)) " (estimate)" else ""),
                   sprintf('<rect x="0" y="%d" width="%.1f" height="16" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">saige_fast, %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s×</text>',
                           y + 40, w, t$fast, w + 8, y + 52, t$text, fmt_big(r$fast), W, y + 52, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2, big.mark = ",")))
        }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}

one <- rd("scaling_one_thread.tsv"); large <- rd("large.tsv"); mk <- rd("makers.tsv"); est <- rd("saige_estimate.tsv")
if (!is.null(one)) {
    sg <- one[grepl("^SAIGE", one$program), ]; sf <- one[one$program == "saige_fast", ]
    series <- list(list(name = "SAIGE 1.5.1, one thread", col = "stock", x = sg$samples, y = sg$cpu_s))
    if (!is.null(est)) series <- c(series, list(list(name = "SAIGE, estimate from its scaling", col = "est", x = c(max(sg$samples), est$samples), y = c(sg$cpu_s[which.max(sg$samples)], est$cpu_s), dash = TRUE)))
    fx <- sf$samples; fy <- sf$cpu_s
    if (!is.null(large)) { l <- large[!large$samples %in% fx & large$threads == max(large$threads), ]; fx <- c(fx, l$samples); fy <- c(fy, l$user_s + l$sys_s) }
    series <- c(series, list(list(name = "saige_fast", col = "fast", x = fx, y = fy)))
    line_chart("scaling", "CPU time as the cohort grows", "100,000 markers, simulated cohorts with families; both axes logarithmic", series, "people", "CPU time of SAIGE and saige_fast against the number of people")
    pick <- intersect(c(10000, 100000), sg$samples)
    rows <- lapply(pick, function(n) list(name = sprintf("%s people (simulated)", fmt(n)), note = "100,000 markers, one thread, CPU time", stock = sg$cpu_s[sg$samples == n], fast = sf$cpu_s[sf$samples == n]))
    pub <- rd("public.tsv")
    if (!is.null(pub)) {
        # the whole public campaign of 1000 Genomes: 17 runs, one thread each
        rows <- c(list(list(name = "1000 Genomes, 17 runs (public data)", note = "490 to 3,202 people, one thread, CPU time", stock = sum(pub$cpu_s[grepl("^SAIGE", pub$program)]), fast = sum(pub$cpu_s[pub$program == "saige_fast"]))), rows)
    }
    if (!is.null(est) && !is.null(large)) {
        n <- max(est$samples); l <- large[large$samples == n, ]
        if (nrow(l)) rows <- c(rows, list(list(name = sprintf("%s people (simulated)", fmt(n)), note = "CPU time summed over the threads", stock = est$cpu_s[est$samples == n], fast = l$user_s[1] + l$sys_s[1], est = TRUE)))
    }
    thr <- rd("scaling_threads.tsv")
    if (!is.null(thr) && any(thr$samples == 200000)) {
        # as SAIGE's documentation runs it: with its threads; what a user waits for
        a <- thr[thr$samples == 200000 & grepl("^SAIGE", thr$program), ]; b <- thr[thr$samples == 200000 & thr$program == "saige_fast", ]
        rows <- c(rows[1:3], list(list(name = "200,000 people (simulated)", note = "16 threads each, wall time", stock = a$wall_s[1], fast = b$wall_s[1])), rows[-(1:3)])
    }
    bar_chart("headline", rows, "CPU time of SAIGE and saige_fast for the sparse relationship matrix")
}
st <- rd("step12.tsv")
if (!is.null(st)) {
    # steps 1 and 2 of SAIGE 1.5.3 on the simulated cohorts (docs/BENCHMARKS.md, section 8)
    g <- function(n, s, tr) st[st$people == n & st$step == s & st$trait == tr, ]
    r1 <- g(5000, "1", "quantitative"); r2 <- g(50000, "1", "quantitative"); r3 <- g(800000, "1", "quantitative"); r4 <- g(800000, "2", "quantitative")
    rows <- list(
        list(name = "Step 1, 5,000 people", note = "null model, quantitative trait, one thread each, CPU time", stock = r1$saige_cpu_s, fast = r1$fast_cpu_s),
        list(name = "Step 1, 50,000 people", note = "8 threads each, CPU time", stock = r2$saige_cpu_s, fast = r2$fast_cpu_s),
        list(name = "Step 1, 800,000 people", note = "32 threads each, wall time (different processors)", stock = r3$saige_wall_s, fast = r3$fast_wall_s),
        list(name = "Step 2, 800,000 people", note = "100,000 tests, wall time: SAIGE one thread, saige_fast 32", stock = r4$saige_wall_s, fast = r4$fast_wall_s))
    bar_chart("steps", rows, "Time of SAIGE and saige_fast for the null model and the single-variant tests on simulated cohorts")
}
if (!is.null(mk)) {
    cols <- c("saige_fast" = "fast", "GCTA" = "other1", "KING" = "other2", "PLINK 2" = "other3")
    tot <- aggregate(cpu_s ~ data + program + samples, data = mk[mk$what != "cut-off 0.125", ], FUN = sum)
    series <- lapply(names(cols), function(p) { d <- tot[tot$program == p, ]; list(name = c("saige_fast" = "saige_fast (cut-off 0.05)", "GCTA" = "GCTA (full matrix, then sparse)", "KING" = "KING --kinship", "PLINK 2" = "PLINK 2 --make-king-table")[[p]], col = cols[[p]], x = d$samples, y = d$cpu_s) })
    line_chart("makers", "The related pairs of a cohort: CPU time of four programs", "100,000 markers, simulated cohorts with families, 16 threads; CPU time summed over the threads", series, "people", "CPU time of saige_fast, GCTA, KING and PLINK 2 against the number of people")
}
