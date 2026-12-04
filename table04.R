###############################################################################
# Table 4. Scores of the seed 3 partitions of the modulated series under (9) on
# the band [0, 0.1] (default kernel library, taper 0.5).  Section 5.2.
#
# From PART 1b, PART 4 and PART 5b of autoSpecDP_modulated.R.  Breaks are STARTS.
#   * AutoSpecDP, default grid (h = 2, window 2):          495
#   * AutoSpecDP, h = 10 (h = 1 gives the same answer):     490
#   * AutoSpec band runs on seed 3 (five consecutive runs): 497, 564, 491, 491, 489
# The genetic-algorithm runs are stochastic and depend on the random stream, so by
# default the reported breaks are rescored instead of re-running the GA.  Set
# rerun.ga <- TRUE to repeat the ten consecutive runs of PART 5 (five full band,
# then five band) and use whatever the band runs return.
# run.h1 <- TRUE adds the h = 1 fit (57 minutes on the paper's machine).
# Convention: no source(), no library(astsa).
###############################################################################

n.cores   <- 10
rerun.ga  <- FALSE
run.h1    <- FALSE
ga.band   <- c(497, 564, 491, 491, 489)           # reported AutoSpec band runs, seed 3

.h <- function(nm){
  if (exists(nm, envir = globalenv(), inherits = FALSE)) get(nm, envir = globalenv())
  else utils::getFromNamespace(nm, "astsa")
}
.dp.newCache   <- .h(".dp.newCache")
.dp.segCostAny <- .h(".dp.segCostAny")
.dp.pen        <- .h(".dp.pen")
score <- function(x, starts, m0 = 10, taper = .5, min.freq = 0, max.freq = .5,
                  kernels = c("bartlett","daniell","modified.daniell","dirichlet")){
  n <- length(x); u <- c(starts, n + 1); m <- length(starts); cache <- .dp.newCache()
  cst <- sapply(1:m, function(i)
    .dp.segCostAny(x[u[i]:(u[i+1] - 1)], m0, taper, min.freq, max.freq, kernels, cache)$mdl)
  sum(cst) + .dp.pen(m, n, length(kernels))
}
starts.of <- function(f) f$breakpoints[-length(f$breakpoints)]

gen.series <- function(num = 500, noiseSD = 1) {
  t  <- 1:num; w <- 2*pi/25; d <- 2*pi/150
  x1 <- sqrt(2) * cos(w*t) + rnorm(num, 0, noiseSD)
  x2 <- 2 * cos(w*(t + 500)) * cos(d*(t + 500)) + rnorm(num, 0, noiseSD)
  list(x1 = x1, x2 = x2, x = c(x1, x2))
}
make.x <- function(seed){ set.seed(seed); gen.series()$x }

x3 <- make.x(3)

# ---- optionally repeat the GA runs exactly as in PART 5
if (rerun.ga) {
  ga.run <- function(xx, band = NULL) {
    out <- capture.output(fit <- if (is.null(band)) autoSpec(xx) else autoSpec(xx, max.freq = band))
    bp <- fit$breakpoints; ib <- bp[bp > 1 & bp < max(bp)]
    if (length(ib) == 1) ib else NA_real_
  }
  xx <- make.x(3)
  invisible(vapply(1:5, function(r) ga.run(xx), 0))          # the five full-band runs consume the stream
  ga.band <- vapply(1:5, function(r) ga.run(xx, .1), 0)
  cat("AutoSpec band runs:", ga.band, "\n")
}

# ---- AutoSpecDP fits on the band
out <- capture.output(f2  <- autoSpecDP(x3, max.freq = .1, n.cores = n.cores))                     # h = 2
out <- capture.output(f10 <- autoSpecDP(x3, max.freq = .1, grid.step = 10, n.cores = n.cores))     # h = 10
cat("AutoSpecDP breaks: h = 2 ->", f2$breakpoints[-c(1, length(f2$breakpoints))],
    "  h = 10 ->", f10$breakpoints[-c(1, length(f10$breakpoints))], "\n")
if (run.h1) {
  out <- capture.output(f1 <- autoSpecDP(x3, max.freq = .1, grid.step = 1, refine.window = 1, n.cores = n.cores))
  cat("AutoSpecDP h = 1 ->", f1$breakpoints[-c(1, length(f1$breakpoints))], " mdl", round(f1$mdl, 2), "\n")
}

# ---- score every partition on the band under (9)
sc <- function(starts) score(x3, starts, max.freq = .1)
parts <- list("No split" = 1, "True break (501)" = c(1, 501))
for (b in sort(unique(ga.band[!is.na(ga.band)]), decreasing = TRUE)) {
  k <- sum(ga.band == b, na.rm = TRUE)
  parts[[sprintf("AutoSpec (%d%s)", b, if (k > 1) sprintf(", %d runs", k) else "")]] <- c(1, b)
}
b2 <- f2$breakpoints[-c(1, length(f2$breakpoints))]; b10 <- f10$breakpoints[-c(1, length(f10$breakpoints))]
parts[[sprintf("AutoSpecDP, h = 2 (%s)", paste(b2, collapse = ", "))]]   <- starts.of(f2)
parts[[sprintf("AutoSpecDP, h = 10 (%s)", paste(b10, collapse = ", "))]] <- starts.of(f10)

mdl <- vapply(parts, sc, 0)
tab <- data.frame(Partition = names(parts), MDL = round(mdl, 2),
                  Difference = round(mdl - mdl[["No split"]], 2), row.names = NULL)
tab <- tab[c(1, 2, order(-tab$MDL[-c(1, 2)]) + 2), ]          # no split, true, then worst -> best
cat("\nTable 4 (band [0, 0.1], taper 0.5):\n")
print(tab, row.names = FALSE)
cat("\nPaper: no split 354.76; true 331.83; GA 564 343.44, 489 330.41, 497 329.62, 491 329.04;",
    "DP h=2 328.63; DP h=10 or 1 325.05\n")
cat("check, fit$mdl vs rescored: h = 2", round(f2$mdl, 2), round(sc(starts.of(f2)), 2),
    "  h = 10", round(f10$mdl, 2), round(sc(starts.of(f10)), 2), "\n")

saveRDS(list(table = tab, f2 = f2, f10 = f10, ga.band = ga.band), "table04.rds")
