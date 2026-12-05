###############################################################################
# Table 5. Fixed-split calibration at s = 501 for the modulated series
# (Section 5.2), taper 0.5, full band and max.freq = .1.
# Null: stationary pure tone of length 1000.  Alternative: the two-regime series.
# R = 1000 series each, seed 4  (calib() and PART 7 of autoSpecDP_modulated.R).
#
# Paper: full  size .123, c.95 11.5, power .627, power at c.95 .420
#        band  size .035, c.95 -2.3, power .695, power at c.95 .749
# Cost: 2 scores per series per band; the script times R = 5 first.
# Convention: no source(), no library(astsa).
###############################################################################

R.final <- 1000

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

gen.series <- function(num = 500, noiseSD = 1) {
  t  <- 1:num; w <- 2*pi/25; d <- 2*pi/150
  x1 <- sqrt(2) * cos(w*t) + rnorm(num, 0, noiseSD)
  x2 <- 2 * cos(w*(t + 500)) * cos(d*(t + 500)) + rnorm(num, 0, noiseSD)
  list(x1 = x1, x2 = x2, x = c(x1, x2))
}
null.series <- function(num = 1000, noiseSD = 1)
  sqrt(2) * cos(2*pi/25 * (1:num)) + rnorm(num, 0, noiseSD)

gg <- function(x, s = 501, taper = .5, max.freq = .5)
  score(x, 1, taper = taper, max.freq = max.freq) -
  score(x, c(1, s), taper = taper, max.freq = max.freq)

calib <- function(R = 200, bands = c(full = .5, band = .1), tapers = .5, s = 501, seed = 3) {
  set.seed(seed)
  xn <- replicate(R, null.series(), simplify = FALSE)
  xa <- replicate(R, gen.series()$x, simplify = FALSE)
  out <- list()
  for (bn in names(bands)) for (tp in tapers) {
    g0  <- sapply(xn, gg, s = s, taper = tp, max.freq = bands[[bn]])
    g1  <- sapply(xa, gg, s = s, taper = tp, max.freq = bands[[bn]])
    c95 <- unname(quantile(g0, .95))
    out[[length(out) + 1]] <- data.frame(band = bn, taper = tp, R = R,
      size = mean(g0 > 0), c95 = c95,
      power = mean(g1 > 0), power.at.c95 = mean(g1 > c95),
      median.gain = median(g1))
  }
  do.call(rbind, out)
}

print(system.time(cal5 <- calib(R = 5)))                     # timing check
cal <- calib(R = R.final, seed = 4)

tab <- data.frame(Band = ifelse(cal$band == "full", "Full", "max.freq=.1"),
                  Size.of.rule = round(cal$size, 3), c95 = round(cal$c95, 1),
                  Power.of.rule = round(cal$power, 3), Power.at.c95 = round(cal$power.at.c95, 3))
cat("\nTable 5 (R =", R.final, ", seed 4):\n")
print(tab, row.names = FALSE)
cat("\nMedian alternative gain (paper: 7.28 full, 5.91 band):", round(cal$median.gain, 2), "\n")

# ---- position of the seed 3 gain in the null / alternative (PART 7b)
make.x <- function(seed){ set.seed(seed); gen.series()$x }
set.seed(4)
xn <- replicate(R.final, null.series(), simplify = FALSE)
xa <- replicate(R.final, gen.series()$x, simplify = FALSE)
x3 <- make.x(3)
for (mf in c(.5, .1)) {
  g0 <- sapply(xn, gg, max.freq = mf); g1 <- sapply(xa, gg, max.freq = mf); g3 <- gg(x3, max.freq = mf)
  cat("\nmax.freq =", mf, ": null quantiles (.95, .99, 1):", round(quantile(g0, c(.95, .99, 1)), 1),
      "| seed 3 gain", round(g3, 1), "| fraction of alternative gains below it", mean(g1 < g3), "\n")
}

saveRDS(list(table = tab, calib = cal), "table05.rds")
