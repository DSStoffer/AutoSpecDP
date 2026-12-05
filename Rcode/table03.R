###############################################################################
# Table 3. Breaks returned on the modulated series (Section 5.2), by seed and band.
# True second segment starts at 501.  Breaks are STARTS of the second segment.
#
# Assembled from PART 0, PART 2 and PART 5 of autoSpecDP_modulated.R.
#   AutoSpecDP: default grid (h = 2), default refinement, n.cores = 10.
#               About 100 s per fit on the paper's machine (6 fits, ten minutes).
#   AutoSpec  : the genetic algorithm draws from the random stream left after the
#               data are generated, so each call follows make.x(seed) with no
#               reset of the seed, and the runs on a seed are consecutive.
#               Seeds 1, 2: one run per band.  Seed 3: five runs per band.
# Convention: no source(), no library(astsa).
###############################################################################

n.cores <- 10

gen.series <- function(num = 500, noiseSD = 1) {
  t  <- 1:num
  w  <- 2*pi/25
  d  <- 2*pi/150
  x1 <- sqrt(2) * cos(w*t) + rnorm(num, 0, noiseSD)
  x2 <- 2 * cos(w*(t + 500)) * cos(d*(t + 500)) + rnorm(num, 0, noiseSD)
  list(x1 = x1, x2 = x2, x = c(x1, x2))
}
make.x <- function(seed){ set.seed(seed); gen.series()$x }

fmt.breaks <- function(bp){ ib <- bp[bp > 1 & bp < max(bp)]
                            if (length(ib)) paste(ib, collapse = ", ") else "none" }

# ---- AutoSpecDP, seeds 1-3, full band and max.freq = .1
dp <- list()
for (seed in 1:3) {
  xx <- make.x(seed)
  for (b in c("full", "band")) {
    out <- capture.output(
      fit <- if (b == "full") autoSpecDP(xx, n.cores = n.cores)
             else             autoSpecDP(xx, max.freq = .1, n.cores = n.cores))
    ib <- fit$breakpoints[fit$breakpoints > 1 & fit$breakpoints < max(fit$breakpoints)]
    dp[[paste(seed, b)]] <- if (length(ib)) sprintf("%s (%.1f)", paste(ib, collapse = ", "), fit$gain) else "none"
  }
}

# ---- AutoSpec, in the same order as PART 5
ga.run <- function(xx, band = NULL) {
  out <- capture.output(
    fit <- if (is.null(band)) autoSpec(xx) else autoSpec(xx, max.freq = band))
  fmt.breaks(fit$breakpoints)
}
ga <- list()
for (seed in 1:2) {                       # one run per band
  xx <- make.x(seed)
  ga[[paste(seed, "full")]] <- ga.run(xx)
  ga[[paste(seed, "band")]] <- ga.run(xx, .1)
}
xx <- make.x(3)                           # seed 3: five runs per band, consecutive
ga[["3 full"]] <- vapply(1:5, function(r) ga.run(xx),     "")
ga[["3 band"]] <- vapply(1:5, function(r) ga.run(xx, .1), "")

# ---- assemble
tab <- data.frame(
  Seed = 1:3,
  Full.AutoSpec    = c(ga[["1 full"]], ga[["2 full"]], paste(ga[["3 full"]], collapse = "; ")),
  Full.AutoSpecDP  = unlist(dp[paste(1:3, "full")]),
  Band.AutoSpec    = c(ga[["1 band"]], ga[["2 band"]], paste(ga[["3 band"]], collapse = "; ")),
  Band.AutoSpecDP  = unlist(dp[paste(1:3, "band")]), row.names = NULL)
cat("\nTable 3 (AutoSpecDP gain in nats in parentheses; gains are not comparable across bands):\n")
print(tab, row.names = FALSE, right = FALSE)
cat("\nSeed 3, individual AutoSpec runs:\n  full:", ga[["3 full"]], "\n  band:", ga[["3 band"]], "\n")

saveRDS(list(table = tab, dp = dp, ga = ga), "table03.rds")
