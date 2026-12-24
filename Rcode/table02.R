###############################################################################
# Table 2. Fixed-split calibration at s = 501 for the AR(2) pair, by taper
# (tapers 0, 0.25, 0.5; R = 200 series per cell).
#
# This is shift_sweep.R with tapers = c(0, .25, .5).  The simulated series do not
# depend on the taper (the random stream is consumed identically), so the three
# taper columns here are identical to the same columns of Table 6, which is the
# same sweep with five tapers.  If you have run table06.R you do not need this
# script.  Convention: no source(), no library(astsa).
# "Rule" = proportion with g > 0;  "Calibrated" = proportion with g > c.95.
###############################################################################

if (!exists(".sim_burnin", envir = asNamespace("astsa"), inherits = FALSE) && !exists(".sim_burnin")) {
  if (file.exists("sarima_sim.R")) source("sarima_sim.R")
  else stop("the revised sarima.sim is not loaded: install it in astsa (restart R) or put sarima_sim.R in the working directory")
}
.h <- function(nm){
  if (exists(nm, envir = globalenv(), inherits = FALSE)) get(nm, envir = globalenv())
  else utils::getFromNamespace(nm, "astsa")
}
.dp.newCache   <- .h(".dp.newCache")
.dp.segCostAny <- .h(".dp.segCostAny")
.dp.pen        <- .h(".dp.pen")

ar2_from_polar <- function(r, theta) c(phi1 = 2*cos(theta)/r, phi2 = -1/r^2)
score <- function(x, starts, m0 = 10, taper = .5, min.freq = 0, max.freq = .5,
                  kernels = c("bartlett","daniell","modified.daniell","dirichlet")){
  n <- length(x); u <- c(starts, n + 1); m <- length(starts); cache <- .dp.newCache()
  cst <- sapply(1:m, function(i)
    .dp.segCostAny(x[u[i]:(u[i+1] - 1)], m0, taper, min.freq, max.freq, kernels, cache)$mdl)
  sum(cst) + .dp.pen(m, n, length(kernels))
}

R      <- 200
r      <- 1.05
theta  <- pi/4
s      <- 501
tapers <- c(0, .25, .5)
shifts <- c(0.03, 0.06, 0.10, 0.20, 0.40, pi/30)  # radians; pi/30 (the Section 5.1 shift) is
                                                  # last so the other rows reproduce exactly

gg <- function(x) sapply(tapers, function(tp)
  score(x, 1, taper = tp) - score(x, c(1, s), taper = tp))

set.seed(3)
ar1 <- ar2_from_polar(r, theta)
g0  <- replicate(R, gg(sarima.sim(ar = ar1, n = 1000)))      # null gains: length(tapers) x R
c95 <- apply(g0, 1, quantile, probs = .95)
size <- rowMeans(g0 > 0)

rule <- cal <- matrix(NA_real_, length(shifts), length(tapers))
for (i in seq_along(shifts)) {
  ar2 <- ar2_from_polar(r, theta + shifts[i])
  g1  <- replicate(R, gg(c(sarima.sim(ar = ar1), sarima.sim(ar = ar2))))
  rule[i, ] <- rowMeans(g1 > 0)
  cal[i, ]  <- rowMeans(g1 > c95)
}

tab <- data.frame(shift.rad = shifts, shift.cycles = round(shifts/(2*pi), 3))
for (j in seq_along(tapers)) {
  tab[[paste0("rule.t", tapers[j])]] <- rule[, j]
  tab[[paste0("cal.t",  tapers[j])]] <- cal[, j]
}
cat("\nTable 2 (R =", R, ", split at", s, "):\n")
print(format(tab, digits = 3), row.names = FALSE)
cat("\nNull size and c.95 by taper (paper: sizes .265, .205, .210; c.95 28.7, 29.1, 24.6):\n")
print(round(data.frame(taper = tapers, size = size, c95 = c95), 3), row.names = FALSE)

saveRDS(list(table = tab, size = size, c95 = c95, tapers = tapers, shifts = shifts), "table02.rds")
