###############################################################################
# Table 6. Fixed-split calibration at s = 501 for the AR(2) pair at five tapers
# (Section 5.3), design of Table 2: R = 200, the SAME series at every taper.
#
# This is shift_sweep.R with tapers = c(0, .1, .2, .25, .5).  Because the series
# do not depend on the taper, the taper 0, .25 and .5 rows here also give the
# columns of Table 2 (printed as well below).  Convention: no source(), no
# library(astsa).
# Paper: size .265 .250 .220 .205 .210; c.95 28.7 34.7 28.8 29.1 24.6.
# "Size" = proportion of null series with g > 0; the shift columns give the
# proportion of two-regime series with g > c.95 (c.95 is taper specific).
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
tapers <- c(0, .1, .2, .25, .5)
shifts <- c(0.03, 0.06, 0.10, 0.20, 0.40, pi/30)  # radians; pi/30 (the Section 5.1 shift) is
                                                  # last so the other rows reproduce exactly

gg <- function(x) sapply(tapers, function(tp)
  score(x, 1, taper = tp) - score(x, c(1, s), taper = tp))

set.seed(3)
ar1 <- ar2_from_polar(r, theta)
g0  <- replicate(R, gg(sarima.sim(ar = ar1, n = 1000)))
c95 <- apply(g0, 1, quantile, probs = .95)
size <- rowMeans(g0 > 0)

rule <- cal <- matrix(NA_real_, length(tapers), length(shifts))
for (i in seq_along(shifts)) {
  ar2 <- ar2_from_polar(r, theta + shifts[i])
  g1  <- replicate(R, gg(c(sarima.sim(ar = ar1), sarima.sim(ar = ar2))))
  rule[, i] <- rowMeans(g1 > 0)
  cal[, i]  <- rowMeans(g1 > c95)
}
colnames(rule) <- colnames(cal) <- paste0("shift", shifts)

tab6 <- data.frame(Taper = tapers, Size = round(size, 3), c95 = round(c95, 1), round(cal, 3), check.names = FALSE)
cat("\nTable 6 (R =", R, "):\n")
print(tab6, row.names = FALSE)

# the same sweep arranged as Table 2 (tapers 0, .25, .5)
keep <- which(tapers %in% c(0, .25, .5))
tab2 <- data.frame(shift.rad = shifts, shift.cycles = round(shifts/(2*pi), 3))
for (j in keep) {
  tab2[[paste0("rule.t", tapers[j])]] <- round(rule[j, ], 3)
  tab2[[paste0("cal.t",  tapers[j])]] <- round(cal[j, ], 3)
}
cat("\nTable 2 (same series, tapers 0, .25, .5):\n")
print(tab2, row.names = FALSE)

saveRDS(list(table6 = tab6, table2 = tab2, size = size, c95 = c95, rule = rule, cal = cal,
             tapers = tapers, shifts = shifts), "table06.rds")
