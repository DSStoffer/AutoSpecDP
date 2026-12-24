###############################################################################
# Table 1. Scores of partitions of the resonant AR(2) series (Section 5.1)
# under criterion (9): no split, the true break (501), three AutoSpec runs,
# the best single break among those AutoSpecDP returns, and the AutoSpecDP
# partition.
#
# Series: regime 1 has root argument pi/4, regime 2 has pi/4 + pi/30, r = 1.05,
# 500 observations each, revised sarima.sim.  Set `seed` below to the seed used
# for the Section 5.1 figure.  Convention: no source() and no library(astsa);
# astsa with the patched autoSpecDP is already loaded.
# Not run here: nothing below is hard-coded to a particular AutoSpecDP result, so
# the partitions in the table are whatever the methods return on this series.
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
starts.of <- function(f) f$breakpoints[-length(f$breakpoints)]   # first observation of each segment

# ---- data: regime 1 (theta = pi/4), regime 2 (theta + pi/30), 500 observations each
seed <- 7                                  # <- the seed used for the Section 5.1 figure
r <- 1.05; theta1 <- pi/4; delta <- pi/30
ar1 <- ar2_from_polar(r, theta1); ar2 <- ar2_from_polar(r, theta1 + delta)
set.seed(seed)
x1 <- sarima.sim(ar = ar1); x2 <- sarima.sim(ar = ar2)
x  <- c(x1, x2)

# ---- the methods
fit <- autoSpecDP(x, verbose = FALSE)                          # default settings
ga  <- lapply(1:3, function(i){ set.seed(i); out <- NULL
                                invisible(capture.output(out <- autoSpec(x))); out })
ga.starts <- lapply(ga, starts.of)                             # reported breaks taken as starts
dp.starts <- starts.of(fit)

# ---- the partitions
parts <- list(
  "No split"        = 1,
  "True break (501)" = c(1, 501))
for (i in 1:3)
  parts[[sprintf("AutoSpec, run %d (%s)", i, if (length(ga.starts[[i]]) > 1) paste(ga.starts[[i]][-1], collapse = ", ") else "no break")]] <- ga.starts[[i]]
if (length(dp.starts) > 1) {                                   # best single break among AutoSpecDP's
  single <- vapply(dp.starts[-1], function(b) score(x, c(1, b)), 0)
  b1 <- dp.starts[-1][which.min(single)]
  parts[[sprintf("One break at %d", b1)]] <- c(1, b1)
}
parts[[sprintf("AutoSpecDP (%s)", if (length(dp.starts) > 1) paste(dp.starts[-1], collapse = ", ") else "no break")]] <- dp.starts

mdl <- vapply(parts, function(s) score(x, s), 0)
tab <- data.frame(Partition = names(parts), MDL = round(mdl, 1),
                  Difference = round(mdl - mdl[["No split"]], 1), row.names = NULL)
cat("\nTable 1 (taper 0.5, default kernel library), seed", seed, ":\n")
print(tab, row.names = FALSE)

# ---- numbers quoted in the text of Section 5.1
cat("\nChecks quoted in the text:\n")
dp.mdl <- score(x, dp.starts)
cat(" fit$mdl vs rescored AutoSpecDP partition:", round(fit$mdl, 2), round(dp.mdl, 2), "\n")
cat(" AutoSpecDP gain over no split:", round(fit$gain, 1), "\n")
cat(" true-break partition minus AutoSpecDP:", round(mdl[["True break (501)"]] - dp.mdl, 1), "\n")
cat(" true-break partition minus no split:", round(mdl[["True break (501)"]] - mdl[["No split"]], 1), "\n")
cat(" AutoSpec runs (breaks):", sapply(ga.starts, function(s) if (length(s) > 1) paste(s[-1], collapse = ",") else "none"), "\n")
if (length(dp.starts) > 1) {
  cat(" each AutoSpecDP break: single-break score minus no split, and gain given the others\n")
  for (b in dp.starts[-1]) {
    others <- setdiff(dp.starts, b)
    cat(sprintf("   break %d: alone %+.1f, gain given the others %.1f\n", b,
                score(x, c(1, b)) - mdl[["No split"]], score(x, others) - dp.mdl))
  }
}

saveRDS(list(x = x, seed = seed, fit = fit, ga = ga, table = tab), "table01.rds")
