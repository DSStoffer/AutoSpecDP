###############################################################################
# Table 1. Scores of seven partitions of the resonant AR(2) series (Section 5.1)
# under criterion (9): no split, the true break (501), three AutoSpec runs,
# a single break at 401, and the AutoSpecDP partition.
#
# Same data, scoring function and AutoSpec seeding as ar2_runs.R (seed 3,
# revised sarima.sim).  Convention: no source() and no library(astsa); astsa
# with the patched autoSpecDP is already loaded.
# Not run by the author of this file (no R available there): check the output
# against Table 1 (no split 1451.3; true 501 1436.2; AutoSpecDP (101, 401) 1424.5).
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

# ---- data: regime 1 (theta = pi/4), regime 2 (theta + 0.03), 500 observations each
r <- 1.05; theta1 <- pi/4; delta <- 0.03
ar1 <- ar2_from_polar(r, theta1); ar2 <- ar2_from_polar(r, theta1 + delta)
set.seed(3)
x1 <- sarima.sim(ar = ar1); x2 <- sarima.sim(ar = ar2)
x  <- c(x1, x2)

# ---- the methods
fit <- autoSpecDP(x, verbose = FALSE)                          # default settings
ga  <- lapply(1:3, function(i){ set.seed(i); out <- NULL
                                invisible(capture.output(out <- autoSpec(x))); out })
ga.starts <- lapply(ga, starts.of)                             # reported breaks taken as starts

# ---- the seven partitions
parts <- list(
  "No split"        = 1,
  "True break (501)" = c(1, 501))
for (i in 1:3)
  parts[[sprintf("AutoSpec, run %d (%s)", i, paste(ga.starts[[i]][-1], collapse = ", "))]] <- ga.starts[[i]]
parts[["One break at 401"]] <- c(1, 401)
parts[[sprintf("AutoSpecDP (%s)", paste(starts.of(fit)[-1], collapse = ", "))]] <- starts.of(fit)

mdl <- vapply(parts, function(s) score(x, s), 0)
tab <- data.frame(Partition = names(parts), MDL = round(mdl, 1),
                  Difference = round(mdl - mdl[["No split"]], 1), row.names = NULL)
cat("\nTable 1 (taper 0.5, default kernel library):\n")
print(tab, row.names = FALSE)

# ---- numbers quoted in the text of Section 5.1
cat("\nChecks quoted in the text:\n")
cat(" fit$mdl vs rescored AutoSpecDP partition:", round(fit$mdl, 2), round(score(x, starts.of(fit)), 2), "\n")
cat(" AutoSpecDP gain over no split (text: 26.7):", round(fit$gain, 1), "\n")
s1 <- score(x, c(1, 101)); s401 <- score(x, c(1, 401)); s2 <- score(x, c(1, 101, 401))
cat(" single break at 101 minus no split (text: +2.9):", round(s1 - mdl[["No split"]], 1), "\n")
cat(" gain of the break at 101 given 401 (text: 9.2):", round(s401 - s2, 1), "\n")
cat(" true-break partition minus AutoSpecDP (text: 11.7):", round(mdl[["True break (501)"]] - score(x, starts.of(fit)), 1), "\n")
cat(" AutoSpec runs (breaks):", sapply(ga.starts, function(s) paste(s[-1], collapse = ",")), "\n")

saveRDS(list(x = x, fit = fit, ga = ga, table = tab), "table01.rds")
