###############################################################################
# Table 10. autoSpecDP on the MEI (version 1) and on the extended series (version 1
# through 2018.8, then MEI2 rescaled to the mean and sd of version 1 over the
# overlap), Section 7.
#
# Settings from the text: Bartlett kernel, bandwidth order up to m0 = 20 (default
# min.span 4 (2 m0 + 1) = 164), grid.step = 5, bands max.freq = 2/12 and 1/12
# (2 and 1 cycles per year), calibration at 95% on 100 phase-randomised surrogates.
#   candidate breaks : the DP partition before pruning (prune = 0), in decimal years
#   break p          : uncalibrated spectral test of each candidate against its two
#                      neighbours at common resolution (.dp.pruneSpectral, alpha = -1)
#   level            : the calibrated level a break must meet (prune.alpha)
#   null p           : position of the whole procedure among the 100 surrogates
#                      (prune.p)
# Candidate breaks and break p are deterministic.  The level and null p depend on the
# surrogates, so `seed` is an argument (the seed used in the paper is not stated;
# expect the null p-values to differ somewhat from .50, .82, .76, .85).
# Paper: no break retained in any row; levels .026 / .022 (MEI) and .035 / .027
# (extended).  Convention: no source(), no library(astsa).
# Cost: four calibrated fits of 100 surrogates each (minutes to tens of minutes).
###############################################################################

n.cores <- 10
seed    <- 1
nsur    <- 100

.h <- function(nm){
  if (exists(nm, envir = globalenv(), inherits = FALSE)) get(nm, envir = globalenv())
  else utils::getFromNamespace(nm, "astsa")
}
.dp.pruneSpectral <- .h(".dp.pruneSpectral")

# ---- the two series
stopifnot(length(MEI) == 827, length(MEI2) == 557,
          abs(tsp(MEI)[1] - 1950) < 1e-6, abs(tsp(MEI2)[1] - 1979) < 1e-6)
ov1 <- MEI[349:827]                    # 1979.0 - 2018.8, 479 values
ov2 <- MEI2[1:479]
stopifnot(length(ov1) == 479)
a <- sd(ov1)/sd(ov2); b <- mean(ov1) - a*mean(ov2)         # rescale MEI2 to version 1 on the overlap
cat("overlap correlation (paper .95):", round(cor(ov1, ov2), 2),
    " means", round(mean(ov1), 2), round(mean(ov2), 2), " sds", round(sd(ov1), 2), round(sd(ov2), 2), "\n")
ext <- ts(c(as.numeric(MEI), a*as.numeric(MEI2[480:557]) + b), start = 1950, frequency = 12)
stopifnot(length(ext) == 905)

series <- list("MEI (version 1)" = MEI, "MEI extended" = ext)
bands  <- c("2/12" = 2/12, "1/12" = 1/12)

# ---- one row
one.row <- function(label, xs, bn, mf){
  x <- as.numeric(xs); n <- length(x)
  common <- list(kernels = "bartlett", m0 = 20, max.freq = mf, grid.step = 5,
                 n.cores = n.cores, verbose = FALSE)
  f0 <- do.call(autoSpecDP, c(list(x), common, list(prune = 0)))             # candidates
  starts <- f0$breakpoints[-length(f0$breakpoints)]
  cand   <- starts[-1]
  p0 <- if (length(cand)) .dp.pruneSpectral(x, n, starts, 0, mf, -1)$p0 else numeric(0)
  fc <- do.call(autoSpecDP, c(list(x), common, list(prune = .95, null.reps = nsur, seed = seed)))
  kept <- fc$breakpoints[-c(1, length(fc$breakpoints))]
  data.frame(Series = label, Band = bn,
             Candidate.breaks = if (length(cand)) paste(sprintf("%.1f", time(xs)[cand]), collapse = ", ") else "none",
             Break.p = if (length(p0)) paste(sub("^0", "", sprintf("%.2f", p0)), collapse = ", ") else "-",
             Level = if (is.na(fc$prune.alpha)) NA else round(fc$prune.alpha, 3),
             Null.p = if (is.na(fc$prune.p)) NA else round(fc$prune.p, 2),
             Retained = if (length(kept)) paste(sprintf("%.1f", time(xs)[kept]), collapse = ", ") else "none")
}

res <- list()
for (sn in names(series)) for (bn in names(bands)) {
  cat(sn, bn, "\n")
  res[[length(res) + 1]] <- one.row(sn, series[[sn]], bn, bands[[bn]])
}
tab10 <- do.call(rbind, res)
cat("\nTable 10 (", nsur, " phase-randomised surrogates, seed ", seed, "):\n", sep = "")
print(tab10, row.names = FALSE)
saveRDS(tab10, "table10.rds")
