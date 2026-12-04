###############################################################################
# Table 8. Held-out validation of the windowed rules R1, R2, R3 (W = 1200, g = 0).
#   R1: L = 12, tol = 40;  R2: L = 15, tol = 50;  R3: L = 10, tol = 30.
# R1 and R2 ignore alarms until n > 1200 + 10 (L - 1); R3 until n > 1200.
# Counts are out of 200 series per cell: no-change series of length 3500 (modulated
# tone / pure tone) and changes at 1500 in series of length 2500 (mod->tone,
# tone->mod); a correct first alarm is within 1000 observations of the change with
# its break within +-60 of tau + 1.  Median delay is over the detected series.
#
# RECONSTRUCTED from Section 6 (see sec6_common.R and the ASSUMPTIONS there);
# the original simulation code was not available.  The paper reports, e.g.,
#   R2: null alarms 0 / 7, detected 131 / 135, median delay 410 / 420.
# Cost: 800 series of up to 3500 observations through a sliding window, roughly
# 0.05-0.1 s per update (about 20-35 s per series); parallel over n.cores
# (about 40-60 minutes on 10 cores).  Set R smaller to try it first.
# Convention: no library(astsa); the patched autoSpecDP.R is already loaded.
###############################################################################

source("sec6_common.R")

n.cores <- 10
R       <- 200
W       <- 1200
tau     <- 1500
len.null <- 3500; len.chg <- 2500
seed0   <- 8000

rules <- list(R1 = list(L = 12, tol = 40, after = W + 10*(12 - 1)),
              R2 = list(L = 15, tol = 50, after = W + 10*(15 - 1)),
              R3 = list(L = 10, tol = 30, after = W))

models <- c("null.mod", "null.tone", "mod2tone", "tone2mod")
specs  <- list()
for (m in seq_along(models)) for (i in 1:R)
  specs[[length(specs) + 1]] <- list(model = models[m], seed = seed0 + 1000*m + i)

sec6.worker.win <- function(sp){
  set.seed(sp$seed)
  null <- grepl("^null", sp$model)
  x <- sec6.series(sp$model, if (null) len.null else len.chg, tau = if (null) NA else tau)
  sec6.trace.window(x, window = W)
}
print(system.time(tr1 <- sec6.worker.win(list(model = "null.tone", seed = 1))))   # timing of one series
traces <- sec6.parlapply(specs, sec6.worker.win, n.cores = n.cores,
                         extra = c("len.null", "len.chg", "tau", "W"))
mod.of <- vapply(specs, function(sp) sp$model, "")
saveRDS(list(traces = traces, models = mod.of), "table08_traces.rds")

out <- do.call(rbind, lapply(names(rules), function(nm) {
  ru <- rules[[nm]]
  sm <- lapply(models, function(m) {
    idx  <- which(mod.of == m); null <- grepl("^null", m)
    sec6.summarise(lapply(idx, function(k)
      sec6.grade(sec6.alarm(traces[[k]], L = ru$L, tol = ru$tol, g = 0, after = ru$after),
                 tau = if (null) NA else tau, horizon = 1000, loc.tol = 60)))
  })
  names(sm) <- models
  data.frame(Rule = sprintf("%s: L = %d, tol = %d", nm, ru$L, ru$tol),
             Null.alarms = sprintf("%d / %d", sm$null.mod[["false"]], sm$null.tone[["false"]]),
             Detected    = sprintf("%d / %d", sm$mod2tone[["correct"]], sm$tone2mod[["correct"]]),
             Median.delay = sprintf("%s / %s", format(sm$mod2tone[["median.delay"]]), format(sm$tone2mod[["median.delay"]])))
}))
cat("\nTable 8 (counts out of", R, "series per cell):\n")
print(out, row.names = FALSE)
saveRDS(out, "table08.rds")
