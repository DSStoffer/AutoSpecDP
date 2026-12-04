###############################################################################
# Table 7. Growing stream, g = 0, tol = 10, change at 500 in series of length 1000,
# 100 series per model (Section 6.3).  Rows: persistence L = 5, 10, 12, 15, 20.
# Columns: false alarms (no-change modulated / tone series), detection (correct
# first alarm) for mod->tone and tone->mod, median delay of the detected series.
#
# RECONSTRUCTED from the description in Section 6 (see sec6_common.R); the
# original simulation code was not available, so expect the same pattern of
# results (L = 1 alarms almost always; false alarms and detection both fall as L
# grows; roughly 5% false alarms at L = 12-15 with detection 15-26%), not
# identical numbers.
#
#   ASSUMPTIONS: alarms are counted from n > 100 (= min.span), which gives the
#   "900 monitored observations"; the envelope phase is uniform on (0, 2 pi);
#   horizon for a correct alarm = the rest of the series; location tolerance
#   for a correct alarm = +-60 of tau + 1.
# Cost: 400 series x ~3-5 s of incremental updates; parallel over n.cores.
# Convention: no library(astsa); the patched autoSpecDP.R is already loaded.
###############################################################################

source("sec6_common.R")

n.cores <- 10
R       <- 100                 # series per model
n.len   <- 1000; tau <- 500
Ls      <- c(5, 10, 12, 15, 20)
tol     <- 10; g <- 0; after <- 100
seed0   <- 7000

models <- c("null.mod", "null.tone", "mod2tone", "tone2mod")
specs  <- list()
for (m in seq_along(models)) for (i in 1:R)
  specs[[length(specs) + 1]] <- list(model = models[m], seed = seed0 + 1000*m + i)

sec6.worker.grow <- function(sp){
  set.seed(sp$seed)
  x <- sec6.series(sp$model, n.len, tau = if (grepl("^null", sp$model)) NA else tau)
  sec6.trace.grow(x)
}
print(system.time(tr1 <- sec6.worker.grow(specs[[1]])))       # timing of one series
traces <- sec6.parlapply(specs, sec6.worker.grow, n.cores = n.cores, extra = c("n.len", "tau"))
mod.of <- vapply(specs, function(sp) sp$model, "")
saveRDS(list(traces = traces, models = mod.of), "table07_traces.rds")

# ---- apply each rule to the stored traces
res <- do.call(rbind, lapply(Ls, function(L) {
  sm <- lapply(models, function(m) {
    idx <- which(mod.of == m)
    gr  <- lapply(idx, function(k) sec6.grade(sec6.alarm(traces[[k]], L = L, tol = tol, g = g, after = after),
                                              tau = if (grepl("^null", m)) NA else tau,
                                              horizon = n.len, loc.tol = 60))
    sec6.summarise(gr)
  })
  names(sm) <- models
  data.frame(L = L,
             FA.mod = sm$null.mod[["false"]]/R,  FA.tone = sm$null.tone[["false"]]/R,
             Det.m2t = sm$mod2tone[["correct"]]/R, Det.t2m = sm$tone2mod[["correct"]]/R,
             Delay.m2t = sm$mod2tone[["median.delay"]], Delay.t2m = sm$tone2mod[["median.delay"]])
}))
cat("\nTable 7 (", R, " series per model; paper: L = 12 gives FA .04/.06, detection .26/.21, delay 225/210):\n", sep = "")
print(res, row.names = FALSE, digits = 3)
saveRDS(res, "table07.rds")
