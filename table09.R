###############################################################################
# Table 9. Detection within 1000 observations of the change (2000 in the last
# row) by the targeted statistic (alpha = .01, KNOWN null) and by the DP rule R2.
#
# RECONSTRUCTED from Sections 6.3-6.4 (see sec6_common.R); the original
# simulation code was not available.  The structure follows Table 9; the
# ASSUMPTIONS below are choices the paper does not pin down.
#
# Targeted statistic (tg_monitor / .tg.trace in autoSpecDP.R): Wref = 1200,
# Wc = 600, stride 25, m = 1, taper .2, stat "whittle", L = 1, alpha = .01,
# band = +-.02 cycles/obs around the reference peak ("band") or all frequencies
# ("no band").  KNOWN-null threshold: the (1 - alpha) quantile of the maximum of D
# over simulated series from the TRUE pre-change model (Bcal = 1000), each
# estimating its own reference, over `span` monitored observations.
#   ASSUMPTIONS: series length = Wref + Wc + span (3400 for span 1600, 2800 for
#   1000, 3800 for 2000); the change is at tau = 1500; false alarms are counted on
#   400 null series per direction (mod->tone uses the modulated null, tone->mod
#   the tone null); detection series: 200 per direction; a first alarm at
#   n <= tau is a false alarm, a correct one is within `horizon` of tau.
#   "Halved separation" halves delta (d = 2 pi / 300); "amplitude 0.3" scales the
#   signal, not the noise; "noise sd 1.5" scales the noise.
# DP rule R2 (L = 15, tol = 50, g = 0, W window, alarms ignored until
#   n > W + 10 (L - 1)): changes at tau = W + 300, series of length tau + 1000;
#   no-change series of length W + 2300.
#
# Runtime: the targeted rows take a few minutes in total; the DP rows are the
# expensive part (as for Table 8) and W = 2400 is slower still.  Choose rows with
# rows.to.run, or lower R.dp, to try it first.
# Convention: no library(astsa); the patched autoSpecDP.R is already loaded.
###############################################################################

source("sec6_common.R")

n.cores <- 10
tau     <- 1500
R.det   <- 200; R.null <- 400          # targeted statistic
R.dp    <- 100                         # DP rows (200 in the default row of Table 8)

set.default <- list(w = 2*pi/25, d = 2*pi/150, amp = 1,  sd = 1)
set.noise   <- list(w = 2*pi/25, d = 2*pi/150, amp = 1,  sd = 1.5)
set.halved  <- list(w = 2*pi/25, d = 2*pi/300, amp = 1,  sd = 1)
set.halved3 <- list(w = 2*pi/25, d = 2*pi/300, amp = .3, sd = 1)

# ---- known-null threshold for the targeted statistic
sec6.known.thr <- function(null.model, set, span, bw, B = 1000, alpha = .01, seed = 1,
                           Wref = 1200, Wc = 600, stride = 25, L = 1, m = 1, taper = .2, stat = "whittle"){
  set.seed(seed)
  N  <- Wref + Wc + span
  sc <- vapply(seq_len(B), function(b) {
    x <- sec6.series(null.model, N, w = set$w, d = set$d, amp = set$amp, sd = set$sd)
    D <- .tg.trace(x, Wref, Wc, stride, m, taper, NULL, stat, bw)$D
    max(.tg.runmin(D, L))
  }, 0)
  unname(quantile(sc, 1 - alpha))
}

# ---- one direction of one targeted row
sec6.targeted.dir <- function(dir, set, span, horizon, bw, R.det, R.null, seed){
  null.model <- if (dir == "m2t") "null.mod" else "null.tone"
  chg.model  <- if (dir == "m2t") "mod2tone" else "tone2mod"
  Wref <- 1200; Wc <- 600; N <- Wref + Wc + span
  thr <- sec6.known.thr(null.model, set, span, bw, seed = seed)
  cal <- structure(list(thr = thr, L = 1, alpha = .01, span = span, Bcal = 1000, Wref = Wref, Wc = Wc,
                        stride = 25, m = 1, taper = .2, stat = "whittle", bw = bw, band = NULL),
                   class = "tg_cal")
  fa <- sum(vapply(seq_len(R.null), function(i) {
    set.seed(seed*100000 + i)
    x <- sec6.series(null.model, N, w = set$w, d = set$d, amp = set$amp, sd = set$sd)
    isTRUE(tg_monitor(x, cal)$alarm)
  }, TRUE))
  gr <- lapply(seq_len(R.det), function(i) {
    set.seed(seed*100000 + 50000 + i)
    x  <- sec6.series(chg.model, N, tau = tau, w = set$w, d = set$d, amp = set$amp, sd = set$sd)
    at <- tg_monitor(x, cal)$alarm_time
    if (is.na(at)) list(status = "none", delay = NA_real_)
    else if (at <= tau) list(status = "false", delay = NA_real_)
    else if (at - tau <= horizon) list(status = "correct", delay = at - tau)
    else list(status = "wrong", delay = NA_real_)
  })
  s <- sec6.summarise(gr)
  list(detected = 100*s[["correct"]]/R.det, false = fa, delay = s[["median.delay"]])
}

sec6.targeted.row <- function(setting, method, set, span, horizon, bw, seed){
  a <- sec6.targeted.dir("m2t", set, span, horizon, bw, R.det, R.null, seed)
  b <- sec6.targeted.dir("t2m", set, span, horizon, bw, R.det, R.null, seed + 1)
  data.frame(Setting = setting, Method = method,
             Detected = sprintf("%.0f / %.0f", a$detected, b$detected),
             False.alarms = sprintf("%d / %d of %d", a$false, b$false, R.null),
             Median.delay = sprintf("%s / %s", format(a$delay), format(b$delay)))
}

# ---- one DP row (rule R2 on a sliding window of length W)
sec6.worker.row <- function(sp){
  set.seed(sp$seed)
  x <- sec6.series(sp$model, sp$len, tau = sp$tau, w = sp$set$w, d = sp$set$d,
                   amp = sp$set$amp, sd = sp$set$sd)
  sec6.trace.window(x, window = sp$W)
}
sec6.dp.row <- function(setting, method, set, W, R, seed0){
  models <- c("null.mod", "null.tone", "mod2tone", "tone2mod")
  tau.W <- W + 300; len.chg <- tau.W + 1000; len.null <- W + 2300
  specs <- list()
  for (m in seq_along(models)) for (i in 1:R)
    specs[[length(specs) + 1]] <- list(model = models[m], seed = seed0 + 1000*m + i, set = set, W = W,
                                       tau = tau.W, len = if (grepl("^null", models[m])) len.null else len.chg)
  traces <- sec6.parlapply(specs, sec6.worker.row, n.cores = n.cores)
  mod.of <- vapply(specs, function(sp) sp$model, "")
  L <- 15; tol <- 50; after <- W + 10*(L - 1)
  sm <- lapply(models, function(m) {
    null <- grepl("^null", m)
    sec6.summarise(lapply(which(mod.of == m), function(k)
      sec6.grade(sec6.alarm(traces[[k]], L = L, tol = tol, g = 0, after = after),
                 tau = if (null) NA else tau.W, horizon = 1000, loc.tol = 60)))
  })
  names(sm) <- models
  data.frame(Setting = setting, Method = method,
             Detected = sprintf("%.0f / %.0f", 100*sm$mod2tone[["correct"]]/R, 100*sm$tone2mod[["correct"]]/R),
             False.alarms = sprintf("%d / %d of %d", sm$null.mod[["false"]], sm$null.tone[["false"]], R),
             Median.delay = sprintf("%s / %s", format(sm$mod2tone[["median.delay"]]), format(sm$tone2mod[["median.delay"]])))
}

# ---- the rows of Table 9 (edit rows.to.run to run a subset)
rows <- list(
  function() sec6.targeted.row("Default change", "Targeted statistic", set.default, 1600, 1000, .02, 11),
  function() sec6.dp.row("Default change", "DP rule R2", set.default, 1200, R.dp, 21000),
  function() sec6.targeted.row("Noise sd 1.5", "Targeted, no band", set.noise, 1600, 1000, NULL, 12),
  function() sec6.targeted.row("Noise sd 1.5", "Targeted, band", set.noise, 2000, 1000, .02, 13),
  function() sec6.dp.row("Noise sd 1.5", "DP rule R2", set.noise, 1200, R.dp, 22000),
  function() sec6.targeted.row("Halved separation", "Targeted, no band", set.halved, 1000, 1000, NULL, 14),
  function() sec6.targeted.row("Halved separation", "Targeted, band", set.halved, 1000, 1000, .02, 15),
  function() sec6.dp.row("Halved separation", "DP rule R2, W = 1200", set.halved, 1200, R.dp, 23000),
  function() sec6.dp.row("Halved separation", "DP rule R2, W = 2400", set.halved, 2400, R.dp, 24000),
  function() sec6.targeted.row("Halved, amplitude 0.3", "Targeted, band, 1000 obs.", set.halved3, 2000, 1000, .02, 16),
  function() sec6.targeted.row("Halved, amplitude 0.3", "Targeted, band, 2000 obs.", set.halved3, 2000, 2000, .02, 16))

rows.to.run <- seq_along(rows)                        # e.g. c(1, 3, 4, 6, 7, 10, 11) for the targeted rows only
res <- list()
for (k in rows.to.run) {
  cat("row", k, "of", length(rows), "\n")
  res[[length(res) + 1]] <- rows[[k]]()
  print(res[[length(res)]], row.names = FALSE)
}
tab9 <- do.call(rbind, res)
cat("\nTable 9 (detected %, m->t / t->m; false alarms m->t / t->m; median delay m->t / t->m):\n")
print(tab9, row.names = FALSE)
saveRDS(tab9, "table09.rds")
