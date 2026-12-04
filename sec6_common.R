###############################################################################
# sec6_common.R : helpers shared by table07.R, table08.R and table09.R
# (Section 6, online monitoring).  Source it from those scripts; it needs the
# patched autoSpecDP.R (with the .dp.stream.* and .dp.wstream.* functions and
# the .tg.* / tg_* monitor) already loaded.  No library(astsa).
#
# RECONSTRUCTED FROM THE TEXT OF SECTION 6, not from the original simulation
# code.  Everything the paper does not pin down is marked "ASSUMPTION" and is
# easy to change.  Expect the same pattern of results, not identical numbers.
###############################################################################

.h <- function(nm){
  if (exists(nm, envir = globalenv(), inherits = FALSE)) get(nm, envir = globalenv())
  else utils::getFromNamespace(nm, "astsa")
}

# bring the helpers into the global environment whether the patched file was sourced
# or they live only in the astsa namespace (so the code below, and the PSOCK workers,
# can find them by name)
for (.nm in c(".dp.stream.init", ".dp.stream.update", ".dp.wstream.init", ".dp.wstream.update",
              ".tg.trace", ".tg.runmin", "tg_monitor"))
  assign(.nm, .h(.nm), envir = globalenv())
rm(.nm)

# ---------------------------------------------------------------------------
# Signals.  Tone: sqrt(2) cos(w t).  Modulated tone: 2 cos(w t) cos(d (t - t0) + phi).
# Same average power.  The carrier uses ABSOLUTE time, so it keeps its phase across
# the change; only the envelope starts/restarts, with a phase phi drawn at random
# in each series (ASSUMPTION: the envelope restarts at the change in tone->mod and
# starts at t = 0 in mod->tone and in the stationary modulated null).
#   model: "null.tone", "null.mod", "mod2tone", "tone2mod"
#   amp scales the signal (not the noise); sd = noise standard deviation;
#   d = 2*pi/150 by default (halve it for the "halved separation" settings).
# ---------------------------------------------------------------------------
sec6.series <- function(model, n, tau = NA, w = 2*pi/25, d = 2*pi/150, amp = 1, sd = 1){
  t   <- 1:n
  phi <- runif(1, 0, 2*pi)
  tone <- sqrt(2) * cos(w*t)
  mod0 <- 2 * cos(w*t) * cos(d*t + phi)
  s <- switch(model,
    null.tone = tone,
    null.mod  = mod0,
    mod2tone  = ifelse(t <= tau, mod0, tone),
    tone2mod  = ifelse(t <= tau, tone, 2 * cos(w*t) * cos(d*(t - tau) + phi)),
    stop("unknown model: ", model))
  amp * s + rnorm(n, 0, sd)
}

# ---------------------------------------------------------------------------
# Streams.  One update every `block` = 10 observations; settings of Section 6:
# Bartlett kernel, taper .5, band 0 <= w <= .1, min.span 100, grid.step 10, M = 6.
# A trace stores, at every update, n (observations fed), the interior breaks of
# the current fit and its gain over no split, so any alarm rule can be applied
# afterwards without refitting.
# ---------------------------------------------------------------------------
sec6.trace.grow <- function(x, block = 10, M = 6, max.freq = .1, min.span = 100, grid.step = 10){
  st <- .dp.stream.init(max.n = length(x), m0 = 10, taper = .5, min.freq = 0, max.freq = max.freq,
                        kernels = "bartlett", M = M, min.span = min.span, grid.step = grid.step)
  ends <- seq(block, length(x), by = block)
  brk  <- vector("list", length(ends)); gain <- rep(NA_real_, length(ends))
  for (k in seq_along(ends)) {
    o <- .dp.stream.update(st, x[(ends[k] - block + 1):ends[k]]); st <- o$state
    brk[[k]] <- numeric(0)
    if (!is.null(o$fit)) {
      u <- o$fit$breakpoints
      brk[[k]] <- u[-c(1, length(u))]                    # first observation of each later segment
      gain[k]  <- o$fit$gain.vs.nosplit
    }
  }
  list(n = ends, breaks = brk, gain = gain)
}

sec6.trace.window <- function(x, window, block = 10, M = 6, max.freq = .1, min.span = 100, grid.step = 10){
  st <- .dp.wstream.init(window = window, m0 = 10, taper = .5, min.freq = 0, max.freq = max.freq,
                         kernels = "bartlett", M = M, min.span = min.span, grid.step = grid.step)
  ends <- seq(block, length(x), by = block)
  brk  <- vector("list", length(ends)); gain <- rep(NA_real_, length(ends))
  for (k in seq_along(ends)) {
    o <- .dp.wstream.update(st, x[(ends[k] - block + 1):ends[k]]); st <- o$state
    brk[[k]] <- numeric(0)
    if (!is.null(o$fit)) {
      u <- o$fit$breakpoints                              # absolute observation numbers
      brk[[k]] <- u[-c(1, length(u))]
      gain[k]  <- o$fit$gain.vs.nosplit
    }
  }
  list(n = ends, breaks = brk, gain = gain)
}

# ---------------------------------------------------------------------------
# Alarm rule R(L, tol, g, after): the first update n > after at which the current
# fit has an interior break b with gain >= g and, in each of the previous L - 1
# updates, a break within +-tol of b.  Returns list(n, b) or NULL.
# ---------------------------------------------------------------------------
sec6.alarm <- function(tr, L, tol, g = 0, after = 0){
  for (k in seq_along(tr$n)) {
    if (tr$n[k] <= after || k < L) next
    b.now <- tr$breaks[[k]]
    if (!length(b.now) || is.na(tr$gain[k]) || tr$gain[k] < g) next
    prev <- if (L > 1) (k - L + 1):(k - 1) else integer(0)
    ok <- vapply(b.now, function(b)
            all(vapply(prev, function(j) any(abs(tr$breaks[[j]] - b) <= tol), TRUE)), TRUE)
    if (any(ok)) return(list(n = tr$n[k], b = b.now[which(ok)[1]]))
  }
  NULL
}

# ---------------------------------------------------------------------------
# Grading of the first alarm.  No-change series (tau = NA): any alarm is false.
# With a change at tau: alarm at n <= tau is false; within `horizon` observations
# after tau with its break within +-loc.tol of tau + 1 is correct; anything else
# is a wrong-location / too-late alarm; no alarm is a miss.
# Returns c(status, delay) with status in none / false / correct / wrong.
# ---------------------------------------------------------------------------
sec6.grade <- function(al, tau = NA, horizon = 1000, loc.tol = 60){
  if (is.null(al)) return(list(status = "none", delay = NA_real_))
  if (is.na(tau))  return(list(status = "false", delay = NA_real_))
  if (al$n <= tau) return(list(status = "false", delay = NA_real_))
  if (al$n - tau <= horizon && abs(al$b - (tau + 1)) <= loc.tol)
    return(list(status = "correct", delay = al$n - tau))
  list(status = "wrong", delay = NA_real_)
}

# summary of a set of graded series: counts and median delay of the correct ones
sec6.summarise <- function(grades){
  st <- vapply(grades, function(z) z$status, "")
  dl <- vapply(grades, function(z) z$delay, 0)
  c(n = length(st), false = sum(st == "false"), correct = sum(st == "correct"),
    wrong = sum(st == "wrong"), none = sum(st == "none"),
    median.delay = if (any(st == "correct")) median(dl[st == "correct"]) else NA_real_)
}

# ---------------------------------------------------------------------------
# Parallel map.  Unix: mclapply.  Windows: a PSOCK cluster to which every .dp.* /
# .tg.* helper (from the global environment or the astsa namespace), the tg_*
# functions and every sec6.* object are exported.  Worker functions must take a
# single argument (a list, with its own seed inside) and use only these objects.
# ---------------------------------------------------------------------------
sec6.parlapply <- function(X, FUN, n.cores = 1, extra = character(0)){
  if (n.cores <= 1) return(lapply(X, FUN))
  if (.Platform$OS.type == "unix") return(parallel::mclapply(X, FUN, mc.cores = n.cores))
  cl <- parallel::makeCluster(n.cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, library(astsa))
  pat  <- "^(\\.dp\\.|\\.tg\\.|tg_|sec6\\.)"
  nms  <- unique(c(ls(globalenv(), all.names = TRUE, pattern = pat),
                   ls(asNamespace("astsa"), all.names = TRUE, pattern = "^(\\.dp\\.|\\.tg\\.|tg_)"),
                   extra))
  fe <- new.env()
  for (nm in nms) assign(nm, .h(nm), envir = fe)
  parallel::clusterExport(cl, varlist = nms, envir = fe)
  parallel::parLapply(cl, X, FUN)
}
