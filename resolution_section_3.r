library(astsa)  

set.seed(3)
num=500
noiseSD=1
t = 1:num
w = 2*pi/25
d = 2*pi/150
x1 =  sqrt(2)* cos(w*t) + rnorm(num,0,noiseSD)     # scaled so x1 and x2 have similar RMS
x2 = 2*cos(w*(t+500))*cos(d*(t+500)) + rnorm(num,0,noiseSD)
mean(x1); sd(x1); mean(x2); sd(x2)
x = c(x1,x2)




############################################################
# data  and periodggram plots
layout(matrix(c(1,2,1,3,1,4),2))
tsplot(x, col=4, lwd=1.5, nxm=2, las=1, ylab=expression(X[~t]), gg=TRUE, cex.axis=1.1, cex.lab=1.3, mgpp=c(-.1,0,0))
axis(1, seq(100,1000,by=200), cex.axis=1.1); box(col='white', lwd=2)
abline(v=500.5, lty=2, col=8)
text(200, -4.25, "Regime 1",  cex = 1.05)
text(800, -4.25, "Regime 2",  cex = 1.05)
u1=mvspec(x1, xlim=c(0,.1), lwd=1.5, main='Regime 1 (1-500)', col=5, gg=TRUE, cex.axis=1.15,cex.lab=1.45,las=0 )
u2=mvspec(x2, xlim=c(0,.1), lwd=1.5, main='Regime 2 (501-1000)', col=5, gg=TRUE , cex.axis=1.15,cex.lab=1.45,las=0 )
u3=mvspec(x, xlim=c(0,.1), lwd=1.5, main='All', col=5, gg=TRUE, cex.axis=1.15,cex.lab=1.45,las=0  )


######################################
############ autoParm ##############
######################################
fitap = autoParm(x)
fitap
# 
# returned breakpoints include the endpoints 
# > fitap
# $breakpoints
# [1]    1 1000
# 
# $number_of_segments
# [1] 1
# 
# $segment_AR_orders
# [1] 12

##  to plot the estimated spec
spec.ar(x, order=12)

### note spec.ic (with order=10% of the data)
spec.ic(x)
# finds order=15
spec.ic(x, order=12, log='y') # look the same as autoparm 


#############################################
#  BayesSpec  
#   this is archived ... I downloaded it from 
#   https://cran.r-project.org/src/contrib/Archive/BayesSpec/
#   and then in R, you can use "Install packages from local  file ..."
#   under the Packages tab
#####################################
fit = BayesSpec::adaptspec(nloop = 80, nwarmup = 20, nexp_max = 5, x =x)
str(fit)
fit[[1]]  # with m=anything it finds no break - these are all 1s

# 1. Define grids and post-warmup indices
n_time <- length(fit$x)                          # 1000
freqs  <- seq(0, 0.5, length.out = fit$nfreq_hat + 1) # 51 frequencies from 0 to 0.5
keep   <- (fit$nwarmup + 2):length(fit$nexp_curr)     # Post-warmup MCMC iterations (22:81)

# 2. Reconstruct full [frequency x time x iteration] posterior array
post_log_spec <- array(NA, dim = c(length(freqs), n_time, length(keep)))

for (idx in seq_along(keep)) {
  iter <- keep[idx]
  m    <- fit$nexp_curr[iter]                    # Number of segments in this draw
  ends <- fit$xi[[m]][, iter]                    # Segment end-times
  starts <- c(1, head(ends, -1) + 1)             # Segment start-times
  
  for (seg in seq_len(m)) {
    t_range <- starts[seg]:ends[seg]
    post_log_spec[, t_range, idx] <- fit$log_spec_hat[[m]][, seg, iter]
  }
}

# 3. Compute posterior mean (and 95% credible bounds) on the spectral density scale
spec_draws <- exp(post_log_spec)
spec_mean  <- apply(spec_draws, c(1, 2), mean)   # [51 x 1000] matrix
spec_low   <- apply(spec_draws, c(1, 2), quantile, probs = 0.025)
spec_high  <- apply(spec_draws, c(1, 2), quantile, probs = 0.975)

# and
fit2 <- BayesSpec::adaptspec(nloop = 2000, nwarmup = 500, nexp_max = 5, x = x)
idx2 <- (fit2$nwarmup + 2):(fit2$nloop + 1)
table(fit2$nexp_curr[idx2]) / length(idx2)

# ==============================================================================
# Spectral Density Curve at a Specific Time Point (with 95% CI)
#  but the picture is not in the paper
# ==============================================================================

t_slice <- 500  # Choose any time point from 1 to 1000 (if stationary, all t are identical)

tsplot(freqs, spec_mean[, t_slice],
     #type = "l",
     log  = "y",
     ylim = range(c(spec_low[, t_slice], spec_high[, t_slice])),
     lwd  = 1.5,
     col  = 4,
     xlab = "Frequency",
     ylab = "Estimated Spectral Density",
     main = "BayesSpec") 

# Add 95% credible interval lines
lines(freqs, spec_low[, t_slice],  lty = 2, col = 5)
lines(freqs, spec_high[, t_slice], lty = 2, col = 5)
legend("topright",
       legend = c("Posterior Mean", "95% Credible Interval"),
       col    = c(4, 5),
       lty    = c(1, 2),
       lwd    = c(2, 1),
       bty    = "n")


#########################################################
######### for fun - let's try PELT ##################
library(changepoint)

# --- Approach A: Direct PELT (likely finds 0 changepoints) ---
fit_raw <- cpt.meanvar(x, method = "PELT", penalty = "MBIC")
cpts(fit_raw)
# finds no changepoint - obvious 

######################################################
#####################################################################
###  autoSpec 
autoSpec(x)

#  returned breakpoints include the endpoints 
# $breakpoints
# [1]    1  489 1000
# 
# $number_of_segments
# [1] 2
# 
# $segment_kernel_orders_m
# [1] 1 2

autoSpec(x)
# $breakpoints
# [1]    1  375  552 1000
# 
# $number_of_segments
# [1] 3
# 
# $segment_kernel_orders_m
# [1] 1 1 1

autoSpec(x)
# returned breakpoints include the endpoints 
# $breakpoints
# [1]    1  499 1000
# 
# $number_of_segments
# [1] 2
# 
# $segment_kernel_orders_m
# [1] 1 1

autoSpec(x)
# returned breakpoints include the endpoints 
# $breakpoints
# [1]    1  496 1000
# 
# $number_of_segments
# [1] 2
# 
# $segment_kernel_orders_m
# [1] 1 1

autoSpec(x)
# returned breakpoints include the endpoints 
# $breakpoints
# [1]    1  492 1000
# 
# $number_of_segments
# [1] 2
# 
# $segment_kernel_orders_m
# [1] 1 1

########## we're redoing with max.freq=.1-500



###################################################################
# autospecDP
####################################################################

autoSpecDP(x)

# returned breakpoints include the endpoints 
# $breakpoints
# [1]    1  494 1000
# 
# $number_of_segments
# [1] 2
# 
# $segment_kernel_orders_m
# [1] 1 1
# 
# $segment_kernel_type
# [1] "bartlett" "bartlett"
# 
# $mdl
# [1] 1433.29
# 
# $gain
# [1] 53.31731
# 
# $prune.method
# [1] "spectral"
# 
# $prune.alpha
# [1] NA
# 
# $break.p
# NULL
# 
# $prune.nats
# [1] 0
# 
# $prune.p
# [1] NA
# 
# $null.W
# NULL
# 
# $elapsed.sec
# [1] 126.7818



###################################################
# Finally,  strucchange
###################################################

library(strucchange)

for (p in c(10, 20, 30, 40)) {
  d  <- embed(x, p + 1)
  df <- data.frame(d)
  names(df) <- c("y", paste0("lag", 1:p))

  # trimming: use an observation count so each segment has enough points
  from <- max(0.1, 3 * (p + 1) / nrow(df))

  fs  <- Fstats(y ~ ., data = df, from = from)
  tst <- sctest(fs, type = "supF")

  cat("p =", p,
      " supF =", round(unname(tst$statistic), 2),
      " p-value =", signif(tst$p.value, 3),
      " argmax break at t =", breakpoints(fs)$breakpoints + p, "\n")
}

p = 10  supF = 16.48  p-value = 0.777  argmax break at t = 371 
p = 20  supF = 45.06  p-value = 0.0449  argmax break at t = 371 
p = 30  supF = 58.66  p-value = 0.0521  argmax break at t = 379 
p = 40  supF = 111.82  p-value = 4.87e-07  argmax break at t = 523 


# Look at one fit in more detail
r <- fit_break(x, p = 40)
summary(r$bp)       # RSS and BIC for 0, 1, 2, ... breaks
plot(r$bp)


