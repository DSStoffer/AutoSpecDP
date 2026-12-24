# Function to get AR(2) coefficients from root modulus r (> 1) and argument theta (radians)
ar2_from_polar <- function(r, theta) {
  stopifnot(r > 1, theta > 0, theta < pi)
  phi1 <- 2 * cos(theta) / r
  phi2 <- -1 / (r^2)
  c(phi1 = phi1, phi2 = phi2)
}

# Base angle and small adjustment (in radians)
theta1 <- pi / 4          # 45 degrees (period = 8 time steps)
delta  <-  pi/30  # about .1
theta2 <- theta1 + delta

# Choose moduli > 1 (closer to 1 = sharper spectral peak)
r1 <- 1.05
r2 <- 1.05

# Generate the two AR(2) coefficient vectors
ar1 <- ar2_from_polar(r1, theta1)
ar2 <- ar2_from_polar(r2, theta2)

ar1
#      phi1      phi2 
#  1.346883 -0.907029 

ar2
#      phi1      phi2 
#  1.305543 -0.907029 

# Verify the roots and their arguments
roots1 <- polyroot(c(1, -ar1))
roots2 <- polyroot(c(1, -ar2))

Mod(roots1); Arg(roots1)
Mod(roots2); Arg(roots2)

########## simulate data
set.seed(3)
x1 = sarima.sim(ar=ar1)
x2 = sarima.sim(ar=ar2)
x = c(x1,x2)
tsplot(x, col=4)

#################
autoParm(x)  
# $breakpoints
# [1]    1 1000
# 
# $number_of_segments
# [1] 1
# 
# $segment_AR_orders
# [1] 2
autoParm(x)   
# same as above
autoParm(x)   
# same as above
##########################################


#################
library(strucchange)
p  = ar(x)$order            # the usual default order: AIC, order.max = floor(10*log10(n)) = 30
z  = embed(x, p + 1)        # columns: x[t], x[t-1], ..., x[t-p]
y  = z[, 1]
X  = z[, -1]
bp = breakpoints(y ~ X)     # defaults: h = 0.15, breaks = NULL
summary(bp)                 # RSS and BIC for 0, 1, 2, ... breaks
bp                          # the breaks chosen by BIC

#note p=2

#          Optimal (m+1)-segment partition: 
# 
# Call:
# breakpoints.formula(formula = y ~ X)
# 
# Breakpoints at observation number:
#                            
# m = 1       420            
# m = 2       364 534        
# m = 3       364 534 727    
# m = 4   207 364 534 727    
# m = 5   207 364 534 696 847
# 
# Corresponding to breakdates:
#                                                                                                  
# m = 1                     0.420841683366733                                                      
# m = 2                     0.364729458917836 0.535070140280561                                    
# m = 3                     0.364729458917836 0.535070140280561 0.728456913827655                  
# m = 4   0.207414829659319 0.364729458917836 0.535070140280561 0.728456913827655                  
# m = 5   0.207414829659319 0.364729458917836 0.535070140280561 0.697394789579158 0.848697394789579
# 
# Fit:
#                                  
# m   0    1    2    3    4    5   
# RSS 1057 1040 1031 1020 1013 1015
# BIC 2917 2929 2947 2964 2985 3014
# > bp                          # the breaks chosen by BIC
# 
#          Optimal 1-segment partition: 
# 
# Call:
# breakpoints.formula(formula = y ~ X)
# 
# Breakpoints at observation number:
# NA 
# 
# Corresponding to breakdates:
# NA 


#####################

# below was run by claude
autoSpec(x)  # finds breaks  - sometimes close  
autoSpec(x)
autoSpec(x)

#####################################################################
############# figure


# Layout
# 
# Top: the series with the true break marked, as in Figure 1.
# Bottom left: the two true spectra on one panel, zoomed to about 0.08 to 0.18 cycles. On the full range the shift is invisible.
# Bottom right: the two spec.ar fits, solid, with the true spectra as thin dashed lines in matching colors, on the same zoomed axis.

#pdf(file="ar2_fig.pdf", width=9, height=6)

layout(matrix(c(1,2,1,3),2), heights = c(4, 3))
# [1]
tsplot(x, col=4, lwd=1.5, nxm=2, las=1, ylab=expression(X[~t]), gg=TRUE , cex.axis=1.1,cex.lab=1.3,mgpp=c(-.1,0,0))
#lines(501:1000, x[501:1000], col = 2, lwd=1.5)
axis(1, seq(100,1000,by=200), cex.axis=1.1); box(col='white', lwd=2)
abline(v=500.5, lty=2, col=8)
text(200, 10.5, "Regime 1",  cex = 1)
text(800, 10.5, "Regime 2",  cex = 1)

# [2]
nf = 2000                                    # more frequencies, smoother peak
u  = arma.spec(ar = ar1, n.freq = nf, col = 4, lwd = 1.5, main = NA,
               gg = TRUE, xlim = c(.05, .20), ylim=c(0,400))
v  = arma.spec(ar = ar2, n.freq = nf, plot = FALSE)
ok = u$freq >= .045 & u$freq <= .25
lines(u$freq[ok], v$spec[ok], col = 2, lwd = 1.5, lty = 2)
legend("topright", legend = c("Regime 1", "Regime 2"),
       col = c(4, 2), lty = c(1, 2), lwd = 1.5,
       bty = "n", cex = .8, seg.len = 1.5, inset = c(.01, .02))

#[3]
ar(x1)
#Coefficients:
#      1        2  
# 1.3361  -0.8959  
#Order selected 2  sigma^2 estimated as  1.112
ar(x2)
# Coefficients:
#       1        2  
#  1.3049  -0.9335  
# Order selected 2  sigma^2 estimated as  1.012


u1 = spec.ic(x1, plot=FALSE)
u1[[1]][1:5,]
#      ORDER       AIC       BIC
# [1,]     0 1152.0137 1143.5845
# [2,]     1  811.2738  807.0592
# [3,]     2    0.0000    0.0000   ******
# [4,]     3    1.996792    6.21140
# [5,]     4    3.770111   12.19933

u2 = spec.ic(x2, plot=FALSE)
 u2[[1]][1:5,]
#      ORDER         AIC        BIC
# [1,]     0 1328.767032 1320.33782
# [2,]     1 1027.084827 1022.87022
# [3,]     2    0.000000    0.00000  *********
# [4,]     3    1.973212    6.18782
# [5,]     4    2.903761   11.33298

tsplot(u2[[2]][,1], u2[[2]][,2], lwd=1.5, col=2, gg=TRUE, main=NA, xlim=c(.05,.2), lty=2, ylab='estimated spectrum', xlab='frequency')
lines(u1[[2]][,1], u1[[2]][,2], col=4,  lwd=1.5)
legend("topright", legend = c("Regime 1", "Regime 2"),
       col = c(4, 2), lty = c(1, 2), lwd = 1.5,
       bty = "n", cex = .8, seg.len = 1.5, inset = c(.01, .02))



#dev.off()