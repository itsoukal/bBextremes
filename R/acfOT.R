#' ACF of a dichotomized process
#'
#' @param PD Marginal probability of the threshold in \code{[0, 1]}.
#' @param ACSn Gaussian autocorrelation vector including lag zero.
#' @param fast Use vectorized bivariate normal integration (0), the bivariate normal
#' approximation (1), or the direct Bernoulli correlation approximation (2).
#'
#' @return The correlations at positive lags, with one entry per element of
#' \code{ACSn[-1]}. At \code{PD = 0} or \code{PD = 1}, these are undefined and
#' returned as \code{NA}.
#' @export
#'
#' @examples
#'  # Define an AR(1) ACF, with rho=0.6, up to lag 100.
#'  ACS=0.6^(0:100)
#'
#'  # Estimate the over-threshold ACF using the "fast", and the "slow" method.
#'  acfOTfast=acfOT(PD = 0.7, ACSn = ACS, fast = 1)
#'  acfOT=acfOT(PD = 0.7, ACSn = ACS, fast = 0)
#'
#'  plot(acfOTfast, acfOT, type = "n", asp = 1,
#'       xlab = "Approximate indicator correlation", ylab = "Integrated indicator correlation")
#'  grid(col = "#E6EAF0", lty = 1)
#'  abline(0, 1, col = "#A1ADBB", lty = 2)
#'  points(acfOTfast, acfOT, pch = 19, col = "#244D7B")
#'
acfOT <- function(PD, ACSn, fast = 0) {
  ACSn <- validate_acf(ACSn, "ACSn")
  validate_fast(fast)
  if (!is.numeric(PD) || length(PD) != 1L || !is.finite(PD) ||
      PD < 0 || PD > 1) {
    stop("PD must be a single probability in [0, 1].")
  }
  if (PD == 0 || PD == 1) return(rep(NA_real_, length(ACSn) - 1L))
  threshold_correlations(min(PD, 1 - PD), ACSn[-1L], fast)
}

validate_fast <- function(fast) {
  if (length(fast) != 1L || !(fast %in% c(0, 1, 2))) {
    stop("fast must be 0, 1, or 2.")
  }
}

threshold_correlations <- function(p, rho, fast) {
  if (fast == 2) return(approximate_binary_correlations(p, rho))
  binary_correlations(p, rho, approximate = fast == 1)
}

binary_correlations <- function(p, rho, approximate = FALSE) {
  result <- numeric(length(rho))
  result[rho == 1] <- 1
  result[rho == -1] <- -p / (1 - p)
  regular <- which(rho != 0 & abs(rho) < 1)
  joint <- if (approximate) {
    pbivnorm(qnorm(p), rho[regular])
  } else {
    normal_pair_cdf(p, rho[regular])
  }
  correlation <- (joint / p - p) / (1 - p)
  result[regular] <- sign(rho[regular]) * pmax(0, sign(rho[regular]) * correlation)
  result
}

# library(anySim)
#
# ACS=acsHurst(H=0.7, lag=500, var=1)
# PD=0.8
# PW=1-PD
# fx='qbinom'
# pfx=list(size=1, prob=PW)
#
# ARTApar=EstARTAp(ACF=ACS, maxlag=0, dist=fx, params=pfx,
#                  NatafIntMethod ='Int', NoEval=9, polydeg=0)
#
# Sim=SimARTAp(ARTApar = ARTApar, burn = 1000, steps = 10^5, stand = 0)
# acf(Sim$X)
# lines(0:(length(ACS)-1), ACS)
# plot(Sim$X[1:1000], type='l', col='red')
#
# ACSz=ARTApar$ACFn
#
#
# PD=0.9999
# # Estimate the over-threshold ACF (extremogram) using the "fast", and the "slow" method.
# acfOTfast1=acfOT(PD = PD, ACSn = ACSz, fast = 1)
# acfOTfast2=acfOT(PD =  PD, ACSn = ACSz, fast = 2)
# acfOTv=acfOT(PD = PD, ACSn = ACSz, fast = 0)
#
# # Compare the fast", and the "slow" method.
# plot(acfOTfast1, acfOTv)
# abline(0,1,col='red')
#
# plot(acfOTfast2[-1], acfOTv)
# abline(0,1,col='red')
#
#
#
# acf(Sim$X)
# lines(0:(length(ACS)-1), ACS)
# lines(0:(length(ACS)-1), c(1, acfOTfast), col='red')
# lines(0:(length(ACS)-1), c(1, acfOTv), col='blue')
#
# Nataf=NatafGH(rho = ACS, fx = 'qbinom', fy = 'qbinom',
#               paramlistfx=list(size=1, prob=1-PD),
#               paramlistfy=list(size=1, prob=1-PD), nodes = 151)
# plot(ACS, Nataf, t='p')
# abline(0,1,col='red')
#
# plot(ACS, c(0, acfOTv), t='p')
# abline(0,1,col='red')
# natafbin= NatafBin2(P = min(PD, 1-PD), ACSz = ACS) # See Nataf_Bernoulli2.R
# # plot(Nataf, ACS, t='p')
# lines(ACS,natafbin, col='blue')
#
# lines(ACS[-1], acfOTv, col='green')
#
# plot(Nataf[-1], natafbin[-1])
# abline(0,1,col='red')
#
#
# # compare alternative ways to estimate RhoBB
# acs=acs[1:100]
# bBextremes::ICcorr(acs, SV = 1 )
#
# CC=toeplitz(acs)
# SS=0
# for (i in 1:100) {
#   for (j in 1:100) {
#     SS=SS+CC[i,j]
#   }
# }
# (SS-100)/(100*(100-1))
#
# ONES=(rep(1,100))
# (t(ONES)%*%CC%*%ONES - 100)/(100*(100-1))
#
# X=rgamma(1000000, shape=0.5, scale=10)
# xu=1; p=1-pgamma(q = xu, shape=0.5, scale=10); p
#
# Bin=ifelse(X>xp, 1, 0)
# mean(Bin)

