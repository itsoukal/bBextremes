#' Fast simulation of stationary univariate processes with any marginal distribution and autocorrelation structure
#'
#' @param n number of realizations
#' @param ACF A vector with the target autocorrelation structure (including lag-0, i.e., 1). The length of the ACF vector should be equal to that of the time series to be generated.
#' @param dist Marginal quantile function or its name.
#' @param params 	A named list with the parameters of the target distribution.
#' @param NatafIntMethod Nataf integration method. By default uses Hermite
#' with anySim and Gauss--Hermite quadrature otherwise. See \code{NatafInvD}.
#' @param NoEval 	A scalar indicating (default: 9) the number of evaluation points for the integration methods.
#' @param polydeg Order of the polynomial fit for quadrature-based methods.
#' For the automatic method, the default is 3 or \code{NoEval - 1}, whichever
#' is smaller. An explicit \code{"GH"}, \code{"Int"}, or \code{"MC"} uses the
#' two-parameter fit (order 0) by default.
#' @param stand If \code{TRUE}, center and scale each Gaussian realization
#' by its sample mean and standard deviation before applying the marginal
#' transformation. The default uses the standard normal CDF directly.
#' @param fft Use FFT-based Gaussian simulation. The default, \code{NULL},
#' selects FFT for series of at least 2048 observations. The
#' Durbin--Levinson method is used when the circulant embedding fails or
#' when \code{fft = FALSE}. Singular Gaussian ACFs can use a matrix
#' factorization if the recursion fails.
#' @param ... Additional arguments for \code{NatafInvD()}, such as \code{K}
#' and \code{M} for the Hermite method.
#' @param fit A calibration returned by \code{fitSimsuperG()}. Supply
#' \code{fit} to reuse the same marginal and autocorrelation across draws.
#' The marginal, ACF, and calibration arguments are supplied when making
#' the fit.
#'
#' @return \code{fitSimsuperG()} returns a calibration containing the
#' marginal and the Nataf fit. \code{simsuperG()} returns a list with the
#' Nataf fit (\code{nataf}), Gaussian autocorrelation
#' (\code{acfz}), and simulated values on the Gaussian (\code{Z}), uniform
#' (\code{U}), and target marginal (\code{X}) scales. For multiple
#' realizations, \code{Z} and \code{U} have one column per realization and
#' \code{X} concatenates the realizations in column order.
#' @export
#'
#' @examples
#' simsuperG(ACF = 0.6^(0:4), dist = "qnorm", params = list())
#' fit <- fitSimsuperG(ACF = 0.6^(0:4), dist = "qnorm", params = list())
#' simsuperG(n = 2, fit = fit)
simsuperG <- function(n = 1, ACF, dist, params, NatafIntMethod = "auto",
                      NoEval = 9, polydeg = if (NatafIntMethod == "auto") min(3, NoEval - 1) else 0,
                      stand = 0, fft = NULL, ..., fit = NULL) {
  if (!is_whole_number(n, 1)) stop("n must be a positive integer.")
  if (length(stand) != 1L || !(stand %in% c(FALSE, TRUE))) {
    stop("stand must be TRUE or FALSE.")
  }
  if (!is.null(fft) && (!is.logical(fft) || length(fft) != 1L || is.na(fft))) {
    stop("fft must be NULL, TRUE, or FALSE.")
  }
  if (is.null(fit)) {
    fit <- fitSimsuperG(ACF, dist, params, NatafIntMethod, NoEval, polydeg, ...)
  } else {
    if (!inherits(fit, "bBextremes_simulation_fit")) {
      stop("fit must be returned by fitSimsuperG().")
    }
    if (!missing(ACF) || !missing(dist) || !missing(params) ||
        !missing(NatafIntMethod) || !missing(NoEval) || !missing(polydeg) ||
        length(substitute(list(...))) > 1L) {
      stop("Supply the marginal, ACF, and calibration arguments to fitSimsuperG().")
    }
  }
  nataf <- fit$nataf
  acfz <- nataf$rzEq
  if (all(acfz == 1) || (length(acfz) > 1L &&
      all(acfz == (-1)^(seq_along(acfz) - 1L)))) {
    Z <- acfz %o% rnorm(n)
  } else {
    if (is.null(fft)) fft <- length(acfz) >= 2048L
    Z <- tryCatch(
      SuperGauss::rnormtz(n = n, acf = acfz, fft = fft, tol = 64 * .Machine$double.eps),
      error = function(error) {
        if (!fft || !startsWith(conditionMessage(error),
                               "toeplitz(acf) does not embed directly")) stop(error)
        SuperGauss::rnormtz(n = n, acf = acfz, fft = FALSE)
      }
    )
  }
  if (any(!is.finite(Z))) {
    factor <- gaussian_matrix_factor(acfz)
    Z <- factor %*% matrix(rnorm(length(acfz) * n), nrow = length(acfz))
  }
  Z <- matrix(Z, nrow = length(acfz), ncol = n)
  transform <- Z
  if (stand) {
    spread <- apply(Z, 2L, sd)
    if (any(!is.finite(spread) | spread == 0)) {
      stop("Standardization requires at least two distinct values in each realization.")
    }
    transform <- scale(Z, scale = spread)
  }
  U <- normal_probabilities(transform)
  X <- qFX(as.vector(U), fit$dist, fit$params)
  if (!is.numeric(X) || length(X) != length(Z) || any(!is.finite(X))) {
    stop("The marginal quantile function must return one finite numeric value per probability.")
  }
  if (n == 1L) {
    Z <- as.vector(Z)
    U <- as.vector(U)
  }
  list(nataf = nataf, acfz = acfz, Z = Z, U = U, X = X)
}

#' @rdname simsuperG
#' @export
fitSimsuperG <- function(ACF, dist, params, NatafIntMethod = "auto",
                         NoEval = 9, polydeg = if (NatafIntMethod == "auto") min(3, NoEval - 1) else 0,
                         ...) {
  ACF <- validate_acf(ACF, "ACF")
  nataf <- NatafInvD(targetrho = ACF, fx = dist, fy = dist,
                     paramlistfx = params, paramlistfy = params,
                     NatafIntMethod = NatafIntMethod, NoEval = NoEval,
                     polydeg = polydeg, ...)
  nataf$rzEq[1L] <- 1
  if (any(!is.finite(nataf$rzEq))) {
    stop("The target ACF contains correlations outside the fitted Nataf range.")
  }
  structure(list(nataf = nataf, dist = dist, params = params),
            class = "bBextremes_simulation_fit")
}

# N=6*24*365*100
#
# dist='qzi'
# params=list(p0=0.95, Distr=qgamma, shape=0.1, scale=2)
#
# ACF <- anySim::acsCAS(param = c(2, 0.1), N)
#
# sim=simsuperG(n = 1, ACF = ACF, dist = dist, params = params)
# X=sim$X
#
# source("~/Dropbox/R_Home/Extremes/blockmaxxer.R")
#
# AM10=blockmaxxer(x = sim$X, k = 6*24*365, n = 100, fun = max)
# plot(1/(1-ppoints(AM10, a=0)), sort(AM10), log='xy')
#
# min=6
# d=c(1,2,3,5,10,30,60, 90)
# scales=c(min, min*24*d)
#
# dfagg=list()
# for (i in 1:length(scales) ) {
#   dfagg[[i]]=SMATAPKG::aggregateTS(x = X, k = scales[i], Div = 0)
# }
# names(dfagg)=c('1h', '1d', '2d', '3d', '5d,', '10d', '30d', '60d', '90d')
# unlist(lapply(dfagg, SMATAPKG::pdry))
#
#
# source("~/Dropbox/R_Home/Extremes/pbbextremes.R")
# source("~/Dropbox/R_Home/Extremes/acfPOT.R")
# source("~/Dropbox/R_Home/Extremes/pbivnorm.R")
#
#
# ACS=anySim::acsCAS(param = c(3.1, 0.01), lag =  (max(scales)-1))
# PD=0.95
# pkbb=pkcop=pkAR1=rep(NA, length(scales))
# for (i in 1:length(scales)) {
#   pkbb[i]=pbbextremes(u = PD, ACFn = ACS[1:scales[i]])$Pnew
#
# }
#
# plot(c(1, scales), c(0.95, unlist(lapply(dfagg, SMATAPKG::pdry))), t='o', lwd=2, col='red', log='xy', ylim=c(0.001,1))
# points(scales, pkbb, lwd=2, col='black')
#
# ACS=anySim::acsCAS(param = c(3.1, 0.02), lag =  (max(scales)-1))
# plot(0:10000, ACS[1:10001])
# lines(0:10000, sim$acfz[1:10001], col='red')
#
# z=seq(0, 5, by = 0.1)
# u=pnorm(z)
# x=qFX(p = u, FX = dist, PFX = list(p0=0.95, Distr=qgamma, shape=0.1, scale=2))
# ubb=pbbextremes(u = u, ACFn = anySim::acsCAS(param = c(4.8, 0.0165), lag = 6*24*365), fast = 1)$Pnew
#
#
# plot(1/(1-ubb), x, log='xy',t='l', xlim=c(1,100))
# points(1/(1-ppoints(AM10, a=0)), sort(AM10), pch=19, col='orange')
