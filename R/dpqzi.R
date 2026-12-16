#' @title Zero-Inflated distribution model (i.e., with an atom at zero)
#'
#' @description Density, distribution function, quantile function and random generation
#'  for the zero-inflated (i.e., mixed) distribution model. This model is composed by two parts,
#'  1) the discrete part, which regards an atom at zero, and
#'  2) the continuous part, which regards a continuous distribution model (J-shaped and with left support >0).
#'
#' @param x,q Vector of quantiles.
#' @param p Vector of probabilities.
#' @param n Number of observations. If length(n) > 1, the length is taken to be the number required.
#' @param Distr The name (as a function) of the continuous distribution model.
#' @param p0 A single probability of zero values in \code{[0, 1]}.
#' @param ... Additional named arguments containing the continuous distribution parameters
#'
#' @name zi
#' @aliases zi
#' @aliases dzi
#'
#' @return
#' dzi gives the density of the zero-inflated distribution model.
#' pzi gives the cdf of the zero-inflated distribution model.
#' qzi gives the quantile (ICDF) of the zero-inflated distribution model.
#' rzi gives random variates from the zero-inflated distribution model.
#' @export
#'
#' @examples
#' ## Plot the CDF of a Gamma distribution.
#' p=seq(0,1,0.01)
#' x=qzi(p, Distr = qgamma, p0=0.7, shape=0.5, scale=1)
#' plot(x, p)
#'
#' ## Generate 1000 random variables with a Gamma continuous component.
#' X=rzi(1000, qgamma, p0=0.7, shape=0.5, scale=1)
#' hist(X)
#'
dzi <- function(x, Distr, p0, ...) {
  validate_p0(p0)
  y <- rep(0, length(x))
  y[is.na(x)] <- x[is.na(x)]
  y[which(x == 0)] <- p0
  positive <- which(x > 0)
  for (i in positive) {
    if (p0 < 1) y[i] <- (1 - p0) * Distr(x[i], ...)
  }
  y
}

#' @rdname zi
#' @export

pzi <- function(q, Distr, p0, ...) {
  validate_p0(p0)
  y <- rep(0, length(q))
  y[is.na(q)] <- q[is.na(q)]
  y[which(q == 0)] <- p0
  positive <- which(q > 0)
  for (i in positive) {
    y[i] <- if (p0 == 1) 1 else p0 + (1 - p0) * Distr(q[i], ...)
  }
  y
}

#' @rdname zi
#' @export

qzi <- function(p, Distr, p0, ...) {
  validate_p0(p0)
  y <- rep(0, length(p))
  y[is.na(p)] <- p[is.na(p)]
  invalid <- which(p < 0 | p > 1)
  if (length(invalid)) {
    y[invalid] <- NaN
    warning("NaNs produced")
  }
  for (i in which((p > p0 | (p == 0 & p0 == 0)) & p <= 1)) {
    y[i] <- Distr((p[i] - p0) / (1 - p0), ...)
  }
  y
}

#' @rdname zi
#' @export

rzi <- function(n, Distr, p0, ...) {
  validate_p0(p0)
  qzi(runif(n), Distr, p0, ...)
}

validate_p0 <- function(p0) {
  if (!is.numeric(p0) || length(p0) != 1L ||
      !is.finite(p0) || p0 < 0 || p0 > 1) {
    stop("p0 must be a single probability in [0, 1].")
  }
}
