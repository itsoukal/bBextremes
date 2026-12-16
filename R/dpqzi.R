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
#' @param lower.tail If \code{TRUE}, use the cumulative probability
#'   \code{P(X <= q)}; otherwise use the exceedance probability \code{P(X > q)}.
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
#' plot(x, p, type = "n", xlab = "Threshold", ylab = "Cumulative probability", las = 1)
#' grid(col = "#E6EAF0", lty = 1)
#' lines(x, p, col = "#244D7B", lwd = 2.4)
#'
#' ## Generate 1000 random variables with a Gamma continuous component.
#' X=rzi(1000, qgamma, p0=0.7, shape=0.5, scale=1)
#' bins <- hist(X, plot = FALSE)
#' plot(range(bins$breaks), c(0, max(bins$counts)), type = "n",
#'      xlab = "Simulated value", ylab = "Count", las = 1)
#' grid(col = "#E6EAF0", lty = 1)
#' plot(bins, add = TRUE, col = "#B8D7E9", border = "white")
#'
dzi <- function(x, Distr, p0, ...) {
  validate_p0(p0)
  y <- rep(0, length(x))
  y[is.na(x)] <- x[is.na(x)]
  y[which(x == 0)] <- p0
  positive <- which(x > 0)
  if (length(positive) && p0 < 1) {
    density <- zi_eval(x[positive], Distr,
                       list(dgamma, dexp, dweibull, dlnorm, dunif), ...)
    y[positive] <- (1 - p0) * density
  }
  y
}

#' @rdname zi
#' @export

pzi <- function(q, Distr, p0, ..., lower.tail = TRUE) {
  validate_p0(p0)
  if (!lower.tail) {
    y <- rep(1, length(q))
    y[is.na(q)] <- q[is.na(q)]
    y[which(q == 0)] <- 1 - p0
    positive <- which(q > 0)
    if (p0 == 1) {
      y[positive] <- 0
    } else if (length(positive)) {
      vectorized <- list(pgamma, pexp, pweibull, plnorm, punif)
      wet <- if ("lower.tail" %in% names(formals(Distr))) {
        zi_eval(q[positive], Distr, vectorized, ..., lower.tail = FALSE)
      } else {
        1 - zi_eval(q[positive], Distr, vectorized, ...)
      }
      y[positive] <- (1 - p0) * wet
    }
    return(y)
  }
  y <- rep(0, length(q))
  y[is.na(q)] <- q[is.na(q)]
  y[which(q == 0)] <- p0
  positive <- which(q > 0)
  if (p0 == 1) {
    y[positive] <- 1
  } else if (length(positive)) {
    cdf <- zi_eval(q[positive], Distr,
                   list(pgamma, pexp, pweibull, plnorm, punif), ...)
    y[positive] <- p0 + (1 - p0) * cdf
  }
  y
}

#' @rdname zi
#' @export

qzi <- function(p, Distr, p0, ..., lower.tail = TRUE) {
  validate_p0(p0)
  y <- rep(0, length(p))
  y[is.na(p)] <- p[is.na(p)]
  invalid <- which(p < 0 | p > 1)
  if (length(invalid)) {
    y[invalid] <- NaN
    warning("NaNs produced")
  }
  if (!lower.tail) {
    wet <- which((p < 1 - p0 | (p == 1 & p0 == 0)) & p >= 0)
    if (length(wet)) {
      tail <- p[wet] / (1 - p0)
      vectorized <- list(qgamma, qexp, qweibull, qlnorm, qunif)
      if ("lower.tail" %in% names(formals(Distr))) {
        y[wet] <- zi_eval(tail, Distr, vectorized, ..., lower.tail = FALSE)
      } else {
        prob <- 1 - tail
        unresolved <- which(prob == 1 & tail > 0)
        if (length(unresolved)) {
          warning("The wet-component quantile needs an upper-tail argument to resolve some probabilities.")
          prob[unresolved] <- NA_real_
        }
        y[wet] <- zi_eval(prob, Distr, vectorized, ...)
      }
    }
    return(y)
  }
  wet <- which((p > p0 | (p == 0 & p0 == 0)) & p <= 1)
  if (length(wet)) {
    y[wet] <- zi_eval((p[wet] - p0) / (1 - p0), Distr,
                      list(qgamma, qexp, qweibull, qlnorm, qunif), ...)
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

zi_eval <- function(x, Distr, vectorized, ...) {
  # Batch known vector-capable marginals with scalar parameters. Custom
  # callbacks continue to receive one value at a time.
  if (any(vapply(vectorized, identical, logical(1), y = Distr)) &&
      all(lengths(list(...)) == 1L)) {
    return(Distr(x, ...))
  }
  result <- numeric(length(x))
  for (i in seq_along(x)) {
    result[i] <- Distr(x[i], ...)
  }
  result
}
