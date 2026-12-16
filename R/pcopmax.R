#' Distribution of Gaussian copula block maxima
#'
#' @param q Vector of block-maximum thresholds.
#' @param dist Marginal CDF function or distribution function name, as in \code{pFX}.
#' @param params List of arguments for the marginal CDF.
#' @param ACSn Gaussian autocorrelation vector including lag zero. Its length
#' is the block size.
#' @param method Use numerical integration (\code{"integration"}, the
#' default) or Monte Carlo simulation (\code{"simulation"}).
#' @param nsim Number of independent blocks to draw for simulation, an
#' integer from 1 through \code{2^53}.
#' @param algorithm Optional \pkg{mvtnorm} integration algorithm. If
#' \code{NULL}, use specialized integration for supported AR(1) and
#' positively equicorrelated blocks, with \code{mvtnorm::pmvnorm()} as
#' the general fallback.
#'
#' @details Simulation draws from the given Gaussian model and uses the same
#' block maxima for every threshold. It only needs the ACF within a block.
#' AR(1) draws use a compiled recursion. Other blocks use FFT embedding
#' when suitable or a reusable matrix factor. Draws are processed in
#' batches. The probability resolution is \code{1 / nsim}. At a true
#' probability \code{p}, the standard error is \code{sqrt(p * (1 - p) / nsim)}.
#' Use \code{set.seed()} for reproducible simulation. The general
#' Genz--Bretz integration algorithm is also randomized.
#'
#' @return A vector of estimated block-maximum CDF probabilities.
#' @export
#'
#' @examples
#' pcopmax(c(-1, 0, 1), "pnorm", list(), ACSn = 0.6^(0:2))
#' set.seed(42)
#' pcopmax(c(0, 1, 2), pnorm, list(), ACSn = 0.6^(0:6),
#'         method = "simulation", nsim = 10000)
pcopmax <- function(q, dist, params, ACSn, method = c("integration", "simulation"),
                    nsim = 10000L, algorithm = NULL) {
  method <- match.arg(method)
  ACSn <- validate_acf(ACSn, "ACSn")
  if (method == "simulation" && (!is_whole_number(nsim, 1) || nsim > 2^53)) {
    stop("nsim must be a positive integer no greater than 2^53.")
  }
  u <- marginal_probabilities(q, dist, params)
  interior <- which(u > 0 & u < 1)
  if (!length(interior)) return(u)
  probabilities <- sort(unique(u[interior]))
  rho <- gaussian_ar1_parameter(ACSn)
  estimates <- if (method == "simulation") {
    simulate_copula_maxima(qnorm(probabilities), ACSn, rho, nsim)
  } else {
    integrate_copula_maxima(probabilities, ACSn, rho, algorithm)
  }
  u[interior] <- estimates[match(u[interior], probabilities)]
  u
}

gaussian_ar1_parameter <- function(acf) {
  if (length(acf) == 1L) return(0)
  rho <- acf[2L]
  expected <- rho^(seq_along(acf) - 1L)
  if (all(abs(acf - expected) <= 8 * .Machine$double.eps)) rho else NA_real_
}

integrate_copula_maxima <- function(u, acf, rho, algorithm) {
  k <- length(acf)
  if (k == 1L || isTRUE(rho == 1)) return(u)
  if (all(acf[-1L] == 0)) return(u^k)
  if (isTRUE(rho == -1)) return(pmax(0, 2 * u - 1))
  if (k == 2L) return(normal_pair_cdf(u, acf[2L]))

  z <- qnorm(u)
  estimate <- rep(NA_real_, length(u))
  if (is.null(algorithm)) {
    if (!is.na(rho) && abs(rho) <= 0.95) {
      estimate <- ar1_copula_diagonal(z, rho, k)
    } else if (acf[2L] > 0 && all(acf[-1L] == acf[2L])) {
      estimate <- equicorrelated_copula_diagonal(z, acf[2L], k)
    }
  }
  remaining <- which(!is.finite(estimate))
  if (length(remaining)) {
    if (k > 1000L) {
      stop("General Gaussian integration supports up to 1000 observations per block. Use method = \"simulation\".")
    }
    correlation <- toeplitz(acf)
    if (is.null(gaussian_cholesky(correlation))) {
      gaussian_eigen(correlation)
    }
    if (is.null(algorithm)) algorithm <- mvtnorm::GenzBretz()
    estimate[remaining] <- vapply(z[remaining], function(level) {
      mvtnorm::pmvnorm(upper = rep(level, k), corr = correlation,
                       algorithm = algorithm, keepAttr = FALSE)
    }, numeric(1L))
  }
  # Fréchet bounds for the intersection of k equal marginal events.
  pmin(u, pmax(0, 1 - k * (1 - u), estimate))
}

ar1_copula_diagonal <- function(z, rho, k) {
  estimate <- rep(NA_real_, length(z))
  remaining <- seq_along(z)
  previous <- rep(NA_real_, length(z))
  variance <- (1 - rho) * (1 + rho)
  for (nodes in c(32L, 64L, 96L, 128L, 160L)) {
    rule <- pracma::gaussLegendre(nodes, 0, 1)
    current <- vapply(z[remaining], function(level) {
      lower <- min(-10, level - 4)
      x <- lower + (level - lower) * rule$x
      w <- (level - lower) * rule$w
      log_density <- dnorm(x, log = TRUE)
      log_joint <- -log(2 * pi) - log(variance) / 2 -
        (outer(x^2, x^2, "+") - 2 * rho * tcrossprod(x)) / (2 * variance)

      # Reversibility makes the weighted transition matrix symmetric.
      # Its (k - 1)th power accounts for the transitions within the block.
      scale <- (log(w) - log_density) / 2
      spectral <- eigen(exp(log_joint + outer(scale, scale, "+")), symmetric = TRUE)
      coefficients <- crossprod(spectral$vectors, sqrt(w * exp(log_density)))
      sum(coefficients^2 * spectral$values^(k - 1))
    }, numeric(1L))
    tolerance <- 1e-10 + 1e-8 * pmax(0, pmin(current, 1 - current))
    converged <- which(abs(current - previous) <= tolerance)
    estimate[remaining[converged]] <- current[converged]
    keep <- setdiff(seq_along(remaining), converged)
    remaining <- remaining[keep]
    if (!length(remaining)) break
    previous <- current[keep]
  }
  estimate
}

equicorrelated_copula_diagonal <- function(z, rho, k) {
  vapply(z, function(level) {
    fit <- integrate(function(x) {
      dnorm(x) * exp(k * pnorm((level - sqrt(rho) * x) / sqrt(1 - rho), log.p = TRUE))
    }, -Inf, Inf, rel.tol = 1e-8, abs.tol = 1e-10, stop.on.error = FALSE)
    if (fit$message == "OK") fit$value else NA_real_
  }, numeric(1L))
}

gaussian_cholesky <- function(correlation) {
  tryCatch(chol(correlation), error = function(error) NULL)
}

gaussian_eigen <- function(correlation) {
  spectral <- eigen(correlation, symmetric = TRUE)
  if (min(spectral$values) < -1e-8) {
    stop("ACSn does not define a positive semidefinite correlation matrix.")
  }
  spectral
}

normal_pair_cdf <- function(p, rho) {
  if (!length(p) || !length(rho)) return(numeric())
  n <- max(length(p), length(rho))
  p <- rep_len(p, n)
  rho <- rep_len(rho, n)
  lower <- pmax(0, 2 * p - 1)
  result <- p^2
  result[rho == -1] <- lower[rho == -1]
  result[rho == 1] <- p[rho == 1]
  regular <- which(rho != 0 & abs(rho) < 1 & p > 0 & p < 1)
  if (length(regular)) {
    z <- qnorm(p[regular])
    joint <- pbivnorm::pbivnorm(z, z, rho[regular])
    result[regular] <- pmin(p[regular], pmax(lower[regular], joint))
  }
  result
}

marginal_probabilities <- function(q, dist, params) {
  u <- pFX(q, dist, params)
  if (!is.numeric(u) || any(u < 0 | u > 1, na.rm = TRUE)) {
    stop("The marginal CDF must return probabilities in [0, 1].")
  }
  u
}
