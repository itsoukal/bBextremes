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
#' positively equicorrelated blocks. Exact zero correlations between
#' interleaved chains can also reduce the integral to independent
#' subproblems. The general fallback is \code{mvtnorm::pmvnorm()}.
#' @param diagnostics Return a data frame with calculation diagnostics when
#'   \code{TRUE}.
#' @param conf.level Confidence level for the pointwise simulation intervals.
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
#' @return A vector of estimated block-maximum CDF probabilities. With
#' \code{diagnostics = TRUE}, the estimates are in \code{estimate} and
#' \code{method} gives the calculation used for each threshold. Integration
#' returns reported absolute error in \code{abs.error} where available.
#' Simulation also reports \code{exceedance}, counts and a standard error.
#' \code{exceedance_lower} and \code{exceedance_upper} give exact binomial
#' intervals conditional on the supplied model.
#' @export
#'
#' @examples
#' pcopmax(c(-1, 0, 1), "pnorm", list(), ACSn = 0.6^(0:2))
#' set.seed(42)
#' pcopmax(c(0, 1, 2), pnorm, list(), ACSn = 0.6^(0:6),
#'         method = "simulation", nsim = 10000)
pcopmax <- function(q, dist, params, ACSn, method = c("integration", "simulation"),
                    nsim = 10000L, algorithm = NULL, diagnostics = FALSE, conf.level = 0.95) {
  method <- match.arg(method)
  ACSn <- validate_acf(ACSn, "ACSn")
  validate_copula_diagnostics(diagnostics, conf.level)
  if (method == "simulation" && (!is_whole_number(nsim, 1) || nsim > 2^53)) {
    stop("nsim must be a positive integer no greater than 2^53.")
  }
  u <- marginal_probabilities(q, dist, params, parent.frame())
  interior <- which(u > 0 & u < 1)
  if (!diagnostics && !length(interior)) return(u)
  endpoints <- which(u == 0 | u == 1)
  probabilities <- sort(unique(u[interior]))
  rho <- gaussian_ar1_parameter(ACSn)
  lookup <- match(u[interior], probabilities)
  details <- if (diagnostics) new.env(parent = emptyenv())
  estimates <- if (method == "simulation") {
    if (diagnostics) {
      counts <- rep(NA_real_, length(u))
      counts[endpoints] <- nsim * (1 - u[endpoints])
      if (length(interior)) {
        below <- simulate_copula_maxima(qnorm(probabilities), ACSn, rho, nsim, counts_only = TRUE)
        counts[interior] <- nsim - below[lookup]
        u[interior] <- below[lookup] / nsim
      }
      result <- binomial_exceedance_diagnostics(counts, nsim, conf.level)
      # At finite thresholds the marginal CDF can round to an endpoint.
      infinite <- endpoints[is.infinite(q[endpoints])]
      result[infinite, c("exceedance_lower", "exceedance_upper")] <- 1 - u[infinite]
      return(data.frame(estimate = u, method = rep(method, length(u)), result))
    }
    simulate_copula_maxima(qnorm(probabilities), ACSn, rho, nsim)
  } else {
    if (length(interior)) {
      integrate_copula_maxima(probabilities, ACSn, rho, algorithm, details = details)
    }
  }
  u[interior] <- estimates[lookup]
  if (diagnostics) {
    methods <- rep(NA_character_, length(u))
    errors <- rep(NA_real_, length(u))
    methods[endpoints] <- "marginal endpoint"
    errors[endpoints] <- 0
    methods[interior] <- details$method[lookup]
    errors[interior] <- details$error[lookup]
    return(data.frame(estimate = u, method = methods, exceedance = 1 - u, abs.error = errors))
  }
  u
}

gaussian_ar1_parameter <- function(acf) {
  if (length(acf) == 1L) return(0)
  rho <- acf[2L]
  expected <- rho^(seq_along(acf) - 1L)
  if (all(abs(acf - expected) <= 8 * .Machine$double.eps)) rho else NA_real_
}

integrate_copula_maxima <- function(u, acf, rho, algorithm, inversion = NULL, details = NULL) {
  k <- length(acf)
  if (k == 1L || isTRUE(rho == 1)) return(copula_closed_form(u, "marginal", details))
  if (all(acf[-1L] == 0)) return(copula_closed_form(u^k, "independent", details))
  if (isTRUE(rho == -1)) return(copula_closed_form(pmax(0, 2 * u - 1), "alternating", details))
  if (!is.null(details)) details$error <- rep(NA_real_, length(u))
  if (k == 2L) {
    if (!is.null(details)) details$method <- rep("bivariate Gaussian", length(u))
    return(normal_pair_cdf(u, acf[2L]))
  }

  z <- qnorm(u)
  estimate <- rep(NA_real_, length(u))
  route <- NA_character_
  if (is.null(algorithm)) {
    if (!is.na(rho) && abs(rho) <= 0.95) {
      estimate <- ar1_copula_diagonal(z, rho, k,
                                      relative_lower = isTRUE(inversion$relative_lower))
      route <- "AR(1) quadrature"
    } else if (acf[2L] > 0 && all(acf[-1L] == acf[2L])) {
      estimate <- equicorrelated_copula_diagonal(z, acf[2L], k, details,
                                                 abs.tol = inversion$lower_abstol)
      route <- "equicorrelation quadrature"
    } else {
      estimate <- interleaved_copula_diagonal(u, acf)
      route <- "independent interleaved chains"
    }
  }
  if (!is.null(details)) details$method <- rep(route, length(u))
  remaining <- which(!is.finite(estimate))
  if (length(remaining)) {
    if (k > 1000L) {
      stop("General Gaussian integration supports up to 1000 observations per block. Use method = \"simulation\".")
    }
    if (is.null(inversion$correlation)) {
      correlation <- toeplitz(acf)
      if (is.null(gaussian_cholesky(correlation))) {
        gaussian_eigen(correlation)
      }
      if (!is.null(inversion)) inversion$correlation <- correlation
    } else {
      correlation <- inversion$correlation
    }
    if (is.null(algorithm)) {
      algorithm <- if (is.null(inversion)) mvtnorm::GenzBretz() else inversion$algorithm
    }
    if (!is.null(inversion) && is.null(inversion$seed) && inherits(algorithm, "GenzBretz")) {
      inversion$seed <- sample.int(.Machine$integer.max, 1L)
    }
    if (!is.null(details)) details$method[remaining] <- class(algorithm)[1L]
    estimate[remaining] <- vapply(remaining, function(i) {
      fit <- mvtnorm::pmvnorm(upper = rep(z[i], k), corr = correlation,
                              algorithm = algorithm,
                              keepAttr = !is.null(details),
                              seed = inversion$seed)
      if (!is.null(details)) {
        error <- attr(fit, "error")
        if (length(error)) details$error[i] <- error
      }
      as.numeric(fit)
    }, numeric(1L))
  }
  # Fréchet bounds for the intersection of k equal marginal events.
  pmin(u, pmax(0, 1 - k * (1 - u), estimate))
}

interleaved_copula_diagonal <- function(u, acf) {
  nonzero <- which(acf[-1L] != 0)
  if (!length(nonzero)) return(rep(NA_real_, length(u)))
  stride <- nonzero[1L]
  for (lag in nonzero[-1L]) {
    while (lag != 0) {
      remainder <- stride %% lag
      stride <- lag
      lag <- remainder
    }
    if (stride == 1L) break
  }
  if (stride == 1L) return(rep(NA_real_, length(u)))

  short <- length(acf) %/% stride
  longer <- length(acf) %% stride
  chain <- acf[seq.int(1L, length(acf), by = stride)]
  evaluate <- function(k) {
    if (k == 1L) return(u)
    if (k == 2L) return(normal_pair_cdf(u, chain[2L]))
    rho <- chain[2L]
    if (rho <= 0 || rho > 0.95 ||
        any(chain[seq_len(k)] != rho^(seq_len(k) - 1L))) {
      return(rep(NA_real_, length(u)))
    }
    ar1_copula_diagonal(qnorm(u), rho, k, tail_reltol = 1e-8 / stride)
  }
  product <- evaluate(short)^(stride - longer)
  if (longer > 0L) product <- product * evaluate(short + 1L)^longer
  product
}

ar1_copula_diagonal <- function(z, rho, k, tail_reltol = NULL, relative_lower = FALSE) {
  estimate <- rep(NA_real_, length(z))
  remaining <- seq_along(z)
  previous <- rep(NA_real_, length(z))
  variance <- (1 - rho) * (1 + rho)
  for (nodes in c(32L, 64L, 96L, 128L, 160L)) {
    rule <- pracma::gaussLegendre(nodes, 0, 1)
    current <- vapply(z[remaining], function(level) {
      lower <- if (relative_lower) min(-12, level - 6) else min(-10, level - 4)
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
    tail <- pmax(0, pmin(current, 1 - current))
    tolerance <- if (relative_lower) 1e-8 * abs(current) else 1e-10 + 1e-8 * tail
    if (!is.null(tail_reltol)) {
      tolerance <- tail_reltol * tail
      omitted_mass <- k * pnorm(pmin(-10, z[remaining] - 4))
      roundoff <- 16 * k * .Machine$double.eps * abs(current)
      # Evaluate a split only when both the CDF and its complement resolve.
      tolerance <- tolerance - omitted_mass - roundoff
      tolerance[tail == 0] <- -Inf
    }
    converged <- which(abs(current - previous) <= tolerance)
    estimate[remaining[converged]] <- current[converged]
    keep <- setdiff(seq_along(remaining), converged)
    remaining <- remaining[keep]
    if (!length(remaining)) break
    previous <- current[keep]
  }
  estimate
}

equicorrelated_copula_diagonal <- function(z, rho, k, details = NULL, abs.tol = NULL) {
  if (is.null(abs.tol)) abs.tol <- 1e-10
  vapply(seq_along(z), function(i) {
    level <- z[i]
    fit <- integrate(function(x) {
      dnorm(x) * exp(k * pnorm((level - sqrt(rho) * x) / sqrt(1 - rho), log.p = TRUE))
    }, -Inf, Inf, rel.tol = 1e-8, abs.tol = abs.tol, stop.on.error = FALSE)
    if (fit$message != "OK") return(NA_real_)
    if (!is.null(details)) details$error[i] <- fit$abs.error
    fit$value
  }, numeric(1L))
}

gaussian_cholesky <- function(correlation) {
  tryCatch(chol(correlation), error = function(error) NULL)
}

gaussian_eigen <- function(correlation) {
  spectral <- eigen(correlation, symmetric = TRUE)
  tolerance <- 64 * .Machine$double.eps * max(abs(spectral$values))
  if (min(spectral$values) < -tolerance) {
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
    joint <- gaussian_pair_joint(z, rho[regular])
    result[regular] <- pmin(p[regular], pmax(lower[regular], joint))
  }
  result
}

gaussian_pair_joint <- function(z, rho) {
  result <- pbivnorm::pbivnorm(z, z, rho)
  # In the negative-correlation lower tail, the ordinary formula can
  # subtract quantities many orders of magnitude larger than the answer.
  negative <- which(z < 0 & rho < 0)
  lower <- negative[-rho[negative] * z[negative]^2 / (1 + rho[negative]) > 8]
  log_underflow <- log(.Machine$double.xmin) + log(.Machine$double.eps / 2)
  for (i in lower) {
    level <- z[i]
    r <- rho[i]
    sd <- sqrt((1 - r) * (1 + r))
    intercept <- level * (1 - r) / sd
    slope <- -r / sd
    step <- 1 / max(1, -level, slope * max(1, -intercept))
    log_conditional <- pnorm(intercept, log.p = TRUE)
    if (pnorm(level, log.p = TRUE) + log_conditional < log_underflow) {
      result[i] <- 0
      next
    }
    integral <- integrate(function(t) {
      delta <- t * step
      exp(delta * (level - delta / 2) +
            pnorm(intercept - slope * delta, log.p = TRUE) - log_conditional)
    }, 0, Inf, rel.tol = 1e-9, abs.tol = 0)$value
    result[i] <- exp(dnorm(level, log = TRUE) + log_conditional + log(step) + log(integral))
  }
  result
}

marginal_probabilities <- function(q, dist, params, envir) {
  u <- pFX(q, resolve_cdf(dist, envir), params)
  if (!is.numeric(u) || length(u) != length(q) || any(u < 0 | u > 1, na.rm = TRUE)) {
    stop("The marginal CDF must return one probability in [0, 1] per threshold.")
  }
  u
}
