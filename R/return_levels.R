#' Return levels for dependent block maxima
#'
#' @param Rp Numeric vector of return periods from 1 to `Inf`, measured in
#'   blocks. A finite period `T > 1` targets a block exceedance probability
#'   of `1 / T`.
#' @param dist Marginal quantile function or its name, as in [qFX()].
#' @param params List of arguments for the marginal quantile function.
#' @param ACSn Gaussian autocorrelation vector including lag zero. Its length
#'   is the block size.
#' @param method Use numerical integration (the default) or Monte Carlo
#'   simulation under the Gaussian copula. See [pcopmax()].
#' @param nsim Number of independent blocks to draw for simulation. The
#'   simulated block maxima are stored and shared across all return periods.
#'   Must be a positive integer no greater than `.Machine$integer.max`.
#' @param algorithm Optional `mvtnorm` integration algorithm. See [pcopmax()].
#' @param diagnostics Return a data frame with calculation diagnostics when
#'   `TRUE`.
#' @param conf.level Confidence level for the pointwise simulation intervals.
#' @param fast Method for threshold-indicator correlations. See [acfOT()].
#'
#' @details
#' `qcopmax()` inverts the Gaussian copula block-maximum distribution.
#' `qbbextremes()` inverts the beta-binomial approximation. Both work on the
#' copula probability scale and then apply the marginal quantile, so they
#' support discrete and zero-inflated marginals. At a jump the return level
#' can have a smaller exceedance probability than the target. For `Rp = 1`
#' and `Rp = Inf` the functions use the marginal quantile at 0 and 1,
#' respectively, following [qmaxiid()].
#'
#' For simulation, use `set.seed()` for reproducibility. Return levels are
#' empirical quantiles without interpolation. Finite periods with fewer than
#' 20 expected simulated exceedances (`nsim / Rp`) trigger a warning.
#' Periods with fewer than one expected exceedance return `NA`.
#' The general Gaussian integrator can also use random numbers. It uses
#' the same integration seed across thresholds within a call. A warning
#' flags estimated integration error that is material relative to the
#' requested exceedance probability.
#'
#' @return A numeric vector of return levels, in the order of `Rp`.
#'   Missing periods are propagated. The beta-binomial method returns `NA`
#'   with a warning when it encounters a negative mean indicator correlation
#'   while bracketing or solving for a level.
#'   For `qcopmax(diagnostics = TRUE)`, `estimate` gives the return level
#'   and `method` gives the calculation used. Integration reports the
#'   integrator's estimated absolute probability error at the solved level
#'   where available.
#'   Simulation reports `expected_exceedances` and an order-statistic interval
#'   for the return level in `lower` and `upper`. The interval can reach a
#'   marginal endpoint at low simulation sizes. These intervals describe
#'   simulation uncertainty conditional on the model.
#' @seealso [pcopmax()], [pbbextremes()], [qmaxiid()]
#' @md
#' @export
#'
#' @examples
#' acf <- 0.6^(0:6)
#' qcopmax(c(10, 50), qnorm, list(), acf)
#' qbbextremes(c(10, 50), qnorm, list(), acf)
#' qcopmax(c(10, 50), qpois, list(lambda = 3), acf)
qcopmax <- function(Rp, dist, params, ACSn, method = c("integration", "simulation"),
                    nsim = 100000L, algorithm = NULL, diagnostics = FALSE, conf.level = 0.95) {
  log_tail <- return_period_tail(Rp)
  dist <- resolve_marginal_function(dist, parent.frame())
  ACSn <- validate_acf(ACSn, "ACSn")
  method <- match.arg(method)
  validate_copula_diagnostics(diagnostics, conf.level)
  rho <- gaussian_ar1_parameter(ACSn)
  interior <- which(is.finite(Rp) & Rp > 1)
  details <- if (diagnostics) new.env(parent = emptyenv())

  if (method == "simulation") {
    if (!is_whole_number(nsim, 1) || nsim > .Machine$integer.max) {
      stop("nsim must be a positive integer no greater than .Machine$integer.max.")
    }
    log_tail[interior] <- simulated_return_tails(Rp[interior], ACSn, rho, nsim,
                                                  details, conf.level)
  } else if (length(interior)) {
    log_tail[interior] <- integrated_return_tails(Rp[interior], ACSn, rho, algorithm, details)
  }
  estimate <- return_level_quantiles(log_tail, dist, params)
  if (!diagnostics) return(estimate)
  endpoints <- which(Rp == 1 | Rp == Inf)
  if (method == "simulation") {
    lower <- upper <- rep(NA_real_, length(Rp))
    lower[endpoints] <- upper[endpoints] <- estimate[endpoints]
    limits <- return_level_quantiles(c(details$lower, details$upper), dist, params)
    lower[interior] <- limits[seq_along(interior)]
    upper[interior] <- limits[length(interior) + seq_along(interior)]
    return(data.frame(estimate = estimate, method = rep(method, length(Rp)),
                      expected_exceedances = nsim / Rp, nsim = rep(nsim, length(Rp)),
                      lower = lower, upper = upper))
  }
  methods <- rep(NA_character_, length(Rp))
  error <- rep(NA_real_, length(Rp))
  methods[endpoints] <- "marginal endpoint"
  error[endpoints] <- 0
  methods[interior] <- details$method
  error[interior] <- details$error
  data.frame(estimate = estimate, method = methods, abs.error = error)
}

#' @rdname qcopmax
#' @export
qbbextremes <- function(Rp, dist, params, ACSn, fast = 0) {
  log_tail <- return_period_tail(Rp)
  dist <- resolve_marginal_function(dist, parent.frame())
  ACSn <- validate_acf(ACSn, "ACSn")
  validate_fast(fast)
  k <- length(ACSn)
  lag <- seq_len(k - 1L)
  interior <- which(is.finite(Rp) & Rp > 1)
  if (all(ACSn[-1L] == 0)) {
    log_tail[interior] <- independent_return_tails(Rp[interior], k)
  } else if (length(interior) && !all(ACSn[-1L] == 1)) {
    rho <- ACSn[-1L]
    weights <- 2 * (1 - lag / k) / (k - 1)
    log_cdf <- function(log_u, log_s) {
      s <- exp(log_s)
      terms <- weights * threshold_correlations(min(s, exp(log_u)), rho, fast)
      rbb <- sum(terms)
      if (abs(rbb) <= 8 * .Machine$double.eps * sum(abs(terms))) rbb <- 0
      if (rbb < 0) return(NA_real_)
      beta_binomial_log_zero(log_u, s, min(rbb, 1), lag)
    }
    exceedance <- function(log_s) -expm1(log_cdf(log_complement(log_s), log_s))
    lower_cdf <- function(log_u) exp(log_cdf(log_u, log_complement(log_u)))
    periods <- unique(Rp[interior])
    solved <- vapply(periods, invert_maximum_tail, numeric(1L),
                     k = k, exceedance = exceedance, lower_cdf = lower_cdf)
    if (anyNA(solved)) {
      warning("Negative mean indicator correlations are outside the beta-binomial model. See qcopmax().")
    }
    log_tail[interior] <- solved[match(Rp[interior], periods)]
  }
  return_level_quantiles(log_tail, dist, params)
}

return_period_tail <- function(Rp) {
  if (!is.numeric(Rp) || any(Rp < 1, na.rm = TRUE)) {
    stop("Rp must be numeric with return periods from 1 to Inf.")
  }
  -log(Rp)
}

independent_return_tails <- function(Rp, k) {
  log_complement(log_complement(-log(Rp)) / k)
}

log_complement <- function(log_p) {
  result <- log(-expm1(log_p))
  small <- which(log_p < -log(2))
  result[small] <- log1p(-exp(log_p[small]))
  result
}

invert_maximum_tail <- function(period, k, exceedance, lower_cdf) {
  # The union bound and the marginal event give target / k <= s <= target.
  lower <- -log(period) - log(k)
  upper <- -log(period)
  use_lower <- period < 2
  if (use_lower) {
    target <- -expm1(upper)
    interval <- log_complement(c(upper, lower))
    evaluate <- lower_cdf
  } else {
    target <- 1 / period
    interval <- c(lower, upper)
    evaluate <- exceedance
  }
  invalid <- FALSE
  objective <- function(log_p) {
    value <- evaluate(log_p)
    if (!is.finite(value)) {
      invalid <<- TRUE
      return(0)
    }
    (value - target) / target
  }
  left <- objective(interval[1L])
  right <- objective(interval[2L])
  if (invalid) return(NA_real_)
  tolerance <- 1e-12
  root <- uniroot(objective, interval, f.lower = min(0, left),
                  f.upper = max(0, right), tol = tolerance)$root
  if (invalid) return(NA_real_)
  # Approach the quantile from below at its marginal probability boundary.
  if (use_lower) {
    log_complement(max(interval[1L], root - tolerance))
  } else {
    min(upper, root + tolerance)
  }
}

integrated_return_tails <- function(Rp, acf, rho, algorithm, details = NULL) {
  k <- length(acf)
  if (k == 1L || isTRUE(rho == 1)) return(copula_closed_form(-log(Rp), "marginal", details))
  if (all(acf[-1L] == 0)) {
    return(copula_closed_form(independent_return_tails(Rp, k), "independent", details))
  }
  if (isTRUE(rho == -1)) return(copula_closed_form(-log(Rp) - log(2), "alternating", details))

  periods <- unique(Rp)
  if (k == 2L) {
    if (!is.null(details)) {
      details$method <- rep("bivariate Gaussian", length(Rp))
      details$error <- rep(NA_real_, length(Rp))
    }
    exceedance <- function(log_s) {
      s <- exp(log_s)
      2 * s - normal_pair_cdf(s, acf[2L])
    }
    lower_cdf <- function(log_u) normal_pair_cdf(exp(log_u), acf[2L])
    solved <- vapply(periods, invert_maximum_tail, numeric(1L),
                     k = k, exceedance = exceedance, lower_cdf = lower_cdf)
    return(solved[match(Rp, periods)])
  }

  inversion <- new.env(parent = emptyenv())
  at_level <- new.env(parent = emptyenv())
  methods <- rep(NA_character_, length(periods))
  errors <- rep(NA_real_, length(periods))
  imprecise <- FALSE
  solved <- vapply(seq_along(periods), function(i) {
    period <- periods[i]
    if (-expm1(-log(period) - log(k)) == 1) return(NA_real_)
    target <- min(1 / period, -expm1(-log(period)))
    inversion$relative_lower <- period < 2 && target < 1e-6
    inversion$lower_abstol <- if (inversion$relative_lower) target * 1e-8
    inversion$algorithm <- if (is.null(algorithm)) {
      mvtnorm::GenzBretz(maxpts = 250000L, abseps = target / 1000)
    }
    exceedance <- function(log_s) {
      1 - integrate_copula_maxima(-expm1(log_s), acf, rho, algorithm, inversion)
    }
    lower_cdf <- function(log_u) integrate_copula_maxima(exp(log_u), acf, rho, algorithm, inversion)
    level <- invert_maximum_tail(period, k, exceedance, lower_cdf)
    if (is.finite(level)) {
      integrate_copula_maxima(-expm1(level), acf, rho, algorithm, inversion, at_level)
      if (!is.null(details)) {
        methods[i] <<- at_level$method
        errors[i] <<- at_level$error
      }
      # Specialized integration also has an absolute tolerance on the CDF.
      error <- at_level$error
      if (is.na(error) && !inversion$relative_lower &&
          at_level$method %in% c("AR(1) quadrature", "independent interleaved chains")) {
        error <- 1e-10
      }
      if (!is.na(error) && (!is.finite(error) || error > target / 100)) imprecise <<- TRUE
    }
    level
  }, numeric(1L))
  if (anyNA(solved)) warning("Gaussian integration could not resolve some requested return periods.")
  if (imprecise) warning("Gaussian integration error may be material at some requested return periods.")
  lookup <- match(Rp, periods)
  if (!is.null(details)) {
    details$method <- methods[lookup]
    details$error <- errors[lookup]
  }
  solved[lookup]
}

simulated_return_tails <- function(Rp, acf, rho, nsim, details = NULL, conf.level = 0.95) {
  expected <- nsim / Rp
  if (any(expected < 20)) {
    warning("Fewer than 20 expected simulated exceedances for some return periods. Periods above nsim give NA.")
  }
  feasible <- which(expected >= 1)
  result <- rep(NA_real_, length(Rp))
  if (!is.null(details)) details$lower <- details$upper <- result
  if (!length(feasible)) return(result)

  draw <- gaussian_maximum_sampler(acf, rho)
  batch_size <- max(1, floor(5e5 / length(acf)))
  maxima <- numeric(nsim)
  for (start in seq.int(1, nsim, by = batch_size)) {
    positions <- seq.int(start, min(nsim, start + batch_size - 1))
    maxima[positions] <- draw(length(positions))
  }
  ranks <- pmax(1, nsim - floor(expected[feasible]))
  requested <- ranks
  if (!is.null(details)) {
    tail <- 1 / Rp[feasible]
    alpha <- (1 - conf.level) / 2
    lower <- nsim - qbinom(1 - alpha, nsim, tail)
    upper <- nsim + 1 - qbinom(alpha, nsim, tail)
    requested <- c(ranks, lower, upper)
  }
  sorted <- sort.int(maxima, partial = unique(requested[requested >= 1 & requested <= nsim]))
  selected <- function(index) {
    z <- sorted[pmax(1, pmin(nsim, index))]
    z[index == 0] <- -Inf
    z[index > nsim] <- Inf
    pnorm(z, lower.tail = FALSE, log.p = TRUE)
  }
  result[feasible] <- selected(ranks)
  if (!is.null(details)) {
    details$lower[feasible] <- selected(lower)
    details$upper[feasible] <- selected(upper)
  }
  result
}

return_level_quantiles <- function(log_tail, dist, params) {
  arguments <- names(formals(dist))
  if ("lower.tail" %in% arguments) {
    params$lower.tail <- FALSE
    if ("log.p" %in% arguments) {
      params$log.p <- TRUE
      p <- log_tail
    } else {
      p <- exp(log_tail)
    }
  } else {
    p <- -expm1(log_tail)
    unresolved <- which(is.finite(log_tail) & p == 1)
    if (length(unresolved)) {
      warning("The marginal quantile needs an upper-tail argument to resolve some requested return periods.")
      p[unresolved] <- NA_real_
    }
  }
  result <- qFX(p, dist, params)
  if (!is.numeric(result) || length(result) != length(p)) {
    stop("The marginal quantile must return one numeric value per probability.")
  }
  result
}
