#' Distribution of extremes (maxima) of a stochastic process with any autocorrelation structure (ACS)
#'
#' @param q Vector of block-maximum thresholds.
#' @param dist Marginal CDF function or distribution function name, as in \code{pFX}.
#' @param params List of arguments for the marginal CDF.
#' @param ACSn Gaussian autocorrelation vector including lag zero. Its length
#' is the block size.
#' @param fast Method for the threshold-indicator correlations. See \code{acfOT}.
#' @description Approximation based on the beta-Binomial distribution. For more details see, Serinaldi F, Lombardo F, Kilsby CG (2020) All in order: Distribution of serially correlated order statistics with applications to hydrological extremes. Adv Water Resour 144:103686. doi: 10.1016/j.advwatres.2020.103686.
#' @return A list with the block-maximum CDF probabilities (\code{Pnew}) and
#' mean threshold-indicator correlations (\code{rbbk}). Correlation is
#' undefined for size-one blocks and probabilities at 0 or 1. Negative mean
#' correlations give \code{NA} probabilities and a warning. Use \code{pcopmax}
#' for Gaussian copula probabilities in that case.
#' @export
#'
#' @examples
#' pbbextremes(c(-1, 0, 1), "pnorm", list(), ACSn = 0.6^(0:9))
pbbextremes <- function(q, dist, params, ACSn, fast = 0) {
  ACSn <- validate_acf(ACSn, "ACSn")
  validate_fast(fast)
  beta_binomial_max_cdf(marginal_probabilities(q, dist, params, parent.frame()), ACSn, fast)
}

beta_binomial_max_cdf <- function(u, acf, fast) {
  k <- length(acf)
  correlations <- beta_binomial_correlations(u, acf, fast, k)[, 1L]
  list(Pnew = beta_binomial_probability(u, correlations, k), rbbk = correlations)
}

beta_binomial_correlations <- function(u, acf, fast, sizes) {
  result <- matrix(NA_real_, nrow = length(u), ncol = length(sizes))
  interior <- which(u > 0 & u < 1)
  if (!length(interior)) return(result)

  useful <- which(sizes > 1L)
  lags <- lapply(sizes[useful] - 1L, seq_len)
  needed <- logical(length(useful))
  for (j in seq_along(useful)) {
    rho <- acf[lags[[j]] + 1L]
    if (all(rho == 0)) {
      result[interior, useful[j]] <- 0
    } else if (all(rho == 1)) {
      result[interior, useful[j]] <- 1
    } else {
      needed[j] <- TRUE
    }
  }
  if (!any(needed)) return(result)

  lags <- lags[needed]
  cols <- useful[needed]
  weights <- Map(function(lag, k) 2 * (1 - lag / k) / (k - 1), lags, sizes[cols])
  rho <- acf[seq_len(max(sizes[cols]))][-1L]
  signed <- any(rho < 0) && any(rho > 0)
  tail <- pmin(u[interior], 1 - u[interior])
  thresholds <- unique(tail)
  means <- matrix(0, nrow = length(thresholds), ncol = length(cols))
  # Limit temporary storage for long blocks and large threshold grids.
  batch_size <- max(1L, floor(2e5 / length(rho)))
  for (start in seq.int(1L, length(thresholds), by = batch_size)) {
    rows <- seq.int(start, min(length(thresholds), start + batch_size - 1L))
    grid <- threshold_correlation_grid(thresholds[rows], rho, fast)
    for (j in seq_along(cols)) {
      prefix <- if (length(lags[[j]]) == length(rho)) grid else grid[lags[[j]], , drop = FALSE]
      weighted <- prefix * weights[[j]]
      total <- colSums(weighted)
      if (signed) {
        roundoff <- 8 * .Machine$double.eps * colSums(abs(weighted))
        total[abs(total) <= roundoff] <- 0
      }
      means[rows, j] <- total
    }
  }

  means[means > 1] <- 1
  result[interior, cols] <- means[match(tail, thresholds), , drop = FALSE]
  result
}

threshold_correlation_grid <- function(p, rho, fast) {
  if (fast != 0 || length(p) == 1L) {
    values <- vapply(p, threshold_correlations, numeric(length(rho)), rho = rho, fast = fast)
    return(matrix(values, nrow = length(rho)))
  }

  result <- matrix(0, nrow = length(rho), ncol = length(p))
  result[rho == 1, ] <- 1
  result[rho == -1, ] <- rep(-p / (1 - p), each = sum(rho == -1))
  regular <- which(rho != 0 & abs(rho) < 1)
  if (length(regular)) {
    probability <- rep(p, each = length(regular))
    z <- rep(qnorm(p), each = length(regular))
    correlations <- rep(rho[regular], times = length(p))
    joint <- pmin(probability, pmax(0, gaussian_pair_joint(z, correlations)))
    correlation <- (joint / probability - probability) / (1 - probability)
    result[regular, ] <- sign(correlations) * pmax(0, sign(correlations) * correlation)
  }
  result
}

beta_binomial_probability <- function(u, correlations, k) {
  cdf <- u
  independent <- which(correlations == 0)
  cdf[independent] <- u[independent]^k
  dependent <- which(correlations > 0 & correlations < 1)
  if (length(dependent)) {
    lag <- seq_len(k - 1L)
    for (i in dependent) {
      cdf[i] <- exp(beta_binomial_log_zero(log(u[i]), 1 - u[i], correlations[i], lag))
    }
  }
  negative <- which(correlations < 0)
  if (length(negative)) {
    cdf[negative] <- NA_real_
    warning("Negative mean indicator correlations are outside the beta-binomial model. See pcopmax().")
  }
  cdf
}

beta_binomial_log_zero <- function(log_u, tail, rho, lag) {
  # Conditional probability of an exceedance given the earlier non-exceedances.
  prior <- lag * rho
  denominator <- 1 - rho + prior
  exceedance <- tail * (1 - rho) / denominator
  # Form the small non-exceedance probability directly to avoid cancellation.
  direct <- which(exceedance > 0.5)
  log_factors <- log1p(-exceedance)
  log_factors[direct] <- log((exp(log_u) * (1 - rho) + prior[direct]) / denominator[direct])
  log_u + sum(log_factors)
}
