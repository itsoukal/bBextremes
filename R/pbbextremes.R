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
  beta_binomial_max_cdf(marginal_probabilities(q, dist, params), ACSn, fast)
}

beta_binomial_max_cdf <- function(u, acf, fast) {
  k <- length(acf)
  cdf <- u
  correlations <- rep(NA_real_, length(u))
  interior <- which(u > 0 & u < 1)
  if (k == 1L || !length(interior)) return(list(Pnew = cdf, rbbk = correlations))
  rho <- acf[-1L]
  if (all(rho == 0)) {
    correlations[interior] <- 0
    return(list(Pnew = u^k, rbbk = correlations))
  }
  if (all(rho == 1)) {
    correlations[interior] <- 1
    return(list(Pnew = cdf, rbbk = correlations))
  }

  lag <- seq_len(k - 1L)
  weights <- 2 * (1 - lag / k) / (k - 1)
  tail <- pmin(u[interior], 1 - u[interior])
  thresholds <- unique(tail)
  means <- vapply(thresholds, function(p) {
    sum(weights * threshold_correlations(p, rho, fast))
  }, numeric(1))
  means[abs(means) < 8 * .Machine$double.eps] <- 0
  correlations[interior] <- pmin(1, means[match(tail, thresholds)])

  independent <- which(correlations == 0)
  cdf[independent] <- u[independent]^k
  for (i in which(correlations > 0)) {
    rho_i <- correlations[i]
    # Each factor is the probability of another non-exceedance given
    # the earlier non-exceedances.
    exceedance <- (1 - u[i]) * (1 - rho_i) / (1 - rho_i + lag * rho_i)
    cdf[i] <- exp(log(u[i]) + sum(log1p(-exceedance)))
  }
  negative <- which(correlations < 0)
  if (length(negative)) {
    cdf[negative] <- NA_real_
    warning("Negative mean indicator correlations are outside the beta-binomial model. See pcopmax().")
  }
  list(Pnew = cdf, rbbk = correlations)
}
