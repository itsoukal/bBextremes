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
  if (k > 1L) {
    lag <- seq_len(k - 1L)
    weights <- 2 * (1 - lag / k) / (k - 1)
    for (i in which(u > 0 & u < 1)) {
      rho <- sum(weights * acfOT(u[i], acf, fast))
      # Preserve the limits for exact independence and perfect dependence.
      rho <- if (abs(rho) < 8 * .Machine$double.eps) 0 else min(rho, 1)
      correlations[i] <- rho
      if (rho < 0) {
        cdf[i] <- NA_real_
      } else if (rho == 0) {
        cdf[i] <- u[i]^k
      } else {
        # Probability of zero exceedances. Each factor is the conditional
        # non-exceedance probability after the preceding non-exceedances.
        exceedance <- (1 - u[i]) * (1 - rho) / (1 - rho + lag * rho)
        cdf[i] <- exp(log(u[i]) + sum(log1p(-exceedance)))
      }
    }
    if (any(correlations < 0, na.rm = TRUE)) {
      warning("Negative mean indicator correlations are outside the beta-binomial model. See pcopmax().")
    }
  }
  list(Pnew = cdf, rbbk = correlations)
}
