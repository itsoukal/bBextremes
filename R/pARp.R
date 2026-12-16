#' Distribution of extremes (maxima) of a stochastic process with AR(p) autocorrelation structure and any marginal distribution
#'
#' @param q Vector of block-maximum thresholds.
#' @param dist Marginal CDF function or distribution function name, as in \code{pFX}.
#' @param params List of arguments for the marginal CDF.
#' @param ACSn Gaussian autocorrelation vector including lag zero.
#' @param k duration (e.g., 365) or block length
#' @param p AR(p) model order
#' @param fast Method for the threshold-indicator correlations. See \code{acfOT}.
#'
#' @return Vector of block-maximum CDF probabilities from the beta-binomial
#' and order-\code{p} Markov approximations. The block length must be at least
#' \code{p}.
#' @export
#'
#' @examples
#' pARp(c(-1, 0, 1), "pnorm", list(), ACSn = c(1, 0.6, 0.36), k = 10, p = 2)
pARp <- function(q, dist, params, ACSn, k, p, fast = 0) {
  if (!is_whole_number(p, 1) || !is_whole_number(k, p)) {
    stop("p and k must be positive integers with k >= p.")
  }
  ACSn <- validate_acf(ACSn, "ACSn")
  validate_fast(fast)
  required <- min(k, p + 1)
  if (length(ACSn) < required) {
    stop("ACSn must include lag zero and at least ", required - 1, " further lags.")
  }
  u <- marginal_probabilities(q, dist, params)
  acf <- ACSn[seq_len(required)]
  if (k == required) return(beta_binomial_max_cdf(u, acf, fast)$Pnew)
  correlations <- beta_binomial_correlations(u, acf, fast, c(required, p))
  upper <- beta_binomial_probability(u, correlations[, 1L], required)
  lower <- beta_binomial_probability(u, correlations[, 2L], p)
  active <- which(lower > 0)
  upper[active] <- lower[active] * (upper[active] / lower[active])^(k - p)
  upper[which(lower == 0)] <- 0
  upper[is.na(lower)] <- lower[is.na(lower)]
  upper
}
