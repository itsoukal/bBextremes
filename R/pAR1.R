#' Distribution of extremes (maxima) of a stochastic process with AR(1) autocorrelation structure and any marginal distribution
#'
#' @param q Vector of block-maximum thresholds.
#' @param dist Marginal CDF function or distribution function name, as in \code{pFX}.
#' @param params List of arguments for the marginal CDF.
#' @param rhoz A scalar, with the lag-1 equivelant (i.e., Gaussian) correlation coefficient
#' @param k duration (e.g., 365) or block length
#'
#' @return Vector of block-maximum CDF probabilities. The calculation uses a
#' first-order Markov approximation for the threshold indicators.
#' @export
#'
#' @examples
#' pAR1(c(-1, 0, 1), "pnorm", list(), rhoz = 0.6, k = 10)
pAR1 <- function(q, dist, params, rhoz, k) {
  if (!is_whole_number(k, 1)) stop("k must be a positive integer.")
  if (!is.numeric(rhoz) || length(rhoz) != 1L || !is.finite(rhoz) ||
      abs(rhoz) > 1) {
    stop("rhoz must be a single correlation in [-1, 1].")
  }
  u <- marginal_probabilities(q, dist, params, parent.frame())
  if (k == 1L || rhoz == 1) return(u)
  if (rhoz == 0) return(u^k)
  if (rhoz == -1) return(pmax(0, 2 * u - 1))
  interior <- which(u > 0 & u < 1)
  joint <- normal_pair_cdf(u[interior], rhoz)
  u[interior] <- u[interior] * (joint / u[interior])^(k - 1)
  u
}
