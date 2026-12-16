#' Distribution of extremes (maxima) of a stochastic process with any autocorrelation structure (ACS) using Copulas
#'
#' @param q Vector of block-maximum thresholds.
#' @param dist Marginal CDF function or distribution function name, as in \code{pFX}.
#' @param params List of arguments for the marginal CDF.
#' @param ACSn Gaussian autocorrelation vector including lag zero. Its length
#' is the block size.
#'
#' @return vector of probabilities
#' @export
#'
#' @examples
#' pcopmax(c(-1, 0, 1), "pnorm", list(), ACSn = 0.6^(0:2))
pcopmax <- function(q, dist, params, ACSn) {
  ACSn <- validate_acf(ACSn, "ACSn")
  u <- marginal_probabilities(q, dist, params)
  k <- length(ACSn)
  interior <- which(u > 0 & u < 1)
  if (!length(interior) || all(ACSn == 1)) return(u)
  if (all(ACSn[-1L] == 0)) return(u^k)
  if (k == 2L) {
    u[interior] <- vapply(u[interior], normal_pair_cdf, numeric(1), rho = ACSn[2L])
    return(u)
  }
  correlation <- toeplitz(ACSn)
  if (min(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values) < -1e-8) {
    stop("ACSn does not define a positive semidefinite correlation matrix.")
  }
  for (i in interior) {
    u[i] <- as.numeric(mvtnorm::pmvnorm(upper = rep(qnorm(u[i]), k),
                                       corr = correlation))
  }
  u
}

normal_pair_cdf <- function(p, rho) {
  if (rho == 0) return(p^2)
  if (rho == 1) return(p)
  if (rho == -1) return(max(0, 2 * p - 1))
  correlation <- matrix(c(1, rho, rho, 1), 2L)
  joint <- mvtnorm::pmvnorm(upper = rep(qnorm(p), 2L), corr = correlation,
                           algorithm = mvtnorm::TVPACK())
  min(p, max(0, 2 * p - 1, as.numeric(joint)))
}

marginal_probabilities <- function(q, dist, params) {
  u <- pFX(q, dist, params)
  if (!is.numeric(u) || any(u < 0 | u > 1, na.rm = TRUE)) {
    stop("The marginal CDF must return probabilities in [0, 1].")
  }
  u
}
