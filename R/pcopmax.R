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
    u[interior] <- normal_pair_cdf(u[interior], ACSn[2L])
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
