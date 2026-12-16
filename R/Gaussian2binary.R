#' Approximate correlations for thresholded Gaussian processes
#'
#' @param P Bernoulli probability strictly between 0 and 1.
#' @param ACSn Gaussian autocorrelation vector including lag zero.
#'
#' @return Bernoulli correlations including lag zero. Negative correlations
#' are evaluated by bivariate normal integration.
#' @export
#'
#' @examples
#' Gaussian2binary(0.7, 0.6^(0:5))
Gaussian2binary <- function(P, ACSn) {
  ACSn <- validate_acf(ACSn, "ACSn")
  if (!is.numeric(P) || length(P) != 1L || !is.finite(P) || P <= 0 || P >= 1) {
    stop("P must be a single probability strictly between 0 and 1.")
  }
  approximate_binary_correlations(min(P, 1 - P), ACSn)
}

approximate_binary_correlations <- function(p, rho) {
  a <- 0.2567 + 1.3821 * p^(0.3035 + 0.1287 * p) * exp(-0.4837 * p)
  b <- 1.9718 + 84.2456 * p^(1.5883 + 8.6981 * p) * exp(-21.1004 * p)
  nonnegative <- rho >= 0
  result <- rho
  result[nonnegative] <- (-expm1(log1p(-rho[nonnegative]) / b))^(1 / a)
  result[!nonnegative] <- binary_correlations(p, rho[!nonnegative])
  result
}
