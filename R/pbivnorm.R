#' Approximation of the bivariate normal CDF
#'
#' @param q vector of quantiles
#' @param rho Pearson's correlation
#'
#' @return vector of probabilities
#' @export
#'
#' @examples
#' q <- seq(-3, 3, by = 0.5)
#' approx <- pbivnorm(q, rho = 0.6)
#' exact <- pcopmax(q, "pnorm", list(), ACSn = c(1, 0.6))
#' cbind(q, approx, exact)
pbivnorm <- function(q, rho) {
  if (any(abs(rho) > 1, na.rm = TRUE)) stop("rho must be in [-1, 1].")
  if (!length(q) || !length(rho)) return(numeric())
  m <- 2 * sqrt((1 - rho) / (17 + rho))
  s <- sqrt((17 + rho) / (1 + rho)) / 3
  marginal <- pnorm(q)
  lower <- pmax(0, 2 * marginal - 1)
  approximation <- lower + exp(m^2 / 2) * pnorm(-s * abs(q) - m) / s
  correlations <- rep_len(rho, length(approximation))
  p <- ifelse(correlations == -1, lower, approximation)
  p <- ifelse(correlations == 1, marginal, p)
  p <- ifelse(correlations == 0, marginal^2, p)
  pmin(marginal, pmax(lower, p))
}
