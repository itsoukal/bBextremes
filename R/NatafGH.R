#' @title Solve the Nataf integral with the Gauss-Hermite integration method
#'
#' @description Estimation of the resulting (i.e., in the actual domain) correlation coefficients,
#' given the equivalent correlation coefficients (i.e., in the Gaussian domain).
#'
#' @param rho A scalar or vector of correlation coefficients (i.e., in seq(from=0, to=1, by=0.1)).
#' @param fx A marginal quantile function or its name.
#' @param fy A marginal quantile function or its name.
#' @param paramlistfx A named list with the parameters of the distribution.
#' @param paramlistfy A named list with parameters of the distribution.
#' @param nodes Number of quadrature nodes per dimension, at least 2.
#' @param prune Fraction of the smallest quadrature weights to prune, in
#' \code{[0, 1)}. A value of 0 keeps all nodes.
#'
#' @return A vector of correlation coefficients in the actual domain
#' @note Avoid the use of this function, when the marginal(s) are discrete.
#' This R function is based on the blog-post of Matthew S. Shotwell (https://biostatmatt.com/archives/2754).
#' @export
#'
#' @examples
#' ## The case of two identrical Gamma distributions, with shape=1 and scale=1.
#'\dontrun{
#' fx=fy='qgamma'
#' pfx=pfy=list(shape=1, scale=1)
#' rhoz=seq(from=0, to=1 , by=0.05)
#' rhox=NatafGH(rho = rhoz, fx = fx, fy = fy, paramlistfx = pfx,
#' paramlistfy = pfy, nodes = 10, prune = 0)
#' plot(rhoz, rhox, type = "n", asp = 1,
#'      xlab = "Gaussian correlation", ylab = "Marginal-scale correlation")
#' grid(col = "#E6EAF0", lty = 1)
#' abline(0, 1, col = "#A1ADBB", lty = 2)
#' lines(rhoz, rhox, col = "#244D7B", lwd = 2.4)
#'
#' ## The case of two identrical zero-inflated (i.e., mixed) distributions,
#' with p0=0.7 a Gamma distribution
#' ## for the continuous part with shape=1 and scale=1.
#'
#' fx=fy='qzi'
#' pfx=pfy=list(Distr=qgamma, p0=0.7, shape=0.5, scale=1)
#' rhoz=seq(from=0, to=1 , by=0.05)
#' rhox=NatafGH(rho = rhoz, fx = fx, fy = fy, paramlistfx = pfx,
#' paramlistfy = pfy, nodes = 21, prune = 0)
#' plot(rhoz, rhox, type = "n", asp = 1,
#'      xlab = "Gaussian correlation", ylab = "Marginal-scale correlation")
#' grid(col = "#E6EAF0", lty = 1)
#' abline(0, 1, col = "#A1ADBB", lty = 2)
#' lines(rhoz, rhox, col = "#244D7B", lwd = 2.4)
#' }
NatafGH <- function(rho, fx, fy, paramlistfx, paramlistfy, nodes = 21, prune = 0) {
  if (!is.numeric(rho) || any(abs(rho) > 1, na.rm = TRUE)) {
    stop("rho must contain correlations in [-1, 1].")
  }
  if (!is_whole_number(nodes, 2)) stop("nodes must be an integer of at least 2.")
  if (!is.numeric(prune) || length(prune) != 1L || !is.finite(prune) ||
      prune < 0 || prune >= 1) {
    stop("prune must be a single fraction in [0, 1).")
  }
  active <- which(rho != 0)
  if (!length(active)) return(rho)
  gh <- pracma::gaussHermite(nodes)
  points <- as.matrix(expand.grid(gh$x, gh$x)) * sqrt(2)
  weights <- as.vector(outer(gh$w, gh$w)) / pi
  if (prune > 0) {
    keep <- weights > 0 & weights >= quantile(weights, prune)
    if (sum(keep) < 2L) stop("prune leaves fewer than two quadrature points.")
    points <- points[keep, , drop = FALSE]
    weights <- weights[keep]
  }
  result <- rho
  for (i in active) {
    sigma <- matrix(c(1, rho[i], rho[i], 1), nrow = 2L)
    eig <- eigen(sigma, symmetric = TRUE)
    rotation <- eig$vectors %*% diag(sqrt(pmax(0, eig$values)))
    u <- normal_probabilities(points %*% t(rotation))
    x <- qFX(u[, 1L], fx, paramlistfx)
    y <- qFX(u[, 2L], fy, paramlistfy)
    result[i] <- cov.wt(cbind(x, y), wt = weights, cor = TRUE, method = "ML")$cor[1L, 2L]
  }
  pmax(-1, pmin(1, result))
}
