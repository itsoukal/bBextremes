#' Quantile function (Inverse cumulative distribution function)
#'
#' @param p vector of probabilities
#' @param FX A quantile function or its name, such as \code{"qgamma"}.
#' @param PFX A list of arguments for the quantile function.
#'
#' @return vector of quantiles
#' @export
#'
#' @examples
#' qFX(c(0.5, 0.95), "qgamma", list(shape = 2))
qFX <- function(p = ppoints(1000, a = 0), FX, PFX) {
  PFX$p <- p
  as.vector(do.call(FX, PFX))
}

normal_probabilities <- function(z) {
  p <- pnorm(z)
  p[p == 0] <- .Machine$double.xmin
  p[p == 1] <- 1 - .Machine$double.eps / 2
  p
}
