#' Evaluate a cumulative distribution function
#'
#' @param q vector of quantiles
#' @param FX A CDF function or its name, such as \code{"pgamma"}.
#' A related quantile name such as \code{"qgamma"} also works.
#' @param PFX A list of arguments for the CDF.
#'
#' @return vector of probabilities
#' @export
#'
#' @examples
#' pFX(c(1, 2), "pgamma", list(shape = 2))
pFX <- function(q, FX, PFX) {
  if (is.character(FX)) {
    substr(FX, 1, 1) <- "p"
  }
  PFX$q <- q
  as.vector(do.call(FX, PFX))
}

