#' @import stats
NULL

is_whole_number <- function(x, minimum) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= minimum && x == floor(x)
}

validate_acf <- function(acf, name) {
  tolerance <- 8 * .Machine$double.eps
  if (!is.numeric(acf) || !length(acf) || any(!is.finite(acf)) ||
      abs(acf[1L] - 1) > tolerance || any(abs(acf) > 1 + tolerance)) {
    stop(name, " must be a vector of correlations in [-1, 1] starting at 1.")
  }
  acf <- pmin(1, pmax(-1, acf))
  acf[1L] <- 1
  acf
}
