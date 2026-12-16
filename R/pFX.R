#' Evaluate a cumulative distribution function
#'
#' @param q vector of quantiles
#' @param FX A CDF function or its name, such as \code{"pgamma"}.
#' A related distribution function name such as \code{"qgamma"} also works.
#' @param PFX A list of arguments for the CDF.
#'
#' @return vector of probabilities
#' @export
#'
#' @examples
#' pFX(c(1, 2), "pgamma", list(shape = 2))
pFX <- function(q, FX, PFX) {
  FX <- resolve_cdf(FX, parent.frame())
  PFX$q <- q
  as.vector(do.call(FX, PFX))
}

resolve_cdf <- function(FX, envir) {
  if (!is.character(FX)) return(FX)
  if (length(FX) != 1L || is.na(FX) || !nzchar(FX)) {
    stop("The marginal CDF name must be a single nonempty string.")
  }
  if (grepl("^[dqr]", FX)) {
    cdf_name <- sub("^[dqr]", "p", FX)
    cdf <- find_marginal_function(cdf_name, envir)
    if (!is.null(cdf)) return(cdf)
  }
  resolve_marginal_function(FX, envir)
}

resolve_marginal_function <- function(FX, envir) {
  if (is.function(FX)) return(FX)
  if (!is.character(FX) || length(FX) != 1L || is.na(FX) || !nzchar(FX)) {
    stop("Supply a marginal function or its name.")
  }
  fn <- find_marginal_function(FX, envir)
  if (is.null(fn)) stop("Could not find marginal function '", FX, "'.")
  fn
}

find_marginal_function <- function(name, envir) {
  fn <- get0(name, envir = envir, mode = "function", inherits = TRUE)
  if (!is.null(fn)) return(fn)
  get0(name, envir = environment(find_marginal_function), mode = "function", inherits = TRUE)
}
