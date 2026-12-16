#' Estimate the Intra-cluster (IC) correlation coefficient
#'
#' @param ACFn An autocorrelation vector including lag zero. The default is
#' the fractional Gaussian noise correlation with Hurst exponent 0.6.
#' @param kmax Maximum block size, up to the length of \code{ACFn}.
#' @param SV If \code{TRUE}, return the result at \code{kmax} only.
#'
#' @return The mean off-diagonal correlation for block sizes from 1 to
#' \code{kmax}, or a single value when \code{SV = TRUE}. The value at size 1
#' is \code{NA}.
#' @export
#'
#' @examples
#'
#' ICcorr(0.6^(0:5))
#' ICcorr(0.6^(0:5), kmax = 3, SV = TRUE)
#'
ICcorr <- function(ACFn = NULL, kmax = length(ACFn), SV = 0) {
  if (is.null(ACFn)) {
    lag <- 0:99
    ACFn <- (abs(lag + 1)^1.2 - 2 * lag^1.2 + abs(lag - 1)^1.2) / 2
  }
  ACFn <- validate_acf(ACFn, "ACFn")
  if (!is_whole_number(kmax, 1) || kmax > length(ACFn)) {
    stop("kmax must be a positive integer no greater than length(ACFn).")
  }
  if (kmax == 1) return(NA_real_)
  lag <- seq_len(kmax - 1)
  correlations <- ACFn[lag + 1]
  if (SV) {
    return(sum((1 - lag / kmax) * correlations) * 2 / (kmax - 1))
  }
  k <- lag + 1
  c(NA_real_, 2 * (cumsum(correlations) - cumsum(lag * correlations) / k) / lag)
}
