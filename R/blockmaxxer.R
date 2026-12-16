#' Extract block maxima
#'
#' @param x a vector with the time series (not xts)
#' @param k Positive integer giving the length of a block.
#' @param n Nonnegative integer giving the number of blocks.
#' @param fun function to apply (default is max)
#'
#' @return A vector with the summary of each block.
#' @useDynLib bBextremes, .registration = TRUE, .fixes = "C_"
#' @export
#'
#' @examples
#' blockmaxxer(1:12, k = 4, n = 3)
blockmaxxer <- function(x, k, n, fun = max) {
  if (!is_whole_number(k, 1) || !is_whole_number(n, 0)) {
    stop("k must be a positive integer and n a nonnegative integer.")
  }
  if (length(x) != as.double(k) * n) {
    stop("The length of x must equal k * n.")
  }
  if (n > 0 && identical(fun, base::max) && !is.object(x) &&
      typeof(x) %in% c("integer", "double")) {
    return(.Call(C_block_maxima, x, as.double(k)))
  }
  summaries <- rep(NA, n)
  for (i in seq_len(n)) {
    end <- i * as.double(k)
    summaries[i] <- fun(x[seq.int(end - k + 1, end)])
  }
  summaries
}
