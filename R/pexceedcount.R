#' Probability of at least a specified number of exceedances
#'
#' @param q Vector of thresholds. An observation exceeds a threshold if it
#'   is strictly greater than it.
#' @param dist Marginal CDF function or its name, as in [pFX()].
#' @param params List of arguments for the marginal CDF.
#' @param ACSn Gaussian autocorrelation vector including lag zero. Its length
#'   is the block size.
#' @param min_count Nonnegative integer vector of required exceedance counts.
#' @param method Use the beta-binomial approximation or Gaussian copula
#'   simulation. Simulation shares the draws across thresholds and counts.
#' @param nsim Number of simulated independent blocks.
#' @param fast Method for threshold-indicator correlations. See [acfOT()].
#'
#' @details For `min_count = 1` this is the probability that the block
#' maximum exceeds the threshold. Multiple exceedances can occur anywhere
#' within the block. The beta-binomial method uses the mean within-block
#' indicator correlation and returns `NA` with a warning when it is negative.
#' Use simulation for those cases. Use `set.seed()` for reproducibility.
#'
#' @return A numeric vector in threshold order for one `min_count`; otherwise
#'   a matrix with thresholds in rows and counts in columns. Missing marginal
#'   probabilities are propagated for counts from 1 through the block size.
#' @seealso [pcopmax()], [pbbextremes()]
#' @md
#' @export
#' @examples
#' pexceedcount(c(1, 2), pnorm, list(), 0.6^(0:13), min_count = c(1, 3, 5))
pexceedcount <- function(q, dist, params, ACSn, min_count = 1L,
                         method = c("beta-binomial", "simulation"), nsim = 10000L,
                         fast = 0) {
  method <- match.arg(method)
  ACSn <- validate_acf(ACSn, "ACSn")
  k <- length(ACSn)
  if (!is.numeric(min_count) || !length(min_count) ||
      any(!is.finite(min_count) | min_count < 0 | floor(min_count) != min_count)) {
    stop("min_count must contain nonnegative integers.")
  }
  if (method == "simulation" && (!is_whole_number(nsim, 1) || nsim > 2^53)) {
    stop("nsim must be a positive integer no greater than 2^53.")
  }
  if (method == "beta-binomial") validate_fast(fast)

  u <- marginal_probabilities(q, dist, params)
  interior <- which(u > 0 & u < 1)
  feasible <- which(min_count >= 1 & min_count <= k)
  result <- matrix(NA_real_, nrow = length(u), ncol = length(min_count),
                   dimnames = list(NULL, as.character(min_count)))
  result[, min_count == 0] <- 1
  result[, min_count > k] <- 0
  result[which(u == 0), feasible] <- 1
  result[which(u == 1), feasible] <- 0
  if (length(interior) && length(feasible)) {
    counts <- min_count[feasible]
    if (method == "beta-binomial") {
      probabilities <- u[interior]
      rho <- beta_binomial_correlations(probabilities, ACSn, fast, k)[, 1L]
      if (k == 1L) rho[] <- 0
      if (any(rho < 0, na.rm = TRUE)) {
        warning("Negative mean indicator correlations are outside the beta-binomial model. Use method = \"simulation\".")
      }
      result[interior, feasible] <- t(vapply(seq_along(probabilities), function(i) {
        beta_binomial_count_tail(probabilities[i], rho[i], k, counts)
      }, numeric(length(counts))))
    } else {
      probabilities <- sort(unique(u[interior]))
      estimates <- simulate_exceedance_counts(qnorm(probabilities), ACSn, nsim, counts)
      result[interior, feasible] <- estimates[match(u[interior], probabilities), , drop = FALSE]
    }
  }
  if (length(min_count) == 1L) result[, 1L] else result
}

beta_binomial_count_tail <- function(u, rho, k, counts) {
  if (is.na(rho) || rho < 0) return(rep(NA_real_, length(counts)))
  if (rho == 0) return(pbinom(counts - 1, k, 1 - u, lower.tail = FALSE))
  if (rho == 1) return(rep(1 - u, length(counts)))

  log_zero <- beta_binomial_log_zero(log(u), 1 - u, rho, seq_len(k - 1L))
  tail <- rep(-expm1(log_zero), length(counts))
  multiple <- which(counts > 1)
  if (length(multiple)) {
    j <- seq_len(k) - 1
    log_ratio <- log(k - j) - log(j + 1) +
      log((1 - u) * (1 - rho) + j * rho) -
      log(u * (1 - rho) + (k - j - 1) * rho)
    mass <- exp(log_zero + cumsum(log_ratio))
    survival <- rev(cumsum(rev(mass)))
    tail[multiple] <- survival[counts[multiple]]
  }
  pmin(1, tail)
}

simulate_exceedance_counts <- function(z, acf, nsim, min_count) {
  k <- length(acf)
  rho <- gaussian_ar1_parameter(acf)
  if (all(min_count == 1)) {
    below <- simulate_copula_maxima(z, acf, rho, nsim, counts_only = TRUE)
    return(matrix((nsim - below) / nsim, nrow = length(z), ncol = length(min_count)))
  }
  batch_size <- max(1, floor(5e5 / max(k, length(z))))
  draw_circulant <- if (is.na(rho)) gaussian_circulant_sampler(acf)
  factor <- if (is.na(rho) && is.null(draw_circulant)) gaussian_matrix_factor(acf)
  totals <- matrix(0, length(z), length(min_count))
  remaining <- nsim
  while (remaining > 0) {
    n <- min(remaining, batch_size)
    if (!is.null(draw_circulant)) {
      paired <- draw_circulant(n)
      draws <- cbind(Re(paired), Im(paired))[, seq_len(n), drop = FALSE]
    } else if (is.na(rho)) {
      draws <- factor %*% matrix(rnorm(k * n), nrow = k)
    } else if (abs(rho) == 1) {
      start <- rnorm(n)
      draws <- rho^(seq_len(k) - 1L) %o% start
    } else {
      count <- .Call(C_ar1_exceedance_counts, rnorm(k * n), as.double(k), rho, z)
    }
    for (i in seq_along(z)) {
      exceeded <- if (!is.na(rho) && abs(rho) < 1) count[, i] else colSums(draws > z[i])
      histogram <- tabulate(exceeded + 1, nbins = k + 1L)
      totals[i, ] <- totals[i, ] + rev(cumsum(rev(histogram)))[min_count + 1L]
    }
    remaining <- remaining - n
  }
  totals / nsim
}
