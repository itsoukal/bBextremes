simulate_copula_maxima <- function(z, acf, rho, nsim, counts_only = FALSE) {
  draw <- gaussian_maximum_sampler(acf, rho)
  batch_size <- max(1, floor(5e5 / length(acf)))
  counts <- numeric(length(z) + 1L)
  remaining <- nsim
  while (remaining > 0) {
    n <- min(remaining, batch_size)
    bins <- findInterval(draw(n), z, left.open = TRUE) + 1L
    counts <- counts + tabulate(bins, nbins = length(counts))
    remaining <- remaining - n
  }
  cumulative <- cumsum(counts)[seq_along(z)]
  if (counts_only) cumulative else cumulative / nsim
}

gaussian_maximum_sampler <- function(acf, rho) {
  k <- length(acf)
  if (k == 1L || isTRUE(rho == 1)) return(rnorm)
  if (isTRUE(rho == -1)) return(function(n) abs(rnorm(n)))
  if (!is.na(rho)) {
    return(function(n) .Call(C_ar1_block_maxima, rnorm(k * n), as.double(k), rho))
  }

  draw_circulant <- gaussian_circulant_sampler(acf)
  if (!is.null(draw_circulant)) {
    return(function(n) {
      draws <- draw_circulant(n)
      pairs <- ncol(draws)
      maxima <- c(blockmaxxer(Re(draws), k, pairs), blockmaxxer(Im(draws), k, pairs))
      maxima[seq_len(n)]
    })
  }

  factor <- gaussian_matrix_factor(acf)
  function(n) {
    draws <- factor %*% matrix(rnorm(k * n), nrow = k)
    blockmaxxer(draws, k, n)
  }
}

gaussian_circulant_sampler <- function(acf) {
  k <- length(acf)
  if (k < 64L) return(NULL)
  # The leading k-by-k block of the circulant has the requested ACF.
  embedding <- c(acf, rev(acf[2:(k - 1L)]))
  spectrum <- Re(fft(embedding))
  tolerance <- 64 * .Machine$double.eps * max(abs(spectrum))
  if (any(spectrum < -tolerance)) return(NULL)

  scale <- sqrt(pmax(spectrum, 0) / length(spectrum))
  function(n) {
    pairs <- ceiling(n / 2)
    m <- length(scale)
    noise <- complex(real = rnorm(m * pairs), imaginary = rnorm(m * pairs))
    transformed <- mvfft(matrix(noise, nrow = m) * scale)
    # A symmetric spectrum gives independent real and imaginary draws.
    transformed[seq_len(k), , drop = FALSE]
  }
}

gaussian_matrix_factor <- function(acf) {
  correlation <- toeplitz(acf)
  chol <- gaussian_cholesky(correlation)
  if (is.null(chol)) {
    spectral <- gaussian_eigen(correlation)
    sweep(spectral$vectors, 2L, sqrt(pmax(spectral$values, 0)), "*")
  } else {
    t(chol)
  }
}
