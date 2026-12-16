library(bBextremes)

# Compare batched integration with one threshold at a time, including
# probabilities that expose loss of precision in either tail.
u <- c(0, 1, NA_real_, NaN, 1e-300, 1e-100, 1e-12, 0.01, 0.5, 0.99,
       1 - 1e-12, 1 - .Machine$double.eps / 2, 0.5)
probability_cdf <- function(q) q
acfs <- list(rep(1, 4), c(1, 0, 0, 0.4), c(1, -1, 1, -1),
             c(1, 0.99), (-0.75)^(0:32), 0.998^(0:4095))
for (fast in 0:2) {
  for (acf in acfs) {
    batch <- function(probabilities, acf) {
      suppressWarnings(pbbextremes(probabilities, probability_cdf, list(),
                                  acf, fast = fast))
    }
    results <- batch(u, acf)
    singles <- lapply(u, batch, acf = acf)
    stopifnot(identical(results$Pnew, vapply(singles, "[[", numeric(1L), "Pnew")),
              identical(results$rbbk, vapply(singles, "[[", numeric(1L), "rbbk")))

    p <- min(32L, length(acf) - 1L)
    k <- p + 8L
    expected <- batch(u, acf[seq_len(p + 1L)])$Pnew
    lower <- batch(u, acf[seq_len(p)])$Pnew
    active <- which(lower > 0 & !is.na(expected))
    conditional <- expected[active] / lower[active]
    invalid <- c(active[conditional > 1 + 8 * .Machine$double.eps],
                 which(lower == 0 & expected > 0))
    expected[active] <- lower[active] * pmin(1, conditional)^(k - p)
    expected[which(lower == 0 & !is.na(expected))] <- 0
    expected[is.na(lower)] <- lower[is.na(lower)]
    expected[invalid] <- NA_real_
    actual <- suppressWarnings(pARp(u, probability_cdf, list(), acf, k, p, fast))
    stopifnot(identical(actual, expected))
  }
}

# Dependence at multiples of three forms two triples and a pair.
# Conditional on the middle of a Gaussian AR(1) triple, its endpoints
# are independent. Integrate over that middle variable for the reference.
rho <- 0.65
lag <- 0:7
acf <- ifelse(lag %% 3 == 0, rho^(lag / 3), 0)
u <- c(0.1, 0.5, 0.9, 0.99)
reference <- vapply(u, function(p) {
  z <- qnorm(p)
  conditional <- function(t, power) {
    middle <- qnorm(log(p) + log(t), log.p = TRUE)
    pnorm((z - rho * middle) / sqrt(1 - rho^2))^power
  }
  pair <- p * integrate(conditional, 0, 1, power = 1,
                        rel.tol = 1e-11, abs.tol = 1e-13)$value
  triple <- p * integrate(conditional, 0, 1, power = 2,
                          rel.tol = 1e-11, abs.tol = 1e-13)$value
  pair * triple^2
}, numeric(1L))
actual <- pcopmax(u, probability_cdf, list(), acf)
stopifnot(all(abs(actual - reference) < 2e-8 * pmin(reference, 1 - reference)))

# Signed chains and nonzero cross-chain correlations retain the general route.
for (acf in list(ifelse(lag %% 3 == 0, (-rho)^(lag / 3), 0),
                 replace(acf, 2L, 1e-7))) {
  set.seed(87)
  automatic <- pcopmax(u, probability_cdf, list(), acf)
  set.seed(87)
  general <- pcopmax(u, probability_cdf, list(), acf, algorithm = mvtnorm::GenzBretz())
  stopifnot(identical(automatic, general))
}

# Retaining the calibration gives the same seeded Gaussian and marginal draws.
acf <- 0.5^(0:39)
params <- list(Distr = qgamma, p0 = 0.6, shape = 0.8, scale = 10)
fit <- fitSimsuperG(acf, qzi, params, NatafIntMethod = "GH", polydeg = 3)
for (fft in c(FALSE, TRUE)) {
  set.seed(301)
  fresh <- simsuperG(4, acf, qzi, params, NatafIntMethod = "GH",
                     polydeg = 3, stand = TRUE, fft = fft)
  set.seed(301)
  cached <- simsuperG(4, fit = fit, stand = TRUE, fft = fft)
  stopifnot(identical(fresh, cached))
}
stopifnot(inherits(try(simsuperG(4, ACF = acf, fit = fit), silent = TRUE), "try-error"))
