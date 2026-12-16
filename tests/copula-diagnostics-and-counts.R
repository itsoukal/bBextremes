library(bBextremes)

acf <- 0.6^(0:8)
q <- c(2, 0, NA, Inf, -Inf, 2, 10)
set.seed(28)
cdf <- pcopmax(q, pnorm, list(), acf, method = "simulation")
set.seed(28)
sim <- pcopmax(q, pnorm, list(), acf, method = "simulation", diagnostics = TRUE)
stopifnot(identical(cdf, sim$estimate), all(sim$exceedance_lower <= sim$exceedance, na.rm = TRUE),
          all(sim$exceedance_upper >= sim$exceedance, na.rm = TRUE), sim$exceedances[7] == 0,
          sim$exceedance_upper[7] > 0, identical(sim[4:5, "exceedance_upper"], c(0, 1)))
stopifnot(nrow(pcopmax(numeric(), pnorm, list(), acf, diagnostics = TRUE)) == 0,
          nrow(pcopmax(numeric(), pnorm, list(), acf, method = "simulation",
                       diagnostics = TRUE)) == 0)

quad <- pcopmax(q, pnorm, list(), acf, diagnostics = TRUE)
stopifnot(identical(quad$estimate, pcopmax(q, pnorm, list(), acf)),
          quad$method[1] == "AR(1) quadrature", is.na(quad$abs.error[1]))
general <- c(1, 0.5, 0.4, 0.2)
set.seed(6)
plain <- pcopmax(q, pnorm, list(), general)
set.seed(6)
general_details <- pcopmax(q, pnorm, list(), general, diagnostics = TRUE)
stopifnot(identical(plain, general_details$estimate), general_details$method[1] == "GenzBretz",
          is.finite(general_details$abs.error[1]))

period <- c(20, 2, 1, Inf, NA, 20)
set.seed(48)
plain <- qcopmax(period, qnorm, list(), acf, method = "simulation")
set.seed(48)
limits <- qcopmax(period, qnorm, list(), acf, method = "simulation", diagnostics = TRUE)
stopifnot(identical(plain, limits$estimate), all(limits$lower <= plain, na.rm = TRUE),
          all(plain <= limits$upper, na.rm = TRUE), limits$expected_exceedances[1] == 5000,
          limits$lower[1] == limits$lower[6], limits$upper[1] == limits$upper[6])
integrated <- qcopmax(period, qnorm, list(), acf, diagnostics = TRUE)
stopifnot(identical(integrated$estimate, qcopmax(period, qnorm, list(), acf)),
          all(integrated$method[c(1, 2, 6)] == "AR(1) quadrature"))
set.seed(48)
extreme <- suppressWarnings(qcopmax(c(100, 101), qnorm, list(), acf,
                                    method = "simulation", nsim = 100, diagnostics = TRUE))
stopifnot(is.finite(extreme$estimate[1]), extreme$upper[1] == Inf, is.na(extreme$estimate[2]),
          nrow(qcopmax(numeric(), qnorm, list(), acf, diagnostics = TRUE)) == 0)

counts <- c(1, 3, 5, 0, 10, 3)
k <- length(acf)
iid <- c(1, rep(0, k - 1L))
thresholds <- c(-1, 0, 1, 2)
p <- pnorm(thresholds, lower.tail = FALSE)
reference <- outer(p, counts, function(s, m) pbinom(m - 1, k, s, lower.tail = FALSE))
estimate <- pexceedcount(thresholds, pnorm, list(), iid, counts)
stopifnot(max(abs(estimate - reference)) < 1e-14)
beta <- pexceedcount(thresholds, pnorm, list(), acf, counts)
fits <- pbbextremes(thresholds, pnorm, list(), acf)
stopifnot(all(abs(beta[, 1] - (1 - fits$Pnew)) < 1e-14))
# Independently calculate a beta-binomial tail for the positive correlations.
for (i in seq_along(p)) {
  concentration <- (1 - fits$rbbk[i]) / fits$rbbk[i]
  j <- 3:k
  expected <- sum(exp(lchoose(k, j) +
    lbeta(j + p[i] * concentration, k - j + (1 - p[i]) * concentration) -
    lbeta(p[i] * concentration, (1 - p[i]) * concentration)))
  stopifnot(abs(beta[i, 2] - expected) < 1e-12)
}
set.seed(56)
sim_counts <- pexceedcount(thresholds, pnorm, list(), acf, counts, method = "simulation")
set.seed(56)
sim_max <- pcopmax(thresholds, pnorm, list(), acf, method = "simulation")
stopifnot(all(abs(sim_counts[, 1] - (1 - sim_max)) < 1e-15),
          all(sim_counts[, 1] >= sim_counts[, 2]), all(sim_counts[, 2] >= sim_counts[, 3]),
          all(sim_counts[, 4] == 1), all(sim_counts[, 5] == 0))
perfect <- rep(1, k)
stopifnot(all(pexceedcount(0, pnorm, list(), perfect, c(1, k)) == 0.5))
negative <- c(1, -1, 1, -1)
stopifnot(identical(as.vector(pexceedcount(0, pnorm, list(), negative, c(1, 2, 3),
                                         method = "simulation")), c(1, 1, 0)))
long <- 0.6 * 0.4^(0:79) + 0.4 * 0.8^(0:79)
stopifnot(is.function(bBextremes:::gaussian_circulant_sampler(long)))
set.seed(57)
fft_counts <- pexceedcount(c(1, 2), pnorm, list(), long, c(1, 3),
                           method = "simulation", nsim = 101)
set.seed(57)
fft_max <- pcopmax(c(1, 2), pnorm, list(), long, method = "simulation", nsim = 101)
stopifnot(all(abs(fft_counts[, 1] - (1 - fft_max)) < 1e-15))

# A scalar callback result for a vector input used to silently drop thresholds.
stopifnot(inherits(try(pcopmax(q, function(q) 0.5, list(), acf), silent = TRUE), "try-error"),
          inherits(try(qcopmax(period, function(p) 0, list(), acf), silent = TRUE), "try-error"))
