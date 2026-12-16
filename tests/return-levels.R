library(bBextremes)

periods <- c(20, 2, 1, Inf, NA_real_, NaN, 20, 1e12)
iid <- qmaxiid(periods, qnorm, k = 6)
acf <- c(1, rep(0, 5))
stopifnot(isTRUE(all.equal(qcopmax(periods, "qnorm", list(), acf), iid)),
          isTRUE(all.equal(qbbextremes(periods, "qnorm", list(), acf), iid)),
          is.nan(qcopmax(NaN, qnorm, list(), acf)))
stopifnot(isTRUE(all.equal(qcopmax(periods, qnorm, list(), rep(1, 6)),
                          qnorm(1 / periods, lower.tail = FALSE))),
          isTRUE(all.equal(qcopmax(c(2, 20), qnorm, list(), c(1, -1, 1)),
                          qnorm(1 / c(4, 40), lower.tail = FALSE))))

periods <- c(1.001, 2, 10, 100, 1e5)
target <- 1 - 1 / periods
acf <- 0.6^(0:8)
copula <- qcopmax(periods, qnorm, list(), acf)
stopifnot(max(abs(pcopmax(copula, pnorm, list(), acf) - target)) < 1e-8)
for (fast in 0:2) {
  beta <- qbbextremes(periods, qnorm, list(), acf, fast = fast)
  stopifnot(max(abs(pbbextremes(beta, pnorm, list(), acf, fast = fast)$Pnew -
                    target)) < 1e-8)
}

# In a bivariate copula the exceedance is the union of two Gaussian tails.
# Test far beyond the resolution of probabilities stored close to one.
rare <- 1e30
negative_pair <- c(1, -0.5)
stopifnot(abs(qcopmax(rare, qnorm, list(), negative_pair) -
                qnorm(1 / (2 * rare), lower.tail = FALSE)) < 1e-11)

# General integration keeps the same randomization across thresholds.
set.seed(28)
general <- qcopmax(c(5, 20), qnorm, list(), c(1, 0.5, 0.4, 0.2))
set.seed(28)
stopifnot(identical(general, qcopmax(c(5, 20), qnorm, list(), c(1, 0.5, 0.4, 0.2))))
reference <- pcopmax(general, pnorm, list(), c(1, 0.5, 0.4, 0.2),
                     algorithm = mvtnorm::GenzBretz(maxpts = 250000L, abseps = 1e-5))
stopifnot(max(abs(reference - c(0.8, 0.95))) < 5e-4)

# The target may be inside the jump at zero or at an integer threshold.
acf <- c(1, 0.65)
q_params <- list(Distr = qgamma, shape = 2, p0 = 0.8)
p_params <- list(Distr = pgamma, shape = 2, p0 = 0.8)
for (model in list(
  list(p = function(x, dist, params) pcopmax(x, dist, params, acf), q = qcopmax),
  list(p = function(x, dist, params) pbbextremes(x, dist, params, acf)$Pnew,
       q = qbbextremes)
)) {
  stopifnot(identical(model$q(2, qzi, q_params, acf), 0),
            model$p(0, pzi, p_params) >= 0.5)
  discrete_target <- model$p(5, ppois, list(lambda = 3))
  stopifnot(model$q(1 / (1 - discrete_target), qpois, list(lambda = 3), acf) == 5,
            model$q(1 / (1 - discrete_target - 1e-6), qpois, list(lambda = 3), acf) == 6)
}
stopifnot(is.na(suppressWarnings(qbbextremes(5, qnorm, list(), negative_pair))))

# Simulation returns an inverse empirical CDF order statistic, including at a
# boundary rank, and uses the same Gaussian draws as pcopmax().
set.seed(413)
nsim <- 2000L
periods <- c(2, 2000 / 31, 100, 2000, 2001)
sim <- suppressWarnings(qcopmax(periods, qnorm, list(), acf,
                                method = "simulation", nsim = nsim))
ranks <- nsim - floor(nsim / periods[1:4])
set.seed(413)
cdf <- pcopmax(c(sim[1:4] - 1e-10, sim[1:4] + 1e-10), pnorm, list(), acf,
               method = "simulation", nsim = nsim)
stopifnot(all(cdf[1:4] == (ranks - 1) / nsim), all(cdf[5:8] == ranks / nsim),
          is.na(sim[5L]))
warned <- FALSE
withCallingHandlers(
  invisible(qcopmax(20, qnorm, list(), acf, method = "simulation", nsim = 20)),
  warning = function(w) {
    warned <<- grepl("Fewer than 20", conditionMessage(w), fixed = TRUE)
    invokeRestart("muffleWarning")
  }
)
stopifnot(warned)
