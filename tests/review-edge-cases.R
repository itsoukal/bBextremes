library(bBextremes)

relative_error <- function(actual, expected) abs(actual / expected - 1)

# The low and high ends of the inverse use the corresponding probability tail.
periods <- 1 + c(2^-52, 1e-14, 1e-10)
target <- (periods - 1) / periods
for (r in c(-0.8, -0.3, 0.6, 0.95)) {
  acf <- c(1, r)
  level <- qcopmax(periods, qnorm, list(), acf)
  stopifnot(all(relative_error(pcopmax(level, pnorm, list(), acf), target) < 1e-7))
}
acf <- 0.65^(0:13)
level <- qcopmax(periods, qnorm, list(), acf)
beta_level <- qbbextremes(periods, qnorm, list(), acf)
stopifnot(all(relative_error(pcopmax(level, pnorm, list(), acf), target) < 1e-6),
          all(relative_error(pbbextremes(beta_level, pnorm, list(), acf)$Pnew, target) < 1e-7))

# Check the rare negatively correlated joint CDF by integrating the
# conditional probability over a truncated normal quantile.
p <- 1e-25
r <- -0.5
z <- qnorm(p)
sd <- sqrt(1 - r^2)
log_end <- pnorm(z * (1 - r) / sd, log.p = TRUE)
reference <- p * exp(log_end) * integrate(function(t) {
  x <- qnorm(log(p) + log(t), log.p = TRUE)
  exp(pnorm((z - r * x) / sd, log.p = TRUE) - log_end)
}, 0, 1, rel.tol = 1e-9, abs.tol = 0)$value
stopifnot(relative_error(pcopmax(z, pnorm, list(), c(1, r)), reference) < 1e-7)

# A tiny positive indicator correlation can still dominate p^2 in a
# two-observation block.
prob_cdf <- function(q) q
pair <- c(1, 0.4)
rare <- 1e-100
stopifnot(relative_error(pbbextremes(rare, prob_cdf, list(), pair)$Pnew,
                        pcopmax(rare, prob_cdf, list(), pair)) < 1e-10)

# Beta-binomial fits for nested blocks can disagree, even with a valid ACF.
# The extrapolation must never present the resulting ratio as a probability.
acf <- c(1, 0, 0.9)
stopifnot(min(eigen(toeplitz(acf), symmetric = TRUE, only.values = TRUE)$values) > 0)
broken <- FALSE
result <- withCallingHandlers(
  pARp(c(0.001, 0.5, 0.9), prob_cdf, list(), acf, k = 1000, p = 2),
  warning = function(w) {
    broken <<- grepl("invalid conditional probability", conditionMessage(w), fixed = TRUE)
    invokeRestart("muffleWarning")
  }
)
stopifnot(broken, is.na(result[1]), any(is.finite(result[-1])),
          all(result >= 0 & result <= 1, na.rm = TRUE))

# The mixed marginal uses the wet-component survival function directly.
period <- 1e100
wet <- list(p0 = 0.7, shape = 2.3, scale = 5)
q_params <- c(list(Distr = qgamma), wet)
p_params <- c(list(Distr = pgamma), wet)
high <- qcopmax(period, qzi, q_params, c(1, 0, 0))
stopifnot(is.finite(high), relative_error(3 * pFX(high, function(q, ...) {
  pzi(q, ..., lower.tail = FALSE)
}, p_params), 1 / period) < 1e-12,
relative_error(do.call(pmaxiid, c(list(q = high, FX = "pzi", k = 3, asRP = TRUE),
                                 p_params)), period) < 1e-12)
stopifnot(identical(pzi(c(-Inf, 0, Inf), pgamma, p0 = 0.75, shape = 2, lower.tail = FALSE),
                    c(1, 0.25, 0)),
          identical(qzi(c(0, 0.25, 1), qgamma, p0 = 0.75, shape = 2, lower.tail = FALSE),
                    c(Inf, 0, 0)),
          identical(qzi(c(0, 1), qexp, p0 = 1, lower.tail = FALSE), c(0, 0)))

# Names resolve in the caller's environment without being rewritten.
local({
  custom_cdf <- function(q) pnorm(q, mean = 1)
  custom_quantile <- function(p) qnorm(p, mean = 1)
  q <- c(0, 2)
  acf <- c(1, 0.6)
  stopifnot(identical(pFX(q, "custom_cdf", list()), custom_cdf(q)),
            identical(pFX(q, "qnorm", list()), pnorm(q)),
            identical(pFX(q, "dnorm", list()), pnorm(q)),
            identical(pcopmax(q, "custom_cdf", list(), acf), pcopmax(q, custom_cdf, list(), acf)),
            identical(pmaxiid(q, "custom_cdf", 2), custom_cdf(q)^2),
            identical(qcopmax(20, "custom_quantile", list(), acf),
                      qcopmax(20, custom_quantile, list(), acf)),
            identical(qmaxiid(20, "qnorm", 2), qmaxiid(20, qnorm, 2)),
            identical(pmaxiid(Inf, "pnorm", 2, asRP = TRUE), Inf))
})

# A sinusoidal ACF is PSD of rank two. Its paths lie in the sinusoidal span.
lag <- 0:6
acf <- cos(0.6 * lag)
set.seed(100)
simulation <- simsuperG(5000, acf, qnorm, list(), fft = FALSE)
span <- cbind(cos(0.6 * lag), sin(0.6 * lag))
stopifnot(max(abs(qr.resid(qr(span), simulation$Z))) < 1e-6,
          max(abs(cov(t(simulation$Z)) - toeplitz(acf))) < 0.06)
invalid <- try(simsuperG(2, c(1, 0.95, -0.95), qnorm, list()), silent = TRUE)
stopifnot(inherits(invalid, "try-error"),
          grepl("positive semidefinite", conditionMessage(attr(invalid, "condition")), fixed = TRUE))
stopifnot(identical(NatafInvD(-1, qt, qt, list(df = 5), list(df = 5),
                            NatafIntMethod = "GH")$rzEq, -1))

if (requireNamespace("anySim", quietly = TRUE) && utils::packageVersion("anySim") >= "0.13.0") {
  symmetric <- NatafInvD(c(-1, 0, 1), qlogis, qlogis, list(), list())
  heavy <- NatafInvD(-1, qt, qt, list(df = 5), list(df = 5))
  asymmetric <- suppressWarnings(NatafInvD(-1, qexp, qexp, list(), list()))
  stopifnot(identical(symmetric$rzEq, c(-1, 0, 1)), identical(heavy$rzEq, -1),
            all(symmetric$dfnataf$rx[symmetric$dfnataf$rz == -1] == -1),
            is.na(asymmetric$rzEq))
}
