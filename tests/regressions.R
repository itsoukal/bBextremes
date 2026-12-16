library(bBextremes)

check_equal <- function(actual, expected, tolerance = 1e-8) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance)))
}

# Zero-inflated distributions keep the atom at zero and handle missing inputs.
check_equal(pzi(c(-Inf, -1, 0, 1, Inf, NA), pexp, 0.3),
            c(0, 0, 0.3, 0.3 + 0.7 * pexp(1), 1, NA))
check_equal(dzi(c(-1, 0, 1, NA), dexp, 0.3), c(0, 0.3, 0.7 * dexp(1), NA))
check_equal(qzi(c(0, 0.3, 0.65, 1, NA), qexp, 0.3), c(0, 0, log(2), Inf, NA))
check_equal(qzi(c(0, 1), qexp, 1), c(0, 0))
check_equal(qzi(0, qunif, 0, min = 1, max = 2), 1)
check_equal(qzi(c(0.7, 0.8), function(p) {
  stopifnot(length(p) == 1L)
  qexp(p)
}, 0.5), qexp(c(0.4, 0.6)))
stopifnot(length(rzi(0, qexp, 0.3)) == 0L)

check_equal(blockmaxxer(1:6, 2, 3), c(2, 4, 6))
stopifnot(identical(blockmaxxer(c(1L, 2L, NA_integer_, 4L), 2, 2),
                    c(2L, NA_integer_)))
stopifnot(identical(blockmaxxer(c(Inf, 2, NaN, NA, NaN, 0, -Inf, -Inf), 2, 4),
                    c(Inf, NA_real_, NaN, -Inf)))
check_equal(blockmaxxer(1:6, 2, 3, fun = sum), c(3, 7, 11))
stopifnot(length(blockmaxxer(numeric(), 2, 0)) == 0L)
stopifnot(inherits(try(blockmaxxer(1:5, 2, 3), silent = TRUE), "try-error"))

# Independent, one-observation, and perfectly dependent block limits.
q <- c(-Inf, -1, 0, 1, Inf, NA)
u <- pnorm(q)
independent <- c(1, 0, 0, 0)
check_equal(pbbextremes(q, "qnorm", list(), independent)$Pnew, u^4)
check_equal(pbbextremes(q, pnorm, list(), 1)$Pnew, u)
check_equal(pbbextremes(q, pnorm, list(), rep(1, 4))$Pnew, u)
check_equal(pbbextremes(c(-1, 0), pzi, list(Distr = pexp, p0 = 0.3),
                       independent)$Pnew, c(0, 0.3^4))
check_equal(pcopmax(q, pnorm, list(), independent), u^4)
check_equal(pAR1(q, pnorm, list(), 0, k = 4), u^4)
check_equal(pARp(q, pnorm, list(), independent, k = 4, p = 2), u^4)
check_equal(pARp(q, pnorm, list(), c(1, 0.5), k = 2, p = 2),
            pbbextremes(q, pnorm, list(), c(1, 0.5))$Pnew)

# In a two-observation block the beta-binomial model matches the joint CDF.
check_equal(pbbextremes(q, pnorm, list(), c(1, 0.6))$Pnew,
            pcopmax(q, pnorm, list(), c(1, 0.6)))
joint_at_zero <- 1 / 4 + asin(0.6) / (2 * pi)
check_equal(pAR1(0, pnorm, list(), 0.6, k = 2), joint_at_zero)
check_equal(acfOT(0.5, c(1, 0.6, -0.6, 0)), c(1, -1, 0) * 2 * asin(0.6) / pi)
check_equal(pAR1(q, pnorm, list(), 0.6, k = 2),
            pcopmax(q, pnorm, list(), c(1, 0.6)))
# Normalize before integrating so the rare joint probability stays measurable.
rare_p <- 1e-100
rare_rho <- 0.99
rare_conditional <- integrate(function(t) {
  z1 <- qnorm(log(rare_p) + log(t), log.p = TRUE)
  pnorm((qnorm(rare_p) - rare_rho * z1) / sqrt(1 - rare_rho^2))
}, 0, 1, rel.tol = 1e-8, abs.tol = 1e-10)$value
check_equal(acfOT(rare_p, c(1, rare_rho)), (rare_conditional - rare_p) / (1 - rare_p))
check_equal(acfOT(0.75, c(1, 0.6), fast = 2), Gaussian2binary(0.25, c(1, 0.6))[-1])
check_equal(pbivnorm(q, 0), u^2)
check_equal(pbivnorm(q, -1), pmax(0, 2 * u - 1))

negative <- local({
  warned <- FALSE
  result <- withCallingHandlers(
    pbbextremes(0, pnorm, list(), c(1, -0.5)),
    warning = function(w) {
      warned <<- grepl("Negative mean indicator correlations", conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  stopifnot(warned)
  result
})
stopifnot(is.na(negative$Pnew), negative$rbbk < 0)

acf <- 0.6^(0:5)
check_equal(ICcorr(acf, 3, SV = TRUE), (sum(toeplitz(acf[1:3])) - 3) / 6)
check_equal(ICcorr(acf, 3), c(NA_real_, 0.6, ICcorr(acf, 3, SV = TRUE)))

# The upper-tail calculation stays finite for large return periods.
periods <- c(1, 10, 1e16, 1e52, Inf)
levels <- qmaxiid(periods, qnorm, k = 365)
stopifnot(all(is.finite(levels[2:4])))
check_equal(pmaxiid(levels, pnorm, k = 365, asRP = TRUE), periods)

# Normal marginals preserve Gaussian correlations under the Nataf map.
rho <- c(-1, -0.5, 0, 0.5, 1, NA)
check_equal(NatafGH(rho, qnorm, qnorm, list(), list(), nodes = 5), rho)
check_equal(NatafInvD(rho, "qnorm", "qnorm", list(), list(), polydeg = 0)$rzEq, rho)
if (requireNamespace("anySim", quietly = TRUE)) {
  set.seed(714)
  check_equal(NatafInvD(rho, "qnorm", "qnorm", list(), list(),
                       NatafIntMethod = "Int", NoEval = 5, polydeg = 1)$rzEq,
              rho, tolerance = 1e-4)
  check_equal(NatafInvD(rho, "qnorm", "qnorm", list(), list(),
                       NatafIntMethod = "MC", NoEval = 5, polydeg = 1,
                       MCsize = 20000)$rzEq,
              rho, tolerance = 0.02)
  bernoulli <- list(size = 1, prob = 0.5)
  targets <- c(-0.5, 0, 0.5, 1, NA)
  hermite <- NatafInvD(targets, qbinom, qbinom, bernoulli, bernoulli,
                       NatafIntMethod = "Hermite")
  check_equal(hermite$rzEq, sin(pi / 2 * targets), tolerance = 0.002)
  stopifnot(hermite$rxmax == 1)
}

set.seed(412)
sim <- simsuperG(n = 3, ACF = acf, dist = "qnorm", params = list(), polydeg = 1)
check_equal(dim(sim$Z), c(6L, 3L))
check_equal(sim$U, pnorm(sim$Z))
check_equal(sim$X, as.vector(sim$Z))
sim <- simsuperG(n = 3, ACF = 1, dist = qnorm, params = list(), polydeg = 1)
check_equal(dim(sim$Z), c(1L, 3L))
sim <- simsuperG(n = 2, ACF = acf, dist = qnorm, params = list(), polydeg = 1, stand = TRUE)
check_equal(colMeans(qnorm(sim$U)), c(0, 0))
check_equal(apply(qnorm(sim$U), 2, sd), c(1, 1))

set.seed(173)
long_acf <- 0.8^(0:2047)
sim <- simsuperG(n = 2, ACF = long_acf, dist = qnorm, params = list(), polydeg = 1)
set.seed(173)
check_equal(sim$Z, SuperGauss::rnormtz(n = 2, acf = sim$acfz, fft = TRUE))

lag <- 0:127
fallback <- simsuperG(ACF = 0.999^lag * cos(0.2 * lag), dist = qnorm,
                      params = list(), polydeg = 1, fft = TRUE)
stopifnot(length(fallback$X) == length(lag), all(is.finite(fallback$X)))
