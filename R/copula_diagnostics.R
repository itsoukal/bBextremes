# The intervals quantify simulation error conditional on the supplied model.
validate_copula_diagnostics <- function(diagnostics, conf.level) {
  if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics)) {
    stop("diagnostics must be TRUE or FALSE.")
  }
  if (diagnostics && (!is.numeric(conf.level) || length(conf.level) != 1L ||
                      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)) {
    stop("conf.level must be a number strictly between zero and one.")
  }
}

binomial_exceedance_diagnostics <- function(count, n, conf.level) {
  p <- count / n
  alpha <- (1 - conf.level) / 2
  lower <- upper <- rep(NA_real_, length(count))
  lower[which(count == 0)] <- 0
  upper[which(count == n)] <- 1
  positive <- which(count > 0)
  incomplete <- which(count < n)
  lower[positive] <- qbeta(alpha, count[positive], n - count[positive] + 1)
  upper[incomplete] <- qbeta(1 - alpha, count[incomplete] + 1, n - count[incomplete])
  data.frame(exceedance = p, exceedances = count, nsim = rep(n, length(count)),
             mc_se = sqrt(p * (1 - p) / n), exceedance_lower = lower, exceedance_upper = upper)
}

copula_closed_form <- function(value, method, details) {
  if (!is.null(details)) {
    details$method <- rep(method, length(value))
    details$error <- rep(0, length(value))
  }
  value
}
