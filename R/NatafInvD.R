#' @title Direct estimation of equivalent correlation coefficients.
#'
#' @description Direct estimation of equivalent correlation coefficients (i.e., in the Gaussian domain).
#'
#' @param targetrho A scalar or vector of target correlation coefficients.
#' @param fx A marginal quantile function or its name.
#' @param fy A marginal quantile function or its name.
#' @param paramlistfx A named list with the parameters of the distribution.
#' @param paramlistfy A named list with parameters of the distribution.
#' @param NoEval Number of points in the calibration grid (default: 19).
#' @param NatafIntMethod The default, \code{"auto"}, uses the exact identity
#' for Gaussian marginals, the Hermite series when anySim 0.13.0 or later is
#' available, and Gauss--Hermite quadrature otherwise. Select
#' \code{"Hermite"}, \code{"GH"}, \code{"Int"}, or
#' \code{"MC"} explicitly to fix the method across installations.
#' \code{"Hermite"}, \code{"Int"}, and \code{"MC"} require anySim.
#' \code{NoEval} and \code{polydeg} do not apply to the Hermite series.
#' @param polydeg Order of the fitted polynomial. Values from -4 through 0
#' select the parametric curves for nonnegative targets. For signed targets
#' with a nonpositive order, the sampled correlation curve is interpolated.
#' @param ... Additional named arguments for the selected "NatafIntMethod" method.
#'
#' @note Avoid the use of the "GH" method (i.e., NatafIntMethod='GH'), when the marginals are discrete.
#' Pearson correlation calibration requires finite, positive marginal variances.
#' @return A list with the sampled correlation pairs (\code{dfnataf}), the
#' Gaussian equivalents (\code{rzEq}), and the largest attainable marginal
#' correlation (\code{rxmax}). A parametric fit also returns \code{fitpars}.
#'
#' @export
#'
#' @examples
#' NatafInvD(c(-0.2, 0, 0.6), "qnorm", "qnorm", list(), list())
NatafInvD <- function(targetrho, fx, fy, paramlistfx, paramlistfy,
                      NatafIntMethod = "auto", NoEval = 19, polydeg = 8, ...) {
  if (!is.numeric(targetrho) || any(abs(targetrho) > 1, na.rm = TRUE)) {
    stop("targetrho must contain correlations in [-1, 1].")
  }
  method <- match.arg(NatafIntMethod, c("auto", "GH", "Int", "MC", "Hermite"))
  if (method == "auto" && normal_marginal(fx, paramlistfx) &&
      normal_marginal(fy, paramlistfy)) {
    points <- c(-1, 0, 1)
    return(list(dfnataf = data.frame(rz = points, rx = points),
                rzEq = targetrho, rxmax = 1))
  }
  if (method != "GH") {
    has_anysim <- requireNamespace("anySim", quietly = TRUE) &&
      utils::packageVersion("anySim") >= "0.13.0"
    if (method == "auto") {
      method <- if (has_anysim) "Hermite" else "GH"
    } else if (!has_anysim) {
      stop("The Int, MC, and Hermite methods require anySim 0.13.0 or later.")
    }
  }
  if (method == "Hermite") {
    identical_margins <- identical(fx, fy) && identical(paramlistfx, paramlistfy)
    antipodal <- which(targetrho == -1)
    if (length(antipodal)) {
      # Truncating the Hermite series can move a perfect negative endpoint
      # just inside the attainable range. Check it by direct quadrature.
      minimum <- tryCatch(NatafGH(-1, fx, fy, paramlistfx, paramlistfy),
                          error = function(error) NA_real_)
      if (!isTRUE(abs(minimum + 1) <= 1e-12)) antipodal <- integer()
    }
    active <- setdiff(which(!is.na(targetrho) & !(identical_margins & targetrho == 1)),
                      antipodal)
    targets <- targetrho[active]
    if (length(antipodal) && !any(targets < 0)) targets <- c(targets, -0.5)
    if (!length(targets)) targets <- 0
    fit <- anySim::NatafInvD(targets, fx, fy, paramlistfx, paramlistfy,
                              NatafIntMethod = "Hermite", ...)
    equivalent <- targetrho
    equivalent[active] <- fit$rzEq[seq_along(active)]
    if (length(antipodal)) fit$dfnataf$rx[fit$dfnataf$rz == -1] <- -1
    maximum <- if (identical_margins) 1 else fit$rxRange[2L]
    return(list(dfnataf = fit$dfnataf, rzEq = equivalent, rxmax = maximum))
  }
  if (!is_whole_number(polydeg, -4) || !is_whole_number(NoEval, 2) ||
      polydeg >= NoEval) {
    stop("NoEval must be an integer of at least 2 and polydeg an integer from -4 to NoEval - 1.")
  }
  rmin <- if (any(targetrho < 0, na.rm = TRUE)) -1 else 0
  rmax <- if (rmin == 0 || any(targetrho > 0, na.rm = TRUE)) 1 else 0
  rz <- sort(unique(c(0, seq(rmin, rmax, length.out = NoEval))))
  evaluation_grid <- sort(unique(c(rz, 1)))
  rx <- switch(method,
    GH = NatafGH(evaluation_grid, fx, fy, paramlistfx, paramlistfy, ...),
    MC = anySim::NatafMC(evaluation_grid, fx, fy, paramlistfx, paramlistfy, ...),
    Int = {
      endpoints <- abs(evaluation_grid) == 1
      values <- evaluation_grid
      values[endpoints] <- NatafGH(evaluation_grid[endpoints], fx, fy,
                                   paramlistfx, paramlistfy)
      values[!endpoints] <- anySim::NatafInt(evaluation_grid[!endpoints], fx, fy,
                                            paramlistfx, paramlistfy, ...)
      values
    }
  )
  if (any(!is.finite(rx))) {
    stop("The Nataf calibration produced non-finite correlations. Check the marginal distributions.")
  }
  rxmax <- min(1, rx[length(rx)])
  rx <- rx[match(rz, evaluation_grid)]
  rx[rz == 0] <- 0
  if (abs(rxmax - 1) < 16 * .Machine$double.eps) {
    rxmax <- 1
    rx[rz == 1] <- 1
  }
  rx[rz == -1 & abs(rx + 1) <= 1e-12] <- -1
  dfnataf <- data.frame(rz = rz, rx = rx)
  if (polydeg > 0 || rmin < 0) {
    x <- rz
    y <- cummax(rx)
    if (polydeg > 0) {
      grid <- sort(unique(c(0, seq(rmin, rmax, by = 0.0002))))
      fitted <- pracma::polyval(pracma::polyfit(rz, rx, polydeg), grid)
      anchors <- match(c(rmin, 0, rmax), grid)
      fitted[anchors] <- rx[match(c(rmin, 0, rmax), rz)]
      if (all(diff(fitted) >= 0)) {
        x <- grid
        y <- fitted
      }
    }
    if (length(unique(y)) < 2L) {
      stop("The Nataf calibration did not produce a usable correlation range.")
    }
    rzEq <- approx(y, x, targetrho, ties = mean)$y
    rzEq[which(targetrho == 0)] <- 0
    rzEq[which(targetrho == rxmax & rmax == 1)] <- 1
    return(list(dfnataf = dfnataf, rzEq = rzEq, rxmax = rxmax))
  }

  if (rxmax <= 0) stop("The Nataf calibration did not produce a positive correlation range.")
  if (polydeg == 0) {
    DE=DEoptim::DEoptim(fn = TwoParfunObj, lower = c(0.0001,0.0001),upper = c(1000, 100),
                        rx=rx, rz=rz, rmax=rxmax,
                        control = DEoptim::DEoptim.control(trace = 0,NP=30,itermax =1000))

    b=DE$optim$bestmem[1]
    c=DE$optim$bestmem[2]
    targetrho=ifelse(targetrho>rxmax,NA,targetrho)
    rzEq=TwoParfun(b, c, rx=targetrho, rmax = rxmax)

  }else if (polydeg==-1) {

    DE=DEoptim::DEoptim(fn = TwoParfun2Obj, lower = c(0.000001, 0.000001),upper = c(10000, 100),
                        rx=rx, rz=rz, rmax=rxmax,
                        control = DEoptim::DEoptim.control(trace = 0, NP=30, itermax = 1000))

    b=DE$optim$bestmem[1]
    k=DE$optim$bestmem[2]

    targetrho=ifelse(targetrho>rxmax,NA,targetrho)
    rzEq=TwoParfun2(b, k, rx=targetrho, rmax = rxmax)

  }else if (polydeg==-2) {

    DE=DEoptim::DEoptim(fn = ThreeParfunObj, lower = c(0.0001, 0.0001, 0.0001),upper = c(10000, 100, 100),
                        rx=rx, rz=rz, rmax=rxmax,
                        control = DEoptim::DEoptim.control(trace = 0, NP=60, itermax = 1000))

    b=DE$optim$bestmem[1]
    c=DE$optim$bestmem[2]
    k=DE$optim$bestmem[3]

    targetrho=ifelse(targetrho>rxmax,NA,targetrho)
    rzEq=ThreeParfun(b, c, k, rx=targetrho, rmax = rxmax)

  }else if (polydeg==-3) {

    DE=DEoptim::DEoptim(fn = TwoParfun2ObjInv, lower = c(0.0001, 0.0001),upper = c(1000, 100),
                        rx=rx, rz=rz, rmax=rxmax,
                        control = DEoptim::DEoptim.control(trace = 0, NP=60, itermax = 1000))

    b=DE$optim$bestmem[1]
    c=DE$optim$bestmem[2]


    targetrho=ifelse(targetrho>rxmax,NA,targetrho)
    rzEq=TwoParfun2(b, c, rx=targetrho, rmax = rxmax)

  } else if (polydeg==-4) {

    DE=DEoptim::DEoptim(fn = ThreeParfunObjInv, lower = c(0.0001, 0.0001, 0.0001),upper = c(1000, 100, 100),
                        rx=rx, rz=rz, rmax=rxmax,
                        control = DEoptim::DEoptim.control(trace = 0, NP=60, itermax = 1000))

    b=DE$optim$bestmem[1]
    c=DE$optim$bestmem[2]
    k=DE$optim$bestmem[3]

    targetrho=ifelse(targetrho>rxmax,NA,targetrho)
    rzEq=ThreeParfun(b, c, k, rx=targetrho, rmax = rxmax)
  }

  list(dfnataf = dfnataf, rzEq = as.vector(rzEq), fitpars = DE$optim$bestmem, rxmax = rxmax)
}

normal_marginal <- function(quantile, params) {
  if (!identical(quantile, qnorm) && !identical(quantile, "qnorm")) return(FALSE)
  if (!is.list(params)) return(FALSE)
  if (!length(params)) return(TRUE)
  args <- names(params)
  length(args) == length(params) && !anyDuplicated(args) &&
    all(args %in% c("mean", "sd")) &&
    all(vapply(params, function(x) is.numeric(x) && length(x) == 1L &&
      is.finite(x), logical(1L))) &&
    (is.null(params$sd) || params$sd > 0)
}

TwoParfun<-function(b,c,rx,rmax=1){
  if (c == 1) return(log1p(b * rx) / log1p(b * rmax))
  expm1((1 - c) * log1p(b * rx)) / expm1((1 - c) * log1p(b * rmax))
}

TwoParfunInv<-function(b,c,rz,rmax=1){
  rx=(-((1 - ((1 - (1 + b* rmax)^(1 - c))* (1/(1 - (1 + b* rmax)^(1 - c)) - rz))^(1/(1 - c)))/b))
  # TO-DO
  return(rx)
}

TwoParfunObj<-function(par,rz,rx,rmax=1){
  b=par[1];  c=par[2];
  rzhat=TwoParfun(b = b, c = c,rx = rx,rmax = rmax)

  SSE=sum((rz-rzhat)^2)
  SSE=ifelse(is.nan(SSE),10^6,SSE)
  return(SSE)
}

TwoParfun2<-function(b,c,rx,rmax=1){

  # rzhat=(-1 + (1 + b*rx)^(c))/(-1 + (1 + b*rmax)^(c))
  rzhat=(1 - (1 + b*rx)^(c))/(1 - (1 + b*rmax)^(c)) #lomax
  return(rzhat)
}

TwoParfun2Inv<-function(b,c,rz,rmax=1){

  # rx=((-1 + (1 + (-1 + (1 + b* rmax)^c) *rz)^(1/c))/b)
  rx=(-1 + (1 + (-1 + (1 + b* rmax)^c)* rz)^(1/c))/b #lomax
  return(rx)
}

TwoParfun2Obj<-function(par,rz,rx,rmax=1){
  b=par[1]; c=par[2]
  rzhat=TwoParfun2(b = b, c = c, rx = rx, rmax = rmax)

  SSE=sum((rz-rzhat)^2)
  SSE=ifelse(is.nan(SSE),10^6,SSE)
  return(SSE)
}

TwoParfun2ObjInv<-function(par,rz,rx,rmax=1){
  b=par[1]; c=par[2]
  rxhat=TwoParfun2Inv(b = b, c = c, rz = rz, rmax = rmax)

  SSE=sum((rx-rxhat)^2)
  SSE=ifelse(is.nan(SSE),10^6,SSE)
  return(SSE)
}


ThreeParfun<-function(b,c,k,rx,rmax=1){

  rzhat=(-1 + (1 + b*rx^k)^(c))/(-1 + (1 + b*rmax^k)^(c))
  return(rzhat)
}

ThreeParfunInv<-function(b,c,k,rz,rmax=1){

  rx=((-1 + (1 + (-1 + (1 + b * rmax^k)^c) * rz)^(1/c))/b)^(1/k)
  return(rx)
}

ThreeParfunObj<-function(par,rz,rx,rmax=1){
  b=par[1];  c=par[2]; k=par[3]
  rzhat=ThreeParfun(b = b, c = c, k = k, rx = rx, rmax = rmax)

  SSE=sum((rz-rzhat)^2)
  SSE=ifelse(is.nan(SSE),10^6,SSE)
  return(SSE)
}

ThreeParfunObjInv<-function(par,rz,rx,rmax=1){
  b=par[1];  c=par[2]; k=par[3]
  rxhat=ThreeParfunInv(b = b, c = c, k = k, rz = rz, rmax = rmax)

  SSE=sum((rx-rxhat)^2)
  SSE=ifelse(is.nan(SSE),10^6,SSE)
  return(SSE)
}

# fx=fy='qzi'
# pfx=list(Distr=qgamma, p0=0.97, shape=0.01, scale=1)
# pfy=list(Distr=qgamma, p0=0.97, shape=0.01, scale=1)
# rhoz=seq(from=-1, to=1 , length.out = 21)
# rhox=NatafInt(rho = rhoz, fx = fx, fy = fy, paramlistfx = pfx, paramlistfy = pfy)
# plot(rhox,rhoz, col='red', pch=19); abline(0,1)
#
# rhotarget=seq(from=-1, to=1 , by=0.01)
# req=NatafInvD(targetrho = rhotarget, fx = fx, fy = fy, paramlistfx = pfx, paramlistfy = pfy,
#               NatafIntMethod = 'GH', polydeg=8, NoEval = 51)
# lines(rhotarget, req$rzEq, col='blue', lwd=2);
#
# req=NatafInvD(targetrho = rhotarget, fx = fx, fy = fy, paramlistfx = pfx, paramlistfy = pfy,
#              NatafIntMethod = 'GH', polydeg=-3, NoEval = 9)
# plot(rhoz,rhox, col='red', pch=19); abline(0,1)
# points(req$rzEq,rhotarget, col='green')




