
# build models equations. provide specs and complementary functions

## Parameters in estimation order, shared by data selection and model fitting
ur_parameter_spec <- function(family, parameterization, phases, fixA) {
  dFree <- is.null(ur_family(family)$lambda)
  if (phases == 1L) {
    naturalNames <- c(if (!fixA) c(logA = "A"), logK = "K",
      if (parameterization == "Ti") c(Ti = "Ti") else c(eta0 = "W0"),
      if (dFree) c(lambda = "d"))
  } else {
    naturalNames <- c(if (fixA) c(etaA1 = "A1") else c(logA1 = "A1"),
      logK1 = "K1", if (parameterization == "Ti") c(Ti1 = "Ti1") else c(eta0 = "W0"),
      if (dFree) c(lambda1 = "d1"), if (!fixA) c(logA2 = "A2"), logK2 = "K2",
      logDeltaTi = if (parameterization == "Ti") "Ti2" else "deltaTi",
      if (dFree) c(lambda2 = "d2"))
  }
  randomScale <- setNames(rep("lognormal", length(naturalNames)), names(naturalNames))
  randomScale[names(randomScale) %in% c("Ti", "Ti1")] <- "identity"
  randomScale[naturalNames %in% c("W0", "Ti2") | names(randomScale) == "etaA1"] <- "delta"
  list(naturalNames = naturalNames, randomScale = randomScale)
}


## A blank asymptote field leaves the final asymptote free
ur_fixed_asymptote <- function(fixValue) {
  if (is.null(fixValue) || !nzchar(trimws(fixValue)))
    return(NULL)
  fixValue <- suppressWarnings(as.numeric(fixValue))
  if (!is.finite(fixValue) || fixValue <= 0)
    stop("The fixed asymptote must be a positive number", call. = FALSE)
  fixValue
}


## Select the Unified-Richards specification by number of phases
spec_urichards <- function(
    t,
    y,
    family = "richards",
    parameterization = "Ti",
    phases = 1L,
    fixValue = NULL
) {
  if (!parameterization %in% c("Ti", "W0"))
    stop("Unsupported growth parameterization: ", parameterization, call. = FALSE)
  if (identical(phases, 1L))
    return(spec_urichards_single(t, y, family, parameterization, fixValue))
  if (identical(phases, 2L))
    return(spec_urichards_double(t, y, family, parameterization, fixValue))
  stop("Unsupported number of growth phases: ", phases, call. = FALSE)
}


## Single U-Richards - Tjørve and Tjørve, 2010 (Eq. 9)
spec_urichards_single <- function(t, y, family, parameterization, fixValue) {
  fam <- ur_family(family)
  
  lambdaFixed <- fam$lambda
  dFree <- is.null(lambdaFixed)
  
  ### Order observations
  ord <- order(t)
  t <- t[ord]
  y <- y[ord]
  
  
  ### Initial asymptote
  fixValue <- ur_fixed_asymptote(fixValue)
  fixA <- !is.null(fixValue)
  A0 <- if (fixA) fixValue else max(y, na.rm = TRUE) * 1.10
  
  
  ### Initial inflection time
  ss <- smooth.spline(t, y)
  
  dy <- predict(ss, x = t, deriv = 1)$y
  
  iMax <- which.max(dy)
  
  Ti0 <- t[iMax]
  
  
  ### Initial relative growth rate
  K0 <- max(max(dy, na.rm = TRUE) / A0, 1e-4)
  
  
  ### Initial shape parameter
  lambda0 <- if (is.null(lambdaFixed)) {
    0
  } else {
    lambdaFixed
  }
  d0 <- exp(lambda0)
  
  
  ### Project the first observed response back to t = 0
  p0 <- pgm_R(lambda0, 1)
  c0 <- K0 * exp(lambda0) / p0
  
  rhoFirst <- y[1] / A0
  rhoFirst <- min(max(rhoFirst, 1e-8), 1 - 1e-8)
  hFirst <- ur_h(lambda0, rhoFirst)
  h00 <- hFirst * exp(c0 * t[1])
  
  a0 <- expm1(lambda0)
  
  if (a0 < 0) {
    hmax <- -1 / a0
    
    h00 <- min(h00, hmax * (1 - 1e-8))
  }
  
  rho0 <- pgm_R(lambda0, h00)
  rho0 <- min(max(rho0, 1e-8), 1 - 1e-8)
  
  W00 <- A0 * rho0
  eta00 <- qlogis(rho0)
  
  ### Model expression in natural parameterization
  ANat <- if (fixA) fixValue else quote(A)
  lambdaNat <- if (dFree) quote(log(d)) else lambdaFixed
  
  if (parameterization == "Ti") {
    rhsNat <- bquote(
      ur_value(
        t,
        .(ANat),
        K,
        .(lambdaNat),
        "Ti",
        Ti = Ti
      )
    )
  } else {
    rhsNat <- bquote(
      ur_value(
        t,
        .(ANat),
        K,
        .(lambdaNat),
        "W0",
        rho = W0 / .(ANat)
      )
    )
  }
  mexpr <- as.expression(rhsNat)
  
  ### Initial values for transformed fit
  if (parameterization == "Ti") {
    tparinit <- list(logA = log(A0), logK = log(K0), Ti = Ti0)
  } else {
    tparinit <- list(logA = log(A0), logK = log(K0), eta0 = eta00)
  }
  if (is.null(lambdaFixed)) {
    tparinit$lambda <- lambda0
  }
  
  ### Transformed parameters restrictions
  tparlower <- setNames(rep(-Inf, length(tparinit)), names(tparinit))
  tparupper <- setNames(rep(Inf, length(tparinit)), names(tparinit))
  
  if ("logA" %in% names(tparinit)) {
    tparlower["logA"] <- log(max(y, na.rm = TRUE))
    tparupper["logA"] <- log(max(y, na.rm = TRUE) * 10)
  }
  tparlower["logK"] <- log(1e-8)
  
  if ("Ti" %in% names(tparinit)) {
    tparlower["Ti"] <- min(t, na.rm = TRUE)
    tparupper["Ti"] <- max(t, na.rm = TRUE)
  }
  
  if (fixA) {
    tparinit$logA <- NULL
    tparlower <- tparlower[names(tparlower) != "logA"]
    tparupper <- tparupper[names(tparupper) != "logA"]
  }
  
  ### Transformed formula
  AFit <- if (fixA) fixValue else quote(exp(logA))
  
  ## Richards: lambda is estimated
  if (dFree) {
    if (parameterization == "Ti") {
      rhsFit <- bquote(
        .(AFit) *
          ifelse(
            (lambda + 0 * t) == 0,
            ## Gompertz limit
            exp(
              -exp(
                -exp(logK + 1) *
                  (t - Ti)
              )
            ),
            ## Richards, lambda != 0
            exp(
              -log1p(
                exp(
                  -exp(logK) *
                    (t - Ti) *
                    exp(
                      lambda +
                        lambda / expm1(lambda)
                    )
                ) *
                  expm1(lambda)
              ) /
                expm1(lambda)
            )
          )
      )
    } else {
      rhsFit <- bquote(
        .(AFit) *
          ifelse(
            (lambda + 0 * t) == 0,
            ## Gompertz W0 limit
            exp(
              -log1p(exp(-eta0)) *
                exp(
                  -exp(logK + 1) * t
                )
            ),
            ## Richards W0, lambda != 0
            exp(
              -log1p(
                expm1(
                  expm1(lambda) *
                    log1p(exp(-eta0))
                ) *
                  exp(
                    -exp(logK) *
                      t *
                      exp(
                        lambda +
                          lambda / expm1(lambda)
                      )
                  )
              ) /
                expm1(lambda)
            )
          )
      )
    }
  ## Gompertz: lambda = 0 fixed
  } else if (lambdaFixed == 0) {
    if (parameterization == "Ti") {
      rhsFit <- bquote(
        .(AFit) *
          exp(
            -exp(
              -exp(logK + 1) *
                (t - Ti)
            )
          )
      )
    } else {
      rhsFit <- bquote(
        .(AFit) *
          exp(
            -log1p(exp(-eta0)) *
              exp(
                -exp(logK + 1) * t
              )
          )
      )
    }
  ## Logistic / von Bertalanffy: lambda fixed and nonzero
  } else {
    aFixed <- expm1(lambdaFixed)
    cFactorFixed <- exp(lambdaFixed + lambdaFixed / aFixed)
    if (parameterization == "Ti") {
      rhsFit <- bquote(
        .(AFit) *
          exp(
            -log1p(
              .(aFixed) *
                exp(
                  -exp(logK) *
                    (t - Ti) *
                    .(cFactorFixed)
                )
            ) /
              .(aFixed)
          )
      )
    } else {
      rhsFit <- bquote(
        .(AFit) *
          exp(
            -log1p(
              expm1(
                .(aFixed) *
                  log1p(exp(-eta0))
              ) *
                exp(
                  -exp(logK) *
                    t *
                    .(cFactorFixed)
                )
            ) /
              .(aFixed)
          )
      )
    }
  }
  mformula <- as.formula(call("~", quote(y), rhsFit), env = environment())
  
  
  ### Back-transformation of transformed coef.s
  backtransform <- function(coef) {
    
    A <- if (fixA) fixValue else exp(unname(coef["logA"]))
    K <- exp(unname(coef["logK"]))
    
    out <- numeric()
    if (!fixA) out["A"] <- A
    out["K"] <- K
    
    if (parameterization == "Ti") {
      out["Ti"] <- unname(coef["Ti"])
    } else {
      rho <- plogis(unname(coef["eta0"]))
      out["W0"] <- A * rho
    }
    
    if (dFree) out["d"] <- exp(unname(coef["lambda"]))
    
    out
  }
  
  jacobian <- function(coef) {
    
    betaOriginal <- backtransform(coef)
    
    J <- matrix(
      0,
      nrow = length(betaOriginal),
      ncol = length(coef),
      dimnames = list(
        names(betaOriginal),
        names(coef)
      )
    )
    
    if (!fixA) J["A", "logA"] <- betaOriginal["A"]
    
    J["K", "logK"] <- betaOriginal["K"]
    
    if (parameterization == "Ti") {
      J["Ti", "Ti"] <- 1
    } else {
      A <- if (fixA) fixValue else betaOriginal["A"]
      rho <- plogis(unname(coef["eta0"]))
      if (!fixA)  J["W0", "logA"] <- betaOriginal["W0"]
      J["W0", "eta0"] <- A * rho * (1 - rho)
    }
    
    if (dFree) J["d", "lambda"] <- betaOriginal["d"]
    
    J
  }
  
  
  meta <- ur_parameter_spec(family, parameterization, 1L, fixA)
  stopifnot(identical(names(tparinit), names(meta$naturalNames)))
  list(
    mname = fam$name,
    family = family,
    phases = 1L,
    parameterization = parameterization,
    mexpr = mexpr,
    mformula = mformula,
    tparinit = tparinit,
    tparlower = tparlower,
    tparupper = tparupper,
    naturalNames = meta$naturalNames,
    randomScale = meta$randomScale,
    backtransform = backtransform,
    jacobian = jacobian
  )
}


## Double U-Richards with component amplitudes and ordered inflection times
spec_urichards_double <- function(t, y, family, parameterization, fixValue) {
  fam <- ur_family(family)
  dFree <- is.null(fam$lambda)
  fixValue <- ur_fixed_asymptote(fixValue)
  fixA <- !is.null(fixValue)
  meta <- ur_parameter_spec(family, parameterization, 2L, fixA)
  if (length(unique(t)) < length(meta$naturalNames))
    stop("Double requires at least one distinct time per estimated parameter.", call. = FALSE)
  if (any(!is.finite(t)) || any(!is.finite(y)) || (!fixA && max(y) <= 0))
    stop("Double requires finite observations and a positive final asymptote.", call. = FALSE)

  ### Start from two peaks of the smoothed growth rate when visible
  span <- range(t)
  grid <- seq(span[1L], span[2L], length.out = 200L)
  smooth <- smooth.spline(t, y)
  rate <- predict(smooth, grid, deriv = 1)$y
  mid <- seq.int(2L, length(grid) - 1L)
  peaks <- mid[rate[mid] >= rate[mid - 1L] & rate[mid] > rate[mid + 1L] & rate[mid] > 0]
  if (length(peaks) >= 2L) {
    peaks <- sort(peaks[order(rate[peaks], decreasing = TRUE)[1:2]])
    between <- seq.int(peaks[1L], peaks[2L])
    valley <- grid[between[which.min(rate[between])]]
  } else {
    peaks <- round(c(1 / 3, 2 / 3) * (length(grid) - 1L)) + 1L
    valley <- mean(span)
  }

  ### The valley response estimates the share of the first phase
  A0 <- if (fixA) fixValue else max(y) * 1.10
  share <- min(max(predict(smooth, valley)$y / A0, 0.05), 0.95)
  A <- A0 * c(share, 1 - share)
  K <- pmax(rate[peaks] / A, 1e-4)
  Ti <- grid[peaks]
  lambda0 <- if (dFree) 0 else fam$lambda
  rho0 <- sum(A * c(ur_double_component(0, K[1L], lambda0, Ti[1L]),
    ur_double_component(0, K[2L], lambda0, Ti[2L]))) / A0
  eta0 <- qlogis(min(max(rho0, 1e-12), 1 - 1e-12))

  start <- c(if (fixA) c(etaA1 = qlogis(share)) else c(logA1 = log(A[1L]), logA2 = log(A[2L])),
    logK1 = log(K[1L]), logK2 = log(K[2L]),
    if (parameterization == "Ti") c(Ti1 = Ti[1L]) else c(eta0 = eta0),
    logDeltaTi = log(diff(Ti)), if (dFree) c(lambda1 = lambda0, lambda2 = lambda0))
  tparinit <- as.list(start[names(meta$naturalNames)])

  ### Build the formula from mathematical operations accepted by jamovi
  A1Fit <- if (fixA) bquote(.(fixValue) * .(ur_logistic_expr(quote(etaA1)))) else quote(exp(logA1))
  A2Fit <- if (fixA) bquote(.(fixValue) * .(ur_logistic_expr(quote(-etaA1)))) else quote(exp(logA2))
  lambda1Fit <- if (dFree) quote(lambda1) else fam$lambda
  lambda2Fit <- if (dFree) quote(lambda2) else fam$lambda
  fitExpr <- ur_double_fit_expr(A1Fit, A2Fit, lambda1Fit, lambda2Fit, parameterization)
  mformula <- as.formula(call("~", quote(y), fitExpr$rhs), env = environment())

  backtransform <- function(coef) {
    A1 <- if (fixA) fixValue * plogis(coef[["etaA1"]]) else exp(coef[["logA1"]])
    A2 <- if (fixA) fixValue * plogis(-coef[["etaA1"]]) else exp(coef[["logA2"]])
    deltaTi <- exp(coef[["logDeltaTi"]])
    c(A1 = A1, K1 = exp(coef[["logK1"]]),
      if (dFree) c(d1 = exp(coef[["lambda1"]])), A2 = A2, K2 = exp(coef[["logK2"]]),
      if (dFree) c(d2 = exp(coef[["lambda2"]])),
      if (parameterization == "Ti") c(Ti1 = coef[["Ti1"]], Ti2 = coef[["Ti1"]] + deltaTi)
      else c(W0 = (A1 + A2) * ur_double_fraction(plogis(coef[["eta0"]])), deltaTi = deltaTi))
  }

  jacobian <- function(coef) {
    beta <- backtransform(coef)
    J <- matrix(0, length(beta), length(coef), dimnames = list(names(beta), names(coef)))
    for (p in names(meta$randomScale)[meta$randomScale == "lognormal"])
      J[meta$naturalNames[[p]], p] <- beta[[meta$naturalNames[[p]]]]
    if (fixA) {
      J["A1", "etaA1"] <- beta[["A1"]] * plogis(-coef[["etaA1"]])
      J["A2", "etaA1"] <- -J["A1", "etaA1"]
    }
    if (parameterization == "Ti") {
      J[c("Ti1", "Ti2"), "Ti1"] <- 1
      J["Ti2", "logDeltaTi"] <- exp(coef[["logDeltaTi"]])
    } else {
      if (!fixA) {
        rho <- beta[["W0"]] / (beta[["A1"]] + beta[["A2"]])
        J["W0", c("logA1", "logA2")] <- rho * beta[c("A1", "A2")]
      }
      J["W0", "eta0"] <- beta[["W0"]] * plogis(-coef[["eta0"]])
    }
    J
  }

  list(mname = fam$name, family = family, phases = 2L, parameterization = parameterization,
    mformula = mformula, fitWork = fitExpr$work, tparinit = tparinit, naturalNames = meta$naturalNames,
    randomScale = meta$randomScale, backtransform = backtransform, jacobian = jacobian)
}

