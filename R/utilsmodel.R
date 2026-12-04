
# additional functions and helpers for models specifications in specsmodel.R

## switch options name by model spec function
get_model_spec <- function(
    model,
    t,
    y,
    parameterization = "Ti",
    double = FALSE,
    fixValue = NULL
) {
  
  if (!model %in% c(
    "richards",
    "gompertz",
    "logistic",
    "bertalanffy"
  ))
    stop("ERROR: Invalid model family")
  
  spec_urichards(
    t = t,
    y = y,
    family = model,
    parameterization = parameterization,
    phases = if (isTRUE(double)) 2L else 1L,
    fixValue = fixValue
  )
}


##
pgm_resolve_modeling <- function(
    modeling,
    deps,
    validate = TRUE
) {
  
  if (length(modeling) == 0L) {
    
    if (length(deps) == 0L)
      return(list())
    
    setupIds <- make.unique(
      paste0("setup_", make.names(deps))
    )
    
    return(Map(
      function(dep, setupId) {
        list(
          setupId = setupId,
          setupLabel = "M1",
          var = dep,
          model = "richards",
          errorVarType = "none",
          errorCorType = "none",
          fixValue = ""
        )
      },
      deps,
      setupIds
    ))
  }
  
  if (isTRUE(validate)) {
    
    setupVars <- vapply(
      modeling,
      function(setup) {
        
        if (is.null(setup$var) ||
            length(setup$var) != 1L ||
            is.na(setup$var) ||
            !nzchar(setup$var)) {
          
          jmvcore::reject(
            paste(
              "Each modeling setup must define exactly",
              "one dependent variable in 'var'"
            )
          )
        }
        
        as.character(setup$var)
      },
      character(1)
    )
    
    invalid <- setdiff(
      unique(setupVars),
      deps
    )
    
    if (length(invalid) > 0L) {
      jmvcore::reject(
        sprintf(
          paste(
            "Modeling setup refers to dependent variable(s)",
            "not listed in 'deps': %s"
          ),
          paste(invalid, collapse = ", ")
        )
      )
    }
  }
  
  modeling
}


## 
ur_family <- function(family) {
  
  switch(
    family,
    
    richards = list(
      name = "Richards",
      lambda = NULL
    ),
    
    gompertz = list(
      name = "Gompertz",
      lambda = 0
    ),
    
    logistic = list(
      name = "Logistic",
      lambda = log(2)
    ),
    
    bertalanffy = list(
      name = "von Bertalanffy",
      lambda = log(2 / 3)
    ),
    
    stop("Invalid U-Richards family")
  )
}


# Regular Richards core
pgm_R <- function(lambda, x) {
  u <- x * expm1(lambda)
  L <- ifelse(u == 0, 1, log1p(u) / u)
  exp(-x * L)
}


## Invert the normalized Richards response, including the Gompertz limit
ur_h <- function(lambda, rho) {
  ell <- -log(rho)
  u <- ell * expm1(lambda)
  q <- ifelse(u == 0, 1, expm1(u) / u)
  ell * q
}


## Compute the time-dependent argument in either location parameterization
ur_x <- function(
    t,
    K,
    lambda,
    parameterization,
    Ti = NULL,
    rho = NULL
) {
  
  a <- expm1(lambda)
  p <- pgm_R(lambda, 1)
  c <- K * exp(lambda) / p
  
  if (parameterization == "Ti") {
    x <- exp(-c * (t - Ti))
  } else {
    h0 <- ur_h(lambda, rho)
    x <- h0 * exp(-c * t)
  }
  
  list(x = x, a = a, c = c)
}


## Evaluate a single Unified-Richards curve
ur_value <- function(
    t,
    A,
    K,
    lambda,
    parameterization,
    Ti = NULL,
    rho = NULL
) {
  
  s <- ur_x(
    t = t,
    K = K,
    lambda = lambda,
    parameterization = parameterization,
    Ti = Ti,
    rho = rho
  )
  
  A * pgm_R(lambda, s$x)
}


## Evaluate derivatives for a single Unified-Richards curve
ur_derivatives <- function(
    t,
    A,
    K,
    lambda,
    parameterization,
    Ti = NULL,
    rho = NULL
) {
  
  s <- ur_x(
    t = t,
    K = K,
    lambda = lambda,
    parameterization = parameterization,
    Ti = Ti,
    rho = rho
  )
  
  x <- s$x
  a <- s$a
  c <- s$c
  
  W <- A * pgm_R(lambda, x)
  ur_derivative_terms(W, c * x / (1 + a * x), a, c)
}


## Recurrence in the relative growth rate v = W'/W, used for curve geometry
ur_derivative_terms <- function(W, v, a, c) {
  v1 <- v * (a * v - c)
  v2 <- (2 * a * v - c) * v1
  v3 <- 2 * a * v1^2 +
    (2 * a * v - c) * v2
  v4 <- 6 * a * v1 * v2 +
    (2 * a * v - c) * v3
  
  W1 <- W * v
  
  W2 <- W * (
    v^2 + v1
  )
  
  W3 <- W * (
    v^3 +
      3 * v * v1 +
      v2
  )
  
  W4 <- W * (
    v^4 +
      6 * v^2 * v1 +
      3 * v1^2 +
      4 * v * v2 +
      v3
  )
  
  W5 <- W * (
    v^5 +
      10 * v^3 * v1 +
      15 * v * v1^2 +
      10 * v^2 * v2 +
      10 * v1 * v2 +
      5 * v * v3 +
      v4
  )
  
  list(
    W = W,
    W1 = W1,
    W2 = W2,
    W3 = W3,
    W4 = W4,
    W5 = W5
  )
}


## Keep the fitted W0 fraction inside the numerically invertible interval
ur_double_fraction <- function(rho) {
  pmin(pmax(rho, .Machine$double.xmin), 1 - .Machine$double.eps)
}


ur_double_rate <- function(K, lambda) {
  exp(log(K) + lambda + ifelse(lambda == 0, 1, lambda / expm1(lambda)))
}


## These builders run outside the model; only their mathematical expressions are fitted
ur_logistic_expr <- function(eta) {
  bquote(exp(-pmax(-.(eta), 0)) / (1 + exp(-abs(.(eta)))))
}


ur_phase_fit_expr <- function(rate, a, offset) {
  x <- bquote(exp(pmin(.(rate) * .(offset), 690)))
  if (identical(a, 0)) return(bquote(exp(-.(x))))
  u <- bquote(.(x) * .(a))
  value <- bquote(exp(-log1p(pmax(.(u), -1)) / (.(a) + (.(a) == 0))))
  if (!is.numeric(a))
    value <- bquote(ifelse(.(a) + 0 * .(x) == 0, exp(-.(x)), .(value)))
  value
}


ur_quantile_fit_expr <- function(a, rate, ell) {
  if (identical(a, 0)) return(bquote(-log(.(ell)) / .(rate)))
  h <- bquote(ifelse(.(a) == 0, .(ell), expm1(.(a) * .(ell)) / (.(a) + (.(a) == 0))))
  bquote(-log(.(h)) / .(rate))
}


## Each step of the W0 bisection consists only of local mathematical assignments.
## The two phase quantiles bracket the requested fraction of the final asymptote.
ur_origin_fit_expr <- function(A1, A2, rate1, rate2, a1, a2, gap) {
  rho <- bquote(pmin(pmax(.(ur_logistic_expr(quote(eta0))), .(.Machine$double.xmin)),
    1 - .(.Machine$double.eps)))
  rate1Expr <- rate1
  rate2Expr <- rate2
  rate1 <- quote(.pgmRate1)
  rate2 <- quote(.pgmRate2)
  quantile1 <- ur_quantile_fit_expr(a1, rate1, quote(.pgmEll))
  quantile2 <- ur_quantile_fit_expr(a2, rate2, quote(.pgmEll))
  value1 <- ur_phase_fit_expr(rate1, a1, quote(-.pgmMid))
  value2 <- ur_phase_fit_expr(rate2, a2, bquote(.(gap) - .pgmMid))
  setup <- list(
    bquote(.pgmRate1 <- .(rate1Expr)), bquote(.pgmRate2 <- .(rate2Expr)),
    bquote(.pgmA1 <- .(A1)), bquote(.pgmA2 <- .(A2)), bquote(.pgmRho <- .(rho)),
    quote(.pgmEll <- -log(.pgmRho)),
    bquote(.pgmQ1 <- .(quantile1)), bquote(.pgmQ2 <- .(gap) + .(quantile2)),
    quote(.pgmLower <- pmin(.pgmQ1, .pgmQ2)), quote(.pgmUpper <- pmax(.pgmQ1, .pgmQ2))
  )
  step <- list(
    quote(.pgmMid <- .pgmLower / 2 + .pgmUpper / 2),
    bquote(.pgmBelow <- (.pgmA1 * .(value1) + .pgmA2 * .(value2)) / (.pgmA1 + .pgmA2) < .pgmRho),
    quote(.pgmLower <- ifelse(.pgmBelow, .pgmMid, .pgmLower)),
    quote(.pgmUpper <- ifelse(.pgmBelow, .pgmUpper, .pgmMid))
  )
  offset <- quote(-t - (.pgmLower / 2 + .pgmUpper / 2))
  first <- ur_phase_fit_expr(rate1, a1, offset)
  second <- ur_phase_fit_expr(rate2, a2, bquote(.(offset) + .(gap)))
  value <- bquote(.pgmA1 * .(first) + .pgmA2 * .(second))
  steps <- c(setup, rep(step, 60L))
  list(rhs = as.call(c(list(as.name("{")), steps, list(value))),
    work = unique(vapply(c(setup, step), function(x) as.character(x[[2L]]), character(1))))
}


ur_double_fit_expr <- function(A1, A2, lambda1, lambda2, parameterization) {
  rate <- function(logK, lambda, a) {
    if (is.numeric(lambda)) return(bquote(exp(.(logK)) * .(ur_double_rate(1, lambda))))
    bquote(exp(.(logK) + .(lambda) + ifelse(.(a) == 0, 1, .(lambda) / (.(a) + (.(a) == 0)))))
  }
  a1 <- if (is.numeric(lambda1)) expm1(lambda1) else bquote(expm1(.(lambda1)))
  a2 <- if (is.numeric(lambda2)) expm1(lambda2) else bquote(expm1(.(lambda2)))
  rate1 <- rate(quote(logK1), lambda1, a1)
  rate2 <- rate(quote(logK2), lambda2, a2)
  gap <- quote(exp(logDeltaTi))
  if (parameterization == "W0")
    return(ur_origin_fit_expr(A1, A2, rate1, rate2, a1, a2, gap))
  offset <- quote(Ti1 - t)
  phase1 <- ur_phase_fit_expr(rate1, a1, offset)
  phase2 <- ur_phase_fit_expr(rate2, a2, bquote(.(offset) + .(gap)))
  list(rhs = bquote(.(A1) * .(phase1) + .(A2) * .(phase2)))
}


## On the finite-origin side (d < 1), a component contributes zero before its start
ur_double_shape <- function(logX, a) {
  a <- rep_len(a, length(logX))
  logW <- -exp(logX)
  logBase <- numeric(length(logX))

  positive <- which(a > 0)
  z <- logX[positive] + log(a[positive])
  logBase[positive] <- pmax(0, z) + log1p(exp(-abs(z)))
  logW[positive] <- -logBase[positive] / a[positive]

  negative <- which(a < 0)
  z <- logX[negative] + log(-a[negative])
  active <- which(z < 0)
  inside <- negative[active]
  u <- z[active]
  logBase[inside] <- ifelse(u < -log(2), log1p(-exp(u)), log(-expm1(u)))
  logW[inside] <- -logBase[inside] / a[inside]
  outside <- negative[which(z >= 0)]
  logW[outside] <- -Inf
  list(logW = logW, logBase = logBase, join = negative[which(z == 0)])
}


ur_double_component <- function(t, K, lambda, Ti, derivatives = FALSE) {
  rate <- ur_double_rate(K, lambda)
  logX <- -rate * (t - Ti)
  a <- expm1(lambda)
  z <- ur_double_shape(logX, a)
  W <- exp(z$logW)
  if (!derivatives)
    return(W)

  v <- rep(NA_real_, length(W))
  active <- which(W > 0)
  v[active] <- rep_len(rate, length(W))[active] * exp(logX[active] - z$logBase[active])
  v[which(W == 0)] <- 0
  out <- ur_derivative_terms(W, v, a, rate)
  for (key in c("W2", "W3", "W4", "W5"))
    out[[key]][z$join] <- NA_real_
  out
}


## Locate t = 0 on a curve whose first component inflects at zero
ur_double_origin <- function(rho, A1, K1, lambda1, A2, K2, lambda2, deltaTi) {
  rho <- ur_double_fraction(rho)
  rate1 <- ur_double_rate(K1, lambda1)
  rate2 <- ur_double_rate(K2, lambda2)
  share1 <- A1 / (A1 + A2)
  share2 <- A2 / (A1 + A2)

  ## The total reaches rho between the two times the components reach rho
  q1 <- -log(ur_h(lambda1, rho)) / rate1
  q2 <- deltaTi - log(ur_h(lambda2, rho)) / rate2
  n <- max(length(q1), length(q2), length(share1))
  q1 <- rep_len(q1, n)
  q2 <- rep_len(q2, n)
  lower <- pmin(q1, q2)
  upper <- pmax(q1, q2)
  a1 <- expm1(lambda1)
  a2 <- expm1(lambda2)

  ## Vectorized bisection also covers parameters that vary across observations
  for (i in seq_len(60L)) {
    middle <- lower / 2 + upper / 2
    if (all(middle == lower | middle == upper, na.rm = TRUE))
      break
    f1 <- exp(ur_double_shape(-rate1 * middle, a1)$logW)
    f2 <- exp(ur_double_shape(-rate2 * (middle - deltaTi), a2)$logW)
    below <- share1 * f1 + share2 * f2 < rho
    lower <- ifelse(below, middle, lower)
    upper <- ifelse(below, upper, middle)
  }
  lower / 2 + upper / 2
}


ur_derivative_functions <- function(
    beta,
    family,
    parameterization,
    fixValue = NULL,
    phases = 1L
) {
  if (phases == 2L)
    return(ur_double_derivative_functions(beta, family, parameterization))
  
  if ("A" %in% names(beta)) {
    
    A <- unname(beta["A"])
    
  } else {
    
    A <- suppressWarnings(
      as.numeric(fixValue)
    )
  }
  
  K <- unname(
    beta["K"]
  )
  
  lambda <- if ("d" %in% names(beta))
    log(unname(beta["d"]))
  else
    ur_family(family)$lambda
  
  Ti <- if (parameterization == "Ti")
    unname(beta["Ti"])
  else
    NULL
  
  rho <- if (parameterization == "W0")
    unname(beta["W0"]) / A
  else
    NULL
  
  
  calc <- function(t) {
    
    ur_derivatives(
      t = t,
      A = A,
      K = K,
      lambda = lambda,
      parameterization = parameterization,
      Ti = Ti,
      rho = rho
    )
  }
  ur_derivative_outputs(calc)
}


## Sum the component derivatives before calculating nonlinear functions such as OGF
ur_double_derivative_functions <- function(beta, family, parameterization) {
  lambda <- ur_family(family)$lambda
  lambda1 <- if (is.null(lambda)) log(beta[["d1"]]) else lambda
  lambda2 <- if (is.null(lambda)) log(beta[["d2"]]) else lambda
  A1 <- beta[["A1"]]
  A2 <- beta[["A2"]]
  K1 <- beta[["K1"]]
  K2 <- beta[["K2"]]
  if (parameterization == "Ti") {
    Ti1 <- beta[["Ti1"]]
    Ti2 <- beta[["Ti2"]]
  } else {
    deltaTi <- beta[["deltaTi"]]
    Ti1 <- -ur_double_origin(beta[["W0"]] / (A1 + A2), A1, K1, lambda1,
      A2, K2, lambda2, deltaTi)
    Ti2 <- Ti1 + deltaTi
  }

  calc <- function(t) {
    z1 <- ur_double_component(t, K1, lambda1, Ti1, derivatives = TRUE)
    z2 <- ur_double_component(t, K2, lambda2, Ti2, derivatives = TRUE)
    Map(function(u, v) A1 * u + A2 * v, z1, z2)
  }
  Wderivs <- ur_derivative_outputs(calc)
  Wderivs$W <- function(t)
    A1 * ur_double_component(t, K1, lambda1, Ti1) + A2 * ur_double_component(t, K2, lambda2, Ti2)
  Wderivs$phaseTimes <- c(Ti1, Ti2)
  lambda <- c(lambda1, lambda2)
  finiteOrigin <- lambda < 0
  Wderivs$joins <- Wderivs$phaseTimes[finiteOrigin] +
    log(-expm1(lambda[finiteOrigin])) / ur_double_rate(c(K1, K2)[finiteOrigin], lambda[finiteOrigin])
  Wderivs
}


ur_derivative_outputs <- function(calc) {
  list(
    
    W = function(t)
      calc(t)$W,
    
    W1 = function(t)
      calc(t)$W1,
    
    W1s = function(t) {
      z <- calc(t)
      z$W1^2
    },
    
    W_W1s = function(t) {
      z <- calc(t)
      z$W * z$W1^2
    },
    
    W2 = function(t)
      calc(t)$W2,
    
    W4 = function(t)
      calc(t)$W4,
    
    OGF = function(t) {
      z <- calc(t)
      z$W1 * z$W2
    },
    
    OGF3 = function(t) {
      z <- calc(t)
      
      3 * z$W3^2 +
        4 * z$W2 * z$W4 +
        z$W1 * z$W5
    }
  )
}

