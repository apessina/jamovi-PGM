
# helpers for fitted model evaluation in gceval.R

## get fixed coefficients according to model type
get_fixed_coef <- function(fit) {
  
  if (inherits(fit, "nlme")) {
    
    beta <- nlme::fixed.effects(fit)
    
  } else if (
    inherits(fit, "gnls") ||
    inherits(fit, "nls")
  ) {
    
    beta <- stats::coef(fit)
    
  } else {
    
    stop("ERROR: Unsupported fitted model class")
  }
  
  
  betaNames <- names(beta)
  beta <- as.numeric(beta)
  names(beta) <- betaNames
  
  return(beta)
}


## get fixed covariance matrix according to model type
get_fixed_vcov <- function(fit, betaTrans) {
  
  covm <- try(
    stats::vcov(fit),
    silent = TRUE
  )
  
  if (inherits(covm, "try-error")) {
    return(NULL)
  }
  
  covm <- as.matrix(covm)
  
  required <- names(betaTrans)
  
  if (!all(required %in% rownames(covm))) {
    return(NULL)
  }
  
  covm <- covm[
    required,
    required,
    drop = FALSE
  ]
  
  return(covm)
}


## get fixed y_hats according to model type
get_fitted_response <- function(fit) {
  
  if (inherits(fit, "nlme")) {
    level <- fit$dims$Q
    return(as.numeric(stats::fitted(fit, level = level)))
  }
  
  return(as.numeric(stats::fitted(fit)))
}


## get fixed residuals according to model type
get_response_residuals <- function(fit) {
  
  if (inherits(fit, "nlme")) {
    level <- fit$dims$Q
    return(as.numeric(stats::residuals(fit, level = level, type = "response")))
  }
  
  if (inherits(fit, "gnls")) {
    return(as.numeric(stats::residuals(fit, type = "response")))
  }
  
  return(as.numeric(stats::residuals(fit)))
}


## get fixed norm. residuals according to model type
get_normalized_residuals <- function(fit) {
  
  if (inherits(fit, "nlme")) {
    level <- fit$dims$Q
    return(as.numeric(stats::residuals(fit, level=level, type="normalized")))
  }
  
  if (inherits(fit, "gnls")) {
    return(as.numeric(stats::residuals(fit, type = "normalized")))
  }
  
  res <- as.numeric(
    stats::residuals(fit)
  )
  
  sigmaHat <- try(
    stats::sigma(fit),
    silent = TRUE
  )
  
  if (
    inherits(sigmaHat, "try-error") ||
    !is.finite(sigmaHat) ||
    sigmaHat <= 0
  ) {
    
    return(
      rep(
        NA_real_,
        length(res)
      )
    )
  }
  
  return(res / sigmaHat)
}


## provide pooled ACF for autocorrelation diagnostic 
pooled_subject_acf <- function(
    residuals,
    time,
    id,
    lagMax = NULL
) {
  
  dat <- data.frame(
    residual = residuals,
    time = time,
    id = id
  )
  
  dat <- dat[
    is.finite(dat$residual) &
      is.finite(dat$time) &
      !is.na(dat$id),
    ,
    drop = FALSE
  ]
  
  splittedData <- split(dat, dat$id)
  
  subjectAcf <- lapply(splittedData, function(d) {
    
    d <- d[order(d$time), , drop = FALSE]
    
    if (nrow(d) < 4L)
      return(NULL)
    
    localLagMax <- if (is.null(lagMax)) {
      min(10L, nrow(d) - 1L)
    } else {
      min(lagMax, nrow(d) - 1L)
    }
    
    acfResult <- stats::acf(
      d$residual,
      lag.max = localLagMax,
      plot = FALSE,
      na.action = stats::na.pass
    )
    
    data.frame(
      lag = as.numeric(acfResult$lag),
      acf = as.numeric(acfResult$acf)
    )
  })
  
  subjectAcf <- Filter(Negate(is.null), subjectAcf)
  
  if (length(subjectAcf) == 0L)
    return(NULL)
  
  allAcf <- do.call(
    rbind,
    Map(
      function(x, subject) {
        x$subject <- subject
        x
      },
      subjectAcf,
      names(subjectAcf)
    )
  )
  
  aggregate(
    acf ~ lag,
    data = allAcf,
    FUN = mean,
    na.rm = TRUE
  )
}

## Keep the likelihood and model structure needed for the next setup of this response.
lrt_setup <- function(setup, fittedmodel, rows, phases) {
  
  fit <- fittedmodel$fit
  likelihood <- tryCatch(stats::logLik(fit), error = function(e) NULL)
  mixed <- inherits(fit, "nlme")
  
  list(
    label = setup$setupLabel,
    model = setup$model,
    phases = phases,
    asymptote = ur_fixed_asymptote(setup$fixValue),
    variance = setup$errorVarType,
    correlation = setup$errorCorType,
    fixedTerms = fittedmodel$fixedTerms,
    randomGroups = Filter(length, fittedmodel$randomGroups),
    grouping = if (mixed) names(fit$groups),
    mixed = mixed,
    ml = !mixed || identical(fit$method, "ML"),
    converged = fittedmodel$converged,
    rows = rows,
    nobs = stats::nobs(fit),
    logLik = if (length(likelihood) && is.finite(likelihood)) as.numeric(likelihood) else NA,
    df = if (length(likelihood)) attr(likelihood, "df") else NA_integer_,
    zeroFitted = any(get_fitted_response(fit) == 0, na.rm = TRUE)
  )
}

## Require a known regular nesting in the direction defined by the setup order.
lrt_pair_issue <- function(reduced, full) {

  if (!identical(reduced$rows, full$rows) || reduced$nobs != length(reduced$rows) || full$nobs != length(full$rows))
    return("The setups used different observations.")

  failed <- c(if (!reduced$converged) reduced$label, if (!full$converged) full$label)

  if (length(failed))
    return(paste0("Final optimization reported a convergence problem in ", paste(failed, collapse = ", "), "."))
  if (!all(is.finite(c(reduced$logLik, full$logLik))))
    return("A finite log-likelihood was unavailable.")
  if (reduced$mixed != full$mixed || !identical(reduced$randomGroups, full$randomGroups) ||
      !identical(reduced$grouping, full$grouping))
    return("Changes to the random-effects structure require separate calibration.")
  if (!reduced$ml || !full$ml)
    return("The setups must use maximum likelihood.")

  if (reduced$phases != full$phases || (reduced$model != full$model && full$model != "richards"))
    return("The growth functions are not nested in this order.")
  if (!identical(reduced$asymptote, full$asymptote) &&
      (full$phases != 1L || is.null(reduced$asymptote) || !is.null(full$asymptote)))
    return("This change to the asymptote is not a supported nesting.")
  shared <- names(reduced$fixedTerms)
  if (!identical(reduced$fixedTerms, full$fixedTerms[shared]))
    return("The shared growth parameters have different fixed-effect specifications.")

  if (reduced$variance != full$variance) {
    if (full$variance == "cpower" && reduced$variance %in% c("none", "power"))
      return("Adding constant plus power variance requires separate calibration.")
    if (reduced$variance != "none" || !full$variance %in% c("power", "exp"))
      return("The variance functions are not nested in this order.")
    if (full$variance == "power" && reduced$zeroFitted)
      return("The power variance comparison requires nonzero fitted values in the reduced model.")
  }
  
  if (reduced$correlation != full$correlation) {
    if (reduced$correlation == "none" && full$correlation == "car1")
      return("Adding CAR(1) requires boundary calibration.")
    if (reduced$correlation != "none" || full$correlation != "ar1")
      return("The correlation structures are not nested in this order.")
  }
  
  NULL
}

setup_lrt <- function(reduced, full) {
  
  result <- list(logLik = full$logLik, LR = NA, df = NA, p = NA)
  if (is.null(reduced)) return(result)
  issue <- lrt_pair_issue(reduced, full)
  
  if (is.null(issue)) {
    df <- full$df - reduced$df
    LR <- 2 * (full$logLik - reduced$logLik)
    tolerance <- sqrt(.Machine$double.eps) * max(1, abs(full$logLik), abs(reduced$logLik))
    if (!is.finite(df) || df <= 0) {
      issue <- "The current setup must have more estimated parameters than the preceding setup."
    } else if (LR < -tolerance) {
      issue <- "The current setup has a lower log-likelihood than the preceding setup."
    } else {
      result$LR <- max(0, LR)
      result$df <- as.integer(df)
      result$p <- stats::pchisq(result$LR, df, lower.tail = FALSE)
    }
  }
  
  if (!is.null(issue)) result$note <- paste0("Compared with ", reduced$label, ". ", issue)
  result
}


## Draw on the estimation scale and keep the analysis reproducible.
critical_coefficient_draws <- function(beta, covariance, n, seed = 2718L) {
  if (is.null(covariance) || any(!is.finite(covariance)) || any(!is.finite(beta))) return(NULL)
  eig <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
  tolerance <- max(abs(eig$values)) * sqrt(.Machine$double.eps)
  if (any(eig$values < -tolerance)) return(NULL)

  oldKind <- RNGkind()
  oldSeed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(oldKind))
    if (is.null(oldSeed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", oldSeed, envir = .GlobalEnv)
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  Z <- matrix(stats::rnorm(length(beta) * n), nrow = length(beta))
  draws <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * Z)
  rownames(draws) <- names(beta)
  sweep(draws, 1L, beta, "+")
}


## A growth-rate peak of the total curve is distinct from a phase inflection.
critical_interval_times <- function(cp) {
  first <- unlist(pgm_critical_point_times(cp))
  if (isTRUE(cp$totalInflection)) names(first)[names(first) == "iPoint"] <- "iPointTotal"
  c(first, unlist(pgm_critical_point_times(cp, phase2 = TRUE)))
}


critical_point_estimates <- function(cp, Wderivs) {
  times <- critical_interval_times(cp)
  times <- times[is.finite(times)]
  cbind(time = times, response = vapply(times, Wderivs$W, numeric(1L)))
}


## A fitted curve is evaluated once per draw for the requested descriptors.
curve_descriptor_draws <- function(op, t, estimates, auc, draws, mspec, setup,
                                   criticalPoints, checkpoint, pointN, aucN) {
  keys <- rownames(estimates)
  if (!length(keys)) pointN <- 0L
  if (is.null(auc)) aucN <- 0L
  if (is.null(draws) || max(pointN, aucN) == 0L) return(list())

  pointValues <- if (pointN > 0L) array(NA_real_, dim = c(length(keys), 2L, pointN))
  aucValues <- if (aucN > 0L) matrix(NA_real_, nrow = length(auc$metrics), ncol = aucN,
                                     dimnames = list(names(auc$metrics), NULL))
  for (i in seq_len(max(pointN, aucN))) {
    if ((i - 1L) %% 25L == 0L) checkpoint()
    functions <- tryCatch(suppressWarnings({
      natural <- mspec$backtransform(draws[, i])
      if (all(is.finite(natural)))
        ur_derivative_functions(natural, setup$model, op$modelParam, setup$fixValue, mspec$phases)
    }), error = function(e) NULL)
    if (is.null(functions)) next

    if (i <= pointN) {
      candidate <- tryCatch(suppressWarnings({
        simulated <- critical_interval_times(criticalPoints(op, t, functions, op$thValue))[keys]
        cbind(simulated, vapply(simulated, function(x) {
          if (is.finite(x)) functions$W(x) else NA_real_
        }, numeric(1L)))
      }), error = function(e) NULL)
      if (!is.null(candidate)) pointValues[, , i] <- candidate
    }
    if (i <= aucN)
      aucValues[, i] <- unlist(suppressWarnings(compute_auc(op, t, functions, auc$interval, collectNotes = FALSE)$metrics))
  }
  list(points = pointValues, auc = aucValues)
}


## Percentile intervals are conditional on successful evaluation.
simulation_summary <- function(values, valid = is.finite(values)) {
  result <- list(lower = NA_real_, upper = NA_real_, identified = NA_integer_)
  if (!length(values)) return(result)
  result$identified <- sum(valid)
  if (mean(valid) >= 0.95) {
    limits <- stats::quantile(values[valid], probs = c(0.025, 0.975), names = FALSE)
    result$lower <- limits[1L]
    result$upper <- limits[2L]
  }
  result
}

