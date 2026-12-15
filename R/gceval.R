
# functions for model evaluation in gccurve.b.R


## Fitted profiles and their common coefficient covariance
fitted_parameters <- function(fit, mspec, fixedTerms, data) {
  beta <- get_fixed_coef(fit)
  covariance <- get_fixed_vcov(fit, beta)
  if (!is.null(covariance)) {
    if (any(!is.finite(covariance))) {
      covariance <- NULL
    } else {
      covariance <- (covariance + t(covariance)) / 2
      eigenvalues <- eigen(covariance, symmetric = TRUE, only.values = TRUE)$values
      if (min(eigenvalues) < -max(abs(eigenvalues)) * sqrt(.Machine$double.eps))
        covariance <- NULL
    }
  }

  profiles <- fixed_effect_profiles(fixedTerms, data, beta, mspec)
  ref <- profiles[[1L]]
  list(
    profiles = profiles,
    fixedTerms = fixedTerms,
    betaTrans = ref$eta,
    covmBase = if (!is.null(covariance)) ref$design %*% covariance %*% t(ref$design),
    betaAll = beta,
    covmAll = covariance,
    nfixed = length(beta)
  )
}


# calculate requested GoF and Error metrics for a model
fittedmodel_evaluation <- function (
  op,
  fit,
  npar
) {
  
  
  ## Original-scale fitted values
  yhat <- get_fitted_response(fit)
  
  ## Original-scale fitted residuals
  res <- get_response_residuals(fit)
  resnorm <- get_normalized_residuals(fit)
  
  ## Observed response aligned with fitted/residual vectors
  yobs <- yhat + res
  
  ## Number of observations
  n <- stats::nobs(fit)
  
  
  ## GoF
  AIC <- NA_real_
  BIC <- NA_real_
  AICc <- NA_real_
  R2 <- NA_real_
  R2adj <- NA_real_
  
  if (any(c("r2", "r2adj") %in% op$gofMetrics)) {
    
    ## Residual degrees of freedom
    df2 <- n - npar
    
    ## Sum of squares
    SSt <- sum((yobs - mean(yobs))^2, na.rm = TRUE)
    SSe <- sum(res^2, na.rm = TRUE)
    
    if ("r2" %in% op$gofMetrics)
      R2 <- 1 - SSe / SSt
    if (df2 > 0 && n > 1)
      R2adj <- 1 - (SSe / df2) / (SSt / (n - 1))
    
  }

  
  ## Information criteria
  if ("bic" %in% op$gofMetrics) {
    BIC <- stats::BIC(fit)
  }
  
  if (any(c("aic", "aicc") %in% op$gofMetrics)) {
    
    AIC <- stats::AIC(fit)
    
    if ("aicc" %in% op$gofMetrics) {
      
      ## Likelihood
      nparTotal <- attr(
        stats::logLik(fit), "df"
      )
      
      if (
        is.finite(nparTotal) &&
        n > nparTotal + 1
      ) {
        AICc <- AIC +
          (
            2 *
              nparTotal *
              (nparTotal + 1)
          ) /
          (
            n -
              nparTotal -
              1
          )
      } else {
        AICc <- NA_real_
      }
    
    }
  }
  
  
  ## Error metrics
  RMSE <- NA_real_
  MAE <- NA_real_
  MedAE <- NA_real_
  sMAPE <- NA_real_
  RRMSE <- NA_real_
  
  if (any(c("rmse", "rrmse") %in% op$errorMetrics)) {
    
    MSE <- mean(
      res^2,
      na.rm = TRUE
    )
    RMSE <- sqrt(MSE)
    
    if ("rrmse" %in% op$errorMetrics) {
      RRMSE <- RMSE /
        mean(yobs, na.rm = TRUE)
    }
    
  }
  
  if ("mae" %in% op$errorMetrics) {
    MAE <- mean(
      abs(res),
      na.rm = TRUE
    )
  }
  
  if ("medae" %in% op$errorMetrics) {
    MedAE <- stats::median(
      abs(res),
      na.rm = TRUE
    )
  }
  
  if ("smape" %in% op$errorMetrics) {
    sMAPE <- mean(
      2 * abs(res) /
        pmax(
          abs(yobs) + abs(yhat),
          1e-8
        ),
      na.rm = TRUE
    ) * 100
  }
  
  
  list(
    gof = list(
      AIC   = AIC,
      BIC   = BIC,
      AICc  = AICc,
      R2    = R2,
      R2adj = R2adj
    ),
    em = list(
      RMSE  = RMSE,
      MAE   = MAE,
      MedAE = MedAE,
      sMAPE = sMAPE,
      RRMSE = RRMSE
    )
  )
}


## Model residuals by fit type for diagnostics
residual_diagnostics <- function(
  fit, 
  time, 
  id = NULL
) {
  
  stopifnot(length(time) > 0L)
  
  
  ## NLME: conditional diagnostics
  if (inherits(fit, "nlme")) {
    
    ## Innermost grouping level
    diagLevel <- fit$dims$Q
    
    fittedValues <- as.numeric(fitted(fit, level = diagLevel))
    
    residualRaw <- as.numeric(
      residuals(fit, type = "response", level = diagLevel)
    )
    
    residualNorm <- as.numeric(
      residuals(fit, type = "normalized", level = diagLevel)
    )
    
    fitType <- "nlme"
    
  ## GNLS
  } else if (inherits(fit, "gnls")) {
    
    fittedValues <- as.numeric(fitted(fit))
    
    residualRaw <- as.numeric(
      residuals(fit, type = "response")
    )
    
    residualNorm <- as.numeric(
      residuals(fit, type = "normalized")
    )
    
    fitType <- "gnls"
    
  ## NLS
  } else if (inherits(fit, "nls")) {
    
    fittedValues <- as.numeric(fitted(fit))
    residualRaw <- as.numeric(residuals(fit))
    
    dfResidual <- tryCatch(
      stats::df.residual(fit),
      error = function(e) {
        length(residualRaw) -
          length(stats::coef(fit))
      }
    )
    
    sigmaHat <- sqrt(
      sum(residualRaw^2, na.rm = TRUE) /
        max(dfResidual, 1L)
    )
    
    residualNorm <- residualRaw / sigmaHat
    fitType <- "nls"
    
  } else {
    stop(
      "ERROR: Unsupported fitted model class: ",
      paste(class(fit), collapse = ", "),
      call. = FALSE
    )
  }
  
  
  n <- min(
    length(time),
    length(fittedValues),
    length(residualRaw),
    length(residualNorm)
  )
  
  output <- data.frame(
    time = as.numeric(time)[seq_len(n)],
    fittedValues = fittedValues[seq_len(n)],
    residualNorm = residualNorm[seq_len(n)]
  )
  
  if (!is.null(id)) {
    output$id <- as.factor(id[seq_len(n)])
  }
  
  output
}


## Random-effects variance components
fitted_random_effects <- function(
    fit,
    randomGroups,
    randomGroupLabels,
    mspec,
    betaTrans
) {
  
  if (!inherits(fit, "nlme"))
    return(NULL)
  
  reStruct <- fit$modelStruct$reStruct
  if (!length(reStruct))
    return(NULL)

  ## Convert random-effect SDs at the reference profile using the model's scale
  naturalBase <- mspec$backtransform(betaTrans)
  Jbase <- mspec$jacobian(betaTrans)
  rows <- list()
  
  
  for (g in names(reStruct)) {
    
    groupLabel <- pgm_group_label(group = g, labels = randomGroupLabels)
    
    pars <- names(randomGroups)[vapply(randomGroups, function(x) g %in% x, logical(1))]
    
    if (!length(pars))
      next
    
    
    vc <- as.matrix(nlme::VarCorr(reStruct[[g]], sigma = fit$sigma))
    n <- min(length(pars), nrow(vc))
    
    
    for (i in seq_len(n)) {
      
      p <- pars[i]
      
      tau <- as.numeric(vc[i, "StdDev"])
      natural <- mspec$naturalNames[[p]]
      sdNatural <- switch(mspec$randomScale[[p]],
        lognormal = naturalBase[[natural]] * exp(0.5 * tau^2) * sqrt(expm1(tau^2)),
        delta = abs(Jbase[natural, p]) * tau,
        identity = tau)
      
      
      rows[[length(rows) + 1L]] <-
        data.frame(
          group = groupLabel,
          parameter = natural,
          sd = sdNatural,
          stringsAsFactors = FALSE
        )
    }
  }
  
  
  if (!length(rows))
    return(NULL)
  
  do.call(
    rbind,
    rows
  )
}


## Pointwise intervals for individual parameters on their appropriate scales.
parameter_interval <- function(profile, parameter, components, se, covariance, mspec) {
  estimate <- profile$beta[[parameter]]
  if (!is.finite(se)) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(0.975) * c(-1, 1)
  if (parameter == "W0" && estimate > 0) return(estimate * exp(z * se / estimate))
  if (sum(components) != 1L || parameter == "Ti2") return(estimate + z * se)
  L <- profile$design[components, , drop = FALSE]
  etaSE <- sqrt(max(0, drop(L %*% covariance %*% t(L))))
  limits <- vapply(z * etaSE, function(offset) {
    eta <- profile$eta
    eta[components] <- eta[components] + offset
    mspec$backtransform(eta)[[parameter]]
  }, numeric(1L))
  sort(limits, na.last = TRUE)
}


##
critical_point_intervals <- function(estimates, values, n) {
  keys <- rownames(estimates)
  result <- list(lower = matrix(NA_real_, nrow = length(keys), ncol = 2L, dimnames = list(keys, NULL)),
                 identified = setNames(rep(NA_integer_, length(keys)), keys), n = n)
  result$upper <- result$lower
  if (is.null(values)) return(result)
  for (j in seq_along(keys)) {
    times <- values[j, 1L, ]
    responses <- values[j, 2L, ]
    valid <- is.finite(times) & is.finite(responses)
    timeSummary <- simulation_summary(times, valid)
    result$identified[j] <- timeSummary$identified
    if (is.finite(estimates[j, "response"])) {
      responseSummary <- simulation_summary(responses, valid)
      result$lower[j, ] <- c(timeSummary$lower, responseSummary$lower)
      result$upper[j, ] <- c(timeSummary$upper, responseSummary$upper)
    }
  }
  result
}
