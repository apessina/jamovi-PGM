## Draw on the estimation scale and keep the analysis reproducible.
critical_coefficient_draws <- function(beta, covariance, n) {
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
  set.seed(2718L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  Z <- matrix(stats::rnorm(length(beta) * n), nrow = length(beta))
  draws <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * Z)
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


critical_point_intervals <- function(op, t, estimates, fittedpar, mspec, setup,
    criticalPoints, checkpoint, n) {
  keys <- rownames(estimates)
  result <- list(lower = matrix(NA_real_, nrow = length(keys), ncol = 2L, dimnames = list(keys, NULL)),
    identified = setNames(rep(NA_integer_, length(keys)), keys), n = n)
  result$upper <- result$lower
  if (!length(keys)) return(result)

  beta <- fittedpar$betaTrans
  draws <- critical_coefficient_draws(beta, fittedpar$covmBase, n)
  if (is.null(draws)) return(result)
  values <- array(NA_real_, dim = c(length(keys), 2L, n))
  for (i in seq_len(n)) {
    if ((i - 1L) %% 25L == 0L) checkpoint()
    candidate <- tryCatch(suppressWarnings({
      natural <- mspec$backtransform(setNames(draws[, i], names(beta)))
      if (all(is.finite(natural))) {
        functions <- ur_derivative_functions(natural, setup$model, op$modelParam, setup$fixValue, mspec$phases)
        simulated <- critical_interval_times(criticalPoints(op, t, functions, op$thValue))[keys]
        cbind(simulated, vapply(simulated, function(x) {
          if (is.finite(x)) functions$W(x) else NA_real_
        }, numeric(1L)))
      }
    }), error = function(e) NULL)
    if (!is.null(candidate)) values[, , i] <- candidate
  }

  for (j in seq_along(keys)) {
    times <- values[j, 1L, ]
    responses <- values[j, 2L, ]
    valid <- is.finite(times) & is.finite(responses)
    result$identified[j] <- sum(valid)
    if (is.finite(estimates[j, "response"]) && mean(valid) >= 0.95) {
      limits <- vapply(list(times[valid], responses[valid]), stats::quantile, numeric(2L),
        probs = c(0.025, 0.975), names = FALSE)
      result$lower[j, ] <- limits[1L, ]
      result$upper[j, ] <- limits[2L, ]
    }
  }
  result
}
