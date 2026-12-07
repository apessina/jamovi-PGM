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
