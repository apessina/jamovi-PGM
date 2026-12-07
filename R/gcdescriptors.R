# Fitted profiles used by the critical-point and AUC tables and the plots.
evaluate_curve_profiles <- function(op, t, setup, fittedmodel, fittedpar, mspec, checkpoint, seed) {
  pointsRequested <- op$iPoints || any(lengths(list(op$lagPoints, op$ogfPoints, op$accPoints, op$asyPoints)) > 0L)
  aucRequested <- length(op$aucFunction) > 0L
  plotsRequested <- op$growthPlots || op$growthComparisonPlots
  needsProfiles <- (pointsRequested && op$critPointFixedEffects) ||
    (aucRequested && op$aucFixedEffects) || (plotsRequested && op$fixedEffectCurves)
  levels <- if (needsProfiles) fixed_curve_profiles(fittedmodel, fittedpar, mspec)
  profiles <- c(list(list(beta = fittedpar$beta)), levels)
  select <- function(requested, byProfile) {
    if (!requested) return(integer())
    if (byProfile && length(levels)) seq.int(2L, length(profiles)) else 1L
  }
  pointRows <- select(pointsRequested, op$critPointFixedEffects)
  aucRows <- select(aucRequested, op$aucFixedEffects)
  plotRows <- select(plotsRequested, op$fixedEffectCurves)
  active <- sort(unique(c(pointRows, aucRows, plotRows)))

  criticalPoints <- if (mspec$phases == 2L) compute_double_critical_points else if (op$critPointCI)
    function(op, t, Wderivs, thValue) compute_critical_points(op, t, Wderivs, thValue, refine = TRUE)
  else compute_critical_points
  interval <- if (aucRequested) auc_interval(op, t)
  pointN <- aucN <- integer(length(profiles))
  for (i in active) {
    profile <- profiles[[i]]
    profile$name <- if (length(profile$settings)) paste(names(profile$settings), profile$settings, sep = " = ", collapse = ", ")
    profile$functions <- ur_derivative_functions(profile$beta, setup$model, op$modelParam, setup$fixValue, mspec$phases)
    if (i %in% pointRows || (i %in% plotRows && "critPoints" %in% op$plotsElements))
      profile$cp <- criticalPoints(op, t, profile$functions, op$thValue)
    if (i %in% pointRows) {
      profile$estimates <- critical_point_estimates(profile$cp, profile$functions)
      if (op$critPointCI && nrow(profile$estimates)) pointN[i] <- op$critPointCISamples
    }
    if (i %in% aucRows) {
      profile$auc <- compute_auc(op, t, profile$functions, interval)
      if (op$aucCI && any(is.finite(unlist(profile$auc$metrics)))) aucN[i] <- op$aucCISamples
    }
    profile$id <- paste0(nchar(setup$setupId), "_", setup$setupId, "_", i)
    if (i == 1L) profile$referenceId <- setup$setupId
    profiles[[i]] <- profile
  }

  simulated <- which(pointN > 0L | aucN > 0L)
  if (length(simulated)) {
    ## Use the full joint draws if any fitted profile needs contrasts.
    joint <- any(simulated > 1L)
    beta <- if (joint) fittedpar$betaAll else fittedpar$betaTrans
    covariance <- if (joint) fittedpar$covmAll else fittedpar$covmBase
    draws <- critical_coefficient_draws(beta, covariance, max(pointN, aucN), seed)
    for (i in simulated) {
      profile <- profiles[[i]]
      profileDraws <- draws
      if (joint && !is.null(draws)) {
        M <- if (i == 1L) reference_curve_design(fittedpar) else profile$design
        profileDraws <- M %*% draws
      }
      values <- curve_descriptor_draws(op, t, profile$estimates, profile$auc, profileDraws,
        mspec, setup, criticalPoints, checkpoint, pointN[i], aucN[i])
      if (pointN[i] > 0L)
        profile$intervals <- critical_point_intervals(profile$estimates, values$points, pointN[i])
      if (aucN[i] > 0L) profile$auc$draws <- values$auc
      profiles[[i]] <- profile
    }
  }
  list(points = profiles[pointRows], auc = profiles[aucRows], plots = profiles[plotRows])
}
