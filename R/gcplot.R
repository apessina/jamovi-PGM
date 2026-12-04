
# functions to populate plots states

## Use category curves when requested and the fitted curve otherwise
prepare_growth_plots <- function(op, results, setup, label, t, samples, functions, cp,
    fittedmodel, betaBase, mspec, criticalPoints) {
  levelProfiles <- if (op$fixedEffectCurves) fixed_curve_profiles(fittedmodel, betaBase, mspec)
  profiles <- vector("list", length(levelProfiles))
  if (!length(profiles))
    profiles <- list(list(label = label, samples = samples, functions = functions, cp = cp))

  ## Each profile uses its own curve geometry and matching fitted observations.
  data <- fittedmodel$fitData
  for (i in seq_along(levelProfiles)) {
    profile <- levelProfiles[[i]]
    settings <- profile$settings
    observed <- Reduce(`&`, lapply(names(settings), function(v) data[[v]] == settings[[v]]))
    Wderivs <- ur_derivative_functions(profile$beta, setup$model, op$modelParam,
      setup$fixValue, mspec$phases)
    profilePoints <- if ("critPoints" %in% op$plotsElements) criticalPoints(op, t, Wderivs, op$thValue)
    profileLabel <- paste(names(settings), settings, sep = " = ", collapse = ", ")
    profiles[[i]] <- list(label = paste0(label, " [", profileLabel, "]"),
      samples = list(x = data$t[observed], y = data$y[observed]), functions = Wderivs, cp = profilePoints)
  }

  curves <- points <- observations <- list()
  for (i in seq_along(profiles)) {
    profile <- profiles[[i]]
    ## Keep identifiers distinct even when labels or factor levels contain punctuation.
    key <- if (op$fixedEffectCurves) paste0(nchar(setup$setupId), "_", setup$setupId, "_", i) else setup$setupId
    if (op$growthPlots) {
      image <- results$growthPlot$addItem(key = key)
      image$setTitle(paste("Growth Curve for", profile$label))
      image$setState(populate_growthplot(op, t, profile$samples$x, profile$samples$y,
        profile$functions, profile$cp, dep = setup$var, time = op$time, yLegend = profile$label))
    }
    if (op$growthComparisonPlots) {
      comparison <- prepare_comparison_data(op, t, profile$functions, profile$cp, dep = setup$var, time = op$time)
      curveKey <- if (op$fixedEffectCurves) key else label
      if (op$fixedEffectCurves) comparison$curves$label <- profile$label
      curves[[curveKey]] <- comparison$curves
      points[curveKey] <- list(comparison$cps)
      if (i == 1L) observations[[curveKey]] <- samples
    }
  }
  list(curves = curves, cps = points, samples = observations)
}


## provide vectors for growthPlot state
populate_growthplot <- function(
    op,
    tCurves,
    xSamples,
    ySamples,
    functions,
    cp = NULL,
    dep = "", time = "",
    yLegend = NULL
) {
  
  growth <- make_plot_ypred(
    t = tCurves, 
    curve = "growthFunction",
    functions = functions,
    dep = dep, time = time
  )
  
  curves <- list(
    growth = list(
      x = tCurves,
      y = growth$ypred,
      axisLabel = growth$axisLabel,
      legend = if (!is.null(yLegend)) yLegend else growth$legend 
    )
  )
  
  if (op$growthRightAxis) {
    
    rightAxis <- make_plot_ypred(
      t = tCurves, 
      curve = op$growthRightAxisFunc,
      functions = functions,
      dep = dep, time = time
    )
    
    curves$rightAxis <- list(
      x = tCurves,
      y = rightAxis$ypred,
      axisLabel = rightAxis$axisLabel,
      legend = rightAxis$legend
    )
    
  }
  
  if (op$growthNoAxis) {
    
    noAxis <- make_plot_ypred(
      t = tCurves, 
      curve = op$growthNoAxisFunc,
      functions = functions
    )
    
    curves$noAxis <- list(
      x = tCurves,
      y = noAxis$ypred,
      legend = noAxis$legend
    )
    
  }
  
  if ("critPoints" %in% op$plotsElements && !is.null(cp)) {
    critPoints <- get_plot_cpoints(
      op = op,
      yfunc = functions$W,
      critPoints = cp
    )
  } else {
    critPoints <- NULL
  }
  
  list(
    timeLabel = time,
    curves = curves,
    cps = critPoints,
    samples = list(
      x = xSamples, 
      y = ySamples
    )
  )
}


## provide vectors for growthComparisonPlot global lists
prepare_comparison_data <- function(
    op,
    tCurves,
    functions,
    cp = NULL,
    dep = "",
    time = ""
) {
  
  ## Growth curve
  curves <- list(x = tCurves, growth = functions$W(tCurves))
  
  ## Right-axis function
  if (op$comparisonRightFunc != "none") {
    
    rightAxis <- make_plot_ypred(
      t = tCurves,
      curve = op$comparisonRightFunc,
      functions = functions,
      dep = dep,
      time = time
    )
    
    curves$rightAxis <- rightAxis$ypred
    curves$rightAxisLabel <- rightAxis$axisLabel
    curves$rightAxisLegend <- rightAxis$legend
    
  }
  
  ## Critical points
  if ("critPoints" %in% op$plotsElements && !is.null(cp)) {
    
    critPoints <- get_plot_cpoints(
      op = op,
      yfunc = functions$W,
      critPoints = cp
    )
    
  } else {
    critPoints <- NULL
  }
  
  list(
    curves = curves,
    cps = critPoints
  )
}


## Grouping unit for residual ACF
prepare_diagnostic_id <- function(
    op,
    groups,
    data,
    nlmegroups = NULL
) {
  diagnosticId <- NULL
  
  corrDiag <- unique(as.character(unlist(groups, use.names = FALSE)))
  
  ## residual-correlation grouping, when explicitly specified
  if (length(corrDiag) == 1L) {
    diagnosticId <- data[[corrDiag]]
    
  } else if (length(corrDiag) > 1L) {
    diagnosticId <- interaction(
      data[, corrDiag, drop = FALSE],
      drop = TRUE,
      sep = "/"
    )
    
    ## Otherwise use the innermost NLME grouping level
  } else if (!is.null(nlmegroups) && ncol(nlmegroups) > 0L) {
    diagnosticId <- nlmegroups[[ncol(nlmegroups)]]
  }
  
  diagnosticId
}
  
