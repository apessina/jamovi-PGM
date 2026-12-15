
# functions related with growth curve geometry analysis


## Find first sign crossing
find_first_crossing <- function(values, start = 1) {
  
  values <- as.numeric(values)
  idx <- which(is.finite(values))
  
  if (length(idx) < 2)
    return(NA_integer_)
  
  crossing <- which(diff(sign(values)) != 0)
  crossing <- crossing[crossing >= start]
  
  if (length(crossing) == 0)
    return(NA_integer_)
  
  crossing[1]
}


## Critical points calculation
compute_critical_points <- function(
  op,
  t,
  Wderivs,
  thValue = NULL,
  refine = FALSE
) {
  len <- length(t)
  ## Refine only interior extrema selected by the existing search.
  extremum_time <- function(i, fun, maximum = TRUE, from = 1L, to = len) {
    if (!refine) return(t[i])
    if (!length(i) || i <= from || i >= to) return(NA_real_)
    stats::optimize(fun, t[c(i - 1L, i + 1L)], maximum = maximum,
      tol = .Machine$double.eps^0.5)[[if (maximum) "maximum" else "minimum"]]
  }
  first_crossing_time <- function(fun, values, from, to) {
    grid <- from:to
    if (!refine) return(t[grid[find_first_crossing(values[grid])]])
    roots <- find_crossings(t[grid], fun, NULL, tol = .Machine$double.eps^0.75, values = values[grid])$time
    if (length(roots)) roots[1L] else NA_real_
  }
  
  ## Empty points structure
  note <- NULL
  iPoint <- NA_real_
  accPoints <- list(P1=NA_real_, P2=NA_real_)
  ogfPoints <- list(F1=NA_real_, F2=NA_real_)
  
  lagPoints <- list(
    OGF0=NA_real_, 
    PAA=NA_real_,
    tangent=NA_real_, 
    threshold=NA_real_
  )
  
  asyPoints <- list(
    OGF3=NA_real_, 
    PDA=NA_real_
  )
  
  
  ## Check if any critical point was requested
  anyCritPoint <- any(
    op$iPoints,
    length(op$accPoints) > 0,
    length(op$ogfPoints) > 0,
    length(op$lagPoints) > 0,
    length(op$asyPoints) > 0
  )
  
  if (anyCritPoint) {
    
  
    ## Check if the data has an inflection point
    W2_pred <- Wderivs$W2(t)
    if (refine) {
      inflections <- find_crossings(t, Wderivs$W2, NULL, tol = .Machine$double.eps^0.75, values = W2_pred)
      inflection <- inflections$time[inflections$direction > 0][1L]
      i_Pi <- if (is.finite(inflection)) findInterval(inflection, t) else NA_integer_
    } else {
      i_Pi <- find_first_crossing(W2_pred)
    }
    
    
    ## Calculate critical points
    if (is.finite(i_Pi)) {
      
      ### Inflection Point
      if (op$iPoints) {
        iPoint <- if (refine) inflection else t[i_Pi]
      }
      
      
      ## Calculate OGF 3rd derivative vector
      if (any("ogf0" %in% op$lagPoints, "ogf3" %in% op$asyPoints)) {
        OGF3_pred <- Wderivs$OGF3(t)
      }
      
      ## Calculate growth function 4th derivative vector
      if (any("paa" %in% op$lagPoints, "pda" %in% op$asyPoints)) {
        W4_pred <- Wderivs$W4(t)
      }
      
      
      ## Share the acceleration indices with the onset and asymptotic searches.
      
      ### P1
      reportP1 <- "accMax" %in% op$accPoints
      if (reportP1 || any(c("ogf0", "paa") %in% op$lagPoints)) {
        i_P1 <- which.max(W2_pred[1:i_Pi])
        if (reportP1) accPoints[["P1"]] <- extremum_time(i_P1, Wderivs$W2, to = i_Pi)
      }  
      
      ### P2
      reportP2 <- "accMin" %in% op$accPoints
      if (reportP2 || any(c("ogf3", "pda") %in% op$asyPoints)) {
        i_P2 <- i_Pi - 1 + which.min(W2_pred[i_Pi:len])
        if (reportP2) accPoints[["P2"]] <- extremum_time(i_P2, Wderivs$W2, maximum = FALSE, from = i_Pi)
      }
      
      
      ## Effective Growth Onset
      
      ### OGF0
      if ("ogf0" %in% op$lagPoints) {
        
        if (i_P1 >= 2) {
          
          i_F0 <- which.max(OGF3_pred[1:i_P1])
          F0 <- extremum_time(i_F0, Wderivs$OGF3, to = i_P1)
          
          if (isTRUE(all.equal(F0, t[i_P1])) || isTRUE(all.equal(F0, min(t))))
            F0 <- NA_real_
        
        } else {
          F0 <- NA_real_
        }
        
        lagPoints[["OGF0"]] <- F0
      }
      
      ### PAA
      if ("paa" %in% op$lagPoints) {
        
        if (i_P1 >= 2) {
        
          PAA <- first_crossing_time(Wderivs$W4, W4_pred, 1L, i_P1)
          if (isTRUE(all.equal(PAA, t[i_P1])) || isTRUE(all.equal(PAA, min(t))))
            PAA <- NA_real_
          
        } else {
          PAA <- NA_real_
        }
        
        lagPoints[["PAA"]] <- PAA
      }
      
      ### Tangent method
      if ("tangent" %in% op$lagPoints) {
        
        W1_pred <- Wderivs$W1(t)
        
        i_star <- which.max(W1_pred)
        t_star <- extremum_time(i_star, Wderivs$W1)
        
        slope <- W1_pred[i_star]
        y_star <- Wderivs$W(t_star)
        
        y0 <- Wderivs$W(min(t))
        
        if (is.finite(slope) && abs(slope) > .Machine$double.eps) {
          
          t_lag_tangent <- t_star - (y_star-y0) / slope
          
          if (isTRUE(all.equal(t_lag_tangent, min(t))))
            t_lag_tangent <- NA_real_
        
        } else {
          t_lag_tangent <- NA_real_
        }
        
        lagPoints[["tangent"]] <- t_lag_tangent
      }
      
      ### Threshold
      if ("threshold" %in% op$lagPoints) {
        
        if (!is.null(thValue) && is.finite(thValue)) {
          
          y_vals <- Wderivs$W(t)
          
          y_thresh <- Wderivs$W(max(t)) * thValue # custom
          i_thresh <- which(y_vals >= y_thresh)
          
          if (length(i_thresh) > 0) {
            j <- min(i_thresh)
            t_lag_threshold <- t[j]
            if (refine && j > 1L)
              t_lag_threshold <- stats::uniroot(function(x) Wderivs$W(x) - y_thresh,
                t[c(j - 1L, j)], tol = .Machine$double.eps^0.75)$root
            
            if (isTRUE(all.equal(t_lag_threshold, min(t))))
              t_lag_threshold <- NA_real_
            
          } else {
            t_lag_threshold <- NA_real_
          }
          
        } else {
          t_lag_threshold <- NA_real_
        }
        
        lagPoints[["threshold"]] <- t_lag_threshold
      }
      
      
      ## Close to Asymptote
      
      ### F3
      if ("ogf3" %in% op$asyPoints)
        asyPoints[["OGF3"]] <- first_crossing_time(Wderivs$OGF3, OGF3_pred, i_P2, len)
            
      ### PDA
      if ("pda" %in% op$asyPoints)
        asyPoints[["PDA"]] <- first_crossing_time(Wderivs$W4, W4_pred, i_P2, len)
      
      
      ## Ontogenetic Growth Force
      
      if (any(c("ogfMax", "ogfMin") %in% op$ogfPoints)) { 
        OGF_pred <- Wderivs$OGF(t)
      }
      
      ### Fi - inflection point
      if ("ogfI" %in% op$ogfPoints) {
        
        ogfPoints[["Fi"]] <- t[i_Pi]
      }
      
      ### F1
      if ("ogfMax" %in% op$ogfPoints) {
        
        i_F1 <- which.max(OGF_pred[1:i_Pi])
        
        ogfPoints[["F1"]] <- extremum_time(i_F1, Wderivs$OGF, to = i_Pi)
      }
      
      ### F2
      if ("ogfMin" %in% op$ogfPoints) {
        
        i_F2 <- i_Pi - 1 + which.min(OGF_pred[i_Pi:len])
        
        ogfPoints[["F2"]] <- extremum_time(i_F2, Wderivs$OGF, maximum = FALSE, from = i_Pi)
      }
      
  
    } else {
      note <- "No inflection point found"
    }
    
  
  }
  
  
  list(
    note = note,
    iPoint = iPoint,
    ogfPoints = ogfPoints,
    accPoints = accPoints,
    lagPoints = lagPoints,
    asyPoints = asyPoints
  )
}


## Refine sign changes within continuous, finite sections of the curve
find_crossings <- function(t, fun, joins, tol = .Machine$double.eps^0.25, values = NULL) {
  if (length(joins) && length(t) > 1L) {
    span <- range(t)
    joins <- joins[is.finite(joins) & joins >= span[1L] & joins <= span[2L]]
    if (length(joins)) {
      cuts <- sort(unique(c(span, joins)))
      left <- cuts[-length(cuts)]
      right <- cuts[-1L]
      width <- right - left
      step <- pmin(width / 4, 16 * .Machine$double.eps * pmax(abs(left), abs(right)))
      ## Sample within each side of a join, where the derivative can be evaluated.
      t <- sort(unique(c(t, (left + step)[left %in% joins], (right - step)[right %in% joins])))
      values <- NULL
    }
  }

  if (is.null(values)) values <- fun(t)
  nonzero <- which(is.finite(values) & values != 0)
  roots <- directions <- numeric(0)
  if (length(nonzero) >= 2L) {
    for (j in which(diff(sign(values[nonzero])) != 0)) {
      i <- nonzero[j]
      k <- nonzero[j + 1L]
      if (any(!is.finite(values[i:k])) || any(joins >= t[i] & joins <= t[k]))
        next
      root <- stats::uniroot(fun, c(t[i], t[k]), f.lower = values[i], f.upper = values[k], tol = tol)$root
      roots <- c(roots, root)
      directions <- c(directions, sign(values[i]))
    }
  }
  list(time = roots, direction = directions)
}


## Critical points of the summed trajectory, with one region per visible growth peak
compute_double_critical_points <- function(op, t, Wderivs, thValue = NULL) {
  emptyPhase <- list(iPoint = NA_real_, ogfPoints = list(F1 = NA_real_, F2 = NA_real_),
    accPoints = list(P1 = NA_real_, P2 = NA_real_), asyPoints = list(OGF3 = NA_real_, PDA = NA_real_))
  lag <- list(OGF0 = NA_real_, PAA = NA_real_, tangent = NA_real_, threshold = NA_real_)
  phase <- rep(list(emptyPhase), 2L)
  note <- NULL
  totalInflection <- NULL
  if (length(t) < 2L)
    return(c(emptyPhase, list(phase2 = emptyPhase, lagPoints = lag, note = NULL)))

  span <- range(t)
  joins <- Wderivs$joins
  section <- function(lower, upper) sort(unique(c(lower, t[t > lower & t < upper], upper)))

  ## Return only interior extrema, since an endpoint may truncate the feature
  extremum <- function(fun, lower, upper, maximum = TRUE) {
    grid <- section(lower, upper)
    idx <- seq_along(grid)
    values <- if (maximum) fun(grid) else -fun(grid)
    values[!is.finite(values)] <- -Inf
    i <- which.max(values)
    if (!length(i) || !i %in% idx[-c(1L, length(idx))] || !is.finite(values[i]))
      return(NA_real_)
    bracket <- grid[c(i - 1L, i + 1L)]
    if (any(!is.finite(values[c(i - 1L, i + 1L)])) || any(joins >= bracket[1L] & joins <= bracket[2L]))
      return(NA_real_)
    stats::optimize(fun, bracket, maximum = maximum)[[if (maximum) "maximum" else "minimum"]]
  }

  first_root <- function(fun, lower, upper) {
    root <- find_crossings(section(lower, upper), fun, joins)$time
    if (length(root)) root[1L] else NA_real_
  }

  requestPhases <- op$iPoints || length(op$ogfPoints) > 0L || length(op$accPoints) > 0L ||
    length(op$asyPoints) > 0L || any(c("ogf0", "paa", "tangent") %in% op$lagPoints)
  if (requestPhases) {
    crossings <- find_crossings(t, Wderivs$W2, joins)
    peaks <- crossings$time[crossings$direction > 0]
    valleys <- crossings$time[crossings$direction < 0]
    windows <- vector("list", 2L)

    ## The intervening minimum of growth rate separates the two regional searches
    if (length(peaks) == 2L) {
      between <- valleys[valleys > peaks[1L] & valleys < peaks[2L]]
      if (length(between) == 1L)
        windows <- list(c(span[1L], peaks[1L], between), c(between, peaks[2L], span[2L]))
    } else if (length(peaks) == 1L) {
      inRange <- which(Wderivs$phaseTimes >= span[1L] & Wderivs$phaseTimes <= span[2L])
      if (length(inRange) == 1L) {
        windows[[inRange]] <- c(span[1L], peaks, span[2L])
      } else if (op$iPoints) {
        ## Report the peak of the summed curve when it cannot be assigned to a phase.
        phase[[1L]]$iPoint <- peaks[1L]
        totalInflection <- TRUE
      }
    }
    if (isTRUE(totalInflection))
      note <- "Only one growth-rate peak was detected. The reported inflection is for the total curve."
    else if (any(lengths(windows) == 0L))
      note <- "The evaluated time interval does not resolve both growth phases."

    for (i in which(lengths(windows) > 0L)) {
      interval <- windows[[i]]
      left <- interval[1L]
      inflection <- interval[2L]
      right <- interval[3L]
      if (op$iPoints)
        phase[[i]]$iPoint <- inflection

      needP1 <- "accMax" %in% op$accPoints || (i == 1L && any(c("ogf0", "paa") %in% op$lagPoints))
      needP2 <- "accMin" %in% op$accPoints || (i == 2L && length(op$asyPoints) > 0L)
      if (needP1)
        phase[[i]]$accPoints$P1 <- extremum(Wderivs$W2, left, inflection)
      if (needP2)
        phase[[i]]$accPoints$P2 <- extremum(Wderivs$W2, inflection, right, maximum = FALSE)
      if ("ogfMax" %in% op$ogfPoints)
        phase[[i]]$ogfPoints$F1 <- extremum(Wderivs$OGF, left, inflection)
      if ("ogfMin" %in% op$ogfPoints)
        phase[[i]]$ogfPoints$F2 <- extremum(Wderivs$OGF, inflection, right, maximum = FALSE)
    }

    P1 <- phase[[1L]]$accPoints$P1
    if (is.finite(P1)) {
      if ("ogf0" %in% op$lagPoints) lag$OGF0 <- extremum(Wderivs$OGF3, span[1L], P1)
      if ("paa" %in% op$lagPoints) lag$PAA <- first_root(Wderivs$W4, span[1L], P1)
    }
    if ("tangent" %in% op$lagPoints && length(windows[[1L]])) {
      inflection <- windows[[1L]][2L]
      slope <- Wderivs$W1(inflection)
      if (is.finite(slope) && slope > .Machine$double.eps) {
        onset <- inflection - (Wderivs$W(inflection) - Wderivs$W(span[1L])) / slope
        if (is.finite(onset) && onset > span[1L] && onset <= span[2L]) lag$tangent <- onset
      }
    }

    P2 <- phase[[2L]]$accPoints$P2
    if (is.finite(P2)) {
      if ("ogf3" %in% op$asyPoints) phase[[2L]]$asyPoints$OGF3 <- first_root(Wderivs$OGF3, P2, span[2L])
      if ("pda" %in% op$asyPoints) phase[[2L]]$asyPoints$PDA <- first_root(Wderivs$W4, P2, span[2L])
    }
  }

  ## Threshold is global, as in Single, and can be reached during either phase
  if ("threshold" %in% op$lagPoints && length(thValue) && is.finite(thValue)) {
    end <- Wderivs$W(span)
    target <- end[2L] * thValue
    if (all(is.finite(end)) && target > end[1L] && target <= end[2L])
      lag$threshold <- stats::uniroot(function(x) Wderivs$W(x) - target, span)$root
  }

  ## Acceleration extrema also serve as anchors for onset and late descriptors
  for (i in 1:2) {
    if (!"accMax" %in% op$accPoints) phase[[i]]$accPoints$P1 <- NA_real_
    if (!"accMin" %in% op$accPoints) phase[[i]]$accPoints$P2 <- NA_real_
  }
  c(phase[[1L]], list(phase2 = phase[[2L]], lagPoints = lag, note = note, totalInflection = totalInflection))
}


## Area Under the Curve calculation
auc_interval <- function(op, t) {
  if (op$aucInterval) list(aucLower = op$aucLower, aucUpper = op$aucUpper)
  else list(aucLower = min(t, na.rm = TRUE), aucUpper = max(t, na.rm = TRUE))
}


## Show shared bounds once and identify the setups when bounds differ.
add_auc_interval_notes <- function(table, rows, time) {
  intervals <- unique(lapply(rows, `[[`, "interval"))
  for (i in seq_along(intervals)) {
    interval <- intervals[[i]]
    bounds <- format(unlist(interval, use.names = FALSE), digits = 15L, trim = TRUE)
    note <- sprintf("Integration interval (%s) from %s to %s.", time, bounds[1L], bounds[2L])
    key <- paste0("aucInterval", i)
    if (length(intervals) == 1L) {
      table$setNote(key, note, init = FALSE)
    } else {
      selected <- Filter(function(row) identical(row$interval, interval), rows)
      labels <- unique(vapply(selected, `[[`, character(1L), "label"))
      add_note(key, paste(labels, collapse = ", "), note, table)
    }
  }
}


##
compute_auc <- function(
    op,
    t,
    Wderivs,
    interval = auc_interval(op, t),
    collectNotes = TRUE
) {
  
  aucGf <- NA_real_
  aucSgr <- NA_real_
  aucGfSgr <- NA_real_
  
  notes <- character(0)
  
  safe_integrate <- function(fun, label) {
    tryCatch(
      stats::integrate(fun, lower = interval$aucLower, upper = interval$aucUpper)$value,
      error = function(e) {
        if (collectNotes)
          notes <<- c(notes, paste0(label, " AUC could not be computed: ", conditionMessage(e)))
        NA_real_
      }
    )
  }
  
  if ("growthFunction" %in% op$aucFunction)
    aucGf <- safe_integrate(Wderivs$W, "Growth function")
  
  if ("squaredRate" %in% op$aucFunction)
    aucSgr <- safe_integrate(Wderivs$W1s, "Squared growth rate")
  
  if ("gfSquaredRate" %in% op$aucFunction)
    aucGfSgr <- safe_integrate(Wderivs$W_W1s, "Weighted squared growth rate")
  
  list(
    interval = interval,
    metrics = list(aucGf = aucGf, aucSgr = aucSgr, aucGfSgr = aucGfSgr),
    note = if (length(notes)) paste(unique(notes), collapse = " ") else NULL
  )
}


# AUC output and relative ranks.
auc_result_rows <- function(op, profiles, setup, label) {
  metrics <- c(growthFunction = "aucGf", squaredRate = "aucSgr", gfSquaredRate = "aucGfSgr")
  selected <- unname(metrics[names(metrics) %in% op$aucFunction])
  rows <- lapply(profiles, function(profile) lapply(selected, function(metric) {
    auc <- profile$auc
    list(id = paste0(profile$id, "_", metric), profileId = profile$id, setup = setup$setupId, response = setup$var,
         label = label, profile = profile$name, metric = metric, interval = auc$interval,
         estimate = auc$metrics[[metric]], draws = if (!is.null(auc$draws)) auc$draws[metric, ], note = auc$note)
  }))
  unlist(rows, recursive = FALSE, use.names = FALSE)
}


## Rank each descriptor against the largest comparable AUC.
rank_auc_profiles <- function(rows, ci) {
  response <- vapply(rows, `[[`, character(1L), "response")
  metric <- vapply(rows, `[[`, character(1L), "metric")
  lower <- vapply(rows, function(row) row$interval$aucLower, numeric(1L))
  upper <- vapply(rows, function(row) row$interval$aucUpper, numeric(1L))
  key <- interaction(response, metric, match(lower, unique(lower)), match(upper, unique(upper)), drop = TRUE)
  estimates <- vapply(rows, `[[`, numeric(1L), "estimate")
  betweenFits <- FALSE
  for (group in split(seq_along(rows), key)) {
    group <- group[is.finite(estimates[group])]
    if (!length(group) || max(estimates[group]) <= 0) next
    ranks <- 100 * (estimates[group] / max(estimates[group]))
    rankDraws <- NULL
    if (ci) {
      fits <- vapply(rows[group], `[[`, character(1L), "setup")
      draws <- lapply(rows[group], `[[`, "draws")
      if (all(lengths(draws) > 0L)) {
        betweenFits <- betweenFits || length(unique(fits)) > 1L
        draws <- do.call(rbind, draws)
        complete <- colSums(is.finite(draws)) == nrow(draws)
        maxima <- apply(draws, 2L, max)
        valid <- complete & is.finite(maxima) & maxima > 0
        rankDraws <- matrix(NA_real_, nrow(draws), ncol(draws))
        if (any(valid)) rankDraws[, valid] <- 100 * sweep(draws[, valid, drop = FALSE], 2L, maxima[valid], "/")
      }
    }
    for (j in seq_along(group)) {
      rows[[group[j]]]$rank <- ranks[j]
      if (!is.null(rankDraws)) rows[[group[j]]]$rankDraws <- rankDraws[j, ]
    }
  }
  list(rows = rows, betweenFits = betweenFits)
}


# Fitted profiles used by the critical-point and AUC tables and the plots.
evaluate_curve_profiles <- function(op, t, setup, fittedpar, mspec, checkpoint, seed) {
  pointsRequested <- op$iPoints || any(lengths(list(op$lagPoints, op$ogfPoints, op$accPoints, op$asyPoints)) > 0L)
  aucRequested <- length(op$aucFunction) > 0L
  plotsRequested <- op$growthPlots || op$growthComparisonPlots
  profiles <- fittedpar$profiles
  select <- function(requested, byProfile) {
    if (!requested) return(integer())
    if (byProfile) seq_along(profiles) else 1L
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
      if (joint && !is.null(draws)) profileDraws <- profile$design %*% draws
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
