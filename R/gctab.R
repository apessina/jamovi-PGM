
# functions to populate results tables

## Note helper
add_note <- function(key, ref, note, table) {
  
  if (!is.null(note)) {
    
    table$setNote(
      key  = key, 
      # Keep literal brackets from being read as a translation context.
      note = chartr("[]", "\uFF3B\uFF3D", paste(ref, "-", note)),
      init = FALSE
    )
    
  }
  
}


## Estimation info
populate_etable <- function(
  table,
  setup,
  label,
  est,
  opt,
  fixedInfo = NULL,
  asymptote = NULL,
  randomInfo = NULL,
  weq,
  ceq,
  note = NULL
) {
  
  Li <- 0
  
  Li <- Li + 1
  table$addRow(
    rowKey  = paste0(setup, "L", Li),
    
    values  = list(
      var   = label,
      category = "Estimator",
      method = est
    )
  )
  
  Li <- Li + 1
  table$addRow(
    rowKey  = paste0(setup, "L", Li),
    
    values  = list(
      category = "Optimization",
      method = opt
    )
  )
  
  if (!is.null(fixedInfo)) {
    Li <- Li + 1
    table$addRow(
      rowKey = paste0(setup, "L", Li),
      
      values = list(
        category = "Fixed Effects",
        method = fixedInfo
      )
    )
  }
  
  asymptote <- trimws(if (is.null(asymptote)) "" else asymptote)
  fixA <- nzchar(asymptote)
  if (fixA) {
    Li <- Li + 1
    table$addRow(
      rowKey = paste0(setup, "L", Li),
      
      values = list(
        category = "Asymptote",
        method = paste0("Fixed in ", asymptote)
      )
    )
  }
  
  if (!is.null(randomInfo)) {
    Li <- Li + 1
    table$addRow(
      rowKey  = paste0(setup, "L", Li),
      
      values  = list(
        category = "Random Effects",
        method = randomInfo
      )
    )
  }
  
  Li <- Li + 1
  table$addRow(
    rowKey  = paste0(setup, "L", Li),
    
    values  = list(
      category = "Weight Function",
      method = weq
    )
  )
  
  Li <- Li + 1
  table$addRow(
    rowKey  = paste0(setup, "L", Li),
    
    values  = list(
      category = "Residual Correlation",
      method = ceq
    )
  )
  
  add_note(key = setup, ref = label, note, table)
}


## Parameters info
populate_ptable <- function(table, setup, label, rows, note = NULL) {
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    parameter <- if (is.null(row$profile)) row$parameter else paste0(row$parameter, " [", row$profile, "]")
    table$addRow(rowKey = paste0(setup, "L", i), values = list(
      var = if (i == 1L) label, Parameter = parameter, Estimate = row$estimate,
      SE = row$se, Lower = row$lower, Upper = row$upper))
  }
  add_note(key = setup, ref = label, note, table)
}


populate_parameter_contrasts <- function(table, setup, label, rows, adjustment) {
  table$setVisible(TRUE)
  table$getColumn("p")$setTitle(switch(adjustment, none = "p-value",
    holm = "p-value (Holm)", bonferroni = "p-value (Bonferroni)"))
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    key <- paste0(setup, "C", i)
    table$addRow(rowKey = key, values = list(
      var = if (i == 1L) label, Parameter = row$parameter, Profile1 = row$first, Profile2 = row$second,
      Difference = row$difference, SE = row$se, p = row$p))
    stars <- sum(row$p < c(.05, .01, .001), na.rm = TRUE)
    if (stars > 0L) table$addSymbol(col = "Parameter", symbol = strrep("*", stars), rowKey = key)
  }
  table$setNote("significance", "* p < .05, ** p < .01, *** p < .001", init = FALSE)
}


## Random-effects variance components
populate_rtable <- function(
    table,
    setup,
    label,
    randomdf,
    note = NULL
) {
  
  if (!is.data.frame(randomdf)) {
    stop("ERROR: randomdf must be a dataframe in populate_rtable()")
  }
  
  for (i in seq_len(nrow(randomdf))) {
    table$addRow(
      rowKey = paste0(setup, "R", i),
      values = list(
        var = if (i == 1) label,
        Group = randomdf$group[i],
        Parameter = randomdf$parameter[i],
        SD = randomdf$sd[i]
      )
    )
  }
  
  add_note(key = setup, ref = label, note = note, table = table)
}


## Goodness of Fit metrics
populate_goftable <- function(
  table,
  setup,
  label,
  metrics,
  note = NULL,
  lrt = NULL
) {

  if (!is.list(metrics)) {
    stop("ERROR: metrics must be a list in populate_goftable()")
  }  
  
  table$setRow(
  
    rowKey = setup,
    
    values = list(
      var   = label,
      AIC   = metrics$AIC,
      AICc  = metrics$AICc,
      BIC   = metrics$BIC,
      r2    = metrics$R2,
      r2adj = metrics$R2adj,
      logLik = lrt$logLik,
      LR = lrt$LR,
      df = lrt$df,
      p = lrt$p
    )
  
  )
  
  add_note(key = setup, ref = label, note, table)
}

## Error metrics
populate_emtable <- function(
  table,
  setup,
  label,
  metrics,
  note = NULL
) {
  
  if (!is.list(metrics)) {
    stop("ERROR: metrics must be a list in populate_emtable()")
  }
  
  table$setRow(
    
    rowKey = setup, 
    
    values = list(
      var   = label,
      RMSE  = metrics$RMSE,
      MAE   = metrics$MAE,
      MedAE = metrics$MedAE,
      sMAPE = metrics$sMAPE,
      RRMSE = metrics$RRMSE*100
    )
  
  )

  add_note(key = setup, ref = label, note, table)
}

## Critical points location
pgm_critical_tables <- function(results, op) {
  double <- op$modelPhase == "double"
  first <- op$iPoints || any(lengths(list(op$lagPoints, op$ogfPoints, op$accPoints)) > 0L)
  requested <- first || length(op$asyPoints) > 0L
  ## The jamovi compiler omits visibility conditions on result groups.
  results$critPoints$setVisible(double && requested)
  results$critPointsTable$setVisible(!double && requested)
  results$critPoints$phase1Table$setVisible(double && first)
  results$critPoints$phase2Table$setVisible(FALSE)
  if (double) list(results$critPoints$phase1Table, results$critPoints$phase2Table)
  else list(results$critPointsTable)
}


## Keep the estimates and intervals in the same point order.
pgm_critical_point_times <- function(critPoints, phase2 = FALSE) {
  cp <- if (phase2) critPoints$phase2 else critPoints
  points <- list(P1 = cp$accPoints$P1, F1 = cp$ogfPoints$F1, iPoint = cp$iPoint,
    F2 = cp$ogfPoints$F2, P2 = cp$accPoints$P2, F3 = cp$asyPoints$OGF3, PDA = cp$asyPoints$PDA)
  if (phase2) return(setNames(points, paste0(names(points), "p")))
  lag <- cp$lagPoints
  c(list(F0 = lag$OGF0, PAA = lag$PAA, Tangent = lag$tangent, Threshold = lag$threshold), points)
}


format_draw_count <- function(identified, n) {
  if (!is.na(identified)) sprintf("%d/%d (%.1f%%)", identified, n, 100 * identified / n)
}


##
populate_cptable <- function(tables, setup, label, axes, cp, estimates, intervals = NULL, profile = NULL) {
  noteLabel <- if (is.null(profile)) label else paste0(label, " (", profile, ")")
  keys <- as.character(rownames(estimates))
  for (i in seq_along(tables)) {
    table <- tables[[i]]
    selected <- keys[endsWith(keys, "p") == (i == 2L)]
    if (!length(selected)) {
      if (i == 1L && table$visible) {
        note <- if (is.null(cp$note)) "No requested critical point was located." else cp$note
        add_note(setup, noteLabel, note, table)
      }
      next
    }

    table$setVisible(TRUE)
    for (key in selected) {
      point <- sub("^iPoint", "I", sub("p$", "\u2032", key))
      if (key == "iPointTotal") point <- "I (Total Curve)"
      identified <- if (!is.null(intervals)) intervals$identified[[key]] else NA_integer_
      count <- format_draw_count(identified, intervals$n)
      for (axis in seq_along(axes)) {
        estimate <- estimates[key, axis]
        limits <- if (!is.null(intervals)) c(intervals$lower[key, axis], intervals$upper[key, axis])
        ## Omit repeated labels to keep the same row layout as the parameter table.
        table$addRow(rowKey = paste0(setup, "CP", key, axis), values = list(
          var = if (key == selected[1L] && axis == 1L) label,
          Profile = if (key == selected[1L] && axis == 1L) profile,
          Point = if (axis == 1L) point, Axis = axes[axis],
          Estimate = if (is.finite(estimate)) estimate,
          Lower = if (length(limits)) if (is.finite(limits[1L])) limits[1L] else "-",
          Upper = if (length(limits)) if (is.finite(limits[2L])) limits[2L] else "-",
          Identified = if (axis == 1L) count))
      }
    }
    counts <- intervals$identified[selected]
    note <- c(if (i == 1L) cp$note,
      if (anyNA(counts)) "The coefficient covariance matrix is unavailable or invalid.",
      if (any(counts < 0.95 * intervals$n, na.rm = TRUE)) "Limits are omitted below 95% identification.",
      if (any(counts >= 0.95 * intervals$n & counts < intervals$n, na.rm = TRUE))
        "Limits with incomplete identification are conditional on the point being found.")
    if (length(note)) add_note(setup, noteLabel, paste(note, collapse = " "), table)
    if (!is.null(intervals))
      table$setNote("criticalPointSimulation", paste("Approximate pointwise intervals by coefficient simulation.",
        "Limits require at least 95% valid draws."), init = FALSE)
  }
}


##
populate_profile_points <- function(tables, op, label, axes, profiles) {
  scopes <- character()
  for (profile in profiles) {
    cp <- profile$cp
    if (length(tables) == 2L && any(!is.na(unlist(cp))))
      scopes <- c(scopes, if (isTRUE(cp$totalInflection)) "Total Curve" else "First Phase")
    name <- if (op$critPointFixedEffects) {
      if (is.null(profile$name)) "Reference" else profile$name
    }
    id <- if (op$critPointFixedEffects) profile$id else profile$referenceId
    populate_cptable(tables, id, label, axes, cp, profile$estimates, profile$intervals, name)
  }
  scopes
}


##
populate_auctable <- function(table, rows, op) {

  ranked <- if (op$aucRank) rank_auc_profiles(rows, op$aucCI) else list(rows = rows, betweenFits = FALSE)
  descriptors <- c(aucGf = "Growth function", aucSgr = "Squared rate", aucGfSgr = "Weighted rate²")
  firstProfile <- !duplicated(vapply(ranked$rows, `[[`, character(1L), "profileId"))
  setups <- vapply(ranked$rows, `[[`, character(1L), "setup")
  firstSetup <- !duplicated(setups)

  for (i in seq_along(ranked$rows)) {
    row <- ranked$rows[[i]]
    profile <- if (op$aucFixedEffects) {
      if (is.null(row$profile)) "Reference" else row$profile
    }
    estimates <- list(AUC = row$estimate)
    draws <- list(AUC = row$draws)
    if (op$aucRank) {
      estimates["Rank (%)"] <- list(row$rank)
      draws["Rank (%)"] <- list(row$rankDraws)
    }
    for (stat in names(estimates)) {
      first <- stat == "AUC"
      estimate <- estimates[[stat]]
      estimated <- length(estimate) && is.finite(estimate)
      interval <- if (op$aucCI) simulation_summary(draws[[stat]])
      table$addRow(rowKey = paste0(row$id, if (first) "_auc" else "_rank"), values = list(
        var = if (first && firstSetup[i]) row$label, Profile = if (first && firstProfile[i]) profile,
        Descriptor = if (first) unname(descriptors[[row$metric]]), Statistic = stat,
        Estimate = if (estimated) estimate else "-",
        Lower = if (op$aucCI) if (estimated && is.finite(interval$lower)) interval$lower else "-",
        Upper = if (op$aucCI) if (estimated && is.finite(interval$upper)) interval$upper else "-",
        Valid = if (op$aucCI) format_draw_count(interval$identified, op$aucCISamples)))
    }
    if (firstProfile[i] && !is.null(row$note)) {
      noteLabel <- if (is.null(profile)) row$label else paste0(row$label, " (", profile, ")")
      add_note(row$profileId, noteLabel, row$note, table)
    }
  }

  add_auc_interval_notes(table, rows[firstProfile], op$time)
  if (op$aucRank)
    table$setNote("aucRank", paste("Rank (%) is relative to the largest AUC for the same response, descriptor",
                                   "and time interval among the displayed estimates."), init = FALSE)
  if (op$aucCI)
    table$setNote("aucSimulation", paste("Approximate pointwise intervals by coefficient simulation.",
                                         "Limits require at least 95% valid draws."), init = FALSE)
  if (ranked$betweenFits)
    table$setNote("aucRankFits", "Rank intervals across different model setups assume independent fitted coefficients.",
                  init = FALSE)
}


parameter_results <- function(fittedpar, mspec, estimates, contrasts, adjustment) {
  profiles <- fittedpar$profiles
  covariance <- fittedpar$covmAll
  parameters <- intersect(unique(c(unname(mspec$naturalNames), "A2")), names(profiles[[1L]]$beta))
  ## The specification's Jacobian at zero identifies the components of each parameter.
  dependencies <- mspec$jacobian(profiles[[1L]]$eta * 0) != 0
  gradients <- lapply(profiles, function(p) mspec$jacobian(p$eta) %*% p$design)
  wald_se <- function(gradient) {
    if (is.null(covariance) || any(!is.finite(gradient))) return(NA_real_)
    sqrt(max(0, drop(gradient %*% covariance %*% gradient)))
  }
  estimateRows <- contrastRows <- list()
  for (parameter in parameters) {
    components <- dependencies[parameter, ]
    variables <- unique(unlist(fittedpar$fixedTerms[names(components)[components]], use.names = FALSE))
    designs <- do.call(rbind, lapply(profiles, function(p) as.vector(p$design[components, , drop = FALSE])))
    ## Compare distinct designs for this parameter, even if some fitted estimates agree.
    selected <- which(!duplicated(designs))
    labels <- vapply(profiles[selected], function(p) {
      profile_label(p$settings[names(p$settings) %in% variables])
    }, character(1L))
    if (estimates) {
      for (j in seq_along(selected)) {
        i <- selected[j]
        p <- profiles[[i]]
        estimate <- p$beta[[parameter]]
        se <- wald_se(gradients[[i]][parameter, ])
        limits <- parameter_interval(p, parameter, components, se, covariance, mspec)
        estimateRows[[length(estimateRows) + 1L]] <- list(parameter = parameter,
                                                          profile = if (length(variables)) labels[j], estimate = estimate, se = se, lower = limits[1L], upper = limits[2L])
      }
    }
    if (!contrasts || length(selected) < 2L) next
    pairs <- utils::combn(seq_along(selected), 2L)
    rows <- lapply(seq_len(ncol(pairs)), function(k) {
      pair <- rev(pairs[, k])
      i <- selected[pair[1L]]
      j <- selected[pair[2L]]
      difference <- profiles[[i]]$beta[[parameter]] - profiles[[j]]$beta[[parameter]]
      se <- wald_se(gradients[[i]][parameter, ] - gradients[[j]][parameter, ])
      z <- if (is.finite(difference) && is.finite(se) && se > 0) difference / se else NA_real_
      list(parameter = parameter, first = labels[pair[1L]], second = labels[pair[2L]],
           difference = difference, se = se, p = 2 * stats::pnorm(-abs(z)))
    })
    p <- stats::p.adjust(vapply(rows, `[[`, numeric(1L), "p"), method = adjustment, n = length(rows))
    for (k in seq_along(rows)) rows[[k]]$p <- p[k]
    contrastRows <- c(contrastRows, rows)
  }
  list(estimates = estimateRows, contrasts = contrastRows)
}
