
# functions to populate results tables

## Note helper
add_note <- function(key, ref, note, table) {
  
  if (!is.null(note)) {
    
    table$setNote(
      key  = key, 
      note = paste(ref, "-", note),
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
populate_ptable <- function(
  table,
  setup,
  label,
  pardf,
  note = NULL
) {
  
  if (!is.data.frame(pardf)) {
    stop("ERROR: pardf must be a dataframe in populate_ptable()")
  }
  
  for (i in seq_len(nrow(pardf))) {
    
    table$addRow(
      
      rowKey = paste0(setup, "L", i),
      
      values = list(
        var        = if (i == 1) label,
        Parameter  = rownames(pardf)[i],
        Estimate   = pardf$parvalue[i],
        SE         = pardf$parerror[i],
        Lower      = pardf$parlower[i],
        Upper      = pardf$parupper[i],
        p          = if (is.finite(pardf$parp[i])) pardf$parp[i] else "-"
      )
      
    )
    
  }
  
  add_note(key = setup, ref = label, note, table)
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
  note = NULL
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
      r2adj = metrics$R2adj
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

## Area Under the Curve metrics
populate_auctable <- function(
  table,
  setup,
  label,
  interval,
  metrics, 
  note = NULL
) {

  if (!is.list(metrics)) {
    stop("ERROR: metrics must be a list in populate_auctable()")
  }
    
  table$setRow(
      
    rowKey = setup, 
    
    values = list(
      var   = label,
      Lower = interval$aucLower,
      Upper = interval$aucUpper,
      gf    = metrics$aucGf,
      sgr   = metrics$aucSgr,
      gfSgr = metrics$aucGfSgr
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


populate_cptable <- function(tables, setup, label, axes, cp, estimates, intervals = NULL) {
  keys <- as.character(rownames(estimates))
  for (i in seq_along(tables)) {
    table <- tables[[i]]
    selected <- keys[endsWith(keys, "p") == (i == 2L)]
    if (!length(selected)) {
      if (i == 1L && table$visible) {
        note <- if (is.null(cp$note)) "No requested critical point was located." else cp$note
        add_note(setup, label, note, table)
      }
      next
    }

    table$setVisible(TRUE)
    for (key in selected) {
      point <- sub("^iPoint", "I", sub("p$", "\u2032", key))
      if (key == "iPointTotal") point <- "I (Total Curve)"
      identified <- if (!is.null(intervals)) intervals$identified[[key]] else NA_integer_
      count <- if (!is.na(identified)) sprintf("%d/%d (%.1f%%)", identified, intervals$n,
        100 * identified / intervals$n)
      for (axis in seq_along(axes)) {
        estimate <- estimates[key, axis]
        limits <- if (!is.null(intervals)) c(intervals$lower[key, axis], intervals$upper[key, axis])
        ## Omit repeated labels to keep the same row layout as the parameter table.
        table$addRow(rowKey = paste0(setup, "CP", key, axis), values = list(
          var = if (key == selected[1L] && axis == 1L) label,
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
    if (length(note)) add_note(setup, label, paste(note, collapse = " "), table)
    if (!is.null(intervals))
      table$setNote("criticalPointSimulation", "Approximate pointwise intervals by coefficient simulation.", init = FALSE)
  }
}


## Populate the Rank column of aucTable
rank_auctable <- function(
  table,
  aucs
) {
  
  aucDataFrame <- as.data.frame(
    do.call(
      rbind,
      lapply(aucs, function(x) {
        unlist(
          x$metrics[c(
            "aucGf",
            "aucSgr",
            "aucGfSgr"
          )]
        )
      })
    )
  )
  
  maxValues <- vapply(
    aucDataFrame,
    function(x) {
      x <- x[is.finite(x)]
      if (!length(x))
        return(NA_real_)
      max(x)
    },
    numeric(1)
  )
  maxValues[maxValues == 0] <- NA_real_
  
  rankDataFrame <- sweep(
    aucDataFrame,
    MARGIN = 2,
    STATS = maxValues,
    FUN = "/"
  ) * 100
  
  for (setupId in rownames(rankDataFrame)) {
    table$setRow(
      
      rowKey = setupId,
      
      values = list(
        gfRank    = rankDataFrame[setupId, "aucGf", drop = TRUE],
        sgrRank   = rankDataFrame[setupId, "aucSgr", drop = TRUE],
        gfSgrRank = rankDataFrame[setupId, "aucGfSgr", drop = TRUE]
      )
      
    )
  }
  
}
