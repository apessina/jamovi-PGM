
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
        p          = pardf$parp[i]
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
  requested <- op$iPoints || any(lengths(list(op$lagPoints, op$ogfPoints, op$accPoints, op$asyPoints)) > 0L)
  ## The jamovi compiler omits visibility conditions on result groups.
  results$critPoints$setVisible(double && requested)
  if (double) list(results$critPoints$phase1Table, results$critPoints$phase2Table)
  else list(results$critPointsTable)
}


init_cptable <- function(table, setup, label, taxis, daxis) {
  table$addRow(rowKey = paste0(setup, "_time"), values = list(var = label, Axis = taxis))
  table$addRow(rowKey = paste0(setup, "_dep"), values = list(Axis = daxis))
}


populate_cptable <- function(
  table,
  setup,
  label,
  taxis, # name of time variable
  daxis, # name of dep variable
  critPoints, # list of critical points
  dfunc, # function of dep variable
  note = critPoints$note,
  phase2 = FALSE
) {
  if (!is.list(critPoints))
    stop("ERROR: critPoints must be a list in populate_cptable()")

  ## Use the same critical locations for time and fitted response coordinates
  cp <- if (phase2) critPoints$phase2 else critPoints
  points <- list(P1 = cp$accPoints$P1, F1 = cp$ogfPoints$F1, iPoint = cp$iPoint,
    F2 = cp$ogfPoints$F2, P2 = cp$accPoints$P2, F3 = cp$asyPoints$OGF3, PDA = cp$asyPoints$PDA)
  if (phase2) {
    if (!any(is.finite(unlist(points))))
      return()
    names(points) <- paste0(names(points), "p")
    table$setVisible(TRUE)
  } else {
    lag <- cp$lagPoints
    points <- c(list(F0 = lag$OGF0, PAA = lag$PAA,
      Tangent = lag$tangent, Threshold = lag$threshold), points)
  }

  table$setRow(
    rowKey = paste0(setup, "_time"), values = c(list(var = label, Axis = taxis), points)
  )
  response <- lapply(points, function(x) if (is.finite(x)) dfunc(x) else NA_real_)
  table$setRow(
    rowKey = paste0(setup, "_dep"), values = c(list(Axis = daxis), response)
  )

  if (!phase2)
    add_note(key = setup, ref = label, note = note, table = table)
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
