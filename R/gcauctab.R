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


populate_auctable <- function(table, rows, op) {
  ranked <- if (op$aucRank) rank_auc_profiles(rows, op$aucCI) else list(rows = rows, betweenFits = FALSE)
  descriptors <- c(aucGf = "Growth function", aucSgr = "Squared rate", aucGfSgr = "Weighted rate²")
  firstProfile <- !duplicated(vapply(ranked$rows, `[[`, character(1L), "profileId"))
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
        var = if (first && firstProfile[i]) row$label, Profile = if (first && firstProfile[i]) profile,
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
