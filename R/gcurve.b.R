gcurveClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
    "gcurveClass",
    inherit = gcurveBase,
    private = list(
      
      .init = function() {
        
        op <- self$options
        results <- self$results
        
        hasDeps <- length(op$deps) > 0L
        hasTime <- length(op$time) > 0L
        
        setups <- pgm_resolve_modeling(
          modeling = op$modeling,
          deps = op$deps,
          validate = FALSE
        )
        
        results$documentation$setVisible(!(hasDeps && hasTime))
        pgm_critical_tables(results, op)
        
        for (setup in setups) {
          
          setupId <- setup$setupId
          label <- paste0(setup$var, ": ", setup$setupLabel)
          
          results$modelEval$gofTable$addRow(
            rowKey = setupId,
            values = list(var = label)
          )
          
          results$modelEval$emTable$addRow(
            rowKey = setupId,
            values = list(var = label)
          )
          
          results$aucTable$addRow(
            rowKey = setupId,
            values = list(var = label)
          )
          
        }
      },
      
      .run = function() {
        
        ##### Data -----
        
        ## Option values into shorter variable names
        op <- self$options
        results <- self$results
        deps <- op$deps
        time <- op$time
        corrGroups <- op$corrGroups
        cpTables <- pgm_critical_tables(results, op)
        
        ## Get required data
        if (length(deps) == 0L || length(time) == 0L)
          return()
        
        if (isTRUE(op$aucInterval) && op$aucUpper <= op$aucLower) {
          jmvcore::reject(
            "The upper AUC limit must be greater than the lower limit"
          )
        }
        
        phases <- if (op$modelPhase == "double") 2L else 1L
        for (table in cpTables) {
          table$deleteRows()
          for (key in names(table$notes)) table$setNote(key, NULL)
        }
        fixedTermBlocks <- pgm_effect_terms(op$fixedTerms, op$fixedTerms2, op$modelParam, phases)
        randomGroupBlocks <- pgm_effect_terms(op$randomGroups, op$randomGroups2, op$modelParam, phases)
        data <- self$data
        
        ## Convert time to appropriate data type
        data[[time]] <- jmvcore::toNumeric(data[[time]])
        
        
        ##### Curve Resolution -----
        
        ## Giving time a new "resolution" for smooth lines
        if (length(unique(na.omit(data[[time]]))) < 2)
          jmvcore::reject("At least two different time values are required")

        trangeGlobal <- range(data[[time]], na.rm = TRUE)
        tnewSize <- min(3000, 
          max(500, round(diff(trangeGlobal) * op$timeAxisFactor))
        )
        tnewGlobal <- seq(trangeGlobal[1], trangeGlobal[2], length.out = tnewSize)
        
        
        ##### Model Setups Iteration -----
        
        ## Global variables
        ySamplesList <- list()
        curvesList <- list(tnewGlobal = tnewGlobal)
        cpList <- list()
        cpScopes <- character()
        results$growthPlot$clear()
        aucs <- list()
        equations <- list()
        
        ## Modeling Setup Array
        setups <- pgm_resolve_modeling(modeling = op$modeling, deps = deps)
        
        for (setup in setups) {
          
          setupId <- setup$setupId
          setupLabel <- setup$setupLabel
          dep <- setup$var
          model <- setup$model
          evartype <- setup$errorVarType
          ecortype <- setup$errorCorType
          
          ## Build composite dep: Setup label for results output
          depSetupLabel <- paste0(dep,": ",setupLabel)
          
          ## Convert dep to appropriate data type
          data[[dep]] <- jmvcore::toNumeric(data[[dep]])  
          
          ## Select active terms before dropping observations for missing predictors
          fixA <- !is.null(ur_fixed_asymptote(setup$fixValue))
          meta <- ur_parameter_spec(model, op$modelParam, phases, fixA)
          fixedByParam <- pgm_active_terms(fixedTermBlocks, meta$naturalNames)
          randomByParam <- pgm_active_terms(randomGroupBlocks, meta$naturalNames)
          fixedTerms <- unique(unlist(fixedByParam, use.names = FALSE))
          randomGroups <- unique(unlist(randomByParam, use.names = FALSE))
          varsFit <- unique(c(time, dep, corrGroups, fixedTerms, randomGroups))
          datacln <- na.omit(data[, varsFit, drop = FALSE])
          
          ## Clean data vectors
          xraw <- datacln[[time]]
          yraw <- datacln[[dep]]
          
          ## Check if both variables have at least two unique values
          if (length(unique(xraw)) < 2 || length(unique(yraw)) < 2) {
            jmvcore::reject(
              "At least two unique (x, y) pairs are required for growth analysis"
            )
          }
          
          ##### Mean points -----
          samplesMean <- aggregate(yraw, by = list(xraw), FUN = mean, na.rm = TRUE)
          
          t <- samplesMean[[1]]
          y <- samplesMean[[2]]
          
          
          ##### Modeling -----
          
          ## Get model expression, parameters limits
          ## initial and transformed initial values
          mspec <- get_model_spec(
            model = model,
            t = t,
            y = y,
            parameterization = op$modelParam,
            double = phases == 2L,
            fixValue = setup$fixValue
          )
          
          ## Fit data -----
          fitData <- data.frame(
            t = as.numeric(xraw),
            y = as.numeric(yraw)
          )
          
          ### Grouping variables
          groupVars <- unique(c(corrGroups, randomGroups))
          for (g in groupVars)
            fitData[[g]] <- as.factor(datacln[[g]])
          
          ### Fixed-effect predictors
          for (v in setdiff(fixedTerms, groupVars))
            fitData[[v]] <- datacln[[v]]
          
          ## Fit -----
          fittedmodel <- pgm_fit(
            op       = op,
            fitData  = fitData,
            mspec    = mspec,
            fixedTerms = fixedByParam,
            randomTerms = randomByParam,
            evartype = evartype,
            ecortype = ecortype
          )

          
          ##### Parameters and evaluation -----
          
          fittedpar <- fitted_parameters(
            fit = fittedmodel$fit,
            mspec = mspec,
            fixedTerms = fittedmodel$fixedTerms,
            data = fittedmodel$fitData
          )
          betaHat <- fittedpar$beta
          
          fittedrandom <- NULL
          if (inherits(fittedmodel$fit, "nlme")) {
            fittedrandom <- fitted_random_effects(
              fit = fittedmodel$fit,
              randomGroups = fittedmodel$randomGroups,
              randomGroupLabels = fittedmodel$randomGroupLabels,
              mspec = mspec,
              betaTrans = fittedpar$betaTrans
            )
          }
          
          fittedeval <- fittedmodel_evaluation(
            op = op,
            fit = fittedmodel$fit,
            npar = fittedpar$nfixed
          )
          
          ##### dep Resolution -----
          
          ## Trim tnewGlobal unit the max value of t.
          ### This allows graphical comparison in the same plot,
          ### even if measures stopped at a certain age for one variable
          tnew <- if (phases == 2L) seq(min(t), max(t), length.out = tnewSize) else
            tnewGlobal[tnewGlobal >= min(t) & tnewGlobal <= max(t)]
          
          
          ##### Growth Function -----
          
          ## Get growth function and its derivatives
          Wderivs <- ur_derivative_functions(
            beta = betaHat,
            family = model,
            parameterization = op$modelParam,
            fixValue = setup$fixValue,
            phases = mspec$phases
          )

          
          ##### Critical Points by depSetupLabel -----
          criticalPoints <- if (phases == 2L) compute_double_critical_points else if (op$critPointCI)
            function(op, t, Wderivs, thValue) compute_critical_points(op, t, Wderivs, thValue, refine = TRUE)
          else compute_critical_points
          cp <- criticalPoints(
            op = op,
            t = tnew, 
            Wderivs = Wderivs,
            thValue = op$thValue
          )
          
          
          ##### AUC by setupId -----
          aucs[[setupId]] <- compute_auc(
            op      = op,
            t       = tnew, 
            Wderivs = Wderivs
          )
            
          
          ##### Results -----
          
          ## Estimation info
          if (op$estTables) {
            populate_etable(
              table = results$estTable,
              setup = setupId,
              label = depSetupLabel,
              est = fittedmodel$estInfo,
              opt = fittedmodel$optInfo,
              fixedInfo = fittedmodel$fixedInfo,
              asymptote = setup$fixValue,
              randomInfo = fittedmodel$randomInfo,
              weq = fittedmodel$evarEq,
              ceq = fittedmodel$ecorEq
            )
          }
          
          # Parameters info
          if (op$parTables) {
            note <- NULL
            if (any(lengths(fittedmodel$fixedTerms) > 0L))
              note <- paste0(
                "p-values are obtained on model estimation scale; ",
                "factor levels test contrast against reference level."
              )
            if (phases == 2L && fixA) {
              derived <- sprintf("A2 = %.5g at the reference profile (fixed final asymptote).", betaHat[["A2"]])
              note <- paste(c(note, derived), collapse = " ")
            }
            if (phases == 2L && op$modelParam == "Ti" &&
                (length(fixedByParam$logDeltaTi) || length(randomByParam$logDeltaTi)))
              note <- paste(c(note, "Terms assigned to Ti2 act on the interval between phases."), collapse = " ")
            
            populate_ptable(
              table = results$parTable,
              setup = setupId,
              label = depSetupLabel,
              pardf = fittedpar$pardf,
              note = note
            )
          }
          
          if (op$parTables && !is.null(fittedrandom) && nrow(fittedrandom) > 0L) {
            results$randomTable$setVisible(TRUE)
            populate_rtable(
              table = results$randomTable,
              setup = setupId,
              label = depSetupLabel,
              randomdf = fittedrandom
            )
          }
          
          # Goodness of Fit metrics
          if (any(!is.na(unlist(fittedeval$gof)))) {
            populate_goftable(
              table   = results$modelEval$gofTable,
              setup   = setupId,
              label   = depSetupLabel,
              metrics = fittedeval$gof
            )
          }
          
          # Error metrics
          if (any(!is.na(unlist(fittedeval$em)))) {
            populate_emtable(
              table = results$modelEval$emTable,
              setup   = setupId,
              label   = depSetupLabel,
              metrics = fittedeval$em
            )
          }
          
          # Area Under the Curve metrics
          if (length(op$aucFunction) > 0L) {
            populate_auctable(
              table    = results$aucTable,
              setup    = setupId,
              label    = depSetupLabel,
              interval = aucs[[setupId]]$interval,
              metrics  = aucs[[setupId]]$metrics,
              note     = aucs[[setupId]]$note
            )
          }
          
          # Critical points location
          hasCriticalResults <- any(!is.na(unlist(cp)))
          if (phases == 2L && hasCriticalResults)
            cpScopes <- c(cpScopes, if (isTRUE(cp$totalInflection)) "Total Curve" else "First Phase")
          estimates <- critical_point_estimates(cp, Wderivs)
          intervals <- if (op$critPointCI)
            critical_point_intervals(op, tnew, estimates, fittedpar, mspec, setup,
              criticalPoints, function() private$.checkpoint(flush = FALSE), n = op$critPointCISamples)
          populate_cptable(cpTables, setupId, depSetupLabel, c(time, dep), cp, estimates, intervals)
          
          
          ##### Render Data -----
          
          ## Individual and multiple growth curves
          if (op$growthPlots || op$growthComparisonPlots) {
            plotData <- prepare_growth_plots(op, results, setup, depSetupLabel, tnew,
              list(x = xraw, y = yraw), Wderivs, cp, fittedmodel, fittedpar$betaTrans, mspec, criticalPoints)
            ySamplesList[names(plotData$samples)] <- plotData$samples
            curvesList[names(plotData$curves)] <- plotData$curves
            cpList[names(plotData$cps)] <- plotData$cps
          }
          
          ## Residuals plot
          if (op$residualPlots) {
            
            residualPlot <- results$residualPlot$addItem(
              key = setupId
            )
            
            residualPlot$setTitle(
              paste("Residual Diagnostics for", depSetupLabel)
            )
            
            residualPlot$setState(
              list(
                timeLabel = time,
                diagnostics = residual_diagnostics(
                  fit = fittedmodel$fit,
                  time = xraw,
                  id = prepare_diagnostic_id(
                    op = op,
                    groups = corrGroups,
                    data = datacln,
                    nlmegroups = if (inherits(fittedmodel$fit, "nlme")) {
                      fittedmodel$fit$groups
                    } else {NULL}
                  )
                )
              )
            )
          }
          
        } # close loop
        
        
        ##### Global Info -----
        if (phases == 2L) {
          ## One table can contain both phase-specific and total-curve results.
          scopes <- intersect(c("First Phase", "Total Curve"), cpScopes)
          cpTables[[1L]]$setTitle(if (length(scopes)) paste(scopes, collapse = " / ") else "First Phase")
        }
        
        ## Rank AUC table
        if (isTRUE(results$aucTable$visible)) {
          rank_auctable(
            table = results$aucTable,
            aucs = aucs
          )
        }
        
        ## Multiple models plot
        if (op$growthComparisonPlots) {
          growthComparisonPlot <- results$growthComparisonPlot
          
          depNames <- unique(vapply(
            setups, function(setup) setup$var, character(1)
          ))
          depSetupLabels <- setdiff(names(curvesList), "tnewGlobal")
          growthAxisLabel <- if (length(depNames) == 1L)
            depNames[[1L]]
          else
            "Growth"
          rightAxisLabel <- NULL
          if (length(depSetupLabels) > length(ySamplesList))
            growthComparisonPlot$setSize(700, max(500, 310 + 21 * length(depSetupLabels)))
          else
            growthComparisonPlot$setSize(700, 500)
          
          if (op$comparisonRightFunc != "none" && length(depSetupLabels) > 0L) {
            firstCurve <- curvesList[[depSetupLabels[[1L]]]]
            rightAxisLabel <- if (length(depNames) == 1L)
              firstCurve$rightAxisLabel
            else
              firstCurve$rightAxisLegend
          }
          
          growthComparisonPlot$setState(list(
            curvesList = curvesList,
            ySamplesList = ySamplesList,
            cpList = Filter(Negate(is.null), cpList),
            timeLabel = time,
            growthAxisLabel = growthAxisLabel,
            rightAxisLabel = rightAxisLabel
          ))
        }
        
      }, # close .run
      
      ##### Render Functions -----
      
      # Residuals plot
      .residualPlot = function(image, ...) {
        
        if (is.null(image$state))
          return(FALSE)
        
        diag <- image$state$diagnostics
        
        fittedValues <- diag$fittedValues
        residualNorm <- diag$residualNorm
        timeValues <- diag$time
        
        valid <- is.finite(fittedValues) &
          is.finite(residualNorm) &
          is.finite(timeValues)
        
        fittedValues <- fittedValues[valid]
        residualNorm <- residualNorm[valid]
        timeValues <- timeValues[valid]
        
        if (length(residualNorm) < 3L)
          return(FALSE)
        
        oldPlotPar <- par(
          mfrow = c(2, 2),
          mar = c(4.2, 4.2, 3.0, 1.0),
          mgp = c(2.4, 0.7, 0)
        )
        
        on.exit(par(oldPlotPar), add = TRUE)
        
        ## 1. Normalized residuals versus fitted
        plot(fittedValues, residualNorm, pch = 16, cex = 0.7,
          xlab = "Fitted values", ylab = "Normalized residuals",
          main = "Residuals vs fitted"
        )
        
        abline(h = 0, lty = 2)
        
        if (length(unique(fittedValues)) >= 4L) {
          smooth <- stats::lowess(fittedValues, residualNorm)
          lines(smooth, lwd = 2)
        }
        
        ## 2. Normalized residuals versus time
        plot(timeValues, residualNorm, pch = 16, cex = 0.7,
          xlab = image$state$timeLabel, ylab = "Normalized residuals",
          main = "Residuals vs time")
        
        abline(h = 0, lty = 2)
        
        if (length(unique(timeValues)) >= 4L) {
          smooth <- stats::lowess(timeValues, residualNorm)
          lines(smooth, lwd = 2)
        }
        
        ## 3. Normal Q-Q
        qqnorm(residualNorm, pch = 16, cex = 0.7,
          main = "Normal Q–Q", ylab = "Normalized residuals"
        )
        
        qqline(residualNorm, lty = 2)
        
        ## 4. ACF
        if ("id" %in% names(diag)) {
          
          acfData <- pooled_subject_acf(
            residuals = diag$residualNorm,
            time = diag$time,
            id = diag$id
          )
          
          if (!is.null(acfData)) {
            
            plot(
              acfData$lag, acfData$acf, type = "h", lwd = 2,
              xlab = "Within-group lag", ylab = "Mean residual ACF",
              main = "Within-group residual ACF", ylim = c(-1, 1)
            )
            abline(h = 0)
            
          } else {
            
            plot.new()
            text(0.5, 0.5,
              "Insufficient repeated observations\nfor within-group ACF"
            )
          }
          
        } else {
          
          stats::acf(residualNorm, main = "Residual ACF")
        }
        
        
        ## Notify the rendering system that we have plotted something
        TRUE
      }, # close .residualPlot
      
      
      # Model plot
      .growthPlot = function(image, ...) {
        
        ## Check if there is any data to plot
        if (is.null(image$state))
          return(FALSE)
        
        
        ## Options
        op <- self$options
        
        ## Define data variables
        samples <- image$state$samples
        curves <- image$state$curves
        cps <- image$state$cps
        
        
        ## Deactivate the default box around plotting area
        par(bty = 'L')
        
        ## Redefine plot margins to fit axis labels
        par(mar = c(5.1, 3.1, 4.1, 3.1))  # c(5.1, 4.1, 4.1, 2.1)
        par(mgp = c(2, 0.5, 0)) # c(3, 1, 0)
        
        ## Create plot with samples points
        samplesColor = if ("dataPoints" %in% op$plotsElements) "grey" else NA
        xlim <- if (op$fixedEffectCurves) range(c(samples$x, curves$growth$x))
        ylim <- if (op$fixedEffectCurves) better_lim(c(samples$y, curves$growth$y)) else better_lim(samples$y)
        
        plot(
          samples$x, samples$y, 
          xlab = image$state$timeLabel, ylab = curves$growth$axisLabel, 
          col = samplesColor, pch = 16, xlim = xlim, ylim = ylim
        )
        
        ### Add W(t) curve
        lines(curves$growth$x, curves$growth$y, 
              col = op$growthCurveColor, lwd = 2)
        
        legendLabels = c(curves$growth$legend) # legend label
        legendColors = c(op$growthCurveColor) # legend color
        legendTypes = c("solid") # legend line type
        
        ## Add Key Growth Points
        if (!is.null(cps)) {
          for (cpName in names(cps)) {
            cp <- cps[[cpName]]
            draw_cpoint(cp$x, cp$y, label = cpName)
          }
        }

        
        ## Add right y-axis curve
        if (op$growthRightAxis) {
          
          draw_new_curve(
            x = curves$rightAxis$x,
            y = curves$rightAxis$y,
            axisLabel = curves$rightAxis$axisLabel,
            linetype = op$growthRightAxisLine,
            linecolor = op$growthRightAxisColor
          )
          
          legendLabels = c(legendLabels, curves$rightAxis$legend) # legend label
          legendColors = c(legendColors, op$growthRightAxisColor) # legend color
          legendTypes = c(legendTypes, op$growthRightAxisLine) # legend line type
        }
        
        
        ## Add a third curve (just for the shape over time)
        if (op$growthNoAxis && !(
          op$growthRightAxis && op$growthNoAxisFunc == op$growthRightAxisFunc)
          ) 
        {
          
          draw_new_curve(
            x = curves$noAxis$x,
            y = curves$noAxis$y,
            linetype = op$growthNoAxisLine,
            linecolor = op$growthNoAxisColor
          )
          
          legendLabels = c(legendLabels, curves$noAxis$legend) # legend label
          legendColors = c(legendColors, op$growthNoAxisColor) # legend color
          legendTypes = c(legendTypes, op$growthNoAxisLine) # legend line type
        }
        
        
        ## Add lines legend
        legend(
          "bottom", inset = c(0, -0.2), legend = legendLabels, 
          col = legendColors, lty = legendTypes, horiz = TRUE, 
          bty = "n", lwd = 2, xpd = TRUE
        )
        
        
        ## Notify the rendering system that we have plotted something
        TRUE
        
      }, # close .growthPlot
      
      # Multiple plot
      .growthComparisonPlot = function(image, ...) {
        
        ## Check if there is any data to plot
        if (is.null(image$state))
          return(FALSE)
        
        ## Options
        op <- self$options
        
        ## Data
        curvesList <- image$state$curvesList
        ySamplesList <- image$state$ySamplesList
        
        ## Curve identifiers and global time grid
        tnewGlobal <- curvesList$tnewGlobal
        curveKeys <- setdiff(names(curvesList), "tnewGlobal")
        if (!length(curveKeys))
          return(FALSE)
        sampleKeys <- intersect(curveKeys, names(ySamplesList))
        hasLevels <- length(curveKeys) > length(sampleKeys)
        labels <- vapply(curveKeys, function(key) {
          label <- curvesList[[key]]$label
          if (is.null(label)) key else label
        }, character(1L))
        
        ## Generate colors in the standard jamovi palette
        jmvColors <- jmvcore::colorPalette(n = length(curveKeys))
        
        ## Global vertical limits
        yValues <- unlist(lapply(ySamplesList[sampleKeys], function(s) s$y))
        if (hasLevels)
          yValues <- c(yValues, unlist(lapply(curvesList[curveKeys], function(curve) curve$growth)))
        ylimTotal <- better_lim(range(yValues, na.rm = TRUE))
        
        ## Global horizontal limits
        xlimTotal <- range(tnewGlobal)
        
        ## Plot settings
        par(bty = 'L')
        
        ## Wrap the legend for factor levels below the shared time axis.
        legendCols <- if (hasLevels) min(length(labels), max(1L, floor((par("din")[1L] - .6) /
          max(strwidth(labels, units = "inches", cex = .85) + .5)))) else length(labels)
        bottom <- if (hasLevels) 4.1 + .9 * ceiling(length(labels) / legendCols) else 5.1
        par(mar = c(bottom, 3.1, 4.1, 3.1))
        par(mgp = c(2, 0.5, 0)) # c(3, 1, 0)
        
        ## First setup
        samples <- ySamplesList[[sampleKeys[1L]]]
        
        ## The comparison shows all observations from a setup once across its categories.
        sampleColors <- if (hasLevels) rep("grey50", length(sampleKeys)) else jmvColors[match(sampleKeys, curveKeys)]
        samplesColor <- if ("dataPoints" %in% op$plotsElements) adjustcolor(sampleColors[1L], alpha.f = 0.3) else NA
        
        plot(
          samples$x, samples$y, pch = 16, xlim = xlimTotal, ylim = ylimTotal,
          xlab = image$state$timeLabel, ylab = image$state$growthAxisLabel,
          col = samplesColor
        )
        
        ## Remaining setups
        if ("dataPoints" %in% op$plotsElements) {
          for (key in sampleKeys[-1L]) {
            samples <- ySamplesList[[key]]
            points(samples$x, samples$y, pch = 16,
                   col = adjustcolor(sampleColors[match(key, sampleKeys)], alpha.f = 0.3))
          }
        }
        
        ## Add growth curves
        for (i in seq_along(curveKeys)) {
          
          key <- curveKeys[i]
          x <- curvesList[[key]]$x
          ypred <- curvesList[[key]]$growth
          
          ### W(t) curve
          lines(x, ypred, col = jmvColors[i], lwd = 2)
          
          ## Add Key Growth Points
          cps <- image$state$cpList[[key]]
          
          if (!is.null(cps)) {
            for (cpName in names(cps)) {
              cp <- cps[[cpName]]
              draw_cpoint(cp$x, cp$y, label = cpName, 
                pcolor = jmvColors[i], scolor = jmvColors[i]
              )
            }
          }
          
        }
        
        ## Make legend
        if (hasLevels) {
          limits <- par("usr")
          legendY <- limits[3L] - 3 * par("csi") / par("pin")[2L] * diff(limits[3:4])
          legend(mean(limits[1:2]), legendY, labels, xjust = .5, yjust = 1, bty = "n",
            col = jmvColors, lty = 1, lwd = 2, cex = .85, ncol = legendCols, xpd = TRUE)
        } else {
          legend("bottom", inset = c(0, -0.2), legend = labels, bty = "n",
            col = jmvColors, lty = 1, lwd = 2, horiz = TRUE, xpd = TRUE)
        }
        
        ## Right Axis
        if (op$comparisonRightFunc != "none") {
          
          ylimRight <- better_lim(range(
            unlist(lapply(curvesList[curveKeys], \(item) item$rightAxis)),
            na.rm = TRUE
          ))
          
          par(new = TRUE)
          
          plot(tnewGlobal, rep(NA_real_, length(tnewGlobal)), type="n",
               axes=FALSE, xlab="", ylab="", xlim=xlimTotal, ylim=ylimRight)
          
          for (i in seq_along(curveKeys)) {
            key <- curveKeys[i]
            lines(curvesList[[key]]$x,
                  curvesList[[key]]$rightAxis,
                  col = jmvColors[i], lty = "dashed")
          }
          
          axis(4)
          mtext(image$state$rightAxisLabel, side = 4, line = 2)
        }
        
        ## Notify the rendering system that we have plotted something
        TRUE
        
      } # close .growthComparisonPlot
      
    ) # close list
) # close R6Class
