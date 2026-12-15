profile_setup <- function() list(list(setupId = "contrasts", setupLabel = "M1", var = "weight",
  model = "logistic", errorVarType = "none", errorCorType = "none"))

profile_logistic <- function(t, A, K, Ti) A * plogis(4 * K * (t - Ti))

test_that("predictor and grouping columns named y and t preserve the response and time", {
  data <- expand.grid(age = 0:20, y = factor(c("A", "B")), t = factor(seq_len(3L)))
  data$weight <- with(data, profile_logistic(age, 100 + 20 * (y == "B"), .08, 10) +
    .15 * sin(age + as.integer(t)))
  results <- gcurve(data, deps = "weight", time = "age", corrGroups = "t",
    modeling = profile_setup(), fixedTerms = list(list(param = "A", terms = list(list("y")))),
    parameterContrasts = TRUE, fixedEffectCurves = TRUE, growthPlots = TRUE)
  expect_equal(results$parameterContrastTable$asDF$Difference, 20, tolerance = .005)
  plot <- results$growthPlot$items[[1L]]$state
  expect_equal(plot$samples$y, data$weight[data$y == "A"])
  expect_equal(plot$samples$x, data$age[data$y == "A"])
})

test_that("joint profiles give natural-scale Wald contrasts with the fitted covariance", {
  data <- expand.grid(t = seq(0, 20, .5), dose = factor(c("A", "B", "C")), sex = factor(c("F", "M")))
  data$y <- with(data, profile_logistic(t, 100 + 4 * (as.integer(dose) - 1L) + 5 * (sex == "M"),
    .08 * exp(.004 * (as.integer(dose) - 1L)), 10 + .025 * (as.integer(dose) - 1L)) +
    .7 * sin(t + as.integer(dose) + as.integer(sex)))
  data$weight <- data$y
  spec <- get_model_spec("logistic", data$t, data$y, "Ti")
  fixed <- list(logA = list(list("dose"), list("sex")), logK = list(list("dose")), Ti = list(list("dose")))
  fit <- pgm_fit(list(), data, spec, fixed, lapply(fixed, function(x) NULL), "none", "none")$fit
  beta <- coef(fit)
  A <- exp(beta[["logA.(Intercept)"]])
  B <- A * exp(beta[["logA.doseB"]] + beta[["logA.sexM"]])
  gradient <- setNames(numeric(length(beta)), names(beta))
  gradient[c("logA.(Intercept)", "logA.doseB", "logA.sexM")] <- c(B - A, B, B)
  se <- sqrt(drop(gradient %*% vcov(fit) %*% gradient))

  args <- list(data = data, time = "t", deps = "weight", modeling = profile_setup(), parameterContrasts = TRUE,
    fixedTerms = list(list(param = "A", terms = fixed$logA), list(param = "K", terms = fixed$logK),
      list(param = "Ti", terms = fixed$Ti)))
  result <- do.call(gcurve, args)
  estimates <- result$parTable$asDF
  contrasts <- result$parameterContrastTable$asDF
  expect_equal(sum(startsWith(estimates$Parameter, "A [")), 6L)
  expect_equal(estimates$Parameter[startsWith(estimates$Parameter, "K [")], paste0("K [dose = ", LETTERS[1:3], "]"))
  expect_equal(estimates$Parameter[startsWith(estimates$Parameter, "Ti [")], paste0("Ti [dose = ", LETTERS[1:3], "]"))
  expect_named(contrasts, c("var", "Parameter", "Profile1", "Profile2", "Difference", "SE", "p"))
  expect_equal(as.integer(table(contrasts$Parameter)), c(15L, 3L, 3L))
  expect_false(any(grepl("sex", contrasts$Profile1[contrasts$Parameter != "A"])))
  expect_false(any(grepl("sex", contrasts$Profile2[contrasts$Parameter != "A"])))
  row <- contrasts[contrasts$Profile1 == "dose = B, sex = M" & contrasts$Profile2 == "dose = A, sex = F", ]
  expect_equal(row$Difference, B - A, tolerance = 1e-7)
  expect_equal(row$SE, se, tolerance = 1e-7)
  raw <- do.call(gcurve, c(args, list(parameterAdjustment = "none")))$parameterContrastTable
  expect_equal(raw$asDF$p, 2 * pnorm(-abs(contrasts$Difference / contrasts$SE)))
  adjusted <- do.call(gcurve, c(args, list(parameterAdjustment = "bonferroni")))$parameterContrastTable
  for (parameter in unique(contrasts$Parameter)) {
    family <- contrasts$Parameter == parameter
    expect_equal(contrasts$p[family], p.adjust(raw$asDF$p[family], "holm"))
    expect_equal(adjusted$asDF$p[family], p.adjust(raw$asDF$p[family], "bonferroni"))
  }
  expect_equal(raw$getColumn("p")$title, "p-value")
  expect_equal(result$parameterContrastTable$getColumn("p")$title, "p-value (Holm)")
  expect_equal(adjusted$getColumn("p")$title, "p-value (Bonferroni)")
  expect_named(adjusted$notes, "significance")
  expectedSymbols <- vapply(adjusted$asDF$p, function(p) strrep("*", sum(p < c(.05, .01, .001))), character(1L))
  symbols <- vapply(adjusted$getColumn("Parameter")$cells, function(cell) paste0(cell$symbols, collapse = ""), character(1L))
  expect_equal(unname(symbols), expectedSymbols)
  expect_false(do.call(gcurve, modifyList(args, list(parameterContrasts = FALSE)))$parameterContrastTable$visible)
})

test_that("interaction profiles include the reference-level slope and use fitted factor coding", {
  data <- expand.grid(time = seq(0, 20, .5), dose = ordered(c("A", "B", "C")), x = c(2, 4, 6))
  data$weight <- with(data, profile_logistic(time, 100 + x * as.integer(dose), .08, 10) + .15 * sin(time + x))
  args <- list(data = data, time = "time", deps = "weight", modeling = profile_setup(), parameterContrasts = TRUE,
    fixedTerms = list(list(param = "A", terms = list(c("dose", "x")))))
  result <- do.call(gcurve, args)
  contrasts <- result$parameterContrastTable$asDF
  expect_equal(nrow(contrasts), 3L)
  expect_true(all(is.finite(contrasts$p)))
  expect_lt(max(abs(contrasts$Difference - c(4, 8, 4))), 1)
  expect_equal(contrasts$Profile2, paste0("dose = ", c("A", "A", "B"), ", x = 4"))
  medianProfile <- result$parTable$asDF
  expect_true(any(medianProfile$Parameter == "A [dose = A, x = 4]"))
})

test_that("W0 and Ti2 contrasts follow the complete fitted curves", {
  single <- expand.grid(time = seq(0, 30, .5), dose = factor(c("A", "B")))
  single$weight <- with(single, ifelse(dose == "A", 100, 200) *
    plogis(qlogis(ifelse(dose == "A", .10, .075)) + .32 * time) + .15 * sin(time))
  effect <- function(p) list(param = p, terms = list(list("dose")))
  w0 <- gcurve(data = single, time = "time", deps = "weight", modeling = profile_setup(), modelParam = "W0",
    fixedTerms = list(effect("A"), effect("W0")), growthPlots = TRUE, fixedEffectCurves = TRUE, parameterContrasts = TRUE)
  tab <- w0$parameterContrastTable$asDF
  curves <- vapply(w0$growthPlot$items, function(x) x$state$curves$growth$y[1L], numeric(1L))
  expect_equal(tab$Difference[tab$Parameter == "W0"], unname(diff(curves)))
  expect_gt(tab$Difference[tab$Parameter == "W0"], 4)

  double <- expand.grid(time = seq(-8, 52, .5), dose = factor(c("A", "B")))
  double$weight <- with(double, profile_logistic(time, 40, .095, ifelse(dose == "A", 3, 9)) +
    profile_logistic(time, 65, .085, ifelse(dose == "A", 27, 30)) + .14 * sin(time + as.integer(dose)))
  phases <- gcurve(data = double, time = "time", deps = "weight", modeling = profile_setup(), modelPhase = "double",
    fixedTerms = list(effect("Ti1")), fixedTerms2 = list(effect("Ti2")), parameterContrasts = TRUE)
  tab <- phases$parameterContrastTable$asDF
  expect_gt(tab$Difference[tab$Parameter == "Ti2"], 2)
  expect_lt(tab$Difference[tab$Parameter == "Ti2"], 4)
})
