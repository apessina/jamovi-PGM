# Helpers ---------------------------------------------------------------

make_setup <- function(var, model = "logistic") {
  list(
    setupId = "test_1",
    setupLabel = "M1",
    var = var,
    model = model,
    errorVarType = "none",
    errorCorType = "none"
  )
}


empty_parameter_terms <- function(parameterization = "Ti") {
  list(
    list(param = "A", terms = list()),
    list(param = "K", terms = list()),
    list(
      param = if (parameterization == "W0") "W0" else "Ti",
      terms = list()
    ),
    list(param = "d", terms = list())
  )
}


# Explicit U-Logistic in Ti parameterization:
logistic_ti <- function(t, A, K, Ti) {
  A / (1 + exp(-4 * K * (t - Ti)))
}


make_logistic_data <- function() {
  
  t <- seq(0, 20, by = 0.5)
  
  y <- logistic_ti(
    t = t,
    A = 100,
    K = 0.08,
    Ti = 10
  )
  
  # Small deterministic perturbation prevents an exact zero-residual fit
  y <- y + 0.10 * sin(1.7 * t)
  
  data.frame(
    time = t,
    weight = y
  )
}


# 1. Basic NLS ----------------------------------------------------------

test_that("basic Logistic Ti model recovers known parameters", {
  
  data <- make_logistic_data()
  
  results <- PGM::gcurve(
    data = data,
    deps = "weight",
    time = "time",
    modelParam = "Ti",
    modeling = list(
      make_setup("weight")
    ),
    fixedTerms = empty_parameter_terms("Ti"),
    randomGroups = empty_parameter_terms("Ti")
  )
  
  par <- results$parTable$asDF
  
  expect_equal(
    par$Parameter,
    c("A", "K", "Ti")
  )
  
  expect_true(
    all(is.finite(par$Estimate))
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "A"],
    100,
    tolerance = 1
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "K"],
    0.08,
    tolerance = 0.01
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "Ti"],
    10,
    tolerance = 0.2
  )
})


# 2. W0 parameterization ------------------------------------------------

test_that("W0 parameterization returns the expected initial value", {
  
  data <- make_logistic_data()
  
  results <- PGM::gcurve(
    data = data,
    deps = "weight",
    time = "time",
    modelParam = "W0",
    modeling = list(
      make_setup("weight")
    ),
    fixedTerms = empty_parameter_terms("W0"),
    randomGroups = empty_parameter_terms("W0")
  )
  
  par <- results$parTable$asDF
  
  expect_equal(
    par$Parameter,
    c("A", "K", "W0")
  )
  
  expectedW0 <- logistic_ti(
    t = 0,
    A = 100,
    K = 0.08,
    Ti = 10
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "A"],
    100,
    tolerance = 1
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "K"],
    0.08,
    tolerance = 0.01
  )
  
  expect_equal(
    par$Estimate[par$Parameter == "W0"],
    expectedW0,
    tolerance = 0.3
  )
})


# 3. Fixed effects / GNLS -----------------------------------------------

test_that("parameter-specific fixed effects use the GNLS path", {
  
  t <- seq(0, 20, by = 0.5)
  
  dataA <- data.frame(
    time = t,
    weight = logistic_ti(t, A = 100, K = 0.08, Ti = 10) +
      0.10 * sin(1.7 * t),
    treatment = factor("A")
  )
  
  dataB <- data.frame(
    time = t,
    weight = logistic_ti(t, A = 120, K = 0.08, Ti = 10) +
      0.10 * cos(1.3 * t),
    treatment = factor("B")
  )
  
  data <- rbind(dataA, dataB)
  data$treatment <- factor(data$treatment)
  
  fixed <- empty_parameter_terms("Ti")
  
  # Fixed effect on A only
  fixed[[1]]$terms <- list(
    list("treatment")
  )
  
  results <- PGM::gcurve(
    data = data,
    deps = "weight",
    time = "time",
    estTables = TRUE,
    modelParam = "Ti",
    modeling = list(
      make_setup("weight")
    ),
    fixedTerms = fixed,
    randomGroups = empty_parameter_terms("Ti")
  )
  
  est <- results$estTable$asDF
  par <- results$parTable$asDF
  
  estimator <- est$method[
    est$category == "Estimator"
  ]
  
  expect_match(
    estimator,
    "Generalized NLS"
  )
  
  # A should have a reference estimate plus a treatment contrast/profile
  expect_gt(
    sum(startsWith(par$Parameter, "A")),
    1
  )
  
  expect_true(
    all(is.finite(par$Estimate))
  )
})


# 4. Random effects / NLME ----------------------------------------------

test_that("parameter-specific random effects use the NLME path", {
  
  t <- seq(0, 20, by = 1)
  
  subjectA <- c(
    88, 92, 96, 100, 104,
    108, 112, 116, 120, 124
  )
  
  pieces <- lapply(
    seq_along(subjectA),
    function(i) {
      
      data.frame(
        time = t,
        weight =
          logistic_ti(
            t,
            A = subjectA[i],
            K = 0.08,
            Ti = 10
          ) +
          0.15 * sin(t + i),
        id = factor(
          paste0("S", i)
        )
      )
    }
  )
  
  data <- do.call(rbind, pieces)
  data$id <- factor(data$id)
  
  random <- empty_parameter_terms("Ti")
  
  # Random intercept for transformed A (logA) by individual
  random[[1]]$terms <- list(
    list("id")
  )
  
  results <- PGM::gcurve(
    data = data,
    deps = "weight",
    time = "time",
    estTables = TRUE,
    modelParam = "Ti",
    modeling = list(
      make_setup("weight")
    ),
    fixedTerms = empty_parameter_terms("Ti"),
    randomGroups = random
  )
  
  est <- results$estTable$asDF
  ran <- results$randomTable$asDF
  
  estimator <- est$method[
    est$category == "Estimator"
  ]
  
  expect_match(
    estimator,
    "NL Mixed Effects"
  )
  
  expect_true(
    nrow(ran) >= 1
  )
  
  expect_true(
    any(ran$Parameter == "A")
  )
  
  expect_true(
    all(
      is.finite(ran$SD) &
        ran$SD >= 0
    )
  )
})


test_that("existing positional arguments still select goodness of fit metrics", {
  data <- make_logistic_data()
  setup <- list(make_setup("weight"))
  terms <- empty_parameter_terms()
  positional <- gcurve(data, "weight", "time", NULL, TRUE, FALSE, "Ti", "single",
    setup, FALSE, FALSE, terms, terms, "aic")
  named <- gcurve(data = data, deps = "weight", time = "time", modeling = setup, gofMetrics = "aic")

  expect_true("aic" %in% tolower(names(positional$modelEval$gofTable$asDF)))
  expect_equal(positional$modelEval$gofTable$asDF, named$modelEval$gofTable$asDF)
})


test_that("Double accepts second-phase effects in both the dedicated and combined options", {
  t <- seq(-8, 48, by = 1.5)
  subjectEffects <- c(-1, -.5, 0, .5, 1, 1.5)
  data <- do.call(rbind, lapply(seq_len(12L), function(i) {
    A2 <- 60 * exp(.08 * subjectEffects[(i - 1L) %% 6L + 1L] + .12 * (i > 6L))
    data.frame(time = t, treatment = factor(if (i > 6L) "B" else "A"), subject = factor(i),
      weight = logistic_ti(t, 40, .095, 3) + logistic_ti(t, A2, .085, 27) + .12 * sin(t + i))
  }))
  fixed <- list(list(param = "A2", terms = list(list("treatment"))))
  random <- list(list(param = "A2", terms = list(list("subject"))))

  for (mode in c("Ti", "W0")) {
    args <- list(data = data, deps = "weight", time = "time", modelPhase = "double",
      modelParam = mode, modeling = list(make_setup("weight")))
    current <- do.call(gcurve, c(args, list(fixedTerms2 = fixed, randomGroups2 = random,
      growthPlots = TRUE, fixedEffectCurves = TRUE)))
    legacy <- do.call(gcurve, c(args, list(fixedTerms = fixed, randomGroups = random, growthPlots = TRUE)))
    par <- current$parTable$asDF
    ran <- current$randomTable$asDF

    expect_gt(sum(startsWith(par$Parameter, "A2")), 1L)
    expect_true(any(ran$Parameter == "A2" & is.finite(ran$SD)))
    expect_equal(par, legacy$parTable$asDF)
    expect_equal(ran, legacy$randomTable$asDF)
    expect_equal(pgm_effect_terms(NULL, fixed, mode, 1L), pgm_parameter_terms(NULL, mode))
    curves <- lapply(current$growthPlot$items, function(image) image$state$curves$growth$y)
    expect_length(curves, 2L)
    expect_equal(curves[[1L]], legacy$growthPlot$items[[1L]]$state$curves$growth$y)
    expect_gt(tail(curves[[2L]] - curves[[1L]], 1L), 5)
  }
})


test_that("Double Richards formulas remain safe and continuous at the Gompertz limit", {
  t <- seq(-8, 48, by = 1)
  y <- 40 * exp(-exp(-exp(1) * .095 * (t - 3))) +
    60 * exp(-exp(-exp(1) * .085 * (t - 27)))
  W0 <- 40 * exp(-exp(exp(1) * .095 * 3)) + 60 * exp(-exp(exp(1) * .085 * 27))
  pars <- list(t = t, logA1 = log(40), logA2 = log(60), logK1 = log(.095),
    logK2 = log(.085), Ti1 = 3, logDeltaTi = log(24), eta0 = qlogis(W0 / 100))
  validator <- get0("validateSafeFormula", envir = asNamespace("jmvcore"), inherits = FALSE)
  for (mode in c("Ti", "W0")) {
    spec <- get_model_spec("richards", t, y, mode, double = TRUE)
    if (!is.null(validator)) expect_silent(validator(spec$mformula))
    for (lambda in list(c(0, 0), c(-1e-10, 1e-10))) {
      pars$lambda1 <- lambda[1L]
      pars$lambda2 <- lambda[2L]
      expect_equal(eval(spec$mformula[[3L]], pars), y, tolerance = 1e-8)
    }
  }
})


test_that("one critical point control populates both Double phase tables", {
  t <- seq(-8, 48, by = 0.5)
  y <- logistic_ti(t, 40, .095, 3) + logistic_ti(t, 60, .085, 27) + .04 * sin(1.3 * t)
  results <- gcurve(data = data.frame(time = t, weight = y), deps = "weight", time = "time",
    modelPhase = "double", modelParam = "W0", modeling = list(make_setup("weight")),
    accPoints = "accMax", growthPlots = TRUE, plotsElements = "critPoints")
  first <- results$critPoints$phase1Table$asDF
  second <- results$critPoints$phase2Table$asDF
  expect_false(results$critPointsTable$visible)
  expect_true(results$critPoints$visible)
  expect_true(results$critPoints$phase2Table$visible)
  expect_named(first, c("var", "Point", "Axis", "Estimate"))
  expect_named(second, names(first))
  expect_equal(first$Point, c("P1", NA_character_))
  expect_equal(second$Point, c("P1\u2032", NA_character_))
  expect_true(all(is.finite(c(first$Estimate, second$Estimate))))
  expect_setequal(names(results$growthPlot$items[[1L]]$state$cps), c("P1", "P1\u2032"))

  onset <- gcurve(data = data.frame(time = t, weight = y), deps = "weight", time = "time",
    modelPhase = "double", modelParam = "W0", modeling = list(make_setup("weight")),
    lagPoints = "paa", asyPoints = "pda", growthPlots = TRUE, plotsElements = "critPoints")
  expect_equal(onset$critPoints$phase1Table$asDF$Point, c("PAA", NA_character_))
  expect_equal(onset$critPoints$phase2Table$asDF$Point, c("PDA\u2032", NA_character_))
  expect_setequal(names(onset$growthPlot$items[[1L]]$state$cps), c("PAA", "PDA\u2032"))
})


test_that("Single reports acceleration anchors only when requested, with or without intervals", {
  for (ci in c(FALSE, TRUE)) {
    args <- list(data = make_logistic_data(), deps = "weight", time = "time", modeling = list(make_setup("weight")),
      lagPoints = "paa", asyPoints = "pda", growthPlots = TRUE, growthComparisonPlots = TRUE,
      plotsElements = "critPoints", critPointCI = ci)
    onset <- do.call(gcurve, args)
    allPoints <- do.call(gcurve, c(args, list(accPoints = c("accMax", "accMin"))))
    points <- onset$critPointsTable$asDF
    full <- allPoints$critPointsTable$asDF
    expect_equal(points$Point[points$Axis == "time"], c("PAA", "PDA"))
    expect_equal(full$Point[full$Axis == "time"], c("PAA", "P1", "P2", "PDA"))
    expect_equal(points$Estimate, full$Estimate[c(1L, 2L, 7L, 8L)])
    if (ci) expect_equal(points[c("Lower", "Upper")], full[c(1L, 2L, 7L, 8L), c("Lower", "Upper")], ignore_attr = TRUE)
    expect_setequal(names(onset$growthPlot$items[[1L]]$state$cps), c("PAA", "PDA"))
    expect_setequal(names(onset$growthComparisonPlot$state$cpList[[1L]]), c("PAA", "PDA"))
  }
})


test_that("Single shares grid evaluations and refines acceleration only for requested points", {
  t <- seq(0, 20, length.out = 500L)
  functions <- ur_derivative_functions(c(A = 100, K = .08, Ti = 10), "logistic", "Ti")
  evaluate <- function(op) {
    calls <- list(W2 = integer(), W4 = integer())
    checked <- functions
    checked$W2 <- function(x) {
      calls$W2 <<- c(calls$W2, length(x))
      functions$W2(x)
    }
    checked$W4 <- function(x) {
      calls$W4 <<- c(calls$W4, length(x))
      functions$W4(x)
    }
    compute_critical_points(op, t, checked, refine = TRUE)
    calls
  }
  dependencies <- list(iPoints = FALSE, lagPoints = "paa", asyPoints = "pda")
  acceleration <- list(iPoints = FALSE, accPoints = c("accMax", "accMin"))
  anchors <- evaluate(dependencies)
  both <- evaluate(c(dependencies, acceleration["accPoints"]))
  expect_equal(both$W2, evaluate(acceleration)$W2)
  expect_equal(both$W4, anchors$W4)
  expect_length(evaluate(acceleration)$W4, 0L)
  expect_gt(sum(both$W2 == 1L), sum(anchors$W2 == 1L))
  expect_equal(both$W2[both$W2 > 1L], length(t))
  expect_equal(both$W4[both$W4 > 1L], length(t))
  expect_length(evaluate(list(iPoints = FALSE))$W2, 0L)
})


test_that("Single shows only the standalone critical points table", {
  results <- gcurve(data = make_logistic_data(), deps = "weight", time = "time",
    modeling = list(make_setup("weight")), iPoints = TRUE, growthPlots = TRUE, fixedEffectCurves = TRUE)
  expect_true(results$critPointsTable$visible)
  points <- results$critPointsTable$asDF
  expect_named(points, c("var", "Point", "Axis", "Estimate"))
  expect_false(any(c("coeffSimulation", "pointsCI") %in% results$critPointsTable$getRefs()))
  expect_equal(points$Axis, c("time", "weight"))
  expect_true(all(is.finite(points$Estimate)))
  expect_false(results$critPoints$visible)
  expect_false(results$critPoints$phase1Table$visible)
  expect_length(results$growthPlot$items, 1L)
  expect_identical(results$growthPlot$items[[1L]]$title, "Growth Curve for weight: M1")
})


test_that("Double von Bertalanffy resolves both inflections near a component start", {
  t <- seq(-8, 54, by = .75)
  phase <- function(A, K, Ti) A * pmax(1 - exp(-2.25 * K * (t - Ti)) / 3, 0)^3
  y <- phase(40, .095, 3) + phase(60, .085, 27) + .025 * cos(1.4 * t)
  setup <- list(make_setup("weight", model = "bertalanffy"))

  for (mode in c("Ti", "W0")) {
    results <- gcurve(data = data.frame(time = t, weight = y), deps = "weight", time = "time",
      modelPhase = "double", modelParam = mode, modeling = setup, iPoints = TRUE)
    inflections <- c(results$critPoints$phase1Table$asDF$Estimate[1L],
      results$critPoints$phase2Table$asDF$Estimate[1L])

    expect_true(results$critPoints$phase2Table$visible)
    expect_true(all(abs(inflections - c(3, 26.96)) < .04))
  }
})


test_that("crossing searches distinguish roots from jumps at component starts", {
  expect_length(find_crossings(c(0, 2), function(t) ifelse(t < 1, -1, 1), 1)$time, 0L)
  nearJoin <- find_crossings(c(0, 2), function(t) ifelse(t < 1, -1, t - 1.01), 1)
  expect_equal(nearJoin$time, 1.01, tolerance = 1e-6)
  expect_equal(nearJoin$direction, -1)
})


test_that("Double reports the total-curve inflection when both components yield one peak", {
  t <- seq(0, 52, by = .5)
  overlapping <- logistic_ti(t, 642.5, .07232, 11.8) + logistic_ti(t, 1335.3, .04245, 24.27)
  separated <- logistic_ti(t, 900, .09, 8) + logistic_ti(t, 1400, .085, 34)
  data <- data.frame(time = t, weight = overlapping + .2 * sin(1.3 * t), size = separated + .2 * sin(1.3 * t))
  setup <- make_setup("weight")
  other <- utils::modifyList(make_setup("size"), list(setupId = "test_2", setupLabel = "M2"))

  results <- gcurve(data = data, deps = "weight", time = "time", modelPhase = "double",
    modeling = list(setup), iPoints = TRUE, growthPlots = TRUE, plotsElements = "critPoints")
  total <- results$critPoints$phase1Table
  point <- results$growthPlot$items[[1L]]$state$cps
  expect_identical(total$title, "Total Curve")
  expect_match(total$notes$test_1$note, "one growth-rate peak", fixed = TRUE)
  expect_equal(total$asDF$Estimate, c(13.72, 598.78), tolerance = .001)
  expect_named(point, "I")
  expect_equal(unlist(point$I, use.names = FALSE), total$asDF$Estimate)
  expect_false(results$critPoints$phase2Table$visible)

  mixed <- gcurve(data = data, deps = c("weight", "size"), time = "time", modelPhase = "double",
    modelParam = "W0", modeling = list(setup, other), iPoints = TRUE)
  expect_identical(mixed$critPoints$phase1Table$title, "First Phase / Total Curve")
  expect_true(mixed$critPoints$phase2Table$visible)
  expect_equal(mixed$critPoints$phase1Table$asDF$Estimate[1L], total$asDF$Estimate[1L], tolerance = 1e-4)
  expect_equal(mixed$critPoints$phase2Table$asDF$Estimate[1L], 34, tolerance = .001)
})


test_that("fixed-effect curves show two level plots per setup and one shared comparison", {
  data <- expand.grid(time = seq(0, 24, .5), treatment = c("A", "B"))
  data$weight <- with(data, logistic_ti(time, 110 * exp(.18 * (treatment == "B")),
    .09 * exp(.13 * (treatment == "B")), 10) + .15 * sin(1.3 * time + as.integer(treatment)))
  data$size <- 1.1 * data$weight
  setups <- list(make_setup("weight"),
    utils::modifyList(make_setup("weight"), list(setupId = "test_2", setupLabel = "M2")),
    utils::modifyList(make_setup("size"), list(setupId = "test_3")))
  fixed <- list(list(param = "A", terms = list(list("treatment"))),
    list(param = "K", terms = list(list("treatment"))))
  args <- list(data = data, deps = c("weight", "size"), time = "time", modeling = setups, fixedTerms = fixed,
    growthComparisonPlots = TRUE, growthPlots = TRUE, plotsElements = c("critPoints", "dataPoints"), iPoints = TRUE)
  base <- do.call(gcurve, args)
  results <- do.call(gcurve, c(args, list(fixedEffectCurves = TRUE)))
  plots <- results$growthPlot$items
  labels <- vapply(plots, function(image) image$state$curves$growth$legend, character(1L))
  comparison <- results$growthComparisonPlot$state

  expect_length(base$growthPlot$items, 3L)
  expect_length(plots, 6L)
  expect_equal(unname(labels), paste(rep(c("weight: M1", "weight: M2", "size: M1"), each = 2L),
    c("[treatment = A]", "[treatment = B]")))
  expect_equal(unname(labels), unname(vapply(comparison$curvesList[-1L], `[[`, character(1L), "label")))
  expect_length(comparison$ySamplesList, 3L)
  expect_equal(plots[[1L]]$state$curves$growth$y, base$growthPlot$items[[1L]]$state$curves$growth$y)
  expect_equal(plots[[2L]]$state$samples$y, data$weight[data$treatment == "B"])
  expect_equal(results$parTable$asDF, base$parTable$asDF)
  pValues <- lapply(results$parTable$getColumn("p")$cells, function(cell) cell$value)
  expect_true(any(vapply(pValues, is.numeric, logical(1L))))
  expect_true("-" %in% pValues)
})


test_that("interaction curves apply joint levels to every affected parameter", {
  data <- expand.grid(time = seq(0, 32, .5), year = c("2004", "2005", "2017"), sex = c("Female", "Male"))
  data$sex <- ordered(data$sex, levels = c("Female", "Male"))
  amplitude <- function(y, male) c(110, 120, 100)[y] * exp((.10 + c(.04, .20, -.20)[y]) * male)
  rate <- function(y, male) .09 * exp(c(0, .12, -.09)[y] + .09 * male)
  timing <- function(male) 10 + .8 * male
  data$weight <- with(data, logistic_ti(time, amplitude(as.integer(year), sex == "Male"),
    rate(as.integer(year), sex == "Male"), timing(sex == "Male")) + .12 * sin(1.3 * time + as.integer(year) + as.integer(sex)))
  fixed <- list(list(param = "A", terms = list(list("year"), list("sex"), list(c("sex", "year")))),
    list(param = "K", terms = list(list("year"), list("sex"))), list(param = "Ti", terms = list(list("sex"))))
  results <- gcurve(data = data, deps = "weight", time = "time", modeling = list(make_setup("weight")),
    fixedTerms = fixed, growthPlots = TRUE, growthComparisonPlots = TRUE, fixedEffectCurves = TRUE)
  curves <- results$growthComparisonPlot$state$curvesList[-1L]
  labels <- vapply(curves, `[[`, character(1L), "label")
  expectedLabels <- paste0("weight: M1 [year = ", rep(levels(data$year), 2L), ", sex = ",
    rep(levels(data$sex), each = 3L), "]")

  expect_length(results$growthPlot$items, 6L)
  expect_equal(unname(labels), expectedLabels)
  for (i in seq_along(curves)) {
    year <- (i - 1L) %% 3L + 1L
    male <- i > 3L
    expected <- logistic_ti(curves[[i]]$x, amplitude(year, male), rate(year, male), timing(male))
    expect_lt(max(abs(curves[[i]]$growth - expected)), .15)
    state <- results$growthPlot$items[[i]]$state
    expect_equal(state$curves$growth$legend, labels[[i]])
    expect_equal(state$samples$y, data$weight[as.integer(data$year) == year & (data$sex == "Male") == male])
  }
})


test_that("plot profiles use observed interaction combinations once per term", {
  data <- data.frame(year = factor(c("2004", "2005", "2005", "2005")), sex = factor(c("F", "F", "M", "M")),
    site = factor(c("A", "B", "A", "B")))
  fixed <- list(logA = list("year", "sex", c("sex", "year")), logK = list(c("year", "sex"), "site"))
  settings <- fixed_curve_settings(data, fixed)
  expect_identical(settings, list(c(year = "2004", sex = "F"), c(year = "2005", sex = "F"),
    c(year = "2005", sex = "M"), c(site = "A"), c(site = "B")))
})


test_that("Single displays marginal intervals for both coordinates of critical points", {
  data <- make_logistic_data()
  setup <- list(make_setup("weight"))
  set.seed(42L)
  before <- .Random.seed
  result <- gcurve(data = data, deps = "weight", time = "time", modeling = setup,
    iPoints = TRUE, accPoints = c("accMax", "accMin"), asyPoints = "pda", critPointCI = TRUE)
  expect_identical(.Random.seed, before)
  expect_true(result$critPointsTable$visible)
  expect_false(result$critPoints$visible)
  expect_true(all(c("coeffSimulation", "pointsCI") %in% result$critPointsTable$getRefs()))

  points <- result$critPointsTable$asDF
  expect_named(points, c("var", "Point", "Axis", "Estimate", "Lower", "Upper", "Identified"))
  expect_equal(points$Identified[points$Axis == "time"], rep("200/200 (100.0%)", 4L))
  par <- result$parTable$asDF
  expect_true(all(par$p == "-"))
  beta <- setNames(par$Estimate, par$Parameter)
  fractions <- c((3 - sqrt(3)) / 6, .5, (3 + sqrt(3)) / 6, (3 + sqrt(6)) / 6)
  times <- beta[["Ti"]] + qlogis(fractions) / (4 * beta[["K"]])
  expect_equal(points$Point[points$Axis == "time"], c("P1", "I", "P2", "PDA"))
  expect_equal(points$Estimate[points$Axis == "time"], times, tolerance = 1e-5)
  expect_equal(points$Estimate[points$Axis == "weight"], beta[["A"]] * fractions, tolerance = 1e-5)
  expect_true(all(is.finite(points$Lower) & points$Lower < points$Upper))
  args <- list(data = data, deps = "weight", time = "time", modeling = setup, iPoints = TRUE, critPointCI = TRUE)
  result <- do.call(gcurve, c(args, list(critPointCISamples = 2000L)))
  points <- result$critPointsTable$asDF
  expect_equal(points$Identified[1L], "2000/2000 (100.0%)")
  ## Use the larger run to compare the simulated inflection interval with its normal approximation.
  se <- par$SE[par$Parameter == "Ti"]
  standardized <- (c(points$Lower[1L], points$Upper[1L]) - beta[["Ti"]]) / se
  expect_lt(max(abs(standardized - qnorm(c(.025, .975)))), .20)

  for (n in c(199, 2000.5, 2001, 200.5))
    expect_error(do.call(gcurve, c(args, list(critPointCISamples = n))), "critPointCISamples must be")
})


test_that("Double intervals retain the identity of a total-curve inflection", {
  t <- seq(0, 52, length.out = 600L)
  y <- logistic_ti(t, 642.5, .07232, 11.8) + logistic_ti(t, 1335.3, .04245, 24.27)
  spec <- spec_urichards_double(t, y, "logistic", "Ti", "")
  beta <- c(logA1 = log(642.5), logK1 = log(.07232), Ti1 = 11.8,
    logA2 = log(1335.3), logK2 = log(.04245), logDeltaTi = log(24.27 - 11.8))
  functions <- ur_derivative_functions(spec$backtransform(beta), "logistic", "Ti", phases = 2L)
  op <- list(iPoints = TRUE, modelParam = "Ti")
  cp <- compute_double_critical_points(op, t, functions)
  expect_true(cp$totalInflection)
  simulated <- critical_point_intervals(op, t, critical_point_estimates(cp, functions),
    list(betaTrans = beta, covmBase = diag(c(.03, .03, .15, .03, .03, .055)^2)),
    spec, make_setup("weight"), compute_double_critical_points, function() NULL, n = 300L)
  expect_named(simulated$identified, "iPointTotal")
  expect_lt(simulated$identified[[1L]], 285L)
  expect_true(all(is.na(simulated$lower)))
  expect_true(all(is.na(simulated$upper)))

  options <- gcurveOptions$new(modelPhase = "double", iPoints = TRUE, critPointCI = TRUE)
  tables <- pgm_critical_tables(gcurveResults$new(options = options), options)
  populate_cptable(tables, "test_1", "weight: M1", c("time", "weight"), cp,
    critical_point_estimates(cp, functions), simulated)
  expect_equal(tables[[1L]]$asDF$Lower, c("-", "-"))
  expect_equal(tables[[1L]]$asDF$Upper, c("-", "-"))
})
