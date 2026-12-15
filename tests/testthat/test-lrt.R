lrt_test_setup <- function(i, response = "weight", variance = "none", correlation = "none") {
  list(setupId = paste0("lrt", i), setupLabel = paste0("M", i), var = response, model = "logistic",
    errorVarType = variance, errorCorType = correlation)
}

test_that("the LRT uses the preceding setup of each response and skips nonnested pairs", {
  set.seed(61L)
  data <- expand.grid(time = 0:24, subject = factor(seq_len(8L)))
  mu <- 110 * plogis(.30 * (data$time - 11))
  err <- unlist(lapply(seq_len(8L), function(i) {
    as.numeric(stats::filter(rnorm(25L), .6, method = "recursive"))
  }))
  data$weight <- mu + .07 * mu^.8 * err
  data$height <- .8 * data$weight + .15 * sin(data$time)
  modeling <- list(lrt_test_setup(1, variance = "power"), lrt_test_setup(8, "height"),
    lrt_test_setup(2, variance = "power", correlation = "ar1"),
    lrt_test_setup(3, variance = "exp"), lrt_test_setup(4, variance = "exp", correlation = "ar1"))
  results <- gcurve(data, deps = c("weight", "height"), time = "time", corrGroups = "subject",
    modeling = modeling, gofMetrics = c("aic", "lrt"))
  table <- results$modelEval$gofTable
  out <- table$asDF

  expect_true(table$visible)
  expect_named(out, c("var", "AIC", "logLik", "LR", "df", "p"))
  expect_equal(out$var, c("weight: M1", "height: M8", "weight: M2", "weight: M3", "weight: M4"))
  expect_true(all(is.finite(out$logLik)))
  expect_equal(which(!is.na(out$LR)), c(3L, 5L))
  expect_equal(out$LR[c(3L, 5L)], 2 * (out$logLik[c(3L, 5L)] - out$logLik[c(1L, 4L)]))
  expect_equal(out$df[c(3L, 5L)], c(1L, 1L))
  expect_equal(out$p[c(3L, 5L)], pchisq(out$LR[c(3L, 5L)], 1, lower.tail = FALSE))
  expect_identical(table$getCell(col = "LR", rowNo = 1L)$value, NA)
  expect_identical(table$getCell(col = "p", rowNo = 4L)$value, NA)
  expect_match(table$notes$lrt3$note, "variance functions")
})

test_that("the LRT distinguishes regular variance extensions from boundary cases", {
  time <- seq(0, 25, .5)
  weight <- 110 * plogis(.30 * (time - 11))
  data <- data.frame(time = time, subject = factor(1), weight = weight + .05 * weight^.9 * sin(time))
  modeling <- list(lrt_test_setup(1), lrt_test_setup(2, variance = "power"))
  reduced <- gcurve(data, deps = "weight", time = "time", modeling = modeling, gofMetrics = "lrt")
  out <- reduced$modelEval$gofTable$asDF
  expect_named(out, c("var", "logLik", "LR", "df", "p"))
  expect_true(is.na(out$p[1L]))
  expect_equal(out$df[2L], 1L)
  expect_equal(out$LR[2L], 2 * diff(out$logLik))
  expect_gt(out$LR[2L], 0)

  saved <- gcurve(data, deps = "weight", time = "time", modeling = modeling[1L],
    gofMetrics = c("aic", "r2"))$modelEval$gofTable$asDF
  expect_named(saved, c("var", "AIC", "r2"))
  expect_true(is.finite(saved$r2[1L]))

  modeling <- list(lrt_test_setup(1), lrt_test_setup(2, correlation = "car1"))
  boundary <- gcurve(data, deps = "weight", time = "time", corrGroups = "subject",
    modeling = modeling, gofMetrics = "lrt")$modelEval$gofTable
  expect_true(all(is.finite(boundary$asDF$logLik)))
  expect_true(all(is.na(boundary$asDF$p)))
  expect_match(boundary$notes$lrt2$note, "boundary calibration")
})

test_that("AR(1) reports fractional time before fitting", {
  data <- data.frame(time = seq(0, 20, .5), subject = factor(1L))
  data$weight <- with(data, 100 * plogis(.3 * (time - 10)) + .2 * sin(time))
  expect_error(gcurve(data, deps = "weight", time = "time", corrGroups = "subject",
    modeling = list(lrt_test_setup(1, correlation = "ar1")), gofMetrics = "lrt"),
    "AR(1) requires integer-valued time", fixed = TRUE)
})

test_that("the LRT checks ordered nesting, observation identities and fit convergence", {
  setup <- list(label = "M1", model = "logistic", phases = 1L, asymptote = NULL, variance = "none",
    correlation = "none", fixedTerms = list(logA = NULL, logK = NULL, Ti = NULL), randomGroups = list(),
    mixed = FALSE, ml = TRUE, converged = TRUE, rows = letters[1:10], nobs = 10L, logLik = -20, df = 4L,
    zeroFitted = FALSE)
  richards <- modifyList(setup, list(model = "richards", logLik = -16, df = 5L))
  richards$fixedTerms["lambda"] <- list(NULL)
  expect_equal(setup_lrt(setup, richards)$LR, 8)
  expect_match(setup_lrt(richards, setup)$note, "not nested in this order")
  expect_match(setup_lrt(setup, modifyList(richards, list(rows = letters[2:11])))$note, "different observations")
  expect_match(setup_lrt(setup, modifyList(richards, list(label = "M2", converged = FALSE)))$note,
    "Final optimization reported a convergence problem in M2", fixed = TRUE)
  expect_match(setup_lrt(setup, modifyList(richards, list(logLik = -21)))$note, "lower log-likelihood")
})

test_that("an intermediate NLME warning can be resolved before the final iteration", {
  warning_at <- function(i) sprintf("Iteration %d, LME step: nlminb() did not converge (code = 1).", i)
  expect_true(nlme_converged(8L, character()))
  expect_true(nlme_converged(8L, warning_at(c(3L, 6L))))
  expect_false(nlme_converged(8L, warning_at(c(6L, 8L))))
  expect_false(nlme_converged(8L, "The maximum number of iterations was reached without convergence"))
})

test_that("the LRT uses actual growth-model restrictions", {
  time <- seq(0, 26, .5)
  data <- data.frame(time = time, weight = 105 * plogis(.31 * (time - 11)) + .25 * sin(time))
  reduced <- modifyList(lrt_test_setup(1), list(fixValue = "104"))
  richards <- modifyList(lrt_test_setup(3), list(model = "richards"))
  result <- gcurve(data, deps = "weight", time = "time", modeling = list(reduced, lrt_test_setup(2), richards),
    gofMetrics = "lrt")
  tab <- result$modelEval$gofTable$asDF
  expect_true(all(is.finite(tab$logLik)))
  expect_equal(tab$df[2:3], c(1L, 1L))
  expect_equal(tab$LR[2:3], 2 * diff(tab$logLik))
})
