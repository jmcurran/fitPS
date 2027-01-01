smallSurvey = function(){
  readData(system.file("extdata", "s.xlsx", package = "fitPS"))
}

test_that("compareSurveysLRT finds no difference between a survey and itself", {
  for (survey in list(Psurveys$roux, Ssurveys$roux)) {
    result = compareSurveysLRT(survey, survey)

    expect_equal(unname(result$statistic), 0, tolerance = 1e-4)
    expect_equal(result$parameter, c(df = 1))
  }
})

test_that("compareSurveys uses the survey names it is given", {
  result = compareSurveys(Psurveys$lau, Psurveys$jackson,
                          xname = "Lau", yname = "Jackson", print = FALSE)
  expect_identical(result$data.name, "Lau and Jackson")

  result = compareSurveys(Psurveys$lau, Psurveys$jackson, print = FALSE)
  expect_identical(result$data.name, "Psurveys$lau and Psurveys$jackson")
})

test_that("predict returns ordered bounds that contain the prediction", {
  fit = fit(Psurveys$roux, model = zetaModel())
  result = predict(fit, interval = "wald", level = 0.75)

  expect_true(all(result$lower <= result$predicted))
  expect_true(all(result$predicted <= result$upper))
})

test_that("a Wald limit below 1 gives bounds that contain the prediction", {
  fit = fit(smallSurvey(), model = zetaModel())
  expect_lt(confint(fit)$wald[1], 1)
  result = predict(fit, interval = "wald")
  expect_equal(result$lower, rep(0, 10))
  expect_true(all(result$predicted < result$upper))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plot(fit, conf = TRUE))
  expect_no_warning(plot(fit, conf = TRUE, log.scale = TRUE))
})

test_that("plot chooses limits that show the bars on the log scale", {
  fit = fit(Psurveys$roux, model = zetaModel())
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  plot(fit, log.scale = TRUE)
  expect_lte(graphics::par("usr")[3], min(log10(fit$fitted)))

  plot(fit, log.scale = TRUE, ylim = c(-2, 0))
  expect_equal(graphics::par("usr")[3:4], c(-2, 0))
})

test_that("plotUncertainty works for one-parameter maximum-likelihood fits", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  zetaFit = fit(Psurveys$roux, model = zetaModel())
  result = plotUncertainty(zetaFit, level = 0.95, nGrid = 2001)
  expect_equal(unname(result$intervals[1, ]), unname(confint(zetaFit)$prof),
               tolerance = 1e-2)

  logFit = fit(Psurveys$roux, model = logarithmicModel())
  result = plotUncertainty(logFit, level = 0.95)
  expect_lt(result$intervals[1, "lower"], logFit$pi)
  expect_gt(result$intervals[1, "upper"], logFit$pi)
  expect_error(confint(logFit), "plotUncertainty")
})

test_that("plotPosterior defaults to the parameter of a logarithmic fit", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  fit = fit(Psurveys$roux, model = logarithmicModel(), method = "bayes")

  expect_no_error(plotPosterior(fit))
  expect_error(plotPosterior(fit, parameter = "shape"), "must be one of: pi")
})

test_that("surveys of different lengths are not equal", {
  expect_false(Psurveys$lau == Psurveys$roux)
  expect_true(Psurveys$roux == Psurveys$roux)
})

test_that("readData ignores the case of column names and the file extension", {
  csvPath = tempfile(fileext = ".CSV")
  writeLines(c("P,Count", "0,98", "1,1", "2,1"), csvPath)

  result = readData(csvPath)
  expect_identical(result$type, "P")
  expect_equal(result$data$n, 0:2)
  expect_equal(result$data$rn, c(98, 1, 1))
})

test_that("a parameter that never varies gives a clear region error", {
  values = data.frame(pi = rep(1e-8, 20), shape = seq(2, 3, length.out = 20))
  expect_error(
    makeSampleUncertaintyRegion(values, c("pi", "shape"), 0.95),
    "same value of pi"
  )
})

test_that("random zeta values are drawn without warnings", {
  set.seed(1)
  expect_no_warning(values <- replicate(200, rzeta(2, 3)))
  expect_true(all(values >= 1))
  expect_length(rzeta(c(2, 3), 2), 2)
  expect_length(rzeta(0, 2), 0)
  expect_no_warning(values <- replicate(50, rZIzeta(1, pi = 0.99, shape = 3)))
  expect_true(all(values >= 1))
})

test_that("predict uses the limits it is asked for and contains the prediction", {
  for (survey in list(Psurveys$roux, Ssurveys$roux, smallSurvey())) {
    fit = fit(survey, model = zetaModel())
    wald = predict(fit, interval = "wald")
    prof = predict(fit, interval = "prof")

    expect_false(isTRUE(all.equal(wald, prof)))
    for (result in list(wald, prof)) {
      expect_true(all(result$lower <= result$predicted))
      expect_true(all(result$predicted <= result$upper))
    }

    limits = confint(fit)$prof
    shapes = seq(limits[1], limits[2], length.out = 2000)
    for (term in 1:4) {
      expect_equal(
        c(prof$lower[term], prof$upper[term]),
        range(dzetaStandard(rep(term, 2000), shape = shapes)),
        tolerance = 1e-5
      )
    }
  }
})
