test_that("plot.psFit draws error bars on both scales without warnings", {
  p = readData(system.file("extdata", "p.xlsx", package = "fitPS"))
  fit = fitDist(p)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_warning(plot(fit, conf = TRUE))
  expect_no_warning(plot(fit, conf = TRUE, ci.type = "prof"))
  expect_no_warning(plot(fit, conf = TRUE, log.scale = TRUE, ylim = c(-5, 0)))
})

test_that("addErrorBars copes with bars too short for arrows()", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(1:3, c(0.2, 0.5, 0.8), ylim = c(0, 1))

  expect_no_warning(
    addErrorBars(1:3, c(0.2, 0.5, 0.8), c(0.1, 0.5, 0.7999), c(0.3, 0.5, 0.8001))
  )
})
