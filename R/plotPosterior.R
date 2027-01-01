#' Plot a posterior density for a fitted power-series model
#'
#' Plot the marginal posterior density for a parameter in a Bayesian
#' `psFit` object. The posterior density is estimated from stored MCMC
#' samples when they are available. For numerical integration fits, the stored
#' posterior density function is evaluated on a grid.
#'
#' @param object an object of class \code{psFit}, usually returned by
#'   \code{\link{fit}} with \code{method = "bayes"}.
#' @param parameter character; the posterior parameter to plot. The default is
#'   \code{"shape"}, or the model's first parameter if it has no shape
#'   parameter. Zero-inflated Bayesian fits also support \code{"pi"}.
#' @param level numeric; credible level for the interval, if displayed.
#' @param showEstimate logical; if \code{TRUE}, draw a vertical line at the posterior
#'   point estimate stored in the fitted object.
#' @param showInterval logical; if \code{TRUE}, draw vertical lines for the equal-tail
#'   credible interval.
#' @param nGrid integer; number of grid points used when a stored posterior
#'   density function is evaluated directly.
#' @param xlab,ylab,main optional plot labels.
#' @param ... other graphical arguments passed to \code{\link[graphics]{plot}}.
#'
#' @return Invisibly returns a data frame containing the plotted posterior
#'   density grid. The return value has attributes named \code{"estimate"} and
#'   \code{"interval"} when those values are available.
#'
#' @details
#' This function intentionally does not overload \code{\link{plot.psFit}}, which
#' continues to plot fitted probabilities. For MCMC fits, the density is
#' estimated from stored posterior samples. For numerical Bayesian fits, the
#' stored marginal posterior density is evaluated on an automatically chosen
#' grid. The hatched credible region follows the posterior density between the
#' equal-tail interval endpoints.
#'
#' @examples
#' if (interactive()) {
#'   data(Psurveys)
#'   roux = Psurveys$roux
#'   bayesFit = fit(roux, model = zizModel(), method = "bayes")
#'   plotPosterior(bayesFit, parameter = "pi")
#' }
#'
#' @importFrom graphics abline lines plot polygon
#' @importFrom methods is
#' @importFrom stats approx approxfun density integrate quantile uniroot
#' @export
plotPosterior = function(object,
                         parameter = "shape",
                         level = 0.95,
                         showEstimate = TRUE,
                         showInterval = TRUE,
                         nGrid = 512,
                         xlab = NULL,
                         ylab = "Posterior density",
                         main = NULL,
                         ...){
  if(missing(parameter) && methods::is(object, "psFit")){
    parameterNames = modelParameterNames(modelFromFit(object))
    if(!parameter %in% parameterNames){
      parameter = parameterNames[1]
    }
  }

  validatePosteriorPlotInput(object, parameter, level, nGrid)

  posterior = getPosteriorPlotData(object, parameter, level, nGrid)

  if(is.null(xlab)){
    xlab = parameter
  }

  if(is.null(main)){
    main = paste("Posterior density for", parameter)
  }

  plot(
    posterior$x,
    posterior$density,
    type = "l",
    xlab = xlab,
    ylab = ylab,
    main = main,
    ...
  )

  if (showInterval && !any(is.na(posterior$interval))) {
    intervalPolygon = makePosteriorIntervalPolygon(posterior)
    polygon(
      intervalPolygon$x,
      intervalPolygon$y,
      border = NA,
      density = 20
    )
    lines(posterior$x, posterior$density)
    abline(v = posterior$interval, lty = 2)
  }

  if(showEstimate && is.finite(posterior$estimate)){
    abline(v = posterior$estimate, lty = 3)
  }

  return(invisible(makePosteriorPlotReturn(posterior)))
}

#' Validate posterior plotting inputs before representation-specific extraction.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @param level Probability level for intervals or summaries.
#' @param nGrid Number of points used for a plotting or integration grid.
#' @return `TRUE` invisibly when inputs are valid; otherwise an error is raised.
#' @keywords internal
#' @noRd
validatePosteriorPlotInput = function(object, parameter, level, nGrid){
  if(!methods::is(object, "psFit")){
    stop("object must be an object of class psFit.", call. = FALSE)
  }

  if(length(object$method) != 1 || !object$method %in% c("bayes", "integrate")){
    stop("plotPosterior is only available for Bayesian psFit objects.", call. = FALSE)
  }

  if(length(parameter) != 1 || !is.character(parameter)){
    stop("parameter must be a single character value.", call. = FALSE)
  }

  model = modelFromFit(object)
  parameterNames = modelParameterNames(model)
  if (!parameter %in% parameterNames) {
    stop(
      "parameter must be one of: ",
      paste(parameterNames, collapse = ", "),
      call. = FALSE
    )
  }

  if(length(level) != 1 || !is.numeric(level) || !is.finite(level) || level <= 0 || level >= 1){
    stop("level must be a single numeric value in (0, 1).", call. = FALSE)
  }

  if(length(nGrid) != 1 || !is.numeric(nGrid) || !is.finite(nGrid) || nGrid < 32){
    stop("nGrid must be a single numeric value greater than or equal to 32.", call. = FALSE)
  }
}

#' Build the common plotting data structure for a posterior parameter.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @param level Probability level for intervals or summaries.
#' @param nGrid Number of points used for a plotting or integration grid.
#' @return A list containing posterior plotting coordinates and summaries.
#' @keywords internal
#' @noRd
getPosteriorPlotData = function(object, parameter, level, nGrid){
  samples = getPosteriorSamples(object, parameter)

  if(!is.null(samples)){
    return(getSamplePosteriorPlotData(object, parameter, level, samples))
  }

  getDensityPosteriorPlotData(object, parameter, level, nGrid)
}

#' Extract posterior samples for a requested parameter when samples are available.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @return A numeric vector of posterior samples or `NULL` when unavailable.
#' @keywords internal
#' @noRd
getPosteriorSamples = function(object, parameter){
  chain = NULL
  if (inherits(object$posterior, "psPosterior")) {
    chain = object$posterior$representation$value$chain
  }
  if (is.null(chain)) {
    chain = object$chain
  }
  if (is.null(chain)) {
    return(NULL)
  }

  if(is.data.frame(chain) || is.matrix(chain)){
    if(!parameter %in% colnames(chain)){
      return(NULL)
    }
    samples = chain[, parameter]
  } else if (is.numeric(chain)) {
    parameterNames = modelParameterNames(modelFromFit(object))
    if (length(parameterNames) == 1L && identical(parameter, parameterNames)) {
      samples = chain
    } else {
      return(NULL)
    }
  } else {
    return(NULL)
  }

  samples = samples[is.finite(samples)]
  if(length(samples) < 2){
    return(NULL)
  }

  samples
}

#' Construct plotting summaries from posterior samples.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @param level Probability level for intervals or summaries.
#' @param samples Posterior sample values.
#' @return A list of density, estimate, and interval information for plotting.
#' @keywords internal
#' @noRd
getSamplePosteriorPlotData = function(object, parameter, level, samples){
  densityEstimate = density(samples)
  alpha = (1 - level) / 2
  interval = as.numeric(quantile(samples, probs = c(alpha, 1 - alpha), names = FALSE))

  list(
    x = densityEstimate$x,
    density = densityEstimate$y,
    estimate = getPosteriorEstimate(object, parameter),
    interval = interval
  )
}

#' Construct plotting summaries from a posterior density representation.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @param level Probability level for intervals or summaries.
#' @param nGrid Number of points used for a plotting or integration grid.
#' @return A list of density, estimate, and interval information for plotting.
#' @keywords internal
#' @noRd
getDensityPosteriorPlotData = function(object, parameter, level, nGrid){
  storedGrid = getStoredPosteriorGrid(object, parameter)
  if (!is.null(storedGrid)) {
    alpha = (1 - level) / 2
    interval = approx(
      x = storedGrid$cumulative,
      y = storedGrid$x,
      xout = c(alpha, 1 - alpha),
      rule = 2,
      ties = "ordered"
    )$y

    return(list(
      x = storedGrid$x,
      density = storedGrid$density,
      estimate = getPosteriorEstimate(object, parameter),
      interval = interval,
      cumulative = storedGrid$cumulative,
      integrationRule = storedGrid$integrationRule
    ))
  }

  densityFunction = getPosteriorDensityFunction(object, parameter)

  if(is.null(densityFunction)){
    stop("No posterior samples or stored density function are available for this parameter.", call. = FALSE)
  }

  grid = getPosteriorGrid(object, parameter, nGrid)
  densityValues = pmax(as.numeric(densityFunction(grid)), 0)
  densityValues[!is.finite(densityValues)] = 0

  if(sum(densityValues) <= 0){
    stop("The stored posterior density could not be evaluated on a useful grid.", call. = FALSE)
  }

  posteriorFunctions = makePosteriorGridFunctions(grid, densityValues)
  densityValues = densityValues / posteriorFunctions$area

  alpha = (1 - level) / 2
  interval = posteriorGridQuantile(
    posteriorFunctions$cdf,
    range(grid),
    probs = c(alpha, 1 - alpha)
  )

  list(
    x = grid,
    density = densityValues,
    estimate = getPosteriorEstimate(object, parameter),
    interval = interval,
    cumulative = posteriorFunctions$cumulative$cumulative,
    integrationRule = posteriorFunctions$integrationRule
  )
}

#' Extract a stored one-dimensional numerical posterior grid.
#'
#' @param object Bayesian `psFit` object.
#' @param parameter Requested model parameter.
#' @return Stored grid information or `NULL` when unavailable.
#' @keywords internal
#' @noRd
getStoredPosteriorGrid = function(object, parameter) {
  if (!inherits(object$posterior, "psPosterior")) {
    return(NULL)
  }

  representation = object$posterior$representation
  if (!inherits(representation, "numericalPosteriorRepresentation")) {
    return(NULL)
  }

  grid = representation$value$grid
  if (is.null(grid) || is.null(grid$parameter) || !identical(grid$parameter, parameter) ||
      is.null(grid$x) || is.null(grid$density) || is.null(grid$cumulative)) {
    return(NULL)
  }

  if (length(grid$x) != length(grid$density) ||
      length(grid$x) != length(grid$cumulative)) {
    return(NULL)
  }

  grid
}


#' Extract or construct a marginal posterior density function.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @return A function evaluating a marginal posterior density.
#' @keywords internal
#' @noRd
getPosteriorDensityFunction = function(object, parameter){
  if (inherits(object$posterior, "psPosterior")) {
    representation = object$posterior$representation
    if (inherits(representation, "numericalPosteriorRepresentation")) {
      if (is.function(representation$value$density) &&
          length(modelParameterNames(modelFromFit(object))) == 1L &&
          identical(parameter, modelParameterNames(modelFromFit(object)))) {
        return(representation$value$density)
      }
      if (!is.null(representation$value$posteriorGrid)) {
        grid = representation$value$posteriorGrid
        if (parameter == "pi") {
          return(splinefun(grid$pi, grid$marginalDensity$pi, method = "natural"))
        }
        if (parameter == "shape") {
          return(splinefun(grid$shape, grid$marginalDensity$shape, method = "natural"))
        }
      }
    }
  }

  if(!is.null(object$marginalPdf) && is.list(object$marginalPdf)){
    densityFunction = object$marginalPdf[[parameter]]
    if(is.function(densityFunction)){
      return(densityFunction)
    }
  }

  if(parameter == "shape" && !is.null(object$pdf) && is.function(object$pdf)){
    return(object$pdf)
  }

  NULL
}

#' Construct a plotting grid over the useful support of a posterior parameter.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @param nGrid Number of points used for a plotting or integration grid.
#' @return A numeric plotting grid.
#' @keywords internal
#' @noRd
getPosteriorGrid = function(object, parameter, nGrid){
  estimate = getPosteriorEstimate(object, parameter)
  spread = getPosteriorSpread(object, parameter)

  if(!is.finite(estimate)){
    estimate = if(parameter == "pi"){
      0.5
    }else{
      2
    }
  }

  if(!is.finite(spread) || spread <= 0){
    spread = max(abs(estimate) / 4, 0.25)
  }

  lower = estimate - 6 * spread
  upper = estimate + 6 * spread

  if(parameter == "shape"){
    lower = max(1 + sqrt(.Machine$double.eps), lower)
    upper = max(upper, lower + 6 * spread)
  }else{
    lower = max(0, lower)
    upper = min(1, upper)
  }

  seq(lower, upper, length.out = as.integer(nGrid))
}

#' Extract the representative posterior estimate for a parameter.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @return A numeric posterior estimate.
#' @keywords internal
#' @noRd
getPosteriorEstimate = function(object, parameter){
  if (inherits(object$posterior, "psPosterior")) {
    row = object$posterior$parameters$parameter == parameter
    if (sum(row) == 1L) {
      return(object$posterior$parameters$estimate[row])
    }
  }

  if(!is.null(object[[parameter]]) && is.numeric(object[[parameter]]) && length(object[[parameter]]) == 1){
    return(object[[parameter]])
  }

  if(!is.null(object$fit$par)){
    par = object$fit$par
    if(!is.null(names(par)) && parameter %in% names(par)){
      return(par[[parameter]])
    }

    if(parameter == "shape" && length(par) == 1){
      return(as.numeric(par[1]))
    }
  }

  NA_real_
}

#' Estimate posterior spread for choosing a useful plotting range.
#'
#' @param object Posterior or fitted object.
#' @param parameter Name of the posterior parameter to process.
#' @return A positive numeric spread estimate.
#' @keywords internal
#' @noRd
getPosteriorSpread = function(object, parameter){
  if (inherits(object$posterior, "psPosterior")) {
    row = object$posterior$parameters$parameter == parameter
    if (sum(row) == 1L) {
      return(object$posterior$parameters$sd[row])
    }
  }

  if(parameter == "shape" && !is.null(object$var.shape)){
    return(sqrt(as.numeric(object$var.shape)))
  }

  if(!is.null(object$var.cov) && parameter %in% colnames(object$var.cov)){
    return(sqrt(as.numeric(object$var.cov[parameter, parameter])))
  }

  NA_real_
}

#' Construct interpolated density and cumulative-distribution functions from a posterior grid.
#'
#' @param x An input object or numeric vector required by the helper.
#' @param y Observed values used by the legacy likelihood helper.
#' @return A list containing interpolated density and CDF functions.
#' @keywords internal
#' @noRd
makePosteriorGridFunctions = function(x, y){
  densityFun = approxfun(x, y, yleft = 0, yright = 0, rule = 1)
  xRange = range(x)
  cumulativeIntegral = cumulativePosteriorIntegral(x, y)
  cumulativeArea = cumulativeIntegral$cumulative
  area = cumulativeIntegral$area
  cumulativeProbability = cumulativeArea / area
  cdfInterpolation = approxfun(
    x,
    cumulativeProbability,
    yleft = 0,
    yright = 1,
    rule = 2
  )
  cdfFun = function(q){
    q = pmin(pmax(q, xRange[1]), xRange[2])
    cdfInterpolation(q)
  }

  list(
    density = densityFun,
    cdf = cdfFun,
    area = area,
    cumulative = data.frame(
      x = x,
      cumulative = cumulativeProbability
    ),
    integrationRule = cumulativeIntegral$method
  )
}

#' Invert a grid-based posterior cumulative distribution numerically.
#'
#' @param cdfFun Cumulative-distribution function used for numerical inversion.
#' @param xRange Two-element range over which to invert the CDF.
#' @param probs Probabilities at which quantiles are required.
#' @return Numeric posterior quantiles.
#' @keywords internal
#' @noRd
posteriorGridQuantile = function(cdfFun, xRange, probs){
  vapply(
    probs,
    function(prob){
      if(prob <= 0){
        return(xRange[1])
      }

      if(prob >= 1){
        return(xRange[2])
      }

      uniroot(
        function(x){
          cdfFun(x) - prob
        },
        interval = xRange
      )$root
    },
    numeric(1)
  )
}

#' Construct the polygon for a posterior credible region.
#'
#' @param posterior Posterior density information containing \code{x},
#'   \code{density}, and a two-element \code{interval}.
#' @return A list with \code{x} and \code{y} polygon coordinates that follow
#'   the posterior density between the interval endpoints and close at zero.
#' @keywords internal
#' @noRd
makePosteriorIntervalPolygon = function(posterior) {
  lower = posterior$interval[1]
  upper = posterior$interval[2]
  interior = posterior$x > lower & posterior$x < upper
  densityAtBounds = approx(
    posterior$x,
    posterior$density,
    xout = c(lower, upper),
    rule = 2
  )$y

  intervalX = c(lower, posterior$x[interior], upper)
  intervalDensity = c(
    densityAtBounds[1],
    posterior$density[interior],
    densityAtBounds[2]
  )

  list(
    x = c(lower, intervalX, upper),
    y = c(0, intervalDensity, 0)
  )
}

#' Create the invisible structured return value from posterior plotting.
#'
#' @param posterior Posterior density or posterior object.
#' @return A structured list returned invisibly by the plotting method.
#' @keywords internal
#' @noRd
makePosteriorPlotReturn = function(posterior){
  result = data.frame(
    x = posterior$x,
    density = posterior$density
  )
  attr(result, "estimate") = posterior$estimate
  attr(result, "interval") = posterior$interval
  result
}
