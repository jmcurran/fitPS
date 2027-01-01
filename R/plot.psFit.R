#' S3 plot method for an object of class \code{psFit}
#'
#' @param x an object of class \code{psFit}, usually from \code{\link{fitDist}}
#' or \code{\link{fitZIDist}}.
#' @param ylim the limits of the y-axis. If \code{log.scale = TRUE} and
#'   \code{ylim} is not given, limits that show all of the bars are used.
#' @param conf if \code{TRUE}, and the model is the the zeta model (as opposed
#' to the zero-inflated zeta (ZIZ), then confidence intervals (based on the standard
#'   error of the shape parameter) are drawn on the plot. If the ZIZ model has
#'   been used, then this is ignored.
#' @param conf.level the confidence level for the confidence intervals. Must be
#'   between 0.75 and 0.99.
#' @param ci.type Specifies the type of confidence interval. If \code{conf ==
#'   TRUE}, then then \code{ci.type} can be either \code{"wald"} \code{"prof"} (or
#'   an abbreviation), depending on whether the Wald interval or the profile
#'   likelihood interval should be used. Note that these are intervals on the shape
#'   parameter and not the density heights. Therefore the intervals around the
#'   probabilities should not really be thought of as confidence intervals but
#'   rather something more similar to a "sensitivity" interval.
#' @param log.scale if \code{TRUE} the \eqn{y}{y}-axis is changed to a
#'   logarithmic (base 10) axis.
#' @param ... other arguments passed to \code{plot}.
#'
#' @return No return value, called for side effects
#'
#'
#' @importFrom graphics barplot box legend points
#' @importFrom methods is
#' @importFrom stats qnorm
#' @export
#'
#' @examples
#' p = readData(system.file("extdata", "p.xlsx", package = "fitPS"))
#' fit = fitDist(p)
#' plot(fit)
#'
#' ## An example with Wald generated intervals
#' plot(fit, conf = TRUE)
#'
## An example with profile likelihood generated intervals
#' plot(fit, conf = TRUE, ci.type = "p")
plot.psFit = function(x, ylim = c(0, 1), conf = FALSE, conf.level = 0.95,
                      ci.type = c("wald", "prof"),
                      log.scale = FALSE, ...){
  if(!is(x, "psFit")){
    stop("x must be an object of class psFit")
  }

  labels = gsub("(P|S)", "", names(x$fitted))
  type = x$psData$type
  heights = x$fitted
  phat = x$psData$data$rn / sum(x$psData$data$rn)
  showIntervals = conf && x$model == "zeta"

  if(showIntervals){
    ci.type = match.arg(ci.type)

    if(conf.level < 0.75 || conf.level > 0.99){
      stop("The confidence level must be a sensible value, i.e in [0.75, 0.99].")
    }

    ci = confint(x, level = conf.level)[[ci.type]]
    bounds = zetaProbabilityBounds(seq_along(heights), ci)
    lb = bounds$lower
    ub = bounds$upper
  }

  if(log.scale){
    heights = log10(heights)
    phat = log10(phat)

    if(showIntervals){
      lb = log10(lb)
      ub = log10(ub)
    }

    if(missing(ylim)){
      yValues = c(heights, phat, if(showIntervals) c(lb, ub))
      ylim = c(floor(min(yValues[is.finite(yValues)])), 0)
    }
  }

  b = barplot(heights,
              names.arg = labels,
              ylab = if(log.scale) expression(log[10](Probability)) else "Probability",
              xlab = "n",
              main = if(type == 'P'){"P terms"}else{"S terms"},
              ylim = ylim,
              ...)

  ## got to be a smarter way of doing this
  obsLabels = paste0(type, x$psData$data$n)
  i = match(obsLabels, paste0(type, labels))
  points(b[i], phat, pch = 'X')
  legend("topright", pch = 'X', legend = "Observed", bty = "n")
  box()

  if(showIntervals){
    ## A probability of zero is -Inf on the log scale, so run the bar off the
    ## bottom of the plot.
    usr = par("usr")
    lb[lb == -Inf] = usr[3] - abs(usr[4] - usr[3])
    addErrorBars(b, heights, lb, ub)
  }
}

#' Add points with vertical error bars to an existing plot
#'
#' @param x the horizontal positions of the points.
#' @param y the heights of the points.
#' @param lower,upper the ends of the error bars.
#' @param capWidth the full width of the caps, as a fraction of the plot width.
#'
#' @return No return value, called for side effects
#'
#' @importFrom graphics par points
#' @noRd
addErrorBars = function(x, y, lower, upper, capWidth = 0.015){
  points(x, y, pch = 16)
  drawIntervalBars(x, lower, upper, capLength = capWidth * par("pin")[1] / 2)
}

#' Draw vertical bars with caps on an existing plot
#'
#' @param x the horizontal positions of the bars.
#' @param lower,upper the ends of the bars.
#' @param capLength half the width of a cap, in inches.
#'
#' @return No return value, called for side effects
#'
#' @importFrom graphics arrows par segments
#' @noRd
drawIntervalBars = function(x, lower, upper, capLength){
  ## arrows() warns about, and does not draw, bars shorter than 1/1000 inch.
  ## The intervals for the larger terms can be that short, so draw just the caps
  ## for those.
  unitsPerInch = c(abs(diff(par("usr")[1:2])), abs(diff(par("usr")[3:4]))) / par("pin")
  isShort = abs(upper - lower) / unitsPerInch[2] < 0.002
  isLong = which(!isShort)
  isShort = which(isShort)

  if(length(isLong) > 0){
    arrows(x[isLong], lower[isLong], x[isLong], upper[isLong],
           angle = 90, code = 3, length = capLength)
  }

  if(length(isShort) > 0){
    left = x[isShort] - capLength * unitsPerInch[1]
    right = x[isShort] + capLength * unitsPerInch[1]
    segments(left, lower[isShort], right, lower[isShort])
    segments(left, upper[isShort], right, upper[isShort])
  }
}
