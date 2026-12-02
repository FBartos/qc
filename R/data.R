#' Piston-ring diameter measurements
#'
#' Inside diameter measurements for piston rings produced by a forging process.
#' The data contain 25 phase-I trial samples and 15 phase-II monitoring samples,
#' with 5 measurements per sample.
#'
#' @usage data(pistonrings)
#' @format A data frame with 200 rows and 3 variables:
#' \describe{
#'   \item{diameter}{inside diameter measurement}
#'   \item{sample}{sample identifier}
#'   \item{trial}{logical indicator for phase-I trial samples}
#' }
#'
#' @source Montgomery, D. C. (1991). \emph{Introduction to Statistical Quality
#'   Control}, 2nd edition. New York: John Wiley & Sons, pp. 206-213. Data were
#'   imported from the \pkg{qcc} package's \code{pistonrings} dataset.
#'
#' @examples
#' data("pistonrings", package = "qc")
#' summary(pistonrings)
#' with(pistonrings, tapply(diameter, sample, mean))
"pistonrings"
