\name{extract_capability_statistics}
\alias{extract_capability_statistics}
\title{Extract summaries from fitted capability distributions}
\usage{
extract_capability_statistics(
  obj,
  what,
  point_estimate = "none",
  ci = "none",
  ci_level = 0.95,
  ci_custom_left = NULL,
  ci_custom_right = NULL
)
}
\arguments{
\item{obj}{A fitted capability object, its summary, or its capability metrics.}
\item{what}{Character vector of capability metrics.}
\item{point_estimate}{Optional point estimate: \code{"none"}, \code{"mean"},
\code{"median"}, or \code{"mode"}.}
\item{ci}{Interval type: \code{"none"}, \code{"central"}, \code{"HPD"} (shortest contiguous
credible interval), or \code{"custom"}.}
\item{ci_level}{Probability mass for a central or HPD credible interval.}
\item{ci_custom_left,ci_custom_right}{Inclusive bounds for a custom interval.}
}
\value{
A data frame with one row per metric and columns \code{metric}, \code{mean},
\code{median}, \code{point}, \code{lower}, \code{upper}, and \code{coverage}.
Optional values that were not requested are \code{NA}.
}
\description{Extract summaries from fitted capability distributions.}
