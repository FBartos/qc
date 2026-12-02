\name{extract_interval_probabilities}
\alias{extract_interval_probabilities}
\title{Extract probabilities between capability thresholds}
\usage{
extract_interval_probabilities(obj, breaks, what, right = TRUE)
}
\arguments{
\item{obj}{A fitted capability object, its summary, or its capability metrics.}
\item{breaks}{Strictly increasing interval boundaries, including the outer
limits (typically \code{-Inf} and \code{Inf}).}
\item{what}{Character vector of capability metrics.}
\item{right}{Whether intervals include their right endpoint. The outermost
endpoints are included in either case.}
}
\value{A named list with one numeric vector of interval probabilities per metric.}
\description{Extract probabilities between capability thresholds.}
