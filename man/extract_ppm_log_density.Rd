\name{extract_ppm_log_density}
\alias{extract_ppm_log_density}
\title{Extract a logarithmic density for PPM}
\usage{
extract_ppm_log_density(obj, floor = 1e-6)
}
\arguments{
\item{obj}{A fitted capability object, its summary, or its capability metrics.}
\item{floor}{Positive PPM value at which to display all probability mass at
or below that value.}
}
\value{
A list with \code{data}, a data frame of \code{x} and \code{density} values
on the log10 scale, and \code{atoms}, a data frame of log10 positions \code{x}
and their associated probability masses.
}
\description{Extract a logarithmic density for PPM.}
