#' Extract summaries from fitted capability distributions
#'
#' @param obj A fitted capability object, its summary, or its capability metrics.
#' @param what Character vector of capability metrics.
#' @param point_estimate Optional point estimate: `"none"`, `"mean"`,
#'   `"median"`, or `"mode"`.
#' @param ci Interval type: `"none"`, `"central"`, `"HPD"`, or `"custom"`.
#' @param ci_level Probability mass for a central or HPD credible interval.
#' @param ci_custom_left,ci_custom_right Inclusive bounds for a custom interval.
#' @return A data frame with one row per metric and columns `metric`, `mean`,
#'   `median`, `point`, `lower`, `upper`, and `coverage`. Optional values
#'   that were not requested are `NA`.
#' @export
extract_capability_statistics <- function(obj, what, point_estimate = "none",
                                          ci = "none", ci_level = 0.95,
                                          ci_custom_left = NULL, ci_custom_right = NULL) {
  point_estimate <- match.arg(point_estimate, c("none", "mean", "median", "mode"))
  ci <- match.arg(ci, c("none", "central", "HPD", "custom"))
  if (ci == "custom") {
    BayesTools::check_real(ci_custom_left, "ci_custom_left", check_length = 1, allow_NA = FALSE)
    BayesTools::check_real(ci_custom_right, "ci_custom_right", check_length = 1,
                          lower = ci_custom_left, allow_NA = FALSE)
  } else if (ci != "none") {
    BayesTools::check_real(ci_level, "ci_level", check_length = 1, lower = 0, upper = 1, allow_NA = FALSE)
  }

  distributions <- .coerce_qc_metric_distributions(obj, what = what)
  rows <- lapply(distributions, function(dist) {
    mean <- .qc_metric_distribution_point_estimate(dist, "mean")
    median <- .qc_metric_distribution_point_estimate(dist, "median")
    point <- switch(point_estimate,
      none = NA_real_, mean = mean, median = median,
      mode = .qc_metric_distribution_point_estimate(dist, "mode",
        density_frame = .qc_metric_distribution_density_data(dist))
    )
    interval <- if (ci == "none") c(NA_real_, NA_real_) else
      .qc_metric_distribution_interval(dist, ci, ci_level,
        ci_custom_left = ci_custom_left, ci_custom_right = ci_custom_right)
    coverage <- if (ci == "custom")
      .qc_metric_distribution_probability(dist, interval[1L], interval[2L]) else NA_real_

    data.frame(metric = dist$metric, mean = mean, median = median, point = point,
               lower = interval[1L], upper = interval[2L], coverage = coverage)
  })
  do.call(rbind, unname(rows))
}

#' Extract probabilities between capability thresholds
#'
#' @param obj A fitted capability object, its summary, or its capability metrics.
#' @param breaks Strictly increasing interval boundaries, including the outer
#'   limits (typically `-Inf` and `Inf`).
#' @param what Character vector of capability metrics.
#' @param right Whether intervals include their right endpoint. The outermost
#'   endpoints are included in either case.
#' @return A named list with one numeric vector of interval probabilities per metric.
#' @export
extract_interval_probabilities <- function(obj, breaks, what, right = TRUE) {
  breaks <- .integration_validate_interval_breaks(breaks)
  BayesTools::check_bool(right, "right", check_length = 1, allow_NA = FALSE)

  lapply(.coerce_qc_metric_distributions(obj, what = what), function(dist) {
    if (!right) {
      values <- dist$samples %||% dist$entry$samples %||% dist$entry$degenerate$value
      if (!is.null(values)) {
        counts <- tabulate(cut(values, breaks, right = FALSE, include.lowest = TRUE, labels = FALSE),
                           length(breaks) - 1L)
        return(counts / sum(counts))
      }
    }
    .qc_metric_distribution_interval_probs(dist, breaks)
  })
}
