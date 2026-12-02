#' Extract a logarithmic density for PPM
#'
#' @param obj A fitted capability object, its summary, or its capability metrics.
#' @param floor Positive PPM value at which to display all probability mass at
#'   or below that value.
#' @return A list with `data`, a data frame of `x` and `density` values
#'   on the log10 scale, and `atoms`, a data frame of log10 positions `x` and
#'   their associated probability masses.
#' @export
extract_ppm_log_density <- function(obj, floor = 1e-6) {
  BayesTools::check_real(floor, "floor", check_length = 1, allow_NA = FALSE)
  if (!is.finite(floor) || floor <= 0 || floor >= 1e6)
    stop("`floor` must be greater than zero and below one million PPM.", call. = FALSE)

  dist <- .coerce_qc_metric_distributions(obj, what = "PPM")[[1L]]
  samples <- dist$samples
  if (is.null(samples)) samples <- dist$entry$samples
  point <- dist$entry$degenerate$value
  atoms <- data.frame(x = numeric(), mass = numeric())

  if (!is.null(point)) {
    atoms <- data.frame(x = log10(max(point, floor)), mass = 1)
    data <- data.frame(x = rep(atoms$x, 2L) + c(-1, 1), density = 0)
  } else if (!is.null(samples)) {
    floor_mass <- mean(samples <= floor)
    if (floor_mass > 0) atoms <- data.frame(x = log10(floor), mass = floor_mass)
    log_samples <- log10(samples[samples > floor])
    if (length(log_samples) < 2L || diff(range(log_samples)) == 0) {
      if (length(log_samples))
        atoms <- rbind(atoms, data.frame(x = log_samples[1L], mass = 1 - floor_mass))
      data <- data.frame(x = c(min(atoms$x) - 1, max(atoms$x) + 1), density = 0)
    } else {
      bw <- stats::bw.nrd0(log_samples)
      density <- stats::density(log_samples, bw = bw, from = max(log10(floor), min(log_samples) - 3 * bw),
                               to = min(6, max(log_samples) + 3 * bw))
      area <- sum(diff(density$x) * (head(density$y, -1L) + tail(density$y, -1L)) / 2)
      data <- data.frame(x = density$x, density = density$y * (1 - floor_mass) / area)
    }
  } else {
    floor_mass <- .qc_metric_distribution_interval_probs(dist, c(-Inf, floor, Inf))[1L]
    if (floor_mass > 0) atoms <- data.frame(x = log10(floor), mass = floor_mass)
    grid <- dist$entry$grid
    grid <- grid[grid$x > floor, , drop = FALSE]
    data <- data.frame(x = log10(grid$x), density = grid$density * grid$x * log(10) * dist$entry$grid_mass)
    if (nrow(data) < 2L) {
      # A very narrow distribution can be wholly below the display floor.
      data <- data.frame(x = log10(floor) + c(0, 1), density = 0)
    }
  }

  list(data = data, atoms = atoms)
}
