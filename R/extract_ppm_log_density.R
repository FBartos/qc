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
  samples <- dist$samples %||% dist$entry$samples
  if (!is.null(samples))
    return(.ppm_sample_density(samples, floor))

  point <- dist$entry$degenerate$value
  if (!is.null(point)) {
    atoms <- data.frame(x = log10(max(point, floor)), mass = 1)
    return(list(data = .ppm_empty_density(atoms, logarithmic = TRUE), atoms = atoms))
  }

  .ppm_grid_density(dist$entry, floor)
}

.ppm_grid_density <- function(entry, floor = NULL) {
  grid <- entry$grid
  info <- .integration_density_grid_info(entry = entry, x = grid, density = grid$density,
                                         area = entry$area %||% 1)
  cells <- .integration_grid_cells(info)
  if (is.null(floor)) {
    parts <- .mass_cell_density(cells$left, cells$right, cells$mass)
  } else {
    width <- cells$right - cells$left
    fraction_below <- ifelse(width > 0, pmin(1, pmax(0, (floor - cells$left) / width)),
                              cells$right <= floor)
    parts <- .mass_cell_density(log10(pmax(cells$left, floor)), log10(pmax(cells$right, floor)),
                                cells$mass * (1 - fraction_below))
    floor_mass <- sum(cells$mass * fraction_below)
    if (floor_mass > 0)
      parts$atoms <- rbind(data.frame(x = log10(floor), mass = floor_mass), parts$atoms)
  }
  if (!nrow(parts$data))
    parts$data <- .ppm_empty_density(parts$atoms, logarithmic = !is.null(floor))
  parts
}

.mass_cell_density <- function(left, right, mass) {
  continuous <- right > left
  atoms <- !continuous & mass > 0
  cells <- data.frame(left = left[continuous], right = right[continuous], mass = mass[continuous])
  if (nrow(cells) >= 2L) {
    before <- head(cells$right, -1L)
    after <- tail(cells$left, -1L)
    gap <- before < after
    cells <- rbind(cells, data.frame(left = before[gap], right = after[gap], mass = rep(0, sum(gap))))
    cells <- cells[order(cells$left), , drop = FALSE]
  }
  list(
    data = data.frame(
      x = as.numeric(rbind(cells$left, cells$right)),
      density = rep(pmin(cells$mass / (cells$right - cells$left), .Machine$double.xmax), each = 2L)
    ),
    atoms = data.frame(x = right[atoms], mass = mass[atoms])
  )
}

.ppm_empty_density <- function(atoms, logarithmic) {
  x <- if (logarithmic) c(min(atoms$x) - 1, max(atoms$x) + 1) else c(0, 1e6)
  data.frame(x = x, density = 0)
}

.ppm_sample_density <- function(samples, floor = NULL) {
  samples <- samples[is.finite(samples)]
  if (!length(samples)) stop("Cannot estimate a density: no finite PPM values.")

  logarithmic <- !is.null(floor)
  lower <- floor %||% 0
  upper <- 1e6
  transform <- if (logarithmic) log10 else identity
  values <- pmax(samples, lower)
  is_atom <- values == lower | values == upper
  continuous <- unique(values[!is_atom])
  if (length(continuous) == 1L) is_atom[] <- TRUE
  atom_values <- sort(unique(values[is_atom]))
  atoms <- data.frame(x = transform(atom_values),
                      mass = tabulate(match(values[is_atom], atom_values), length(atom_values)) / length(values))

  if (all(is_atom)) return(list(data = .ppm_empty_density(atoms, logarithmic), atoms = atoms))

  continuous <- transform(values[!is_atom])
  limits <- transform(c(lower, upper))
  bw <- stats::bw.nrd0(continuous)
  kernel <- if (logarithmic) continuous else c(continuous, 2 * limits[1L] - continuous,
                                                        2 * limits[2L] - continuous)
  density <- stats::density(kernel, bw = bw, from = max(limits[1L], min(continuous) - 3 * bw),
                            to = min(limits[2L], max(continuous) + 3 * bw))
  area <- sum(diff(density$x) * (head(density$y, -1L) + tail(density$y, -1L)) / 2)
  list(data = data.frame(x = density$x, density = density$y * (mean(!is_atom) / area)), atoms = atoms)
}
