.bisect_vec <- function(lo, hi, left_of_root, n = 32L) {
  for (i in seq_len(n)) {
    mid <- lo + (hi - lo) / 2
    left <- left_of_root(mid)
    lo[left] <- mid[left]
    hi[!left] <- mid[!left]
  }
  lo + (hi - lo) / 2
}

.ppm_constraint <- function(c, LSL, USL) {
  probability <- c / 1e6
  half_width <- (USL - LSL) / 2
  midpoint <- LSL + half_width
  centered_z <- stats::qnorm(probability / 2)
  outer_z <- stats::qnorm(probability)

  # When every bisection step moves the lower bound, all scales share this root.
  steps <- 28L
  last <- centered_z
  for (i in seq_len(steps)) last <- last + (outer_z - last) / 2
  last_probability <- stats::pnorm(last)
  outer_root <- last + (outer_z - last) / 2

  # At fixed sigma the total tail probability increases with distance from the
  # specification midpoint. The one-tail and two-equal-tail cases bracket the root.
  bounds <- function(sigma) {
    z <- half_width / sigma
    feasible <- z > -centered_z
    lower <- upper <- numeric(length(sigma))
    if (any(feasible)) {
      z <- z[feasible]
      # Bound each tail separately at its largest value along that path.
      refine <- last_probability + stats::pnorm(-2 * z - centered_z) > probability
      root <- rep(outer_root, length(z))
      if (any(refine)) {
        shift <- -2 * z[refine]
        lo <- rep(centered_z, length(shift))
        hi <- rep(outer_z, length(shift))
        root[refine] <- .bisect_vec(lo, hi, function(candidate) {
          stats::pnorm(candidate) + stats::pnorm(shift - candidate) <= probability
        }, n = steps)
      }
      offset <- sigma[feasible] * root
      lower[feasible] <- LSL - offset
      upper[feasible] <- USL + offset
    }
    lower[!feasible] <- midpoint
    upper[!feasible] <- midpoint
    list(lower = lower, upper = upper)
  }

  list(sigma_max = half_width / -centered_z, bounds = bounds)
}

.ppm_survival <- function(upper_probability) {
  function(c) {
    vapply(c, function(c) {
      if (c < 0) return(1)
      if (c >= 1e6) return(0)
      pmin(pmax(upper_probability(max(c, .Machine$double.xmin)), 0), 1)
    }, numeric(1))
  }
}

.ppm_conjugate_survival <- function(LSL, USL, post) {
  alpha <- post$alpha_n
  beta <- post$beta_n
  sqrt_k <- sqrt(post$k_n)
  base_edges <- c(0, 10^seq.int(-12L, -1L), 0.5)
  first_edge <- base_edges[2L]
  rare_cutoff <- 1000 * first_edge
  inside <- post$mu_n >= LSL && post$mu_n <= USL
  rule <- .gauss_legendre_rule(8L)
  panels <- function(edges) .composite_gauss_legendre_unit(edges = edges, rule = rule)
  base_rule <- panels(base_edges)

  .ppm_survival(function(c) {
    constraint <- .ppm_constraint(c, LSL, USL)
    threshold <- beta / constraint$sigma_max^2
    sigma_tail <- stats::pgamma(threshold, alpha)
    sigma_mass <- stats::pgamma(threshold, alpha, lower.tail = FALSE)
    if (sigma_mass <= .Machine$double.eps / 2) return(sigma_tail)

    outside_mass <- function(precision) {
      sigma <- sqrt(beta / precision)
      bounds <- constraint$bounds(sigma)
      sd_mu <- sigma / sqrt_k
      stats::pnorm((bounds$lower - post$mu_n) / sd_mu) +
        stats::pnorm((post$mu_n - bounds$upper) / sd_mu)
    }

    left_rule <- right_rule <- base_rule
    left_crossings <- right_crossings <- numeric()
    if (post$k_n > 10 * alpha) {
      # Near a crossing, concentrated conditional mu can make the integrand step-like.
      region <- .ppm_sigma_region(post$mu_n, c, LSL, USL)
      crossings <- c(region$lower, region$upper)
      precision <- beta / crossings[is.finite(crossings) & crossings > 0 &
                                       crossings < constraint$sigma_max]^2
      left_crossings <- (stats::pgamma(precision, alpha) - sigma_tail) / sigma_mass
      right_crossings <- stats::pgamma(precision, alpha, lower.tail = FALSE) / sigma_mass
      left_crossings <- left_crossings[left_crossings > 0 & left_crossings < 0.5]
      right_crossings <- right_crossings[right_crossings > 0 & right_crossings < 0.5]
      if (length(left_crossings)) left_rule <- panels(sort(unique(c(base_edges, left_crossings))))
      if (length(right_crossings)) right_rule <- panels(sort(unique(c(base_edges, right_crossings))))
    }

    # Measure distance from the nearest end so upper-tail probabilities never round to one.
    left_precision <- function(v) stats::qgamma(sigma_tail + sigma_mass * v, alpha)
    right_precision <- function(u) stats::qgamma(sigma_mass * u, alpha, lower.tail = FALSE)
    if (inside && sigma_tail < rare_cutoff) {
      first_exponent <- max(-300L, floor(log10(sigma_tail)) - 4L)
      edges <- sort(unique(c(0, 10^seq.int(first_exponent, -1L), left_crossings, 0.5)))
      widths <- diff(edges)
      # Inside the limits the conditional nonconformity increases with sigma.
      # Endpoint bounds identify the panels that can contribute to the rare tail.
      endpoints <- outside_mass(left_precision(edges[-1L]))
      lower <- sigma_tail + sigma_mass * sum(widths * endpoints)
      active <- widths * c(1, head(endpoints, -1L)) > (lower / sigma_mass) * 1e-9
      rare <- panels(edges)
      keep <- rep(active, each = length(rule$nodes))
      left <- sum(rare$weights[keep] * outside_mass(left_precision(rare$nodes[keep])))
      right <- if (0.5 * sigma_mass * tail(endpoints, 1L) > 1e-8 * lower)
        sum(right_rule$weights * outside_mass(right_precision(right_rule$nodes))) else 0
      return(sigma_tail + sigma_mass * (left + right))
    }

    mass <- outside_mass(c(left_precision(left_rule$nodes), right_precision(right_rule$nodes)))
    left_mass <- left_rule$weights * head(mass, length(left_rule$nodes))
    right_mass <- right_rule$weights * tail(mass, length(right_rule$nodes))
    probability <- sigma_tail + sigma_mass * (sum(left_mass) + sum(right_mass))
    if (probability >= rare_cutoff) return(probability)

    # Outside the limits a rare event can also occur at very small sigma.
    first_exponent <- max(-300L, floor(log10(probability)) - 4L)
    refine <- function(panels_rule, contributions, crossings, precision) {
      edges <- sort(unique(c(0, 10^seq.int(first_exponent, -12L),
                             crossings[crossings < first_edge])))
      rare_rule <- panels(edges)
      sum(contributions[panels_rule$nodes >= first_edge]) +
        sum(rare_rule$weights * outside_mass(precision(rare_rule$nodes)))
    }
    left_total <- refine(left_rule, left_mass, left_crossings, left_precision)
    right_total <- refine(right_rule, right_mass, right_crossings, right_precision)
    sigma_tail + sigma_mass * (left_total + right_total)
  })
}

.ppm_scale <- function(x) {
  # Scaling before exponentiation keeps the lower search endpoint representable.
  ifelse(x < 0, exp(log(1e6) + stats::plogis(pmin(x, 0), log.p = TRUE)),
         1e6 * stats::plogis(x))
}

.ppm_coordinate_limits <- function() {
  c(log(.Machine$double.xmin) - log(1e6), -log(.Machine$double.eps))
}

.ppm_quantile_coordinates <- function(S, probs, coordinates = .ppm_coordinate_limits(),
                                      survival = S(.ppm_scale(coordinates))) {
  vapply(probs, function(p) {
    if (survival[1L] <= p) return(coordinates[1L])
    upper <- match(TRUE, survival <= p)
    if (is.na(upper)) return(tail(coordinates, 1L))
    bracket <- c(upper - 1L, upper)
    stats::uniroot(function(x) S(.ppm_scale(x)) - p, coordinates[bracket],
                   f.lower = survival[bracket[1L]] - p,
                   f.upper = survival[bracket[2L]] - p, tol = 1e-5)$root
  }, numeric(1))
}

.ppm_quantiles <- function(S, probs, positive_mass = S(0), ...) {
  quantiles <- numeric(length(probs))
  continuous <- probs > 1 - positive_mass & probs < 1
  if (any(continuous)) {
    quantiles[continuous] <- .ppm_scale(.ppm_quantile_coordinates(S, 1 - probs[continuous], ...))
  }
  quantiles[probs == 1] <- if (positive_mass == 0) 0 else 1e6
  quantiles
}

.analyze_ppm_distribution <- function(S, moments, n_grid, divergence_info) {
  positive_mass <- S(0)
  endpoints <- .ppm_coordinate_limits()
  endpoint_survival <- S(.ppm_scale(endpoints))
  limits <- .ppm_quantile_coordinates(S, positive_mass * c(0.99999, 0.00001),
                                     endpoints, endpoint_survival)
  # Include the default log-density floor so plotting it requires no cell interpolation.
  floor_coordinate <- stats::qlogis(1e-12)
  coordinates <- sort(unique(c(endpoints, floor_coordinate, seq(limits[1L], limits[2L], length.out = n_grid))))
  known <- match(coordinates, endpoints)
  survival <- endpoint_survival[known]
  survival[is.na(known)] <- S(.ppm_scale(coordinates[is.na(known)]))
  edges <- c(0, .ppm_scale(coordinates), 1e6)
  unique_edges <- !duplicated(edges, fromLast = TRUE)
  mass <- -diff(cummin(c(positive_mass, survival, 0)[unique_edges]))
  edges <- edges[unique_edges]
  width <- diff(edges)
  grid <- data.frame(x = head(edges, -1L) + width / 2,
                     density = pmin(mass / width, .Machine$double.xmax),
                     x_left = head(edges, -1L), x_right = tail(edges, -1L),
                     width = width, mass = mass)
  entry <- .new_integration_grid_entry("PPM", grid, sum(mass), list(
    mass_nonpositive = 1 - positive_mass, left_tail_mass = 0,
    right_tail_mass = 0, support_lower = 0
  ))
  quantiles <- .ppm_quantiles(S, c(0.025, 0.5, 0.975), positive_mass, coordinates, survival)
  hdi <- if (positive_mass <= 0.05) c(0, 0) else
    .integration_hdi_from_density(grid, grid$density, 0.95, entry$area, entry)
  entry$stats <- c(
    Mean = moments$mean, Median = quantiles[2L], SD = moments$sd,
    Q2.5 = quantiles[1L], Q97.5 = quantiles[3L], HDI_Lo = hdi[1L], HDI_Hi = hdi[2L]
  )
  entry$divergence_info <- divergence_info
  entry
}

.ppm_sigma_region <- function(mu, c, LSL, USL) {
  probability <- c / 1e6
  near <- pmin(abs(mu - LSL), abs(USL - mu))
  far <- pmax(abs(mu - LSL), abs(USL - mu))
  inside <- mu >= LSL & mu <= USL
  lower <- rep(Inf, length(mu))
  upper <- rep(-Inf, length(mu))

  interior <- inside & near > 0
  if (any(interior)) {
    ratio <- far[interior] / near[interior]
    precision <- .bisect_vec(
      rep(max(0, -stats::qnorm(probability)), length(ratio)),
      rep(-stats::qnorm(probability / 2), length(ratio)),
      function(z) stats::pnorm(-z) + stats::pnorm(-ratio * z) > probability
    )
    lower[interior] <- 0
    upper[interior] <- near[interior] / precision
  }

  # Outside the specifications, the conforming probability peaks at a finite
  # precision, so the feasible set is a band in sigma.
  if (probability > 0.5) {
    boundary <- inside & near == 0
    lower[boundary] <- 0
    upper[boundary] <- far[boundary] / -stats::qnorm(probability - 0.5)

    outside <- !inside & far > near
    if (any(outside)) {
      idx <- which(outside)
      ratio <- near[idx] / far[idx]
      peak <- sqrt(-2 * log(ratio) / (1 - ratio^2))
      mass <- function(z, ratio) stats::pnorm(-ratio * z) - stats::pnorm(-z)
      required_mass <- 1 - probability
      feasible <- mass(peak, ratio) > required_mass
      if (any(feasible)) {
        idx <- idx[feasible]
        ratio <- ratio[feasible]
        peak <- peak[feasible]
        right_of_left_root <- pmin(peak, 2 * required_mass / ((1 - ratio) * stats::dnorm(0)))
        bracket_too_short <- mass(right_of_left_root, ratio) < required_mass
        right_of_left_root[bracket_too_short] <- peak[bracket_too_short]
        lower_precision <- .bisect_vec(rep(0, length(peak)), right_of_left_root,
          function(z) mass(z, ratio) < required_mass)
        upper_precision <- .bisect_vec(peak, stats::qnorm(probability) / ratio,
          function(z) mass(z, ratio) > required_mass)
        lower[idx] <- far[idx] / upper_precision
        upper[idx] <- far[idx] / lower_precision
      }
    }
  }

  list(lower = lower, upper = upper)
}
