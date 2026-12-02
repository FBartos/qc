.ppm_constraint <- function(c, LSL, USL) {
  probability <- c / 1e6
  half_width <- (USL - LSL) / 2
  midpoint <- LSL + half_width
  centered_z <- stats::qnorm(probability / 2)
  outer_z <- stats::qnorm(probability)

  # At fixed sigma the total tail probability increases with distance from the
  # specification midpoint. The one-tail and two-equal-tail cases bracket the root.
  bounds <- function(sigma) {
    z <- half_width / sigma
    feasible <- z > -centered_z
    lower <- upper <- numeric(length(sigma))
    if (any(feasible)) {
      z <- z[feasible]
      lo <- rep(centered_z, length(z))
      hi <- rep(outer_z, length(z))
      for (i in seq_len(28L)) {
        candidate <- (lo + hi) / 2
        below <- stats::pnorm(candidate) + stats::pnorm(-2 * z - candidate) <= probability
        lo[below] <- candidate[below]
        hi[!below] <- candidate[!below]
      }
      offset <- sigma[feasible] * ((lo + hi) / 2)
      lower[feasible] <- LSL - offset
      upper[feasible] <- USL + offset
    }
    lower[!feasible] <- midpoint
    upper[!feasible] <- midpoint
    list(lower = lower, upper = upper)
  }

  list(sigma_max = half_width / -centered_z, bounds = bounds)
}

.ppm_survival <- function(cdf) {
  function(c) {
    vapply(c, function(c) {
      if (c < 0) return(1)
      if (c >= 1e6) return(0)
      pmin(pmax(1 - cdf(max(c, .Machine$double.xmin)), 0), 1)
    }, numeric(1))
  }
}

.ppm_conjugate_survival <- function(LSL, USL, post) {
  rule <- .composite_gauss_legendre_unit(32L, 8L)
  df <- 2 * post$alpha_n
  .ppm_survival(function(c) {
    constraint <- .ppm_constraint(c, LSL, USL)
    sigma_mass <- stats::pchisq(2 * post$beta_n / constraint$sigma_max^2,
                               df = df, lower.tail = FALSE)
    if (sigma_mass == 0) return(0)
    sigma <- sqrt(2 * post$beta_n / stats::qchisq(
      sigma_mass * rule$nodes, df = df, lower.tail = FALSE
    ))
    bounds <- constraint$bounds(sigma)
    sd_mu <- sigma / sqrt(post$k_n)
    z_lower <- (bounds$lower - post$mu_n) / sd_mu
    z_upper <- (bounds$upper - post$mu_n) / sd_mu
    mass <- ifelse(z_lower > 0,
      stats::pnorm(z_lower, lower.tail = FALSE) - stats::pnorm(z_upper, lower.tail = FALSE),
      stats::pnorm(z_upper) - stats::pnorm(z_lower)
    )
    sigma_mass * sum(rule$weights * mass)
  })
}

.ppm_grid_edges <- function(survival, n_grid) {
  # Use a logit coordinate to locate the bulk, even when PPM is near an endpoint.
  to_ppm <- function(x) 1e6 * stats::plogis(x)
  limits <- c(log(.Machine$double.xmin) - log(1e6), -log(.Machine$double.eps))
  probabilities <- survival(to_ppm(limits))
  boundary <- function(p) {
    if (probabilities[1] <= p) return(limits[1])
    if (probabilities[2] >= p) return(limits[2])
    stats::uniroot(function(x) survival(to_ppm(x)) - p, limits,
                   f.lower = probabilities[1] - p,
                   f.upper = probabilities[2] - p, tol = 1e-5)$root
  }

  q <- c(boundary(0.99999), boundary(0.00001))
  if (q[1] == q[2]) {
    if (q[1] == limits[1]) return(0)
    if (q[1] == limits[2]) return(1e6)
    return(to_ppm(q[1]))
  }
  unique(to_ppm(seq(q[1], q[2], length.out = n_grid)))
}

.ppm_sigma_region <- function(mu, c, LSL, USL) {
  probability <- c / 1e6
  near <- pmin(abs(mu - LSL), abs(USL - mu))
  far <- pmax(abs(mu - LSL), abs(USL - mu))
  inside <- mu >= LSL & mu <= USL
  lower <- rep(Inf, length(mu))
  upper <- rep(-Inf, length(mu))

  bisect <- function(lo, hi, left_of_root) {
    for (i in seq_len(32L)) {
      mid <- lo + (hi - lo) / 2
      left <- left_of_root(mid)
      lo[left] <- mid[left]
      hi[!left] <- mid[!left]
    }
    lo + (hi - lo) / 2
  }

  interior <- inside & near > 0
  if (any(interior)) {
    ratio <- far[interior] / near[interior]
    precision <- bisect(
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
        lower_precision <- bisect(rep(0, length(peak)), right_of_left_root,
          function(z) mass(z, ratio) < required_mass)
        upper_precision <- bisect(peak, stats::qnorm(probability) / ratio,
          function(z) mass(z, ratio) > required_mass)
        lower[idx] <- far[idx] / upper_precision
        upper[idx] <- far[idx] / lower_precision
      }
    }
  }

  list(lower = lower, upper = upper)
}
