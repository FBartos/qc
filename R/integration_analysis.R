# ==============================================================================
# Integration Analysis and Probability Utilities
# ==============================================================================

#' Compute Posterior Probability that a Capability Index is in a Region
#' @param data Numeric vector of observations
#' @param LSL Lower specification limit
#' @param USL Upper specification limit
#' @param bounds Vector c(lower, upper) defining the interval
#' @param prior Prior object (PriorConjugate or PriorGeneric)
#' @param metric Capability index name
#' @param target Target value for Cpm
#' @param cached_state Pre-computed state from precompute_generic_state
#' @return Probability that metric is in (\code{bounds[1]}, \code{bounds[2]})
#' @keywords internal
compute_cpk_prob_integration <- function(data, LSL, USL, bounds, prior,
                                          metric = "Cpk", target = NULL,
                                          cached_state = NULL,
                                          sigma_level = 3,
                                          request = NULL) {
  request <- .as_qc_integration_request(
    request = request,
    data = data,
    LSL = LSL,
    USL = USL,
    prior = prior,
    metric = metric,
    target = target,
    cached_state = cached_state,
    sigma_level = sigma_level
  )
  metric <- request$metric

  case_info <- .integration_metric_case(
    request = request,
    context = "probability"
  )

  if (!is.null(case_info$degenerate)) {
    return(.degenerate_metric_prob(case_info$degenerate, bounds))
  }

  backend <- .integration_backend_resolver(
    request = request,
    prefer_density = TRUE
  )

  if (backend$can_use_density) {
    prob <- tryCatch({
      pdf_vec <- function(x) {
        .integration_eval(
          backend$pdf_fn, x,
          context = "The integration density solver"
        )
      }

      lower <- max(min(bounds), .integration_density_support_lower(metric))
      upper <- max(bounds)
      if (upper <= lower) return(0)

      stats::integrate(pdf_vec, lower, upper, rel.tol = 1e-4)$value
    }, error = function(e) NA_real_)
    if (!is.na(prob)) return(prob)

    backend$S <- tryCatch(
      .integration_make_solver(request = request),
      error = function(e) NULL
    )
    if (!is.null(backend$S)) {
      prob <- tryCatch(
        .integration_interval_prob_from_survival(backend$S, bounds),
        error = function(e) NA_real_
      )
      if (!is.na(prob)) return(prob)
    }

    return(NA_real_)
  }

  if (is.null(backend$S)) {
    return(NA_real_)
  }

  .integration_interval_prob_from_survival(backend$S, bounds)
}

.integration_extract_bayestools_priors <- function(prior, cached_state = NULL) {
  bt <- prior$bayestools_priors %||% NULL
  if (is.null(bt) && !is.null(cached_state)) {
    bt <- cached_state$bayestools_priors %||% NULL
  }
  bt
}

.integration_make_sigma_log_dens_fn <- function(sigma_prior) {
  if (inherits(sigma_prior, "PriorConjugate")) {
    alpha0 <- sigma_prior$alpha0
    beta0 <- sigma_prior$beta0

    if (is.finite(alpha0) && alpha0 > 0 && is.finite(beta0) && beta0 > 0) {
      log_const <- log(2) + alpha0 * log(beta0) - lgamma(alpha0)
      return(function(sigma) {
        ifelse(
          sigma <= 0,
          -Inf,
          log_const - (2 * alpha0 + 1) * log(sigma) - beta0 / sigma^2
        )
      })
    }

    if (identical(alpha0, -0.5) && identical(beta0, 0)) {
      return(function(sigma) ifelse(sigma <= 0, -Inf, -log(sigma)))
    }

    return(function(sigma) {
      ifelse(
        sigma <= 0,
        -Inf,
        -(2 * alpha0 + 1) * log(sigma) - beta0 / sigma^2
      )
    })
  }

  .make_prior_log_dens_fn(sigma_prior)
}

.integration_can_use_density <- function(prior, metric) {
  inherits(prior, "PriorConjugate") ||
    inherits(prior, "PriorGeneric") ||
    inherits(prior, "PriorSemiConjugateMu") ||
    inherits(prior, "PriorSemiConjugateSigma")
}

.integration_divergent_mean_value <- function(metric, approx_mean,
                                              mu_prior = NULL,
                                              LSL = NULL,
                                              USL = NULL) {
  if (!.metric_can_be_negative(metric)) {
    return(Inf)
  }

  if (inherits(mu_prior, "prior") && !is.null(LSL) && !is.null(USL)) {
    mu_bounds <- .extract_prior_bounds(mu_prior)

    if (metric == "Cpu") {
      if (is.finite(mu_bounds$lower) && mu_bounds$lower >= USL) return(-Inf)
      if (is.finite(mu_bounds$upper) && mu_bounds$upper <= USL) return(Inf)
    }

    if (metric == "Cpl") {
      if (is.finite(mu_bounds$upper) && mu_bounds$upper <= LSL) return(-Inf)
      if (is.finite(mu_bounds$lower) && mu_bounds$lower >= LSL) return(Inf)
    }

    if (metric == "Cpk") {
      if (is.finite(mu_bounds$lower) && mu_bounds$lower >= USL) return(-Inf)
      if (is.finite(mu_bounds$upper) && mu_bounds$upper <= LSL) return(-Inf)
      if (is.finite(mu_bounds$lower) && is.finite(mu_bounds$upper) &&
          mu_bounds$lower >= LSL && mu_bounds$upper <= USL) {
        return(Inf)
      }
    }
  }

  if (is.finite(approx_mean) && approx_mean < 0) {
    return(-Inf)
  }

  Inf
}

.analyze_prior_only_mc_samples <- function(mc_samples, metric, LSL, USL, target,
                                           divergence_info, sigma_level = 3) {
  mu_samples <- mc_samples$mu
  sig_samples <- mc_samples$sig
  n_mc <- length(mu_samples)

  metric_samples <- compute_metric_value(
    mu = mu_samples,
    sigma = sig_samples,
    LSL = LSL,
    USL = USL,
    target = target,
    metric = metric,
    sigma_level = sigma_level
  )

  post_mean <- mean(metric_samples)
  post_median <- stats::median(metric_samples)
  post_sd <- stats::sd(metric_samples)
  q2.5 <- unname(stats::quantile(metric_samples, 0.025))
  q97.5 <- unname(stats::quantile(metric_samples, 0.975))

  sorted_samples <- sort(metric_samples)
  n_ci <- floor(0.95 * n_mc)
  ci_widths <- sorted_samples[(n_ci + 1):n_mc] - sorted_samples[1:(n_mc - n_ci)]
  best_ci <- which.min(ci_widths)
  hdi_lo <- sorted_samples[best_ci]
  hdi_hi <- sorted_samples[best_ci + n_ci]

  if (divergence_info$mean_divergent) {
    post_mean <- .integration_divergent_mean_value(metric, post_mean)
    post_sd <- Inf
  } else if (divergence_info$sd_divergent) {
    post_sd <- Inf
  }

  list(
    metric = metric,
    samples = metric_samples,
    area = 1,
    stats = c(Mean = post_mean, Median = post_median, SD = post_sd,
              Q2.5 = q2.5, Q97.5 = q97.5,
              HDI_Lo = hdi_lo, HDI_Hi = hdi_hi),
    divergence_info = divergence_info
  )
}

#' Compute negative-value mean correction for prior-only mode.
#' For Cpu, Cpl, Cpk, the metric can be negative when mu is outside \eqn{[LSL, USL]}.
#' This returns \eqn{E[metric * I(metric <= 0)]}, a negative correction to add to
#' \eqn{area * E[metric | metric > 0]} to get the full unconditional mean.
#' @keywords internal
.compute_negative_mean_correction <- function(metric, LSL, USL, bayestools_priors,
                                              sigma_level = 3) {
  if (is.null(bayestools_priors)) return(0)
  if (metric %in% c("Cp", "Cpm", "Cpc")) return(0)

  log_dens_mu <- .make_prior_log_dens_fn(bayestools_priors$mu)
  log_dens_sigma <- .integration_make_sigma_log_dens_fn(bayestools_priors$sigma)

  # E[1/sigma] from the sigma prior
  E_inv_sigma <- tryCatch({
    integrand_inv_sigma <- function(s) exp(log_dens_sigma(s)) / s
    stats::integrate(integrand_inv_sigma, 1e-10, Inf,
                     rel.tol = 1e-6, subdivisions = 500)$value
  }, error = function(e) Inf)
  if (!is.finite(E_inv_sigma)) return(0)

  tol <- USL - LSL

  if (metric == "Cpu" || metric == "Cpk") {
    # E[(USL - mu) * I(mu > USL)]: negative since USL - mu < 0 when mu > USL
    E_Cpu_neg <- tryCatch({
      integrand_cpu_neg <- function(mu) (USL - mu) * exp(log_dens_mu(mu))
      stats::integrate(integrand_cpu_neg, USL, USL + 20 * tol,
                       rel.tol = 1e-6)$value
    }, error = function(e) 0)
    corr_Cpu <- (1 / sigma_level) * E_Cpu_neg * E_inv_sigma
  }

  if (metric == "Cpl" || metric == "Cpk") {
    # E[(mu - LSL) * I(mu < LSL)]: negative since mu - LSL < 0 when mu < LSL
    E_Cpl_neg <- tryCatch({
      integrand_cpl_neg <- function(mu) (mu - LSL) * exp(log_dens_mu(mu))
      stats::integrate(integrand_cpl_neg, LSL - 20 * tol, LSL,
                       rel.tol = 1e-6)$value
    }, error = function(e) 0)
    corr_Cpl <- (1 / sigma_level) * E_Cpl_neg * E_inv_sigma
  }

  switch(metric,
    "Cpu" = corr_Cpu,
    "Cpl" = corr_Cpl,
    "Cpk" = corr_Cpu + corr_Cpl,
    0
  )
}

# A diffuse prior can spread a metric over many orders of magnitude, which a
# grid built from its mean and sd cannot resolve: the sd is dominated by the
# tail while most of the mass sits close to zero. Returns NULL unless the
# density needs a grid that is spaced on log(x), or on asinh(x / scale) for
# metrics that can be negative.
.wide_density_grid <- function(eval_pdf, n_grid, support_lower = 0) {
  decades <- 10^seq(-30, 30, by = 0.25)
  positive <- is.finite(support_lower) && support_lower >= 0
  probe_edges <- if (positive) decades else c(-rev(decades), 0, decades)
  probe_mid <- (probe_edges[-1L] + probe_edges[-length(probe_edges)]) / 2
  n_failed_before <- get("n_failed", envir = environment(eval_pdf))
  probe_mass <- eval_pdf(probe_mid) * diff(probe_edges)
  n_probe_failed <- get("n_failed", envir = environment(eval_pdf)) - n_failed_before
  skip <- structure(list(), n_probe_failed = n_probe_failed)
  if (!any(probe_mass > 0)) return(skip)

  kept <- which(probe_mass > 1e-10 * max(probe_mass))
  lower <- probe_edges[min(kept)]
  upper <- probe_edges[max(kept) + 1L]
  n_grid <- max(n_grid, 1024L)
  scale <- 1

  if (positive) {
    if (upper / lower < 100) return(skip)
    grid_x <- exp(seq(log(lower), log(upper), length.out = n_grid))
  } else {
    cum_mass <- cumsum(probe_mass) / sum(probe_mass)
    scale <- probe_mid[which(cum_mass >= 0.75)[1L]] -
      probe_mid[which(cum_mass >= 0.25)[1L]]
    if (scale <= 0 || (upper - lower) / scale < 100) return(skip)
    grid_x <- scale * sinh(seq(
      asinh(lower / scale), asinh(upper / scale),
      length.out = n_grid
    ))
  }

  # The metric can pile up against a bound in a spike narrower than a grid
  # cell, so cells are halved wherever the density changes fast between neighbours.
  known_x <- numeric(0)
  known_pdf <- numeric(0)
  pdf_at <- function(x) {
    unseen <- x[!x %in% known_x]
    if (length(unseen) > 0L) {
      known_x <<- c(known_x, unseen)
      known_pdf <<- c(known_pdf, eval_pdf(unseen))
    }
    known_pdf[match(x, known_x)]
  }
  for (pass in seq_len(14L)) {
    mid_x <- (grid_x[-1L] + grid_x[-length(grid_x)]) / 2
    pdf_vals <- pdf_at(mid_x)
    # Compared per unit of the grid's spacing, as the density itself can
    # diverge at zero and hide everything else.
    spaced_mass <- pdf_vals * if (positive) mid_x else sqrt(mid_x^2 + scale^2)
    floored <- log(pmax(spaced_mass, max(spaced_mass) * 1e-12))
    jump <- which(abs(diff(floored)) > log(1.25))
    if (length(jump) == 0L || length(grid_x) > 16384L) break
    grid_x <- sort(c(grid_x, mid_x[unique(c(jump, jump + 1L))]))
  }

  mid_x <- (grid_x[-1L] + grid_x[-length(grid_x)]) / 2
  pdf_vals <- pdf_at(mid_x)
  dx <- diff(grid_x)
  area <- sum(pdf_vals * dx)
  if (area > 0) pdf_vals <- pdf_vals / area
  structure(
    list(grid_x = grid_x, mid_x = mid_x, pdf_vals = pdf_vals, dx = dx, area = area),
    n_probe_failed = n_probe_failed
  )
}

# Two-pass adaptive grid for density evaluation.
# Pass 1 (coarse): ~n_coarse uniform points to locate the significant region
#   and extend edges if density is non-negligible at boundaries.
# Pass 2 (fine):   concentrate remaining points in the significant region
#   (where pdf > 1% of peak), with sparse coverage in the tails.
# Returns a list with grid_x, mid_x, pdf_vals, dx, area — ready for
# downstream statistics and plotting.
.adaptive_density_grid <- function(pdf_fn, x_start, x_end, n_grid,
                                   is_prior_only = FALSE, support_lower = 0) {

  n_coarse <- min(32L, n_grid)

  # Count density evaluations that failed (non-finite), so the caller can
  # fall back to the survival solver rather than plot a silent zero.
  n_failed <- 0L
  eval_pdf <- function(x) {
    vals <- .integration_eval(
      pdf_fn, x,
      context = "The integration density solver"
    )
    n_failed <<- n_failed + sum(!is.finite(vals))
    vals[!is.finite(vals) | vals < 0] <- 0
    vals
  }
  if (is_prior_only) {
    # The probe reaches far outside the metric's range, where a failed
    # contour says nothing about the density; only the final grid counts.
    wide <- .wide_density_grid(eval_pdf, n_grid, support_lower)
    n_probe_failed <- attr(wide, "n_probe_failed")
    n_failed <- n_failed - n_probe_failed
    if (!is.null(wide$grid_x)) {
      wide$n_failed <- n_failed
      return(wide)
    }
  }

  # Every coarse evaluation is kept, so a peak located by an earlier pass is
  # not lost when edge extension widens the coarse spacing past its width.
  seen_x <- numeric(0)
  seen_pdf <- numeric(0)

  # --- Pass 1: coarse grid + edge extension ---
  max_extend <- if (is_prior_only) 5L else 3L
  for (attempt in seq_len(max_extend)) {
    coarse_x   <- seq(x_start, x_end, length.out = n_coarse)
    coarse_mid <- (coarse_x[-1] + coarse_x[-n_coarse]) / 2
    coarse_pdf <- eval_pdf(coarse_mid)
    seen_x <- c(seen_x, coarse_mid)
    seen_pdf <- c(seen_pdf, coarse_pdf)

    peak <- max(coarse_pdf)
    if (peak == 0) break
    edge_threshold <- 0.01 * peak
    need_left  <- coarse_pdf[1] > edge_threshold && x_start > support_lower
    need_right <- coarse_pdf[length(coarse_pdf)] > edge_threshold

    if (!need_left && !need_right) break
    width <- x_end - x_start
    if (need_left)  x_start <- max(support_lower, x_start - width)
    if (need_right) x_end   <- x_end + width
  }

  peak <- max(seen_pdf)
  if (peak == 0) {
    grid_x   <- seq(x_start, x_end, length.out = n_grid)
    mid_x    <- (grid_x[-1] + grid_x[-n_grid]) / 2
    pdf_vals <- rep(0, length(mid_x))
    dx       <- diff(grid_x)
    return(list(grid_x = grid_x, mid_x = mid_x, pdf_vals = pdf_vals,
                dx = dx, area = 0, n_failed = n_failed))
  }

  # For broad prior-only distributions, use log-spaced grid
  if (is_prior_only && x_end > 0 && x_start > 0 && x_end / x_start > 20) {
    n_grid_po <- max(n_grid, 1024L)
    grid_x   <- exp(seq(log(max(x_start, 1e-4)), log(x_end), length.out = n_grid_po))
    mid_x    <- (grid_x[-1] + grid_x[-n_grid_po]) / 2
    pdf_vals <- eval_pdf(mid_x)
    dx   <- diff(grid_x)
    area <- sum(pdf_vals * dx)
    if (area > 0) pdf_vals <- pdf_vals / area
    return(list(grid_x = grid_x, mid_x = mid_x, pdf_vals = pdf_vals,
                dx = dx, area = area, n_failed = n_failed))
  }

  if (is_prior_only) n_grid <- max(n_grid, 1024L)

  # --- Pass 2: adaptive refinement ---
  # Identify significant region from coarse grid (pdf > 1% of peak)
  edge_threshold <- 0.01 * peak
  sig <- coarse_pdf > edge_threshold
  sig_lo <- coarse_mid[which.max(sig)]
  sig_hi <- coarse_mid[length(sig) - which.max(rev(sig)) + 1L]

  # A peak narrower than a few coarse cells would get a single fine-grid
  # point. Zoom the coarse probe in on it (padded by one neighbouring
  # evaluation per side) until the significant region is resolved.
  min_sig <- min(4L, n_coarse %/% 2L)
  zoom_mid <- coarse_mid
  zoom_sig <- sig
  for (zoom in seq_len(8L)) {
    if (sum(zoom_sig) >= min_sig) break
    ord <- order(seen_x)
    sx <- seen_x[ord]
    sig_idx <- which(seen_pdf[ord] > edge_threshold)
    pad_lo <- if (min(sig_idx) > 1L) sx[min(sig_idx) - 1L] else x_start
    pad_hi <- if (max(sig_idx) < length(sx)) sx[max(sig_idx) + 1L] else x_end
    if (pad_hi <= pad_lo) break

    zoom_x <- seq(pad_lo, pad_hi, length.out = n_coarse)
    zoom_mid <- (zoom_x[-1] + zoom_x[-n_coarse]) / 2
    zoom_pdf <- eval_pdf(zoom_mid)
    seen_x <- c(seen_x, zoom_mid)
    seen_pdf <- c(seen_pdf, zoom_pdf)
    peak <- max(seen_pdf)
    edge_threshold <- 0.01 * peak
    zoom_sig <- zoom_pdf > edge_threshold
  }
  if (any(zoom_sig) && !identical(zoom_mid, coarse_mid)) {
    step <- zoom_mid[2] - zoom_mid[1]
    sig_lo <- max(x_start, zoom_mid[which.max(zoom_sig)] - step)
    sig_hi <- min(x_end, zoom_mid[length(zoom_sig) - which.max(rev(zoom_sig)) + 1L] + step)
  }

  # The 1% region spans only ~±3 sd of a normal peak, and the coarse tail
  # cells beyond it are too wide for the midpoint rule on the shoulders.
  # Extend the fine region to every probed point above 1e-6 of the peak,
  # probing the shoulders directly since a zoomed peak may not have been.
  sig_width <- sig_hi - sig_lo
  shoulder_probe <- c(sig_lo - sig_width * (1:4) / 8, sig_hi + sig_width * (1:4) / 8)
  shoulder_probe <- shoulder_probe[shoulder_probe > x_start & shoulder_probe < x_end]
  seen_x <- c(seen_x, shoulder_probe)
  seen_pdf <- c(seen_pdf, eval_pdf(shoulder_probe))
  shoulder_x <- seen_x[seen_pdf > 1e-6 * peak]
  sig_lo <- max(x_start, min(sig_lo, shoulder_x))
  sig_hi <- min(x_end, max(sig_hi, shoulder_x))

  # Allocate ~75% of budget to the significant region, ~25% to tails
  n_fine <- max(16L, as.integer(0.75 * n_grid))
  n_tail <- n_grid - n_fine

  fine_grid <- seq(sig_lo, sig_hi, length.out = n_fine)

  # Tail points: split between left and right tails
  left_width  <- sig_lo - x_start
  right_width <- x_end - sig_hi
  total_tail  <- left_width + right_width
  if (total_tail > 0 && n_tail >= 2L) {
    n_left  <- max(1L, round(n_tail * left_width / total_tail))
    n_right <- max(1L, n_tail - n_left)
    left_grid  <- if (n_left  >= 2L && left_width  > 0) seq(x_start, sig_lo, length.out = n_left + 1L)[-(n_left + 1L)]  else numeric(0)
    right_grid <- if (n_right >= 2L && right_width > 0) seq(sig_hi, x_end, length.out = n_right + 1L)[-1L] else numeric(0)
  } else {
    left_grid <- numeric(0)
    right_grid <- numeric(0)
  }

  grid_x <- sort(unique(c(x_start, left_grid, fine_grid, right_grid, x_end)))
  mid_x    <- (grid_x[-1] + grid_x[-length(grid_x)]) / 2
  pdf_vals <- eval_pdf(mid_x)
  dx   <- diff(grid_x)
  area <- sum(pdf_vals * dx)
  if (area > 0) pdf_vals <- pdf_vals / area

  list(grid_x = grid_x, mid_x = mid_x, pdf_vals = pdf_vals,
       dx = dx, area = area, n_failed = n_failed)
}

.integration_density_tail_masses <- function(pdf_fn, grid_x, grid_mass,
                                             support_lower = 0) {
  left_tail_mass <- 0
  mass_nonpositive <- 0
  pdf_vec <- function(x) {
    .integration_eval(
      pdf_fn, x,
      context = "The integration density solver"
    )
  }
  rule <- .composite_gauss_legendre_unit(4L, 10L)
  span <- if (length(grid_x) >= 2L) grid_x[length(grid_x)] - grid_x[1] else 1
  # One batch of nodes, as each node can be a costly contour integral. The
  # tails decay away from the grid, so the nodes start at the end facing it
  # (the upper end, except for the right tail) and spread out from there.
  integrate_mass <- function(lower, upper) {
    from_lower <- !is.finite(upper)
    anchor <- if (from_lower) lower else upper
    reach <- if (is.finite(lower) && is.finite(upper)) upper - lower else 1e6 * span
    side <- .geometric_side_rule(rule, reach, min(reach, span) * 1e-3)
    nodes <- anchor + (if (from_lower) 1 else -1) * as.vector(side$offsets)
    mass <- tryCatch(
      sum(pdf_vec(nodes) * as.vector(side$weights)),
      error = function(e) NA_real_
    )
    # NA marks a failure.
    if (is.finite(mass)) max(mass, 0) else NA_real_
  }

  if (length(grid_x) >= 2L && grid_x[1] > support_lower) {
    if (support_lower == -Inf && grid_x[1] > 0) {
      mass_nonpositive <- integrate_mass(-Inf, 0)
      left_tail_mass <- integrate_mass(0, grid_x[1])
      support_lower <- 0
    } else {
      left_tail_mass <- integrate_mass(support_lower, grid_x[1])
      # Grid consumers approximate unrepresented tail mass at a finite
      # boundary; they must not treat -Inf as a moment or interval endpoint.
      if (!is.finite(support_lower)) support_lower <- grid_x[1]
    }
  }

  # The right tail is the remainder, so an unmeasured left mass would be
  # silently moved there. Flag the failure so the caller can fall back.
  failed <- !is.finite(mass_nonpositive) || !is.finite(left_tail_mass)
  if (!is.finite(mass_nonpositive)) mass_nonpositive <- 0
  if (!is.finite(left_tail_mass)) left_tail_mass <- 0

  remainder <- max(0, 1 - mass_nonpositive - left_tail_mass - grid_mass)
  right_tail_mass <- remainder

  # The midpoint sum misses a little mass in coarse cells next to a narrow
  # peak. Measure the right tail directly, so that quadrature error stays
  # with the grid instead of landing in the far (x_end, Inf) bin.
  n_x <- length(grid_x)
  if (!failed && n_x >= 2L && is.finite(grid_x[n_x])) {
    direct_right <- integrate_mass(grid_x[n_x], Inf)
    residual <- 1 - mass_nonpositive - left_tail_mass - grid_mass - direct_right
    # A large residual signals a pdf or grid problem rather than quadrature
    # error; keep the remainder so it is not hidden by rescaling the grid.
    if (is.finite(direct_right) && abs(residual) < 1e-3) {
      right_tail_mass <- direct_right
      grid_mass <- max(min(grid_mass + residual, 1), 0)
    }
  }

  list(
    mass_nonpositive = mass_nonpositive,
    left_tail_mass = left_tail_mass,
    right_tail_mass = right_tail_mass,
    grid_mass = grid_mass,
    support_lower = support_lower,
    failed = failed
  )
}

.integration_survival_tail_masses <- function(S, grid_x, grid_mass,
                                              support_lower = 0,
                                              metric_can_be_negative = FALSE) {
  clamp_prob <- function(value) {
    if (!is.finite(value)) {
      return(0)
    }
    max(min(value, 1), 0)
  }

  if (!length(grid_x)) {
    return(list(
      mass_nonpositive = 0,
      left_tail_mass = 0,
      right_tail_mass = max(0, 1 - grid_mass),
      support_lower = support_lower
    ))
  }

  start_prob <- clamp_prob(tryCatch(S(grid_x[1]), error = function(e) NA_real_))
  end_prob <- clamp_prob(tryCatch(S(grid_x[length(grid_x)]), error = function(e) NA_real_))

  mass_nonpositive <- 0
  left_tail_mass <- 0
  support_floor <- if (metric_can_be_negative) grid_x[1] else support_lower

  if (metric_can_be_negative && grid_x[1] > 0) {
    zero_prob <- clamp_prob(tryCatch(S(0), error = function(e) NA_real_))
    mass_nonpositive <- max(0, 1 - zero_prob)
    left_tail_mass <- max(0, zero_prob - start_prob)
    support_floor <- 0
  } else if (!metric_can_be_negative &&
             is.finite(support_lower) &&
             grid_x[1] > support_lower) {
    left_tail_mass <- max(0, 1 - start_prob)
    support_floor <- support_lower
  }

  right_tail_mass <- if (is.finite(grid_x[length(grid_x)])) {
    end_prob
  } else {
    0
  }
  known_mass <- mass_nonpositive + left_tail_mass + grid_mass + right_tail_mass
  if (is.finite(known_mass) && abs(known_mass - 1) > 1e-8) {
    right_tail_mass <- max(0, right_tail_mass + (1 - known_mass))
  }

  list(
    mass_nonpositive = mass_nonpositive,
    left_tail_mass = left_tail_mass,
    right_tail_mass = right_tail_mass,
    support_lower = support_floor
  )
}

.integration_moments_from_grid_entry <- function(entry) {
  grid_info <- .integration_density_grid_info(
    entry = entry,
    x = entry$grid,
    density = entry$grid$density,
    area = entry$area %||% 1
  )
  if (is.null(grid_info)) {
    return(list(mean = NA_real_, sd = NA_real_))
  }

  add_uniform_segment <- function(mass, lower, upper) {
    if (!is.finite(mass) || mass <= 0) {
      return(c(mean = 0, second = 0))
    }

    if (!is.finite(lower) || !is.finite(upper) || upper < lower) {
      point <- if (is.finite(lower)) lower else upper
      if (!is.finite(point)) {
        return(c(mean = Inf, second = Inf))
      }
      return(c(mean = mass * point, second = mass * point^2))
    }

    c(
      mean = mass * (lower + upper) / 2,
      second = mass * (lower^2 + lower * upper + upper^2) / 3
    )
  }

  mean_term <- sum(grid_info$x * grid_info$abs_mass)
  second_term <- sum((grid_info$x^2) * grid_info$abs_mass)

  if (grid_info$left_tail_mass > 0) {
    left_tail <- add_uniform_segment(
      grid_info$left_tail_mass,
      grid_info$support_lower,
      grid_info$left[1]
    )
    mean_term <- mean_term + left_tail[["mean"]]
    second_term <- second_term + left_tail[["second"]]
  }

  if (grid_info$right_tail_mass > 0) {
    right_tail <- add_uniform_segment(
      grid_info$right_tail_mass,
      tail(grid_info$right, 1),
      .integration_right_tail_endpoint(grid_info)
    )
    mean_term <- mean_term + right_tail[["mean"]]
    second_term <- second_term + right_tail[["second"]]
  }

  if (!is.finite(mean_term) || !is.finite(second_term)) {
    return(list(mean = mean_term, sd = Inf))
  }

  variance <- second_term - mean_term^2
  list(mean = mean_term, sd = sqrt(max(0, variance)))
}

#' Analyze Capability with Automatic Grid Detection
#' @param data Numeric vector of observations
#' @param LSL Lower specification limit
#' @param USL Upper specification limit
#' @param prior Prior object (PriorConjugate or PriorGeneric)
#' @param metric Capability index name
#' @param target Target value for Cpm
#' @param n_grid Number of grid points for density evaluation
#' @param cached_state Pre-computed state from precompute_generic_state
#' @param use_density_solver Logical, whether to use direct density solver (default TRUE for conjugate priors)
#' @return List with metric name, grid data.frame, and stats vector
#' @keywords internal
analyze_capability_integration <- function(data, LSL, USL, prior,
                                            metric = "Cpk", target = NULL,
                                            n_grid = 512L,
                                            cached_state = NULL,
                                            use_density_solver = TRUE,
                                            mc_samples = NULL,
                                            divergence_info = NULL,
                                            sigma_level = 3,
                                            request = NULL) {
  request <- .as_qc_integration_request(
    request = request,
    data = data,
    LSL = LSL,
    USL = USL,
    prior = prior,
    metric = metric,
    target = target,
    cached_state = cached_state,
    sigma_level = sigma_level
  )
  data <- request$data
  LSL <- request$LSL
  USL <- request$USL
  prior <- request$prior
  metric <- request$metric
  target <- request$target
  cached_state <- request$cached_state
  sigma_level <- request$sigma_level

  case_info <- .integration_metric_case(
    request = request,
    context = "analysis"
  )

  # Default: no divergence
  if (is.null(divergence_info))
    divergence_info <- list(mean_divergent = FALSE, sd_divergent = FALSE,
                            alpha = Inf, reason = NULL)

  # Check if we're in prior-only mode (no data) with PriorGeneric
  # In this case, use quantile-based grid bounds to avoid slow moment computation
  is_prior_only <- .integration_is_prior_only(data = data, cached_state = cached_state)
  bt_priors <- .integration_extract_bayestools_priors(prior, cached_state)
  has_sigma_quantile_prior <- !is.null(bt_priors) &&
    inherits(bt_priors$sigma %||% NULL, "prior")
  metric_can_be_negative <- case_info$metric_can_be_negative
  moments <- NULL

  if (is_prior_only && !is.null(mc_samples)) {
    return(.analyze_prior_only_mc_samples(
      mc_samples = mc_samples,
      metric = metric,
      LSL = LSL,
      USL = USL,
      target = target,
      divergence_info = divergence_info,
      sigma_level = sigma_level
    ))
  }

  if (inherits(prior, "PriorGeneric") && !inherits(cached_state, "qc_generic_cached_state")) {
    request$cached_state <- precompute_generic_state(data, prior, cached_state)
  }

  if (metric == "PPM" && (is.null(case_info$degenerate) || case_info$degenerate$type == "ppm_boundary")) {
    S <- .integration_make_solver(request = request)
    moments <- .integration_compute_metric_moments(request = request)
    entry <- .analyze_ppm_distribution(S, moments, n_grid, divergence_info)
    if (!is.null(case_info$degenerate)) {
      entry$degenerate <- case_info$degenerate
      entry$stats[c("HDI_Lo", "HDI_Hi")] <- .degenerate_metric_interval(entry$degenerate, "HPD", 0.95)
    }
    return(entry)
  }

  if (!is.null(case_info$degenerate)) {
    return(.analyze_degenerate_metric_distribution(
      metric,
      case_info$degenerate,
      n_grid,
      divergence_info = divergence_info,
      metric_can_be_negative = metric_can_be_negative
    ))
  }

  if (is_prior_only && has_sigma_quantile_prior) {
    # Fast path: compute grid bounds directly from sigma quantiles
    bounds <- .compute_metric_grid_bounds_from_quantiles(
      bt_priors$sigma, LSL, USL, metric, target,
      sigma_level = sigma_level
    )
    x_start <- bounds$x_start
    x_end <- bounds$x_end
  } else if (divergence_info$mean_divergent) {
    # Divergent mean: skip moment computation, use solver-based grid bounds
    x_start <- if (metric_can_be_negative) -3 else 0
    x_end <- 3
  } else {
    # Standard path: compute posterior moments for grid bounds
    moments <- .integration_compute_metric_moments(
      request = request,
      use_analytic = TRUE
    )

    # Grid bounds via normal approximation (clip to natural bounds)
    # Handle NaN moments by falling back to reasonable defaults
    if (is.na(moments$mean) || is.na(moments$sd) || moments$sd <= 0) {
      # Fallback: use a wide grid centered around 1.0
      x_start <- if (metric_can_be_negative) -3 else 0
      x_end <- 3
    } else {
      x_start <- moments$mean - 3 * moments$sd
      if (!metric_can_be_negative) {
        x_start <- max(0, x_start)
      }
      x_end <- moments$mean + 3 * moments$sd
    }
  }

  # Negative-support metrics need explicit lower-tail coverage only when the
  # moment-based bound still leaves visible mass to its left.
  S_fn <- NULL
  if (metric_can_be_negative || divergence_info$mean_divergent || x_end > 50) {
    try({
      S_fn <- .integration_make_solver(request = request)

      if (metric_can_be_negative) {
        start_prob <- tryCatch(S_fn(x_start), error = function(e) NA_real_)
        if (!is.finite(start_prob) || start_prob < 0.995) {
          for (try_limit in c(0, -1, -2, -5, -10, -20, -50, -100, -500, -1000)) {
            if (S_fn(try_limit) > 0.999) {
              x_start <- min(x_start, try_limit)
              break
            }
          }
        }
      }

      for (try_limit in c(1, 2, 5, 10, 20, 50, 100, 500, 1000)) {
        if (S_fn(try_limit) < 0.001) {
          x_end <- if (divergence_info$mean_divergent || x_end > 50) {
            try_limit
          } else {
            max(x_end, try_limit)
          }
          break
        }
      }
    }, silent = TRUE)
  }

  # Ensure valid grid (minimum width)
  if (x_end <= x_start || !is.finite(x_end)) {
    x_end <- max(x_start + 3, 3)
  }

  # For prior-only mode with BayesTools priors, use direct Monte Carlo sampling.
  # This avoids grid resolution issues with heavy-tailed priors.
  # Choose method: density solver (direct PDF) vs survival function + finite diff
  # Density solver works for both PriorConjugate and PriorGeneric with supported metrics
  backend <- .integration_backend_resolver(
    request = request,
    prefer_density = use_density_solver
  )

  if (backend$can_use_density) {
    density_grid <- function(wide) {
      .adaptive_density_grid(
        backend$pdf_fn,
        x_start,
        x_end,
        n_grid,
        is_prior_only = wide,
        support_lower = .integration_density_support_lower(metric)
      )
    }
    result <- density_grid(is_prior_only)

    # Without data the survival function is the less reliable of the two, as
    # its tails are cut off for diffuse priors, so it is only a fallback.
    S <- S_fn
    if (is.null(S) && (!is_prior_only || result$n_failed > 0L)) {
      S <- tryCatch(
        .integration_make_solver(request = request),
        error = function(e) NULL
      )
    }
    # The density has lost mass that the survival function sees on the same
    # grid, e.g. a narrow second mode on a contour or a step inside one cell.
    lost_mass <- function(result) {
      if (is_prior_only || is.null(S)) return(FALSE)
      x <- result$grid_x
      survival_mass <- tryCatch(S(x[1]) - S(x[length(x)]),
                                error = function(e) NA_real_)
      is.finite(survival_mass) && survival_mass - result$area > 0.005
    }

    # A long tail stretches the uniform grid past the peak, leaving most of
    # the mass in a few cells. The wide grid resolves both.
    too_coarse <- !is_prior_only && result$area > 0 &&
      max(result$pdf_vals * result$dx) > 0.02 * result$area
    missing_mass <- result$n_failed == 0L && !too_coarse && lost_mass(result)
    if (result$n_failed == 0L && !is_prior_only && (too_coarse || missing_mass)) {
      wide <- density_grid(TRUE)
      if (wide$n_failed == 0L) result <- wide
      if (too_coarse || wide$n_failed == 0L) missing_mass <- lost_mass(result)
    }

    grid_x <- result$grid_x
    mid_x <- result$mid_x
    pdf_vals <- result$pdf_vals
    dx <- result$dx
    area <- result$area

    # Rebuild the grid from the survival function when the density solver
    # could not evaluate some grid points or still misses mass.
    if (!is.null(S) && (result$n_failed > 0L || missing_mass)) {
      backend$S <- S
      backend$mode <- "survival"
      backend$can_use_density <- FALSE
    }
  }

  if (!backend$can_use_density) {
    # Fallback: Survival function + finite differences
    if (is.null(backend$S)) {
      stop("Failed to construct an integration backend for metric '", metric, "'.")
    }

    # Evaluate grid
    grid_x <- seq(x_start, x_end, length.out = n_grid)
    S_vals <- .integration_eval(
      backend$S,
      grid_x,
      context = "The integration survival solver"
    )

    # Handle NaN in S_vals
    S_vals[!is.finite(S_vals)] <- 0

    # Compute PDF via finite differences
    pdf_vals <- -diff(S_vals) / diff(grid_x)
    mid_x <- (grid_x[-1L] + grid_x[-length(grid_x)]) / 2
    dx <- diff(grid_x)

    # Handle NaN/negative in PDF
    pdf_vals[!is.finite(pdf_vals) | pdf_vals < 0] <- 0

    # Capture the realized mass on the finite survival grid.
    area <- sum(pdf_vals * dx)
    if (area > 0) pdf_vals <- pdf_vals / area
  }

  grid_left <- grid_x[-length(grid_x)]
  grid_right <- grid_x[-1L]
  grid_df <- data.frame(
    x = mid_x,
    density = pdf_vals,
    x_left = grid_left,
    x_right = grid_right,
    width = dx
  )

  grid_entry <- .integration_grid_entry(
    metric = metric,
    grid_df = grid_df,
    area = area,
    backend = backend,
    metric_can_be_negative = metric_can_be_negative,
    make_S = function() .integration_make_solver(request = request)
  )

  # Reuse the moment engine whenever it already produced a stable answer for
  # this posterior. The grid/tail reconstruction is kept as a fallback for
  # cases where we skipped or could not trust the moment computation.
  moment_info <- .integration_moments_from_grid_entry(grid_entry)
  post_mean <- if (!is.null(moments) && is.finite(moments$mean)) {
    moments$mean
  } else {
    moment_info$mean
  }
  post_sd <- if (!is.null(moments) &&
                 is.finite(moments$sd) &&
                 moments$sd >= 0) {
    moments$sd
  } else {
    moment_info$sd
  }
  quantiles <- .integration_quantiles_from_density(
    x = grid_df,
    density = grid_df$density,
    probs = c(0.025, 0.5, 0.975),
    area = grid_entry$area,
    entry = grid_entry
  )
  hdi <- .integration_hdi_from_density(
    x = grid_df,
    density = grid_df$density,
    ci_level = 0.95,
    area = grid_entry$area,
    entry = grid_entry
  )

  # Override with analytic Inf where divergent
  if (divergence_info$mean_divergent) {
    post_mean <- .integration_divergent_mean_value(
      metric,
      post_mean,
      mu_prior = bt_priors$mu %||% NULL,
      LSL = LSL,
      USL = USL
    )
    post_sd <- Inf
  } else if (divergence_info$sd_divergent) {
    post_sd <- Inf
  }

  grid_entry$stats <- c(
    Mean = post_mean,
    Median = quantiles[2],
    SD = post_sd,
    Q2.5 = quantiles[1],
    Q97.5 = quantiles[3],
    HDI_Lo = hdi[1],
    HDI_Hi = hdi[2]
  )
  grid_entry$divergence_info <- divergence_info
  grid_entry
}


# ==============================================================================
# BayesTools Prior Conversion
# ==============================================================================

# ==============================================================================
# Analytic Moment Divergence Detection
# ==============================================================================

