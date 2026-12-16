test_that("PPM measures both specification tails", {
  expect_equal(qc::compute_metric_value(0, 1, -3, 3, 0, "PPM"), 2699.796063, tolerance = 1e-7)
  expect_equal(qc::compute_metric_value(c(-3, 0, 3, 4), 0, -3, 3, 0, "PPM"),
               c(0, 0, 0, 1e6))
  samples <- structure(list(mu = 0.5, scale = 1.2, nu = 5), class = "t")
  expect_equal(qc:::.samples_to_ppm(samples, -3, 3),
               1e6 * (pt(-3.5 / 1.2, 5) + pt(-2.5 / 1.2, 5)))
})

test_that("conjugate PPM integration agrees with simulated posterior and predictive tails", {
  set.seed(561)
  x <- rnorm(25)
  prior <- qc:::create_prior_conjugate(mu0 = 0, k0 = 1, alpha0 = 2, beta0 = 1)
  fit <- qc::bpc(x, LSL = -3, target = 0, USL = 3, prior = prior, method = "integration")
  k <- length(x) + 1
  alpha <- 2 + length(x) / 2
  mu <- sum(x) / k
  beta <- 1 + (sum((x - mean(x))^2) + length(x) * mean(x)^2 / k) / 2
  scale <- sqrt(beta / alpha * (1 + 1 / k))
  expect_equal(fit$coefficients[["PPM"]], 1e6 * (pt((-3 - mu) / scale, 2 * alpha) +
    pt((mu - 3) / scale, 2 * alpha)), tolerance = 1e-8)

  sigma_draw <- sqrt(1 / rgamma(60000, alpha, beta))
  mu_draw <- rnorm(length(sigma_draw), mu, sigma_draw / sqrt(k))
  ppm <- 1e6 * (pnorm((-3 - mu_draw) / sigma_draw) + pnorm((mu_draw - 3) / sigma_draw))
  breaks <- as.numeric(quantile(ppm, c(.05, .5, .95)))
  solver <- qc:::make_solver(x, -3, 3, prior, "PPM", target = 0)
  expect_lt(max(abs(solver(breaks) - c(.95, .5, .05))), .012)
})

test_that("independent prior-only PPM agrees with the prior predictive rate", {
  set.seed(47)
  prior <- qc::prior_independent(mu = BayesTools::prior("normal", list(0, 1)),
    sigma = BayesTools::prior("gamma", list(3, 2)))
  fit <- qc::bpc(NULL, LSL = -3, target = 0, USL = 3, prior = prior,
                 sample_priors = TRUE, method = "integration")
  predictive <- qc::extract_predictive_samples(fit, 20000L)
  expect_length(predictive, 20000L)
  expect_lt(abs(mean(abs(predictive) > 3) - fit$coefficients[["PPM"]] / 1e6), .012)
})

test_that("public capability extractors preserve threshold endpoints and PPM floor mass", {
  metrics <- structure(list(PPM = c(0, .002, .003, .005)), class = "capability_metrics")
  breaks <- c(-Inf, .002, Inf)
  expect_equal(qc::extract_interval_probabilities(metrics, breaks, "PPM")$PPM, c(.5, .5))
  expect_equal(qc::extract_interval_probabilities(metrics, breaks, "PPM", right = FALSE)$PPM, c(.25, .75))

  stats <- qc::extract_capability_statistics(metrics, "PPM", point_estimate = "median",
    ci = "custom", ci_custom_left = 0, ci_custom_right = .002)
  expect_equal(stats$point, .0025)
  expect_equal(stats$coverage, .5)

  log_density <- qc::extract_ppm_log_density(metrics)
  expect_equal(log_density$atoms$x, -6)
  expect_equal(log_density$atoms$mass, .25)
  expect_true(all(log_density$data$x >= -6))
})

test_that("PPM integration keeps numerical zero mass at the lower endpoint", {
  fit <- qc::bpc(c(-1, 0, 1), LSL = -100, target = 0, USL = 100,
                 prior = "Jeffreys", method = "integration")
  result <- qc::extract_capability_statistics(fit, "PPM", ci = "central")
  scale <- sqrt(4 / 3)
  expect_equal(result$mean, 2e6 * pt(-100 / scale, 2))
  expect_equal(result$median, 0)
  expect_lt(result$upper, 1)
  probabilities <- qc::extract_interval_probabilities(fit, c(-Inf, 0, 1e5, Inf), "PPM")$PPM
  expect_gt(probabilities[1], .8)
  expect_lt(probabilities[3], .001)
  expect_equal(sum(probabilities), 1)
  expect_equal(qc::extract_capability_statistics(fit, "PPM", ci = "central", ci_level = .5)$upper, 0)

  survival <- function(c) ifelse(c < 0, 1, ifelse(c < 1e6, 1e-10, 0))
  collapsed <- qc:::.analyze_ppm_distribution(survival, list(mean = 1e-4, sd = 10), 193L, NULL)
  expect_equal(collapsed$stats[["Mean"]], 1e-4)
  expect_equal(collapsed$stats[["Median"]], 0)
})

test_that("PPM log density conserves mass when a bin is split at the floor", {
  fit <- qc::bpc(c(-1, 0, 1), LSL = -10, target = 0, USL = 10,
                 prior = "Jeffreys", method = "integration")
  floor <- 3e-6
  entry <- fit$integration_result$results$PPM
  grid <- entry$grid
  crossing <- grid$x_left < floor & floor < grid$x_right
  expect_true(any(crossing & grid$mass > 0))
  log_density <- qc::extract_ppm_log_density(fit, floor = floor)
  curve <- log_density$data
  area <- sum(diff(curve$x) * (head(curve$density, -1L) + tail(curve$density, -1L)) / 2)
  expect_equal(area + sum(log_density$atoms$mass), 1, tolerance = 1e-10)
  expected <- entry$mass_nonpositive + sum(grid$mass[grid$x_right <= floor]) +
    sum(grid$mass[crossing] * (floor - grid$x_left[crossing]) / grid$width[crossing])
  expect_equal(sum(log_density$atoms$mass[log_density$atoms$x == log10(floor)]), expected)
})

test_that("constant boundary observations use the limiting PPM posterior", {
  for (boundary in c(-3, 3)) {
    fit <- qc::bpc(rep(boundary, 10), LSL = -3, target = 0, USL = 3,
                   prior = "Jeffreys", method = "integration")
    result <- qc::extract_capability_statistics(fit, "PPM", ci = "central")
    expect_equal(result$mean, 5e5)
    expect_equal(result$median, 5e5, tolerance = 1e-5)
    expect_equal(result$upper, 1e6 * pnorm(qnorm(.975) / sqrt(10)), tolerance = 1e-5)
    expect_gt(result$upper - result$lower, 0)
    expect_equal(qc::compute_metric_value(boundary, 0, -3, 3, 0, "PPM"), 0)
  }
})

test_that("prior-only summaries and predictions condition a Normal scale prior on positivity", {
  set.seed(48)
  prior <- qc::prior_independent(mu = BayesTools::prior("normal", list(0, 1)),
    sigma = BayesTools::prior("normal", list(0, 1)))
  fit <- qc::bpc(NULL, LSL = -3, target = 0, USL = 3, prior = prior,
                 sample_priors = TRUE, method = "integration")
  predictive <- qc::extract_predictive_samples(fit, 20000L)
  reference <- integrate(function(sigma) 4 * dnorm(sigma) * pnorm(-3 / sqrt(1 + sigma^2)), 0, Inf)$value
  expect_true(all(is.finite(predictive)))
  expect_lt(abs(fit$coefficients[["PPM"]] / 1e6 - reference), .002)
  expect_lt(abs(mean(abs(predictive) > 3) - reference), .008)
})

test_that("interval extraction returns unconditional mass with finite endpoints", {
  metrics <- structure(list(PPM = 0:3), class = "capability_metrics")
  expect_equal(qc::extract_interval_probabilities(metrics, c(-Inf, Inf), "PPM")$PPM, 1)
  for (right in c(TRUE, FALSE))
    expect_equal(qc::extract_interval_probabilities(metrics, c(1, 2), "PPM", right)$PPM, .5)

  grid <- data.frame(x = c(0.5, 1.5, 2.5), density = rep(1 / 3, 3))
  integrated <- structure(list(metrics = structure(
    list(PPM = 1.5), class = "capability_metrics", method = "integration",
    results = list(PPM = list(grid = grid, area = 1))
  )), class = "bpc")
  expect_equal(qc::extract_interval_probabilities(integrated, c(1, 2), "PPM")$PPM, 1 / 3)
})

test_that("constant-process PPM is invariant to the measurement origin", {
  fit_at <- function(location, offset) {
    fit <- qc::bpc(rep(location + offset, 10), LSL = offset - 1, target = offset,
                   USL = offset + 1, prior = "Jeffreys", method = "integration")
    qc::extract_capability_statistics(fit, "PPM", ci = "central")
  }
  locations <- c(-2, -1, 0, 1, 2)
  expected <- c(1e6, 5e5, 0, 5e5, 1e6)
  for (i in seq_along(locations)) {
    unshifted <- fit_at(locations[i], 0)
    shifted <- fit_at(locations[i], 1e8)
    expect_equal(unshifted$mean, expected[i])
    expect_equal(shifted, unshifted)
  }
})

test_that("ordinary PPM density and its plotted line preserve continuous mass", {
  fit <- qc::bpc(rep(c(-1, 0, 1), 10), LSL = -10, target = 0, USL = 10,
                 prior = "Jeffreys", method = "integration")
  area <- function(x, y) sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  density <- qc::extract_density_data(fit, "PPM")
  continuous_mass <- fit$integration_result$results$PPM$grid_mass
  expect_equal(area(density$x, density$density), continuous_mass, tolerance = 1e-10)

  plot <- expect_no_warning(qc::plot_density(fit, what = "PPM", point_estimate = "mode", ci = "central"))
  line_layer <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomLine"), logical(1)))
  line <- ggplot2::ggplot_build(plot)$data[[line_layer]]
  expect_lte(area(line$x, line$y), continuous_mass + 1e-10)

  grid <- fit$integration_result$results$PPM$grid
  ci <- extract_capability_statistics(fit, "PPM", ci = "central")
  width <- pmax(0, pmin(grid$x_right, ci$upper) - pmax(grid$x_left, ci$lower))
  area_layer <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomArea"), logical(1)))
  fill <- ggplot2::ggplot_build(plot)$data[[area_layer]]
  expect_equal(area(fill$x, fill$y), sum(width * grid$density), tolerance = 1e-10)
})

test_that("PPM HPD extraction distinguishes exact and near-unit mass at zero", {
  for (tail_mass in c(0, .Machine$double.eps)) {
    survival <- function(ppm) ifelse(ppm < 0, 1, ifelse(ppm < 1e6, tail_mass, 0))
    moments <- list(mean = 1e6 * tail_mass, sd = 1e6 * sqrt(tail_mass * (1 - tail_mass)))
    entry <- qc:::.analyze_ppm_distribution(survival, moments, 193L, NULL)
    expect_identical(entry$mass_nonpositive, 1 - tail_mass)
    metrics <- structure(list(PPM = entry$stats), class = "capability_metrics",
                         method = "integration", results = list(PPM = entry))

    for (level in c(.5, .95, 1)) {
      stats <- qc::extract_capability_statistics(metrics, "PPM", ci = "HPD", ci_level = level)
      upper <- if (level == 1 && tail_mass > 0) 1e6 else 0
      expect_equal(c(stats$lower, stats$upper), c(0, upper))
    }
  }
})

test_that("PPM queries reuse integration results when only target and sigma change", {
  x <- rep(c(-1, 0, 1, 0.5), 4)
  fit <- qc::bpc(x, LSL = -3, target = 0, USL = 3, prior = "Jeffreys")
  changed <- summary(fit, LSL = -3, target = 0.5, USL = 3, sigma = 4)
  expect_identical(changed$integration_result$results$PPM, fit$integration_result$results$PPM)
  expect_false(identical(changed$metrics$Cpm, fit$metrics$Cpm))
  expect_false(identical(summary(fit, LSL = -4, target = 0, USL = 3)$metrics$PPM, fit$metrics$PPM))

  shifted <- qc::bpc(1e8 + 4 * x, LSL = 1e8 - 12, target = 1e8, USL = 1e8 + 12, prior = "Jeffreys")
  expect_equal(shifted$metrics$PPM, fit$metrics$PPM, tolerance = 1e-5)
})

test_that("failed bootstrap draws do not contribute probability mass", {
  metrics <- structure(list(PPM = c(1, 2, 3, NA_real_)), class = "capability_metrics")
  expect_equal(qc::extract_interval_probabilities(metrics, c(-Inf, 2, Inf), "PPM")$PPM, c(2 / 3, 1 / 3))
  stats <- qc::extract_capability_statistics(metrics, "PPM", ci = "custom",
                                            ci_custom_left = 1, ci_custom_right = 2)
  expect_equal(stats$mean, 2)
  expect_equal(stats$median, 2)
  expect_equal(stats$coverage, 2 / 3)
})

test_that("ordinary PPM density and mode distinguish atoms from continuous mass", {
  for (location in c(0, 4)) {
    fit <- qc::bpc(rep(location, 10), LSL = -3, target = 0, USL = 3, prior = "Jeffreys")
    density <- qc::extract_density_data(fit, "PPM")
    point <- if (location == 0) 0 else 1e6
    expect_true(all(density$x >= 0 & density$x <= 1e6 & density$density == 0))
    expect_equal(attr(density, "atoms")$x, point)
    expect_equal(attr(density, "atoms")$mass, 1)
    plot <- qc::plot_density(fit, what = "PPM", point_estimate = "mode")
    atom_layer <- which(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomVline"), logical(1)))
    expect_equal(ggplot2::ggplot_build(plot)$data[[atom_layer]]$xintercept, point)
  }

  metrics <- structure(list(PPM = c(0, 1, 2, 3)), class = "capability_metrics")
  expect_equal(qc::extract_capability_statistics(metrics, "PPM", point_estimate = "mode")$point, 0)
})

test_that("conjugate PPM survival resolves rare events near both quadrature endpoints", {
  cases <- data.frame(
    mu = c(0, .5, 0, .5, .5, 5), k = c(10, 100, 10, 999, 100, 1e6),
    shape = c(20, 20, 20, 20, 20, 100),
    threshold = c(1e5, 1e5, 5e5, 1e5, 5e5, 999900),
    reference = c(1.773686e-4, 2.719297757e-5, 8.999336e-12, 1.691166e-5, 3.748165e-19, 2.245723e-55)
  )
  for (i in seq_len(nrow(cases))) {
    post <- list(mu_n = cases$mu[i], k_n = cases$k[i], alpha_n = cases$shape[i], beta_n = cases$shape[i])
    survival <- qc:::.ppm_conjugate_survival(-3, 3, post)
    expect_equal(survival(cases$threshold[i]) / cases$reference[i], 1, tolerance = .01)
  }
})

test_that("refining a PPM partition keeps cached boundary probabilities and total mass", {
  edges <- c(0, 100, 200, 1e6)
  grid <- data.frame(x = head(edges, -1L) + diff(edges) / 2,
                     x_left = head(edges, -1L), x_right = tail(edges, -1L),
                     mass = c(.3, .5, .2))
  context <- qc:::.new_qc_metric_context(prior = qc:::create_prior_conjugate(), LSL = -3, USL = 3,
                                       sigma_level = 3)
  dist <- qc:::.new_qc_metric_distribution("PPM", entry = list(grid = grid), context = context)
  metrics <- structure(list(PPM = 100), class = "capability_metrics", distributions = list(PPM = dist))
  testthat::local_mocked_bindings(
    .integration_make_solver = function(request) function(c) c(.1, .9, .3)[match(c, c(50, 150, 250))],
    .package = "qc"
  )

  coarse <- qc::extract_interval_probabilities(metrics, c(-Inf, 100, 200, Inf), "PPM")$PPM
  refined <- qc::extract_interval_probabilities(metrics, c(-Inf, 50, 100, 150, 200, 250, Inf), "PPM")$PPM
  expect_true(all(refined >= 0))
  expect_equal(sum(refined), 1)
  expect_equal(colSums(matrix(refined, nrow = 2L)), coarse)
})

test_that("PPM mode estimates reuse density data and plots omit PPM region shading", {
  metrics <- structure(list(Cpk = seq(.5, 1.5, length.out = 30), PPM = seq(20, 200, length.out = 30)),
                       class = "capability_metrics")
  estimate <- qc:::.density_frame_from_samples
  calls <- 0L
  testthat::local_mocked_bindings(
    .density_frame_from_samples = function(samples, metric = NULL) {
      if (identical(metric, "PPM")) calls <<- calls + 1L
      estimate(samples, metric)
    },
    .package = "qc"
  )
  qc::extract_capability_statistics(metrics, "PPM", point_estimate = "mode")
  expect_equal(calls, 1L)

  plot <- qc::plot_density(metrics, what = c("Cpk", "PPM"), point_estimate = "mode", show_regions = TRUE)
  expect_equal(calls, 2L)
  regions <- Filter(function(layer) inherits(layer$geom, "GeomArea"), plot$layers)
  expect_length(regions, 1L)
  expect_true(all(regions[[1L]]$data$metric == "Cpk"))
  ppm <- qc::plot_density(metrics, what = "PPM", show_regions = TRUE)
  expect_false(any(vapply(ppm$layers, function(layer) inherits(layer$geom, "GeomArea"), logical(1))))
})

test_that("conjugate PPM survival resolves a small upper tail with concentrated mu", {
  post <- list(mu_n = .25, k_n = 1e10, alpha_n = 20, beta_n = 20)
  S <- qc:::.ppm_conjugate_survival(-3, 3, post)
  sigma <- sqrt(2 * post$beta_n / qchisq(1e-12, 2 * post$alpha_n))
  threshold <- qc:::.ppm_normal(post$mu_n, sigma, -3, 3)
  expect_equal(S(threshold) / 1e-12, 1, tolerance = .01)
  probabilities <- S(c(1e-8, threshold, 999999, 1e6))
  expect_true(all(diff(probabilities) <= 0))
  expect_identical(tail(probabilities, 1L), 0)
  expect_gt(qc:::.ppm_scale(log(.Machine$double.xmin) - log(1e6)), 0)
  expect_identical(qc:::.ppm_scale(Inf), 1e6)
})

test_that("all four PPM integration geometries agree with independent posterior draws", {
  set.seed(917)
  x <- rnorm(30)
  sigma <- sqrt(1 / rgamma(100000, (length(x) - 1) / 2, rate = sum((x - mean(x))^2) / 2))
  mu <- rnorm(length(sigma), mean(x), sigma / sqrt(length(x)))
  ppm <- pnorm((-2 - mu) / sigma) + pnorm((mu - 3) / sigma)
  mu_prior <- BayesTools::prior("normal", list(0, 1))
  sigma_prior <- BayesTools::prior("gamma", list(3, 2))
  mu_weight <- dnorm(mu)
  sigma_weight <- sigma * dgamma(sigma, shape = 3, rate = 2)
  priors <- list("Jeffreys",
    qc::prior_independent(mu = "Jeffreys_mu", sigma = sigma_prior),
    qc::prior_independent(mu = mu_prior, sigma = "Jeffreys_sigma"),
    qc::prior_independent(mu = mu_prior, sigma = sigma_prior))
  weights <- list(rep(1, length(ppm)), sigma_weight, mu_weight, mu_weight * sigma_weight)
  for (i in seq_along(priors)) {
    fit <- qc::bpc(x, LSL = -2, target = 0, USL = 3, prior = priors[[i]], method = "integration")
    mean_ppm <- weighted.mean(ppm, weights[[i]])
    sd_ppm <- sqrt(weighted.mean((ppm - mean_ppm)^2, weights[[i]]))
    expect_lt(abs(fit$coefficients[["PPM"]] / 1e6 - mean_ppm), .003)
    expect_lt(abs(fit$metrics$PPM[["SD"]] / 1e6 - sd_ppm), .003)

    thresholds <- c(.002, .015, .03, .06)
    probs <- qc::extract_interval_probabilities(fit, c(-Inf, thresholds * 1e6, Inf), "PPM")$PPM
    survival <- rev(cumsum(rev(probs[-1L])))
    reference <- vapply(thresholds, function(c) weighted.mean(ppm > c, weights[[i]]), numeric(1L))
    expect_lt(max(abs(survival - reference)), .007)
  }
})

test_that("PPM bounds match full bisection throughout the probability range", {
  for (ppm in c(1e-200, 1e-6, 1, 5e5, 1e6 - 2e-10)) {
    p <- ppm / 1e6
    lo <- qnorm(p / 2)
    z <- -lo + c(1e-6, 0.1, 1, 10, 100)
    sigma <- 1 / z
    root <- qc:::.bisect_vec(rep(lo, length(z)), rep(qnorm(p), length(z)), function(x) {
      pnorm(x) + pnorm(-2 / sigma - x) <= p
    }, n = 28L)
    bounds <- qc:::.ppm_constraint(ppm, -1, 1)$bounds(sigma)
    expect_identical(bounds$upper, 1 + sigma * root)
    expect_identical(bounds$lower, -bounds$upper)
  }
})
