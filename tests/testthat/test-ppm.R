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
  log_density <- qc::extract_ppm_log_density(fit)
  curve <- log_density$data
  area <- sum(diff(curve$x) * (head(curve$density, -1L) + tail(curve$density, -1L)) / 2)
  expect_equal(area + sum(log_density$atoms$mass), 1, tolerance = 1e-10)
  expect_equal(log_density$atoms$mass,
               qc::extract_interval_probabilities(fit, c(-Inf, 1e-6, Inf), "PPM")$PPM[1L])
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

test_that("public extractors restore PPM from legacy fitted objects", {
  fit <- qc::bpc(c(-1, 0, 1), LSL = -3, target = 0, USL = 3,
                 prior = "Jeffreys", method = "integration")
  expected <- fit$coefficients[["PPM"]]
  fit$metrics$PPM <- NULL
  attr(fit$metrics, "distributions")$PPM <- NULL
  expect_equal(qc::extract_capability_statistics(fit, "PPM")$mean, expected)
  expect_gt(nrow(qc::extract_ppm_log_density(fit)$data), 0)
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

test_that("serialized integration summaries can recover PPM from their retained state", {
  fit <- qc::bpc(c(-1, 0, 1), LSL = -3, target = 0, USL = 3,
                 prior = "Jeffreys", method = "integration")
  legacy <- summary(fit)
  legacy$metrics$PPM <- NULL
  attr(legacy$metrics, "distributions")$PPM <- NULL
  attr(legacy$metrics, "results")$PPM <- NULL
  legacy$integration_result$metrics <- legacy$metrics
  legacy$integration_result$results$PPM <- NULL

  path <- tempfile(fileext = ".rds")
  saveRDS(legacy, path)
  legacy <- readRDS(path)

  expect_equal(qc::extract_capability_statistics(legacy, c("PPM", "Cpk")),
               qc::extract_capability_statistics(fit, c("PPM", "Cpk")))
  expect_equal(qc::extract_ppm_log_density(legacy), qc::extract_ppm_log_density(fit))
})
