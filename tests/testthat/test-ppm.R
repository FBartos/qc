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
