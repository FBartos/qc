read_capability_example <- function(name) {
  utils::read.csv(testthat::test_path("fixtures", "capability-examples", paste0(name, ".csv")),
                  stringsAsFactors = FALSE)
}

fit_capability_example <- function(x, limits = c(-2.4, 2.4), prior = "DCSI", sample_priors = FALSE) {
  qc::bpc(x, LSL = limits[1L], target = mean(limits), USL = limits[2L],
          prior = prior, method = "integration", sample_priors = sample_priors)
}

capability_measurements <- function(dataset) {
  data <- get_backend_test_fixture("capability-measurements", function() {
    read_capability_example("measurements")
  })
  data$value[data$dataset == dataset]
}

cumulative_example_fit <- function(dataset, n) {
  get_backend_test_fixture(paste("cumulative", dataset, n), function() {
    x <- capability_measurements(dataset)
    limits <- if (dataset == "secom") c(5.5, 9.5) else c(-2.4, 2.4)
    fit_capability_example(x[seq_len(n)], limits)
  })
}

capability_example_counts <- function(n, updates) {
  unique(as.integer(round(seq(3, n, length.out = updates))))
}

test_that("Normal and SECOM examples reproduce capability tables and density values", {
  combined <- capability_measurements("combined")
  secom <- capability_measurements("secom")
  fits <- list(
    normal = cumulative_example_fit("combined", 50L),
    combined = cumulative_example_fit("combined", length(combined)),
    unit_information = fit_capability_example(combined, prior = "unit_information"),
    jeffreys = fit_capability_example(combined, prior = "Jeffreys"),
    secom = cumulative_example_fit("secom", length(secom)),
    normal_prior = fit_capability_example(NULL, sample_priors = TRUE)
  )
  expected_capability <- read_capability_example("capability")
  expected_intervals <- read_capability_example("intervals")
  expected_density <- read_capability_example("density")

  for (case in names(fits)) {
    if (case %in% expected_capability$case) {
      result <- summary(fits[[case]], ci.level = .95, interval_probability = c(1, 1.33, 1.5, 2))
      capability <- expected_capability[expected_capability$case == case, -1L, drop = FALSE]
      intervals <- expected_intervals[expected_intervals$case == case, -1L, drop = FALSE]
      rownames(capability) <- rownames(intervals) <- NULL

      actual_capability <- as.data.frame(result$summary[match(capability$metric, result$summary$metric), ])
      actual_intervals <- as.data.frame(result$interval_summary[match(intervals$metric, result$interval_summary$metric), ])
      names(actual_intervals) <- names(intervals)
      expect_equal(actual_capability, capability, tolerance = 1e-6, info = case)
      expect_equal(actual_intervals, intervals, tolerance = 1e-6, info = case)
    }
    if (case %in% expected_density$case) {
      reference <- expected_density[expected_density$case == case, -1L, drop = FALSE]
      rownames(reference) <- NULL
      density <- qc::extract_density_data(fits[[case]], what = "Cpk")
      actual <- stats::approx(density$x, density$density, xout = reference$x)
      expect_equal(data.frame(x = actual$x, density = actual$y), reference, tolerance = 1e-6, info = case)
    }
  }
})

test_that("cumulative Cpk estimates and interval probabilities match the Normal examples", {
  combined <- capability_measurements("combined")
  counts <- list(normal = capability_example_counts(50L, 5L),
                 combined = capability_example_counts(length(combined), 5L))
  sizes <- sort(unique(unlist(counts, use.names = FALSE)))
  fits <- setNames(lapply(sizes, cumulative_example_fit, dataset = "combined"), sizes)
  expected <- read_capability_example("sequential")

  for (case in names(counts)) {
    actual <- do.call(rbind, unname(lapply(counts[[case]], function(n) {
      stats <- qc::extract_capability_statistics(fits[[as.character(n)]], "Cpk", ci = "central")
      data.frame(n = n, mean = stats$mean, lower = stats$lower, upper = stats$upper)
    })))
    reference <- expected[expected$case == case, -1L, drop = FALSE]
    rownames(reference) <- NULL
    expect_equal(actual, reference, tolerance = 1e-6, info = case)
  }

  actual_probability <- vapply(counts$combined, function(n) {
    qc::extract_capability_statistics(fits[[as.character(n)]], "Cpk", ci = "custom",
      ci_custom_left = 1, ci_custom_right = 1.33)$coverage
  }, numeric(1))
  expect_equal(data.frame(n = counts$combined, probability = actual_probability),
               read_capability_example("sequential-interval"), tolerance = 1e-6)
})

# Integrate the conditional Normal probability over the conjugate precision posterior.
reference_cpk_probability <- function(x, limits, threshold, mu0, k0, alpha0, beta0) {
  n <- length(x)
  x_bar <- if (n) mean(x) else mu0
  k <- k0 + n
  mu <- (k0 * mu0 + n * x_bar) / k
  alpha <- alpha0 + n / 2
  beta <- beta0 + sum((x - x_bar)^2) / 2 + k0 * n * (x_bar - mu0)^2 / (2 * k)
  stats::integrate(function(u) {
    sigma <- sqrt(2 * beta / stats::qchisq(u, 2 * alpha))
    lower <- limits[1L] + 3 * threshold * sigma
    upper <- limits[2L] - 3 * threshold * sigma
    pmax(0, stats::pnorm(upper, mean = mu, sd = sigma / sqrt(k)) -
             stats::pnorm(lower, mean = mu, sd = sigma / sqrt(k)))
  }, 0, 1, rel.tol = 1e-8, subdivisions = 300L)$value
}

test_that("SECOM cumulative and sensitivity probabilities agree with conjugate quadrature", {
  secom <- capability_measurements("secom")
  limits <- c(5.5, 9.5)
  threshold <- 1.33
  counts <- capability_example_counts(length(secom), 20L)

  probability <- function(fit) {
    qc::extract_interval_probabilities(fit, c(-Inf, threshold, Inf), "Cpk")$Cpk[2L]
  }
  dcsi_reference <- function(x) {
    reference_cpk_probability(x, limits, threshold, mean(limits), 2, 3,
                              3 * (diff(limits) / (6 * 1.25))^2)
  }

  fits <- lapply(counts, cumulative_example_fit, dataset = "secom")
  reference <- vapply(counts, function(n) dcsi_reference(secom[seq_len(n)]), numeric(1))
  actual <- data.frame(n = counts, probability = vapply(fits, probability, numeric(1)))
  expect_equal(actual, data.frame(n = counts, probability = reference), tolerance = 0.002)

  prior_fit <- fit_capability_example(NULL, limits, sample_priors = TRUE)
  unit_fit <- fit_capability_example(secom, limits, prior = "unit_information")
  actual <- data.frame(
    source = c("Prior", "DCSI posterior", "Unit information posterior"),
    probability = c(probability(prior_fit), tail(actual$probability, 1L), probability(unit_fit))
  )
  reference <- c(dcsi_reference(numeric()), tail(reference, 1L),
                 reference_cpk_probability(secom, limits, threshold, mean(secom), 1, .5, stats::var(secom) / 2))
  expect_equal(actual, data.frame(source = actual$source, probability = reference), tolerance = 0.002)
})
