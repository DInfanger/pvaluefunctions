# Exact (mid-p) confidence distribution of the ratio of two Poisson rates.

deaths <- cbind(c(2, 4, 6, 7, 7, 11), c(1, 4, 4, 5, 3, 4))
patients <- cbind(c(39, 44, 107, 103, 110, 154), c(43, 44, 110, 100, 106, 146))

rr <- function(..., n_values = 200L, plot_p_limit = 0) {
  conf_dist_rateratio(..., n_values = n_values, plot_p_limit = plot_p_limit, plot = FALSE)
}

rr_plot <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  conf_dist_rateratio(..., n_values = 200L)
}

# Confidence distribution of one study from the binomial distribution
cd_binomial <- function(ratio, events, exposure) {
  p <- exposure[1] * ratio / (exposure[1] * ratio + exposure[2])
  z <- sum(events)
  pbinom(events[1], z, p, lower.tail = FALSE) + dbinom(events[1], z, p) / 2
}

# Confidence distribution of pooled studies from all possible tables
cd_tables <- function(ratio, events, exposure) {
  z <- rowSums(events)
  tables <- as.matrix(expand.grid(lapply(z, function(size) 0:size)))
  p <- exposure[, 1] * ratio / (exposure[, 1] * ratio + exposure[, 2])
  prob <- apply(tables, 1, function(x) prod(dbinom(x, z, p)))
  total <- rowSums(tables)
  b <- sum(events[, 1])
  sum(prob[total > b]) + sum(prob[total == b]) / 2
}

test_that("curves of single studies agree with the binomial distribution", {
  for (events in list(c(11, 4), c(1, 1), c(1, 20), c(20, 1), c(0, 3), c(400, 350))) {
    exposure <- c(154, 146.5)
    res <- rr(events, exposure)
    rows <- res$res_frame[!is.na(res$res_frame$values), ]
    expected <- cd_binomial(rows$values, events, exposure)
    expect_equal(rows$conf_dist, expected, tolerance = 1e-10)
    expect_equal(rows$p_two, 2 * pmin(expected, 1 - expected), tolerance = 1e-8)
  }
})

test_that("pooled curves agree with an enumeration of all tables", {
  events <- deaths[1:3, ]
  exposure <- cbind(c(39, 440, 10), c(43, 44, 110))
  res <- rr(events, exposure, pool = "only")
  rows <- res$res_frame[!is.na(res$res_frame$values), ]
  rows <- rows[seq(1, nrow(rows), length.out = 15), ]
  expected <- vapply(rows$values, cd_tables, numeric(1), events, exposure)
  expect_equal(rows$conf_dist, expected, tolerance = 1e-10)
})

test_that("the density is the derivative of the confidence distribution", {
  for (rows in list(6, 1, 1:6)) {
    model <- rateratio_model(deaths[rows, , drop = FALSE], patients[rows, , drop = FALSE])
    cdf <- function(x) exp(rateratio_curve(log(x), model)$lower)
    x <- model$estimate * c(0.3, 0.9, 1, 1.1, 3)
    h <- 1e-5 * x
    expect_equal(
      exp(rateratio_curve(log(x), model)$log_density) / x,
      (cdf(x + h) - cdf(x - h)) / (2 * h),
      tolerance = 1e-7
    )
  }
})

test_that("the pooled interval of the lidocaine studies is that of Cunen & Hjort", {
  res <- rr(deaths, patients, pool = "add", conf_level = 0.95, null_values = 1)
  expect_identical(levels(res$res_frame$variable), c(1:6, "Pooled"))
  pooled <- res$conf_frame[res$conf_frame$variable == "Pooled", ]
  # Published: [1.01, 3.01]
  expect_equal(c(pooled$lwr, pooled$upr), c(1.01, 3.01), tolerance = 0.01)
  # Pooling only does not change the curve
  only <- rr(deaths, patients, pool = "only", conf_level = 0.95)
  expect_equal(only$conf_frame$lwr, pooled$lwr)
})

test_that("confidence limits and counternulls invert the test", {
  events <- c(11, 4)
  exposure <- c(154, 146)
  res <- rr(events, exposure, conf_level = c(0.95, 0.5), null_values = c(1, 5))
  expect_equal(cd_binomial(res$conf_frame$lwr, events, exposure), c(0.025, 0.25))
  expect_equal(cd_binomial(res$conf_frame$upr, events, exposure), c(0.975, 0.75))

  nulls <- res$counternull_frame
  p <- cd_binomial(nulls$null_value, events, exposure)
  expect_equal(nulls$p_one, pmin(p, 1 - p))
  expect_equal(cd_binomial(nulls$counternull, events, exposure), 1 - p)

  one_sided <- rr(events, exposure, conf_level = 0.95, alternative = "one_sided")
  expect_equal(cd_binomial(one_sided$conf_frame$lwr, events, exposure), 0.05)
})

test_that("swapping the groups gives the inverse ratio", {
  a <- rr(c(11, 4), c(154, 146), conf_level = 0.95, null_values = 2)
  b <- rr(c(4, 11), c(146, 154), conf_level = 0.95, null_values = 1 / 2)
  expect_equal(a$conf_frame$lwr, 1 / b$conf_frame$upr)
  expect_equal(a$conf_frame$upr, 1 / b$conf_frame$lwr)
  expect_equal(a$point_est$est_median, 1 / b$point_est$est_median)
  expect_equal(a$counternull_frame$p_two, b$counternull_frame$p_two)
  expect_equal(a$counternull_frame$counternull, 1 / b$counternull_frame$counternull)
})

test_that("only the ratio of the exposures matters", {
  a <- rr(c(11, 4), c(154, 146), conf_level = 0.95)
  b <- rr(c(11, 4), c(154, 146) / 1e5, conf_level = 0.95)
  expect_equal(a$res_frame, b$res_frame)
  expect_equal(a$conf_frame, b$conf_frame)
})

test_that("the mean and AUCC only exist with two reference events", {
  res <- rr(rbind(c(11, 4), c(3, 2), c(3, 1)), matrix(1, 3, 2), null_values = 1)
  # Mean of the two Pareto-type parts of the mid-p distribution
  expected <- c(11 / 4 + 12 / 3, 3 / 2 + 4 / 1) / 2
  expect_equal(res$point_est$est_mean, c(expected, NA))
  expect_identical(is.na(res$aucc_frame$aucc), c(FALSE, FALSE, TRUE))
  # Closed form of the area without events in the first group and equal
  # exposures: integral of (1 + x)^-4 = 1 / 3
  zero <- rr(c(0, 4), c(1, 1), null_values = 1, n_values = 5000L)
  expect_equal(zero$aucc_frame$aucc, 1 / 3, tolerance = 1e-4)
})

test_that("the mean is exact for highly imbalanced counts at a common exposure ratio", {
  # A single binomial with 10 million first-group and two reference events has
  # beta-prime component means of 5 million and 10 million plus one.
  single <- rr(c(1e7, 2), c(1, 1))
  expect_equal(single$point_est$est_mean, 7500000.5)

  # The common exposure ratio of 1/2 doubles the mean on the odds scale.
  pooled <- rr(rbind(c(5e6, 1), c(5e6, 1)), rbind(c(1, 2), c(2, 4)), pool = "only")
  expect_equal(pooled$point_est$est_mean, 15000001)
})

test_that("the pooled mean includes the upper tail for widely separated exposures", {
  events <- rbind(c(10, 0), c(0, 10))
  exposure <- rbind(c(1e8, 1), c(1, 1e8))
  pooled <- rr(events, exposure, pool = "only")

  # On the scale where the second study contributes, the first study's events
  # all fall in the first group to numerical precision. The upper tail is then
  # half of (1 + ratio / 1e8)^-10, which integrates to 1e8 / 18.
  expect_equal(pooled$point_est$est_mean, 1e8 / 18, tolerance = 1e-8)
})

test_that("a failed pooled mean leaves the other results available", {
  # Simulate a quadrature error independently of platform and R version.
  skip_if_not_installed("testthat", "3.2.0")
  local_mocked_bindings(
    rateratio_pooled_mean = function(model) stop("roundoff error")
  )
  expect_warning(
    res <- rr(deaths, patients, pool = "only", conf_level = 0.95, null_values = 1),
    "Could not calculate the rate ratio mean.*roundoff error"
  )
  expect_true(is.na(res$point_est$est_mean))
  expect_true(is.finite(res$point_est$est_median))
  expect_true(is.finite(res$conf_frame$lwr))
  expect_true(is.finite(res$counternull_frame$p_two))
})

test_that("no events in the first group give an estimate of 0", {
  res <- rr(c(0, 4), c(1, 1), conf_level = 0.95, null_values = c(1, 0.01))
  expect_identical(res$point_est$est_median, 0)
  expect_identical(res$point_est$est_mode, 0)
  expect_equal(res$point_est$est_mean, 1 / 6)
  expect_identical(res$conf_frame$lwr, 0)
  expect_equal(res$conf_frame$upr, 20^(1 / 4) - 1)
  expect_identical(res$counternull_frame$counternull, c(NA_real_, NA_real_))
  expect_equal(res$counternull_frame$p_two, c(2, 1.01)^-4)
  expect_identical(min(res$res_frame$values, na.rm = TRUE), 0)
})

test_that("studies without events do not change the pooled curve", {
  a <- rr(rbind(c(11, 4), c(3, 2)), matrix(c(2, 3, 4, 5), 2), pool = "only", conf_level = 0.9)
  b <- rr(
    rbind(c(11, 4), c(0, 0), c(3, 2)), cbind(c(2, 9, 3), c(4, 1, 5)),
    pool = "only", conf_level = 0.9
  )
  expect_equal(a$conf_frame, b$conf_frame)
  # Studies without events in the reference group do contribute
  expect_no_error(rr(rbind(c(11, 4), c(3, 0)), matrix(1, 2, 2), pool = "only"))
})

test_that("large counts and extreme null values stay accurate", {
  res <- rr(c(1e6, 1.002e6), c(1, 1), conf_level = 0.95, null_values = 1)
  # The normal approximation of the log rate ratio is accurate here
  se <- sqrt(1 / 1e6 + 1 / 1.002e6)
  expect_equal(
    log(c(res$conf_frame$lwr, res$conf_frame$upr)),
    log(1 / 1.002) + c(-1, 1) * qnorm(0.975) * se,
    tolerance = 1e-5
  )
  # Far in the tails, all of the probability is that of the observed table
  extreme <- rr(c(11, 4), c(1, 1), null_values = c(1e-40, 1e100))
  expect_equal(
    extreme$counternull_frame$s_val,
    -(log2(choose(15, c(11, 4))) - c(11 * 40, 4 * 100) * log2(10)),
    tolerance = 1e-10
  )
})

test_that("counternulls beyond the range of numbers can be plotted", {
  res <- rr_plot(
    c(300, 1), c(1, 1), null_values = c(1e-6, 1), plot_counternull = TRUE,
    x_scale = "logarithm"
  )
  expect_identical(is.na(res$counternull_frame$counternull), c(TRUE, FALSE))
})

test_that("all plot types and scales can be drawn", {
  for (plot_type in c("p_val", "s_val", "cdf", "pdf")) {
    for (events in list(c(11, 4), c(0, 4), c(5, 1))) {
      for (x_scale in c("linear", "logarithm")) {
        expect_no_warning(res <- rr_plot(
          events, c(154, 146), plot_type = plot_type, x_scale = x_scale,
          conf_level = 0.95, null_values = 1, plot_counternull = TRUE,
          plot_p_limit = 0.001, xlim = c(0.01, 20)
        ))
        expect_s3_class(res$plot, "ggplot")
      }
    }
  }
  # The curve starts at 0 without events, which a logarithmic axis cannot show
  expect_error(rr_plot(c(0, 4), c(1, 1), x_scale = "logarithm"), "xlim")
})

test_that("input can be a vector, matrix or data frame", {
  events <- data.frame(treated = c(11, 7), control = c(4, 3), row.names = c("A", "B"))
  a <- rr(events, patients[c(6, 5), ])
  expect_identical(levels(a$res_frame$variable), c("A", "B"))
  b <- rr(as.matrix(events), as.data.frame(patients[c(6, 5), ]), est_names = c("x", "y"))
  expect_equal(a$res_frame$values, b$res_frame$values)
  expect_identical(levels(b$res_frame$variable), c("x", "y"))
})

test_that("invalid input is rejected", {
  expect_error(rr(c(11, 4, 2), c(1, 1)), "two numbers")
  expect_error(rr(deaths, c(1, 1)), "same number of studies")
  expect_error(rr(c(1.5, 4), c(1, 1)), "whole numbers")
  expect_error(rr(c(-1, 4), c(1, 1)), "whole numbers")
  expect_error(rr(c(NA, 4), c(1, 1)), "events")
  expect_error(rr(c("a", "b"), c(1, 1)), "events")
  expect_error(rr(c(11, 4), c(0, 1)), "larger than 0")
  expect_error(rr(c(11, 0), c(1, 1)), "Swap the two groups")
  expect_error(rr(c(0, 0), c(1, 1)), "at least one event")
  expect_error(rr(rbind(c(1, 0), c(1, 1)), matrix(1, 2, 2), pool = "add"), "only")
  expect_error(rr(c(11, 4), c(1, 1), null_values = 0), "larger than 0")
  expect_error(rr(c(11, 4), c(1, 1), xlim = c(-1, 2)), "negative")
  expect_error(rr(c(11, 4), c(1, 1), estimate = 2), "estimate")
  expect_error(rr(c(11, 4), c(1, 1), type = "prop"), "type")
})
