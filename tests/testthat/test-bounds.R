# P-value functions of normally distributed estimates with a bounded parameter.

bounded <- function(estimate, ..., stderr = rep(1, length(estimate)), bounds = c(0, Inf)) {
  cd(estimate = estimate, stderr = stderr, type = "general_z", bounds = bounds, ...)
}

# P(T >= t) from the definition of the likelihood ratio statistic. The region is
# found on a fine grid of possible estimates.
p_direct <- function(d, x) {
  lr <- function(x) (x - d)^2 - (x - pmax(x, 0))^2
  step <- 1e-4
  grid <- seq(-9, 9, by = step) + step / 2
  sum(dnorm(grid)[lr(grid + d) >= lr(x)]) * step
}

test_that("p-values agree with the definition of the test", {
  for (x in c(-2, -0.3, 0, 0.4, 1.5, 4)) {
    d <- c(1e-3, 0.1, 0.5, 1, 1.9, 3)
    expected <- vapply(d, p_direct, numeric(1), x = x)
    expect_equal(exp(log_p_bounded(d, x)), expected, tolerance = 1e-3)
    res <- bounded(x, null_values = d)
    expect_equal(res$counternull_frame$p_two, exp(log_p_bounded(d, x)))
  }
})

test_that("the published interval of an estimate below the bound is reproduced", {
  # Reiersrud et al. (2026): [0, 0.267] for x = -1 at the 68% level
  res <- bounded(-1, conf_level = 0.68)
  expect_identical(res$conf_frame$lwr, 0)
  expect_equal(res$conf_frame$upr, 0.267, tolerance = 0.01)
})

test_that("at the bound, the p-value is that of the one-sided test", {
  x <- c(0.2, 1, 1.7, 5)
  res <- bounded(x, null_values = 0)
  expect_equal(res$counternull_frame$p_two, pnorm(-x))
  expect_equal(bounded(c(-3, 0), null_values = 0)$counternull_frame$p_two, c(1, 1))
})

test_that("curves far from the bound are the usual ones", {
  values <- c(26, 29, 30, 33)
  a <- bounded(30, conf_level = c(0.95, 0.5), null_values = values)
  b <- cd(
    estimate = 30, stderr = 1, type = "general_z", conf_level = c(0.95, 0.5),
    null_values = values, n_values = 5000L
  )
  expect_equal(a$conf_frame, b$conf_frame)
  cols <- c("null_value", "p_two", "s_val", "counternull")
  expect_equal(a$counternull_frame[cols], b$counternull_frame[cols])
  expect_equal(bounded(30, n_values = 5000L)$aucc_frame$aucc, b$aucc_frame$aucc[1], tolerance = 1e-5)
})

test_that("confidence limits and counternulls have the correct p-values", {
  for (x in c(-40, -2, -1e-8, 0, 1e-8, 0.6, 1.7, 3, 50)) {
    levels <- c(0.999, 0.95, 0.8, 0.3, 0.05)
    res <- bounded(x, conf_level = levels)
    expect_true(all(res$conf_frame$lwr >= 0 & res$conf_frame$upr >= max(x, 0)))
    # A limit at the bound has a larger p-value or is part of the jump
    for (limits in res$conf_frame[c("lwr", "upr")]) {
      inside <- limits > 0
      expect_equal(
        exp(log_p_bounded(limits[inside], x)), (1 - levels)[inside],
        tolerance = 1e-6
      )
    }
  }
  nulls <- bounded(1.5, null_values = c(0, 0.5, 1.5, 2.5, 4))$counternull_frame
  expect_equal(is.na(nulls$counternull), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(exp(log_p_bounded(nulls$counternull[1:4], 1.5)), nulls$p_two[1:4])
  expect_identical(nulls$counternull[3], 1.5)
})

test_that("confidence intervals keep their coverage", {
  # Coverage from the acceptance region, close to and at the bound
  x <- seq(-6, 9, by = 0.01)
  for (d in c(0, 0.1, 0.7, 2)) {
    p <- vapply(x, function(x) exp(log_p_bounded(d, x)), numeric(1))
    coverage <- sum(dnorm(x - d)[p > 0.1]) * 0.01
    # At the bound, estimates below it never reject
    expect_equal(coverage, 0.9, tolerance = 0.01)
  }
})

test_that("upper bounds mirror lower bounds", {
  a <- bounded(
    c(-0.5, 0.8), stderr = c(1, 0.3), conf_level = c(0.9, 0.5),
    null_values = c(0.1, 0.7)
  )
  b <- bounded(
    3 - c(-0.5, 0.8), stderr = c(1, 0.3), bounds = c(-Inf, 3),
    conf_level = c(0.9, 0.5), null_values = 3 - c(0.1, 0.7)
  )
  expect_equal(b$conf_frame$lwr, 3 - a$conf_frame$upr)
  expect_equal(b$conf_frame$upr, 3 - a$conf_frame$lwr)
  expect_equal(b$counternull_frame$p_two, a$counternull_frame$p_two)
  expect_equal(b$counternull_frame$counternull, 3 - a$counternull_frame$counternull)
  expect_equal(b$aucc_frame$aucc, a$aucc_frame$aucc)
  expect_equal(b$aucc_frame$p_above_null, 1 - a$aucc_frame$p_above_null, tolerance = 1e-6)
})

test_that("curves are monotone on both sides of the peak, also in the tails", {
  for (x in c(-1e4, -3, 0, 1e-6, 0.5, 4, 1e4)) {
    res <- bounded(x, null_values = max(x, 0) + c(0, 50))
    rows <- res$res_frame[order(res$res_frame$values, -res$res_frame$p_two), ]
    peak <- rows$values >= max(x, 0)
    expect_false(anyNA(rows$p_two))
    expect_true(all(diff(rows$s_val[peak]) >= -1e-12))
    expect_true(all(diff(rows$s_val[!peak]) <= 1e-12))
    expect_true(all(is.finite(res$counternull_frame$s_val)))
    expect_gte(min(rows$values), 0)
  }
})

test_that("the grid resolves the rise when the estimate is close to either bound", {
  # The requested confidence level is deliberately omitted: the curve grid
  # itself must include enough nearby values for interpolation.
  for (side in c(1, -1)) {
    x <- side * 0.001
    bounds <- if (side == 1) c(0, Inf) else c(-Inf, 0)
    res <- conf_dist(
      estimate = x, stderr = 1, bounds = bounds, type = "general_z",
      plot = FALSE, n_values = 1e4L
    )
    curve <- res$res_frame
    near_bound <- curve[which(side * curve$values < abs(x) / 2), ]
    crossing <- approx(
      x = near_bound$p_two, y = near_bound$values, xout = 0.75, ties = mean
    )$y
    expect_equal(crossing / (side * 7.415811e-7), 1, tolerance = 1e-5)
  }
})

test_that("lower limits invert the test even very close to the bound", {
  tiny <- bounded(1e-14, conf_level = 0.25)
  expect_equal(
    exp(log_p_bounded(tiny$conf_frame$lwr, 1e-14)), 0.75,
    tolerance = 1e-8
  )
})

test_that("the AUCC is the integral of the curve", {
  for (x in c(-1, 0.7, 3)) {
    # The curve has a kink at x / 2 and its peak at x
    breaks <- sort(unique(c(0, max(x, 0) / 2, max(x, 0), 12)))
    parts <- vapply(seq_along(breaks)[-1], function(k) {
      integrate(function(d) exp(log_p_bounded(d, x)), breaks[k - 1], breaks[k])$value
    }, numeric(1))
    res <- bounded(x, n_values = 5000L)
    expect_equal(res$aucc_frame$aucc, sum(parts), tolerance = 1e-5)
  }
})

test_that("results without a confidence distribution are missing", {
  res <- bounded(0.4, conf_level = 0.95, null_values = 0)
  expect_true(all(is.na(res$res_frame[c("conf_dist", "conf_dens", "p_one")])))
  expect_true(all(is.na(res$point_est[1:3])))
  expect_true(is.na(res$counternull_frame$p_one))
  expect_output(print(res), "Null values")
})

test_that("bounds work with transformations and in plots", {
  res <- conf_dist_quiet(
    estimate = c(log(0.8), 0.1), stderr = c(0.2, 0.2), type = "coxreg",
    bounds = c(-Inf, 0), trans = "exp", conf_level = 0.95, null_values = 0,
    plot_counternull = TRUE, plot_type = "s_val", n_values = 100L
  )
  expect_equal(res$conf_frame$upr, c(1, 1))
  expect_lte(max(res$res_frame$values, na.rm = TRUE), 1)
  # The secondary axis for one-sided p-values is not shown
  expect_s3_class(res$plot$theme$axis.text.y.right, "element_blank")
  expect_no_warning(conf_dist_quiet(
    estimate = c(-1, 0.7), stderr = c(1, 1), type = "general_z",
    bounds = c(0, Inf), null_values = 1, plot_counternull = TRUE,
    log_yaxis = TRUE, together = TRUE, n_values = 100L
  ))
})

test_that("invalid bounds are rejected", {
  expect_error(bounded(1, bounds = c(0, 1)), "Exactly one")
  expect_error(bounded(1, bounds = c(-Inf, Inf)), "Exactly one")
  expect_error(bounded(1, bounds = 0), "Exactly one")
  expect_error(bounded(1, bounds = c(Inf, 0)), "Exactly one")
  expect_error(bounded(1, bounds = c(NA, 0)), "Exactly one")
  expect_error(bounded(1, bounds = c("0", "Inf")), "Exactly one")
  expect_error(bounded(1, null_values = -1), "within")
  expect_error(bounded(1, plot_type = "cdf"), "p_val")
  expect_error(bounded(1, alternative = "one_sided"), "two_sided")
  expect_error(
    cd(estimate = 0.5, n = 30, type = "prop", bounds = c(0, Inf)), "general_z"
  )
  expect_error(
    conf_dist_rateratio(c(1, 2), c(1, 1), bounds = c(0, Inf), plot = FALSE), "bounds"
  )
})
