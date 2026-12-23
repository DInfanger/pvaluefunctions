test_that("trapz_sorted() sorts and drops missing values", {
  x <- c(2, 0, NA, 1, 3)
  y <- c(2, 0, 5, 1, NA)

  # Remaining points (0, 0), (1, 1), (2, 2): the area under y = x on [0, 2]
  expect_equal(trapz_sorted(x, y), 2)
})

test_that("compute_aucc() integrates a triangular p-value function", {
  x <- seq(-1, 1, length.out = 201)
  res_frame <- data.frame(
    values = x,
    p_two = 1 - abs(x),
    variable = 1
  )

  no_null <- compute_aucc(res_frame, n_estimates = 1, null_values = NULL, centre = 0)

  expect_named(no_null, c("variable", "aucc", "aucc_ratio"))
  expect_equal(no_null$aucc, 1)

  with_null <- compute_aucc(
    res_frame, n_estimates = 1, null_values = c(-1, 0, 0.5), centre = 0
  )

  expect_named(with_null, c("variable", "aucc", "null", "p_above_null", "aucc_ratio"))
  expect_equal(with_null$aucc, c(1, 1, 1))
  expect_equal(with_null$null, c(-1, 0, 0.5))
  # Area above -1, 0 and 0.5: all, half, and 1/8 of the total area. Because
  # null_values is included (or interpolated), the split is exact.
  expect_equal(with_null$p_above_null, c(1, 0.5, 0.125), tolerance = 1e-12)
})

test_that("compute_aucc() interpolates null values between grid points", {
  x <- c(-1, 0, 1)
  res_frame <- data.frame(
    values = x,
    p_two = c(0, 1, 0),
    variable = 1
  )
  res <- compute_aucc(
    res_frame, n_estimates = 1, null_values = c(-0.5, 0.5), centre = 0
  )

  # Triangle of area 1: above -0.5 is 7/8, above 0.5 is 1/8
  expect_equal(res$aucc, c(1, 1))
  expect_equal(res$p_above_null, c(0.875, 0.125))
})

test_that("compute_aucc() handles several estimates", {
  x <- seq(-1, 1, length.out = 201)
  res_frame <- data.frame(
    values = c(x, 2 * x),
    p_two = c(1 - abs(x), 1 - abs(x)),
    variable = rep(1:2, each = length(x))
  )
  res <- compute_aucc(
    res_frame, n_estimates = 2, null_values = 0, centre = c(0, 0)
  )

  expect_equal(res$variable, 1:2)
  expect_equal(res$aucc, c(1, 2))
  expect_equal(res$p_above_null, c(0.5, 0.5), tolerance = 1e-12)
})

aucc_ratio <- function(...) conf_dist(..., plot = FALSE)$aucc_frame$aucc_ratio

test_that("the AUCC ratio is the scaled difference of the areas beside the peak", {
  # Independent calculation from the p-values on both sides of the median
  ratio <- function(p_two, centre, lower = 0, upper = Inf) {
    below <- integrate(p_two, lower, centre, rel.tol = 1e-10)$value
    above <- integrate(p_two, centre, upper, rel.tol = 1e-10)$value
    (above - below) / (above + below)
  }

  wilson <- function(x) 2 * pnorm(-abs(x - 0.1) / sqrt(x * (1 - x) / 50))
  expect_equal(
    aucc_ratio(estimate = 0.1, n = 50, type = "prop"),
    ratio(wilson, 0.1, upper = 1), tolerance = 1e-5
  )

  variance <- function(x) {
    lower <- pchisq(9 * 2 / x, 9)
    2 * pmin(lower, 1 - lower)
  }
  expect_equal(
    aucc_ratio(estimate = 2, n = 10, type = "var"),
    ratio(variance, 9 * 2 / qchisq(0.5, 9)), tolerance = 1e-6
  )

  mid_p <- function(x) {
    upper <- pbinom(11, 15, plogis(log(x)), lower.tail = FALSE) +
      0.5 * dbinom(11, 15, plogis(log(x)))
    2 * pmin(upper, 1 - upper)
  }
  res <- conf_dist_rateratio(c(11, 4), c(1, 1), plot = FALSE)
  expect_equal(
    res$aucc_frame$aucc_ratio, ratio(mid_p, res$point_est$est_median),
    tolerance = 1e-4
  )
})

test_that("the AUCC ratio is 0 for symmetric curves and changes sign if reflected", {
  expect_equal(aucc_ratio(estimate = c(2, -1), stderr = c(1, 3), type = "general_z"), c(0, 0))
  expect_equal(aucc_ratio(estimate = 2, stderr = 1, df = 3, type = "general_t"), 0)
  expect_equal(
    aucc_ratio(estimate = 0.6, n = 20, type = "pearson"),
    -aucc_ratio(estimate = -0.6, n = 20, type = "pearson"), tolerance = 1e-6
  )
  expect_equal(
    aucc_ratio(estimate = c(0.2, 0.5), n = c(30, 40), type = "propdiff"),
    -aucc_ratio(estimate = c(0.5, 0.2), n = c(40, 30), type = "propdiff"),
    tolerance = 1e-6
  )
})

test_that("the AUCC ratio does not depend on null values or transformations", {
  plain <- aucc_ratio(estimate = c(0.1, 0.7), n = c(50, 20), type = "prop")
  nulls <- conf_dist(
    estimate = c(0.1, 0.7), n = c(50, 20), type = "prop",
    null_values = c(0.2, 0.5), plot = FALSE
  )$aucc_frame
  expect_equal(nulls$aucc_ratio, rep(plain, each = 2))
  expect_equal(aucc_ratio(estimate = 1, stderr = 1, type = "logreg", trans = "exp"), 0)
})

test_that("the AUCC ratio is 1 or -1 if the curve peaks at the end of the range", {
  expect_equal(aucc_ratio(estimate = c(0, 1), n = c(20, 20), type = "prop"), c(1, -1))
  bounded <- function(x, bounds) {
    aucc_ratio(estimate = x, stderr = 1, bounds = bounds, type = "general_z")
  }
  expect_equal(bounded(-1, c(0, Inf)), 1)
  expect_equal(bounded(1, c(-Inf, 0)), -1)
  expect_gt(bounded(1, c(0, Inf)), 0)
  expect_equal(bounded(1, c(0, Inf)), -bounded(-1, c(-Inf, 0)))
})

test_that("the AUCC ratio is missing if the AUCC does not exist", {
  expect_true(is.na(aucc_ratio(estimate = 1, stderr = 1, df = 1, type = "general_t")))
  expect_true(is.na(aucc_ratio(estimate = 2, n = 3, type = "var", null_values = 1)))
  one_event <- conf_dist_rateratio(
    c(3, 1), c(1, 1), null_values = c(1, 2), plot = FALSE
  )$aucc_frame
  expect_true(all(is.na(one_event$aucc_ratio)))
  expect_true(all(is.na(one_event$p_above_null)))
})
