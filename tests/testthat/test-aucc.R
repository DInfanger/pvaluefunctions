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

  no_null <- compute_aucc(res_frame, n_estimates = 1, null_values = NULL)

  expect_named(no_null, c("variable", "aucc"))
  expect_equal(no_null$aucc, 1)

  with_null <- compute_aucc(res_frame, n_estimates = 1, null_values = c(-1, 0, 0.5))

  expect_named(with_null, c("variable", "aucc", "null", "p_above_null"))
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
  res <- compute_aucc(res_frame, n_estimates = 1, null_values = c(-0.5, 0.5))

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
  res <- compute_aucc(res_frame, n_estimates = 2, null_values = 0)

  expect_equal(res$variable, 1:2)
  expect_equal(res$aucc, c(1, 2))
  expect_equal(res$p_above_null, c(0.5, 0.5), tolerance = 1e-12)
})
