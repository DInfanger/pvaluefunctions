# Confidence distributions of the relative effect P(X < Y) + P(X = Y) / 2.

re <- function(..., n_values = 200L, plot_p_limit = 0) {
  conf_dist_releffect(..., n_values = n_values, plot_p_limit = plot_p_limit, plot = FALSE)
}

# Example in Table 2 of Schueuerhuis et al. (2025)
x_ex <- c(820, 3364, 1957, 1851, 2984, 744, 2044)
y_ex <- c(1956, 3828, 2051, 3721, 3233, 2000, 4000, 4428, 2603, 2370)

x_tied <- c(1, 1, 2, 2, 2, 3, 4)
y_tied <- c(2, 3, 3, 3, 4, 5, 5, 5)

test_that("the published results are reproduced", {
  c2 <- re(x_ex, y_ex, conf_level = 0.95, null_values = 0.5)
  expect_equal(c2$point_est$est_median, 0.8)
  expect_equal(round(c2$counternull_frame$p_two, 4), 0.0282)
  expect_equal(round(c(c2$conf_frame$lwr, c2$conf_frame$upr), 2), c(0.53, 0.93))

  bm <- re(x_ex, y_ex, method = "t", conf_level = 0.95, null_values = 0.5)
  expect_equal(round(bm$counternull_frame$p_two, 4), 0.0239)
  expect_equal(round(c(bm$conf_frame$lwr, bm$conf_frame$upr), 2), c(0.55, 1.05))
})

test_that("the estimate and variances agree with all pairwise comparisons", {
  for (data in list(list(x_ex, y_ex), list(x_tied, y_tied), list(y_tied, x_tied))) {
    x <- data[[1]]
    y <- data[[2]]
    nx <- length(x)
    ny <- length(y)
    h <- outer(x, y, function(a, b) (a < b) + (a == b) / 2)
    effect <- relative_effect(x, y)
    expect_equal(effect$estimate, mean(h))
    # Variance estimator of DeLong et al.
    expect_equal(effect$stderr^2, var(rowMeans(h)) / nx + var(colMeans(h)) / ny)

    # The unbiased estimator is mean(h)^2 minus the mean product of all pairs
    # of comparisons without a common value
    products <- (sum(h)^2 - sum(rowSums(h)^2) - sum(colSums(h)^2) + sum(h^2)) /
      (nx * (nx - 1) * ny * (ny - 1))
    expect_equal(effect$estimate * (1 - effect$estimate) / effect$n, mean(h)^2 - products)
  }
})

test_that("p-values and limits of the C2 test agree with its formulas", {
  effect <- relative_effect(x_tied, y_tied)
  p_c2 <- function(null) {
    stat <- (effect$estimate - null)^2 * effect$n / (null * (1 - null))
    pchisq(stat, 1, lower.tail = FALSE)
  }
  nulls <- c(0.01, 0.5, 0.7, 0.99)
  res <- re(x_tied, y_tied, conf_level = c(0.95, 0.5), null_values = nulls)
  expect_equal(res$counternull_frame$p_two, p_c2(nulls))
  expect_equal(p_c2(res$counternull_frame$counternull), p_c2(nulls))
  expect_equal(p_c2(res$conf_frame$lwr), c(0.05, 0.5))
  expect_equal(p_c2(res$conf_frame$upr), c(0.05, 0.5))
})

test_that("the logit method is a normal distribution on the logit scale", {
  effect <- relative_effect(x_tied, y_tied)
  centre <- qlogis(effect$estimate)
  scale <- effect$stderr / (effect$estimate * (1 - effect$estimate))
  cdf <- function(x) pnorm((qlogis(x) - centre) / scale)

  res <- re(x_tied, y_tied, method = "logit", conf_level = 0.9, null_values = c(0.5, 0.95))
  rows <- res$res_frame[!is.na(res$res_frame$values), ]
  expect_equal(rows$conf_dist, cdf(rows$values))
  expect_equal(c(res$conf_frame$lwr, res$conf_frame$upr), plogis(centre + c(-1, 1) * qnorm(0.95) * scale))
  nulls <- res$counternull_frame
  expect_equal(nulls$null_value, c(0.5, 0.95))
  expect_equal(cdf(nulls$counternull), 1 - cdf(nulls$null_value))

  # The density and the point estimates refer to the relative effect itself
  inside <- rows[rows$values > 0.4 & rows$values < 0.95, ]
  h <- 1e-6
  expect_equal(
    inside$conf_dens, (cdf(inside$values + h) - cdf(inside$values - h)) / (2 * h),
    tolerance = 1e-6
  )
  dens <- function(x) dnorm(qlogis(x), centre, scale) / (x * (1 - x))
  expect_equal(
    res$point_est$est_mean, integrate(function(x) x * dens(x), 0, 1, rel.tol = 1e-9)$value
  )
  expect_equal(
    res$point_est$est_mode, optimize(dens, c(0.5, 0.99), maximum = TRUE, tol = 1e-9)$maximum,
    tolerance = 1e-5
  )
  # So does the AUCC
  p_two <- function(x) 2 * pmin(cdf(x), 1 - cdf(x))
  split <- effect$estimate
  expect_equal(
    re(x_tied, y_tied, method = "logit", n_values = 5000L)$aucc_frame$aucc,
    integrate(p_two, 0, split)$value + integrate(p_two, split, 1)$value,
    tolerance = 1e-5
  )
})

test_that("swapping the groups gives the complement", {
  for (method in c("C2", "logit", "t")) {
    a <- re(x_tied, y_tied, method = method, conf_level = 0.95, null_values = 0.4)
    b <- re(y_tied, x_tied, method = method, conf_level = 0.95, null_values = 0.6)
    expect_equal(a$point_est$est_median, 1 - b$point_est$est_median)
    expect_equal(a$point_est$est_mean, 1 - b$point_est$est_mean)
    expect_equal(a$conf_frame$lwr, 1 - b$conf_frame$upr)
    expect_equal(a$counternull_frame$p_two, b$counternull_frame$p_two)
    expect_equal(a$counternull_frame$counternull, 1 - b$counternull_frame$counternull)
  }
})

test_that("only the order of the values matters", {
  a <- re(x_ex, y_ex, conf_level = 0.95)
  expect_equal(re(log(x_ex), log(y_ex), conf_level = 0.95)$conf_frame, a$conf_frame)
  # Infinite values have a rank
  y_inf <- replace(y_ex, y_ex == max(y_ex), Inf)
  expect_equal(re(x_ex, y_inf, conf_level = 0.95)$conf_frame, a$conf_frame)
})

test_that("only the C2 test can be used without overlap or variation", {
  res <- re(1:5, 6:12, conf_level = 0.95, null_values = 0.5)
  expect_identical(res$conf_frame$upr, 1)
  # Equation (24) of Schueuerhuis et al. (2025)
  expect_equal(res$conf_frame$lwr, 5 / (5 + qchisq(0.95, 1)))
  expect_equal(res$counternull_frame$p_two, pchisq(5, 1, lower.tail = FALSE))
  expect_identical(res$counternull_frame$counternull, NA_real_)
  expect_identical(re(6:12, 1:5, conf_level = 0.95)$conf_frame$lwr, 0)

  same <- re(rep(1, 4), rep(1, 6), null_values = 0.5)
  expect_identical(same$point_est$est_median, 0.5)
  expect_equal(same$counternull_frame$p_two, 1)

  for (method in c("logit", "t")) {
    expect_error(re(1:5, 6:12, method = method), "overlap")
    expect_error(re(c(1, 1), c(1, 1), method = method), "overlap")
  }
})

test_that("the smallest groups and nearly separated large groups work", {
  small <- re(c(1, 3), c(2, 4), conf_level = 0.95, null_values = 0.5)
  expect_true(all(is.finite(unlist(small$conf_frame[c("lwr", "upr")]))))
  expect_true(small$conf_frame$lwr >= 0 && small$conf_frame$upr <= 1)

  # One pair in the wrong order. Products of the sample sizes exceed the
  # largest integer.
  n <- 50000L
  x <- c(seq_len(n - 1L), n + 1.5)
  y <- n + seq_len(n)
  for (method in c("C2", "logit")) {
    expect_no_warning(res <- re(x, y, method = method, conf_level = 0.95))
    expect_equal(res$point_est$est_median, 1 - 1 / n^2, tolerance = 1e-14)
    expect_lt(res$conf_frame$lwr, res$conf_frame$upr)
    expect_gt(res$conf_frame$lwr, 0.999)
  }
})

test_that("extreme C2 counternulls retain their score scale", {
  n <- 50000L
  x <- c(seq_len(n - 1L), n + 1.5)
  y <- n + seq_len(n)
  # One of n^2 pairs is in the opposite order. At a null of 0.5, the
  # counternull's odds are the square of the observed odds, 1 / (n^2 - 1).
  expected <- 1 / (1 + (n^2 - 1)^2)

  res <- re(
    y, x, plot_type = "s_val", null_values = 0.5,
    plot_counternull = TRUE
  )
  expect_equal(res$counternull_frame$counternull / expected, 1)
  expect_true(is.finite(res$counternull_frame$s_val))
  marker <- res$res_frame[!is.na(res$res_frame$counternull), ]
  expect_true(all(is.finite(marker$conf_dens)))
  expect_equal(marker$values, res$counternull_frame$counternull)
  expect_equal(marker$counternull, res$counternull_frame$s_val)

  swapped <- re(x, y, null_values = 0.5)
  expect_true(is.na(swapped$counternull_frame$counternull))
})

test_that("all plot types and both alternatives can be drawn", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (method in c("C2", "logit", "t")) {
    for (plot_type in c("p_val", "s_val", "cdf", "pdf")) {
      expect_no_warning(res <- conf_dist_releffect(
        x_tied, y_tied, method = method, plot_type = plot_type, n_values = 100L,
        conf_level = 0.95, null_values = 0.5, plot_counternull = TRUE,
        alternative = if (plot_type == "cdf") "one_sided" else "two_sided"
      ))
      expect_s3_class(res$plot, "ggplot")
    }
  }
})

test_that("invalid input is rejected", {
  expect_error(re(1, y_ex), "at least two")
  expect_error(re(x_ex, c(NA, 1, 2)), "y")
  expect_error(re(factor(1:3), y_ex), "numeric")
  expect_error(re(x_ex, y_ex, method = "exact"), "should be one of")
  expect_error(re(x_ex, y_ex, null_values = 1), "between 0 and 1")
  expect_error(re(x_ex, y_ex, null_values = "a"), "null_values")
  expect_error(re(x_ex, y_ex, n = 5), "groups")
  for (method in c("C2", "logit", "t")) {
    expect_error(re(x_ex, y_ex, method = method, bounds = c(0, Inf)), "bounds")
  }
})
