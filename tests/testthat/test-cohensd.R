# Confidence distribution of Cohen's d (noncentral t-distribution).

# Upper tail of the t-statistic for the true effect delta, from base R
pt_upper <- function(delta, d, n1, n2) {
  f <- sqrt(n1 * n2 / (n1 + n2))
  pt(d * f, n1 + n2 - 2, delta * f, lower.tail = FALSE)
}

test_that("curves agree with the noncentral t-distribution of base R", {
  for (n in list(c(2, 2), c(5, 9), c(20, 20), c(100, 50))) {
    for (d in c(-0.8, 0, 0.2, 1.5)) {
      res <- cd(estimate = d, n = n, type = "cohensd", plot_p_limit = 0.001)
      rows <- res$res_frame[!is.na(res$res_frame$p_two), ]
      expected <- suppressWarnings(pt_upper(rows$values, d, n[1], n[2]))
      expect_equal(rows$conf_dist, expected, tolerance = 1e-8)
      expect_equal(rows$p_two, 2 * pmin(expected, 1 - expected), tolerance = 1e-7)
    }
  }
})

test_that("confidence limits and counternulls invert the noncentral t-test", {
  res <- cd(
    estimate = 0.7, n = c(12, 18), type = "cohensd",
    conf_level = c(0.95, 0.8), null_values = c(0, 1.2)
  )
  expect_equal(pt_upper(res$conf_frame$lwr, 0.7, 12, 18), c(0.025, 0.1))
  expect_equal(1 - pt_upper(res$conf_frame$upr, 0.7, 12, 18), c(0.025, 0.1))

  nulls <- res$counternull_frame
  p <- pt_upper(nulls$null_value, 0.7, 12, 18)
  expect_equal(nulls$p_one, pmin(p, 1 - p))
  expect_equal(1 - pt_upper(nulls$counternull, 0.7, 12, 18), p)

  one_sided <- cd(
    estimate = 0.7, n = c(12, 18), type = "cohensd",
    conf_level = 0.95, alternative = "one_sided"
  )
  expect_equal(pt_upper(one_sided$conf_frame$lwr, 0.7, 12, 18), 0.05)
})

test_that("the p-value for no effect is that of the t-test", {
  tt <- t.test(extra ~ group, data = sleep, var.equal = TRUE)
  d <- unname(tt$statistic) / sqrt(10 * 10 / 20)
  res <- cd(estimate = d, n = c(10, 10), type = "cohensd", null_values = 0)
  expect_equal(res$counternull_frame$p_two, tt$p.value)
})

test_that("an estimate of 0 gives a normal distribution, also far in the tails", {
  f <- sqrt(30 * 20 / 50)
  x <- c(-1e3, -40, -5, -0.1, 0, 0.3, 8, 1e3)
  expect_equal(log_cohensd(x, 0, f, 48, "lower"), pnorm(x * f, log.p = TRUE))
  expect_equal(log_cohensd(x, 0, f, 48, "upper"), pnorm(-x * f, log.p = TRUE))
  expect_equal(
    log_cohensd(x, 0, f, 48, "density"), dnorm(x * f, log = TRUE) + log(f)
  )
})

test_that("tails agree with a direct integration", {
  # Integrate over S directly, relative to the largest value of the integrand
  direct <- function(delta, d, f, df) {
    log_f <- function(s) {
      log(2 * s * df) + dchisq(df * s^2, df, log = TRUE) +
        pnorm(f * (delta - d * s), log.p = TRUE)
    }
    top <- optimize(log_f, c(1e-6, 20), maximum = TRUE, tol = 1e-10)
    breaks <- top$maximum + c(-3, -1, -0.3, -0.1, 0, 0.1, 0.3, 1, 3)
    breaks <- unique(pmax(breaks, 0))
    parts <- vapply(seq_len(length(breaks) - 1), function(k) {
      integrate(
        function(s) exp(log_f(s) - top$objective), breaks[k], breaks[k + 1],
        rel.tol = 1e-10
      )$value
    }, numeric(1))
    top$objective + log(sum(parts))
  }
  f <- sqrt(10)
  for (delta in c(-10, -3, -1, 0.5)) {
    expect_equal(
      log_cohensd(delta, 0.8, f, 38, "lower"), direct(delta, 0.8, f, 38),
      tolerance = 1e-10
    )
  }
})

test_that("both tails add up to 1 and the density is the derivative", {
  for (n in list(c(2, 2), c(8, 5), c(3000, 3000), c(5e5, 1e6))) {
    f <- sqrt(n[1] * n[2] / sum(n))
    df <- sum(n) - 2
    d <- 2
    sd <- sqrt(1 / f^2 + d^2 / (2 * df))
    x <- d + sd * c(-3, -1, 0, 1, 3)
    lower <- function(x) exp(log_cohensd(x, d, f, df, "lower"))
    expect_equal(
      lower(x) + exp(log_cohensd(x, d, f, df, "upper")), rep(1, 5),
      tolerance = 1e-9
    )
    h <- 1e-4 * sd
    expect_equal(
      exp(log_cohensd(x, d, f, df, "density")),
      (lower(x + h) - lower(x - h)) / (2 * h),
      tolerance = 1e-5
    )
  }
})

test_that("results are symmetric in the sign and in the order of the groups", {
  fit <- function(d, n) {
    cd(estimate = d, n = n, type = "cohensd", conf_level = 0.9, null_values = c(-0.2, 0.2))
  }
  a <- fit(0.6, c(9, 25))
  b <- fit(-0.6, c(25, 9))
  expect_equal(a$conf_frame$lwr, -b$conf_frame$upr)
  expect_equal(a$counternull_frame$p_two, rev(b$counternull_frame$p_two))
  expect_equal(a$counternull_frame$counternull, -rev(b$counternull_frame$counternull))
  expect_equal(a$aucc_frame$aucc, b$aucc_frame$aucc)
})

test_that("point estimates match the distribution", {
  res <- cd(estimate = 1.2, n = c(6, 5), type = "cohensd")
  f <- sqrt(30 / 11)
  dens <- function(x) exp(log_cohensd(x, 1.2, f, 9, "density"))
  expect_equal(
    res$point_est$est_mean,
    integrate(function(x) x * dens(x), -10, 15, rel.tol = 1e-9)$value
  )
  expect_equal(pt_upper(res$point_est$est_median, 1.2, 6, 5), 0.5)
  expect_equal(
    res$point_est$est_mode, optimize(dens, c(0, 3), maximum = TRUE, tol = 1e-9)$maximum,
    tolerance = 1e-5
  )
})

test_that("extreme effects and sample sizes give finite results", {
  for (d in c(-20, 1e-8, 20)) {
    for (n in list(c(2, 2), c(1e6, 1e6))) {
      expect_no_warning(res <- cd(
        estimate = d, n = n, type = "cohensd", conf_level = 0.95, null_values = c(-5, 0)
      ))
      expect_true(all(is.finite(unlist(res$point_est[1:3]))))
      expect_true(all(is.finite(res$counternull_frame$s_val)))
      expect_true(all(is.finite(res$counternull_frame$counternull)))
      expect_lt(res$conf_frame$lwr, d)
      expect_gt(res$conf_frame$upr, d)
      expect_false(anyNA(res$res_frame$p_two))
    }
  }
})

test_that("several estimates use their own group sizes", {
  both <- cd(
    estimate = c(0.2, 0.9), n = c(10, 12, 40, 30), type = "cohensd",
    est_names = c("A", "B"), conf_level = 0.95
  )
  single <- cd(estimate = 0.9, n = c(40, 30), type = "cohensd", conf_level = 0.95)
  expect_equal(both$conf_frame$lwr[2], single$conf_frame$lwr)
  expect_equal(both$aucc_frame$aucc[2], single$aucc_frame$aucc)
})

test_that("all plots can be drawn", {
  for (type in c("p_val", "s_val", "cdf", "pdf")) {
    res <- conf_dist_quiet(
      estimate = c(0.2, 0.9), n = c(10, 12, 40, 30), type = "cohensd",
      plot_type = type, conf_level = 0.95, null_values = 0, n_values = 200,
      plot_counternull = TRUE, together = TRUE, alternative = "one_sided"
    )
    expect_s3_class(res$plot, "ggplot")
  }
})

test_that("the group sizes are checked", {
  expect_error(cd(estimate = 0.5, type = "cohensd"), "sample size")
  expect_error(cd(estimate = 0.5, n = 40, type = "cohensd"), "both groups")
  expect_error(cd(estimate = c(0.5, 1), n = c(20, 20), type = "cohensd"), "both groups")
  expect_error(cd(estimate = 0.5, n = c(1, 20), type = "cohensd"), "at least 2")
  expect_error(cd(estimate = 0.5, n = c(NA, 20), type = "cohensd"), "missing")

  # A single size for two groups must not be taken for one sample
  expect_error(cd(estimate = 0.5, n = 40, type = "cohensd"), "cohensd_one")
  expect_error(cd(estimate = 0.5, type = "cohensd_one"), "sample size")
  expect_error(cd(estimate = 0.5, n = c(20, 20), type = "cohensd_one"), "same length")
  expect_error(cd(estimate = 0.5, n = 1, type = "cohensd_one"), "at least 2")
})

test_that("one sample agrees with the noncentral t-distribution of base R", {
  for (n in c(2, 3, 10, 200)) {
    for (d in c(-0.8, 0, 1.5)) {
      res <- cd(
        estimate = d, n = n, type = "cohensd_one", conf_level = 0.95,
        plot_p_limit = 0.001
      )
      cdf <- function(x) {
        suppressWarnings(pt(d * sqrt(n), n - 1, x * sqrt(n), lower.tail = FALSE))
      }
      rows <- res$res_frame[!is.na(res$res_frame$p_two), ]
      expect_equal(rows$conf_dist, cdf(rows$values), tolerance = 1e-8)
      expect_equal(cdf(res$conf_frame$lwr), 0.025, tolerance = 1e-7)
      expect_equal(cdf(res$conf_frame$upr), 0.975, tolerance = 1e-7)
    }
  }
})

test_that("paired differences give the p-values of the paired t-test", {
  change <- with(sleep, extra[group == 2] - extra[group == 1])
  res <- cd(
    estimate = c(1, -2) * mean(change) / sd(change), n = c(10, 10),
    type = "cohensd_one", null_values = 0
  )
  expect_equal(res$counternull_frame$p_two[1], t.test(change)$p.value)
  # The extreme sample size of two: a t-distribution with one degree of freedom
  two <- cd(estimate = 3 / sqrt(2), n = 2, type = "cohensd_one", null_values = 0)
  expect_equal(two$counternull_frame$p_two, 2 * pt(-3, 1))
})

test_that("the documented factor of Hedges' g is unbiased", {
  # E[d] = delta / J, so that g = J * d has the mean delta (Hedges 1981)
  for (df in c(2, 5, 63)) {
    J <- exp(lgamma(df / 2) - lgamma((df - 1) / 2)) / sqrt(df / 2)
    inverse_s <- integrate(
      function(x) sqrt(df / x) * dchisq(x, df), 0, Inf, rel.tol = 1e-9
    )$value
    expect_equal(J * inverse_s, 1, tolerance = 1e-6)
  }
})
