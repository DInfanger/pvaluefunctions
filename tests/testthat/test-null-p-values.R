# P-values and s-values at the null values, compared with the tests in R.

null_p <- function(...) cd(...)$counternull_frame

test_that("p-values at the null values match the tests in R", {
  tt <- t.test(extra ~ group, data = sleep)
  ttest <- null_p(
    estimate = -1.58, tstat = unname(tt$statistic), df = unname(tt$parameter),
    type = "ttest", null_values = 0
  )
  expect_equal(ttest$p_two, tt$p.value)
  expect_equal(ttest$p_one, tt$p.value / 2)
  expect_equal(ttest$s_val, -log2(tt$p.value))

  ct <- cor.test(mtcars$mpg, mtcars$wt)
  pearson <- null_p(estimate = ct$estimate, n = 32, type = "pearson", null_values = 0)
  expect_equal(pearson$p_two, ct$p.value, tolerance = 1e-7)

  prop <- null_p(estimate = 0.44, n = 50, type = "prop", null_values = 0.6)
  expect_equal(prop$p_two, prop.test(22, 50, 0.6, correct = FALSE)$p.value)

  variance <- null_p(estimate = 2, n = 15, type = "var", null_values = 5)
  expect_equal(variance$p_one, pchisq(14 * 2 / 5, 14))

  z <- atanh(0.5) / sqrt(0.437 / 26)
  kendall <- null_p(estimate = 0.5, n = 30, type = "kendall", null_values = 0)
  expect_equal(kendall$p_two, 2 * pnorm(-z))
})

test_that("every estimate and null value has its own p-value", {
  estimate <- c(0.3, -0.5)
  stderr <- c(0.1, 0.4)
  for (trans in c("identity", "exp")) {
    res <- null_p(
      estimate = estimate, stderr = stderr, type = "general_z", trans = trans,
      null_values = c(0, 0.2, 0), est_names = c("A", "B")
    )
    z <- c((0.3 - c(0, 0.2, 0)) / 0.1, (-0.5 - c(0, 0.2, 0)) / 0.4)
    expect_equal(as.character(res$variable), rep(c("A", "B"), each = 3))
    expect_equal(res$p_two, 2 * pnorm(-abs(z)))
    expect_equal(res$p_one, pnorm(-abs(z)))
  }
})

test_that("p-values at the null values do not depend on the display options", {
  # Curve values below `plot_p_limit` are missing, those of the nulls are not
  for (type in c("p_val", "s_val", "cdf", "pdf")) {
    for (alternative in c("two_sided", "one_sided")) {
      res <- null_p(
        estimate = 10, stderr = 1, type = "general_z", null_values = 0,
        plot_type = type, alternative = alternative, plot_p_limit = 0.01,
        plot_counternull = TRUE, n_values = 2
      )
      expect_equal(res$p_two, 2 * pnorm(-10))
    }
  }
})

test_that("tiny p-values keep a finite s-value", {
  res <- null_p(estimate = 60, stderr = 1, type = "general_z", null_values = 0)
  expect_equal(res$s_val, -(log(2) + pnorm(-60, log.p = TRUE)) / log(2))
})

test_that("correlations of -1 and 1 have a p-value of 0", {
  for (type in corr_types) {
    res <- null_p(estimate = 0.3, n = 20, type = type, null_values = c(-1, 0.3, 1))
    expect_equal(res$p_two[c(1, 3)], c(0, 0))
    expect_equal(res$s_val[c(1, 3)], c(Inf, Inf))
    expect_gt(res$p_two[2], 0.9)
  }
})

test_that("the p-value of a difference of proportions inverts its limits", {
  estimate <- c(56 / 70, 48 / 80)
  n <- c(70, 80)
  for (level in c(0.5, 0.95, 0.999)) {
    limits <- wilson_cicc_diff(estimate, n, level)
    res <- null_p(estimate = estimate, n = n, type = "propdiff", null_values = limits)
    expect_equal(res$p_two, rep(1 - level, 2), tolerance = 1e-9)
    expect_equal(res$p_one, res$p_two / 2)
    expect_equal(res$s_val, -log2(res$p_two))
    expect_equal(res$counternull, rev(limits), tolerance = 1e-9)
  }
})

test_that("special null values of a difference of proportions are handled", {
  gap <- wilson_cicc_diff(c(0.3, 0.4), c(10, 10), 1e-15)
  # Inside the gap, at its end and beyond all limits
  res <- null_p(
    estimate = c(0.3, 0.4), n = c(10, 10), type = "propdiff",
    null_values = c(-0.1, gap[1], -1, 1)
  )
  expect_equal(res$p_two, c(NA, 1, 0, 0))
  expect_equal(res$s_val, c(NA, 0, Inf, Inf))
  expect_true(all(is.na(res$counternull)))

  # One collapsed branch: a p-value but no counternull
  one_sided <- null_p(
    estimate = c(1, 0), n = c(10, 10), type = "propdiff", null_values = 0.5
  )
  expect_true(one_sided$p_two > 0 && one_sided$p_two < 1)
  expect_true(is.na(one_sided$counternull))

  # The p-value is too small for 1 - p to differ from 1
  extreme <- null_p(
    estimate = c(0.9, 0.1), n = c(500, 500), type = "propdiff", null_values = 0
  )
  z <- qnorm(extreme$p_one, lower.tail = FALSE)
  expect_lt(extreme$p_two, 1e-50)
  expect_equal(wilson_cicc_diff(c(0.9, 0.1), c(500, 500), z = z)[1], 0)
  expect_equal(
    wilson_cicc_diff(c(0.9, 0.1), c(500, 500), z = z)[2], extreme$counternull
  )
})

test_that("two null values give the p-value of an equivalence test", {
  x <- sleep$extra[sleep$group == 1]
  tost <- max(
    t.test(x, mu = -2.5, alternative = "greater")$p.value,
    t.test(x, mu = 2.5, alternative = "less")$p.value
  )
  res <- null_p(
    estimate = mean(x), stderr = sd(x) / sqrt(10), df = 9, type = "general_t",
    null_values = c(-2.5, 2.5)
  )
  expect_equal(max(res$p_one), tost)
})
