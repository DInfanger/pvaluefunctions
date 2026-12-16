# Regression cases from the December 2026 audit. Each test exercises the public
# interface, including the data actually handed to ggplot where appropriate.
test_that("01. Boundary differences have mirror-symmetric areas", {
  area <- function(direction) {
    cd(
      if (direction == 1) c(1, 0) else c(0, 1),
      n = c(10, 10), type = "propdiff", null_values = direction * 0.99
    )$aucc_frame
  }
  a <- area(-1)
  b <- area(1)
  expect_equal(a$aucc, b$aucc)
  expect_true(a$p_above_null >= 0 && a$p_above_null <= 1)
  expect_equal(a$p_above_null + b$p_above_null, 1)
})

test_that("02. Rounded counts determine the whole difference curve", {
  fit <- function(p) {
    cd(
      p, n = c(10, 10), type = "propdiff", conf_level = 0.95,
      alternative = "one_sided", null_values = 0
    )
  }
  expect_warning(actual <- fit(c(0.24, 0.66)), "rounded")
  expect_equal(actual, fit(c(0.2, 0.7)))
})

test_that("03. Wilson endpoints stay inside the parameter space", {
  n <- rep(c(5, 11, 25, 50, 100, 200), each = 2)
  p <- rep(c(0, 1), length(n) / 2)
  expect_no_warning(r <- cd(p, n = n, type = "prop", conf_level = 0.95))
  expect_false(anyNA(r$res_frame$p_two))
  expect_true(all(r$res_frame$values >= 0 & r$res_frame$values <= 1))
  expect_true(all(r$conf_frame$lwr[p == 0] == 0))
  expect_true(all(r$conf_frame$upr[p == 1] == 1))
})

test_that("04. Decreasing transformations reverse directional tails", {
  d <- cd(
    0, stderr = 1, type = "general_z", plot_type = "cdf",
    alternative = "one_sided", trans = function(x) -x,
    null_values = c(-10, -1, 1, 10)
  )$res_frame
  expect_equal(d$conf_dist, pnorm(d$values))
  expect_gt(d$conf_dist[d$values == -10], 0)
  expect_true(all(d$hypothesis[d$values < 0] == "greater"))
  expect_true(all(d$hypothesis[d$values > 0] == "less"))
})

test_that("05. CDF lines and labels intersect the confidence limits", {
  for (side in c("two_sided", "one_sided")) {
    r <- conf_dist_quiet(
      0, stderr = 1, type = "general_z", plot_type = "cdf",
      alternative = side, conf_level = c(0.9, 0.95), n_values = 100
    )
    layers <- ggplot_build(r$plot)$data
    heights <- sort(pnorm(c(r$conf_frame$lwr, r$conf_frame$upr)))
    expect_equal(sort(layers[[2]]$yintercept), heights)
    expect_equal(sort(layers[[3]]$y), heights)
    expect_equal(sort(as.numeric(layers[[3]]$label)), heights)
  }
})

test_that("06. Heavy tails contribute to both total and partial areas", {
  df <- 1.01
  a <- cd(
    0, stderr = 1, type = "general_t", df = df, null_values = c(-1, 0, 1)
  )$aucc_frame
  total <- 4 * dt(0, df) * df / (df - 1)
  central <- integrate(function(x) 2 * pt(-x, df), 0, 1)$value
  expect_equal(a$aucc, rep(total, 3))
  expect_equal(a$p_above_null, 0.5 + c(central, 0, -central) / total)
})

test_that("07. Distant nulls do not change total area", {
  for (type in c("general_z", "var", "prop", "spearman", "pearson")) {
    area <- function(h) {
      cd(
        0.3, stderr = 1, n = 40, type = type, null_values = h, n_values = 60
      )$aucc_frame$aucc
    }
    distant <- if (type %in% c("general_z", "var")) 1e10 else 0.99
    expect_equal(area(distant), area(NULL), tolerance = 1e-10)
    expect_equal(area(0.35), area(NULL), tolerance = 1e-10)
  }
})

test_that("variance area and its split agree with numerical integration", {
  # Integrate each side of the median separately to avoid a cusp.
  median <- 3 / qchisq(0.5, 3)
  curve <- function(x) {
    2 * pmin(pchisq(3 / x, 3), pchisq(3 / x, 3, lower.tail = FALSE))
  }
  left <- integrate(curve, 0, median, rel.tol = 1e-9)$value
  right <- integrate(curve, median, Inf, rel.tol = 1e-9)$value
  a <- cd(1, type = "var", n = 4, null_values = median)$aucc_frame
  expect_equal(a$aucc, left + right)
  expect_equal(a$p_above_null, right / (left + right))
})

test_that("08. Divergent t areas do not abort other estimates", {
  a <- cd(
    c(0, 0), stderr = c(1, 1), type = "general_t", df = c(0.01, 10),
    null_values = 0
  )$aucc_frame
  expect_true(is.na(a$aucc[1]) && is.na(a$p_above_null[1]))
  expect_equal(a$p_above_null[2], 0.5)
})

test_that("09. Extreme Pearson counternulls retain their tail probabilities", {
  fit <- function(r, h) {
    cd(r, n = 1000, type = "pearson", null_values = h, n_values = 40)
  }
  expect_equal(fit(0, 0.9)$counternull_frame$counternull, -0.9)
  # Check an asymmetric case where both ordinary probabilities underflow.
  cn <- fit(0.2, -0.9)$counternull_frame$counternull
  expect_true(cn > 0.2 && cn < 1)
  d <- fit(0.2, c(-0.9, cn))$res_frame
  bits <- d$s_val[match(c(-0.9, cn), d$values)]
  expect_true(all(is.finite(bits)))
  expect_equal(bits[1], bits[2], tolerance = 1e-8)

  # At a zero null the ordinary t statistic provides an independent check.
  r <- 0.999
  expect_no_warning(extreme <- fit(r, 0))
  t <- r * sqrt(998 / (1 - r^2))
  expected <- -1 - pt(-t, 998, log.p = TRUE) / log(2)
  rows <- extreme$res_frame
  expect_equal(rows$s_val[rows$values == 0], expected)
  cn <- extreme$counternull_frame$counternull
  rows <- fit(r, cn)$res_frame
  expect_equal(rows$s_val[rows$values == cn], expected, tolerance = 1e-8)
})

test_that("10. Surprisal survives underflow in the ordinary p-value", {
  d <- cd(0, stderr = 1, type = "general_z", null_values = 40)$res_frame
  expect_equal(d$s_val[d$values == 40], -1 - pnorm(-40, log.p = TRUE) / log(2))
  d <- cd(1, n = 100, type = "var", null_values = 0.01)$res_frame
  expect_true(is.finite(d$s_val[d$values == 0.01]))
})

test_that("11. The largest level below one has finite confidence limits", {
  level <- 1 - 2^-53
  for (type in c("general_z", "general_t", "var", "prop", "propdiff",
                 "spearman", "pearson")) {
    k <- if (type == "propdiff") 2 else 1
    ci <- cd(
      rep(0.1, k), n = rep(10, k), df = 9, stderr = 1,
      type = type, conf_level = level
    )$conf_frame
    expect_true(is.finite(ci$lwr) && is.finite(ci$upr) && ci$lwr < ci$upr)
    if (type == "general_z") {
      expect_equal(ci$lwr, 0.1 + qnorm((1 - level) / 2))
    }
  }
  expect_gt(make_text_frame(level, "two_sided")$p_value, 0)
})

test_that("12. All ten overlaid estimates receive distinct colours", {
  r <- conf_dist_quiet(
    1:10, stderr = rep(1, 10), type = "general_z", together = TRUE,
    n_values = 100
  )
  expect_no_warning(lines <- ggplot_build(r$plot)$data[[1]])
  expect_false(anyNA(lines$colour))
  expect_length(unique(lines$colour), 10)
})

test_that("13. Nearby counternulls produce distinct, exact markers", {
  h <- c(1, 1.01, 1.02)
  r <- conf_dist_quiet(
    0, stderr = 1, type = "general_z", null_values = h, n_values = 50,
    plot_counternull = TRUE
  )
  d <- r$res_frame
  markers <- d[!is.na(d$counternull), ]
  expect_equal(markers$values, sort(-h))
  expect_equal(markers$counternull, markers$p_two)
  points <- ggplot_build(r$plot)$data[[3]]
  expect_equal(sort(points$x[is.finite(points$y)]), sort(-h))
})

test_that("14. Explicit x limits exclude nulls in the expansion margin", {
  expect_message(r <- conf_dist_quiet(
    0, stderr = 1, type = "general_z", xlim = c(-1, 1),
    null_values = c(-1, 1, 1.05), n_values = 100
  ), "outside")
  expect_equal(ggplot_build(r$plot)$data[[2]]$xintercept, c(-1, 1))
})

test_that("15. Invalid transformations fail before producing intervals", {
  fit <- function(f) {
    cd(0, stderr = 1, type = "general_z", trans = f, conf_level = 0.95)
  }
  expect_error(fit(function(x) x^2), "monotone")
  expect_error(fit(function(x) 1), "vector")
  expect_error(fit(function(x) x * NA_real_), "finite")
})
