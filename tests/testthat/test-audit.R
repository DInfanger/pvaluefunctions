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

test_that("16. Transformations only have to be valid on the displayed range", {
  fit <- function(f, estimate, stderr, type = "general_z", ...) {
    conf_dist(
      estimate = estimate, stderr = stderr, type = type, trans = f,
      conf_level = 0.95, n_values = 200, plot = FALSE, ...
    )
  }
  # exp() overflows in the remote tails of a heavy-tailed distribution
  r <- fit("exp", 0.5, 1, "linreg", df = 3, null_values = 0, plot_type = "cdf")
  expect_equal(r$conf_frame$upr, exp(0.5 + qt(0.975, 3)))
  expect_equal(r$counternull_frame$counternull, exp(1))
  shown <- r$res_frame$p_two >= 0.001
  expect_false(anyNA(r$res_frame$values[shown]))
  expect_true(all(is.finite(r$res_frame$values) | is.na(r$res_frame$values)))

  # log() is undefined and x^2 changes direction beyond the displayed range
  expect_no_warning(r <- fit("log", 5, 1))
  expect_equal(r$conf_frame$lwr, log(5 + qnorm(0.025)))
  r <- fit(function(x) x^2, 5, 1, plot_type = "cdf")
  expect_false(is.unsorted(r$res_frame$conf_dist[!is.na(r$res_frame$values)]))

  # A valid function keeps the values outside of the displayed range
  expect_false(anyNA(fit("exp", 0.5, 1, plot_type = "cdf")$res_frame$values))

  # Rounding error near an asymptote is not a change of direction
  inv_logit <- function(x) exp(x) / (1 + exp(x))
  r <- fit(inv_logit, 2, 6, plot_p_limit = 0)
  expect_equal(r$conf_frame$upr, plogis(2 + 6 * qnorm(0.975)))

  # Limits on the x-axis can exclude the undefined part, but not add to it
  expect_error(suppressWarnings(fit("log", 3, 1)), "displayed range")
  expect_no_error(fit("log", 3, 1, xlim = c(1, 5)))
  expect_error(suppressWarnings(fit("log", 5, 1, xlim = c(-1, 5))), "finite")
})

test_that("17. Pearson is correct for half-integer sample sizes", {
  # Reference: FLINT (arb_hypgeom_2f1() of the R package flint, 1024 bits) for
  # 2F1(-1/2, 3/2; n - 1/2; x) and 2F1(1/2, 5/2; n + 1/2; x), used for the
  # density and its mode
  x <- c(0.2, 0.6, 0.99)
  reference <- rbind(
    c(4, 0.9558693061090586, 0.8578826710631644, 0.7399549037377943,
      1.061561651398093, 1.242020200145696, 1.684842735722767),
    c(4.5, 0.9615029429905771, 0.877074490288009, 0.7789629413899348,
      1.05490865614014, 1.209696108860433, 1.534263805265749),
    c(5.5, 0.9693413441958081, 0.9032875600709314, 0.82987096161242,
      1.045120160697469, 1.16502532368544, 1.371259803972664),
    c(7.5, 0.9782227980331233, 0.9322733207600196, 0.8834339935164969,
      1.033222903853698, 1.115237916690335, 1.231131949234778),
    c(10.5, 0.9848243460845507, 0.9533106507115704, 0.9207876196264739,
      1.023783236008877, 1.079100706937065, 1.147862956961027),
    c(30.7, 0.9950129931468334, 0.9849140844736626, 0.9748976026550501,
      1.008146501545771, 1.02530142713955, 1.043282554089407)
  )
  for (i in seq_len(nrow(reference))) {
    n <- reference[i, 1]
    actual <- c(
      hyperg_2f1(-0.5, 1.5, n - 0.5, x), hyperg_2f1(0.5, 2.5, n + 0.5, x)
    )
    # Neighbouring values are averaged at half-integer sample sizes
    limit <- if (n %in% c(4.5, 5.5, 7.5)) 1e-8 else 1e-12
    expect_lt(max(abs(actual / reference[i, -1] - 1)), limit)
  }
  # Results lie between those of the neighbouring sample sizes
  for (n in c(4.5, 10.5)) {
    expect_no_warning(
      r <- cd(rep(0.5, 3), n = n + c(-0.1, 0, 0.1), type = "pearson", n_values = 20)
    )
    for (point in c("est_mean", "est_median", "est_mode")) {
      expect_equal(
        r$point_est[[point]][2], mean(r$point_est[[point]][c(1, 3)]),
        tolerance = 1e-3
      )
    }
  }
})

test_that("18. Curves of differences reach the lower limit of the p-values", {
  fit <- function(n_values, limit) {
    conf_dist(
      estimate = c(0.68, 0.5), n = c(100, 150), type = "propdiff",
      n_values = n_values, plot_p_limit = limit, plot = FALSE
    )
  }
  for (limit in c(1e-3, 1e-5, 1e-8)) {
    p <- fit(1000, limit)$res_frame$p_two
    expect_equal(min(p, na.rm = TRUE), limit, tolerance = 0.1)
  }
  # Both branches start at a p-value of one, next to the gap
  rows <- fit(1000, 0.001)$res_frame
  rows <- rows[!is.na(rows$values), ]
  gap <- range(which(is.na(rows$p_two)))
  expect_equal(rows$p_two[gap + c(-1, 1)], c(1, 1))

  aucc <- function(n_values) fit(n_values, 0.001)$aucc_frame$aucc
  # The evenly spaced levels gave an area that was 4% too large
  expect_equal(aucc(100), aucc(1e4), tolerance = 0.015)
})

test_that("19. Modes do not depend on the grid resolution", {
  for (type in c("spearman", "kendall", "prop")) {
    mode <- function(n_values) {
      cd(0.6, n = 12, type = type, n_values = n_values)$point_est$est_mode
    }
    expect_equal(mode(50), mode(1e4), tolerance = 1e-5)
  }
})

test_that("20. Plots report hidden nulls and colour markers consistently", {
  # Each null value is shown in one of the two panels
  expect_no_message(
    conf_dist_quiet(
      c(0, 10), stderr = c(1, 1), type = "general_z", null_values = c(0, 10)
    )
  )
  # Values below zero cannot be drawn on a logarithmic axis
  expect_no_warning(
    r <- conf_dist_quiet(
      1, stderr = 1, type = "general_z", x_scale = "logarithm", xlim = c(0.1, 3)
    )
  )
  expect_true(any(r$res_frame$values < 0, na.rm = TRUE))
  # The marker has the colour of its half of a one-sided curve
  r <- conf_dist_quiet(
    1, stderr = 1, type = "general_z", alternative = "one_sided",
    null_values = 1.5, plot_counternull = TRUE
  )
  layers <- lapply(seq_along(r$plot$layers), ggplot2::layer_data, plot = r$plot)
  marker <- Filter(function(d) "shape" %in% names(d), layers)[[1]]
  expect_equal(marker$x, 0.5)
  expect_equal(marker$colour, "#08A9CF")
})

test_that("21. Counternull markers of differences lie on the curve", {
  r <- conf_dist_quiet(
    c(0.68, 0.5), n = c(100, 150), type = "propdiff", null_values = c(0, 0.3),
    plot_counternull = TRUE
  )
  rows <- r$res_frame[!is.na(r$res_frame$counternull), ]
  expect_equal(rows$values, sort(r$counternull_frame$counternull))
  curve <- r$res_frame[is.na(r$res_frame$counternull) & !is.na(r$res_frame$p_two), ]
  expect_equal(
    rows$counternull, approx(curve$values, curve$p_two, rows$values)$y,
    tolerance = 1e-4
  )
})

test_that("22. Colours and x limits are validated", {
  expect_error(cd(1, stderr = 1, type = "general_z", col = "notacolour"), "colour")
  expect_error(cd(1, stderr = 1, type = "general_z", col = NULL), "colour")
  expect_error(cd(1, stderr = 1, type = "general_z", xlim = c(1, 1)), "differ")
})
