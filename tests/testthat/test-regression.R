# The reference output in fixtures/regression.rds was created with
# pvaluefunctions 1.6.3, i.e. before the refactoring (see
# fixtures/make-regression.R). These tests make sure that the results did not
# change.

reference <- readRDS(test_path("fixtures", "regression.rds"))
configs <- regression_configs()

# -log2(p) is dominated by floating point noise for the extreme tails of the
# exact Pearson distribution (p below about 1e-6)
mask_extreme_s_val <- function(frame) {
  frame$s_val[is.na(frame$p_two) | frame$p_two < 1e-6] <- NA
  frame
}

# Compare the original proportion grid and the exact marker separately.
check_proportion_curve <- function(name, actual, expected) {
  if (name == "prop") {
    # The old plot snapped its marker to a neighbouring grid point. Check
    # its height and the new exact coordinate, then compare the common grid.
    marker <- !is.na(actual$res_frame$counternull)
    expect_equal(
      actual$res_frame$values[marker], actual$counternull_frame$counternull
    )
    expect_equal(
      actual$res_frame$counternull[marker],
      expected$counternull[!is.na(expected$counternull)]
    )
    actual$res_frame <- actual$res_frame[!marker, ]
    expected$counternull <- NA_real_
    rownames(actual$res_frame) <- NULL
    rownames(expected) <- NULL
  }

  # Version 1.6.3 masked p_one whenever p_one < p_cutoff (twice as early).
  masked <- is.na(expected$p_two)
  expected$p_one[masked] <- NA
  expected$s_val[masked] <- NA
  extra <- !masked & is.na(expected$p_one)
  expected$p_one[extra] <- actual$res_frame$p_one[extra]

  expect_equal(
    mask_extreme_s_val(actual$res_frame),
    mask_extreme_s_val(expected),
    tolerance = 1e-6,
    label = paste(name, "res_frame")
  )
}

# The points of the curve of a difference are now denser in the tails. Compare
# the p-values on each side of the gap by interpolation.
check_difference_curve <- function(name, actual, expected) {
  actual <- actual[!is.na(actual$p_two), ]
  expected <- expected[!is.na(expected$p_two), ]
  for (side in split(expected, expected$values > mean(expected$values))) {
    same_side <- (actual$values > mean(expected$values)) ==
      (side$values[1] > mean(expected$values))
    interp_p <- spline(
      actual$values[same_side], actual$p_two[same_side],
      xout = side$values, ties = mean
    )$y
    expect_equal(interp_p, side$p_two, tolerance = 1e-3, label = paste(name, "p_two"))
  }
}

check_configuration <- function(name) {
  args <- configs[[name]]
  args$plot <- FALSE

  res <- suppressMessages(suppressWarnings(do.call(conf_dist, args)))
  ref <- reference[[name]]

  # The p-values and s-values at the null values are new in version 1.9.0
  res["counternull_frame"] <- list(
    res$counternull_frame[c("null_value", "counternull", "variable")]
  )

  # Version 1.6.3 read the median of the t- and normal distributions, of
  # Fisher's z (Spearman, Kendall) and of proportions off a coarse grid. It is
  # now exactly the estimate. The counternull of a proportion was also read off
  # the grid and is now exact.
  exact_median_types <- c(
    "ttest", "linreg", "gammareg", "general_t",
    "logreg", "poisreg", "coxreg", "general_z",
    "spearman", "kendall", "prop"
  )
  if (args$type %in% exact_median_types) {
    ref$point_est$est_median <- res$point_est$est_median
  }
  if (args$type %in% "prop" && !is.null(ref$counternull_frame)) {
    ref$counternull_frame$counternull <- res$counternull_frame$counternull
  }

  # The limits, counternulls, median and mode of the exact Pearson
  # distribution were found with the default (absolute) tolerance of uniroot()
  # (about 1e-4) and are now more precise
  if (args$type %in% "pearson") {
    frames <- c("conf_frame", "counternull_frame", "point_est")
    for (frame in frames[!vapply(res[frames], is.null, logical(1L))]) {
      cols <- setdiff(names(res[[frame]]), "variable")
      expect_lt(
        max(abs(as.matrix(res[[frame]][cols]) - as.matrix(ref[[frame]][cols]))),
        1e-4,
        label = paste(name, frame)
      )
      ref[[frame]] <- res[[frame]]
    }
  }

  # Decreasing transformations (rse_fun in coxreg_custom) previously left
  # lwr > upr in conf_frame; version 1.8.0 orders them so lwr <= upr.
  if (name == "coxreg_custom") {
    # A decreasing transformation also reverses the CDF on the displayed scale.
    ref$res_frame$conf_dist <- 1 - ref$res_frame$conf_dist
    ref_lwr <- ref$conf_frame$lwr
    ref_upr <- ref$conf_frame$upr
    ref$conf_frame$lwr <- pmin(ref_lwr, ref_upr)
    ref$conf_frame$upr <- pmax(ref_lwr, ref_upr)
  }

  # Version 1.6.3 read these modes off a coarse uniform grid (step ~0.02 for
  # correlations). They are now refined between the grid points.
  if (args$type %in% c("spearman", "kendall", "prop")) {
    expect_lt(
      max(abs(res$point_est$est_mode - ref$point_est$est_mode)),
      0.02,
      label = paste(name, "est_mode")
    )
    ref$point_est$est_mode <- res$point_est$est_mode
  }

  # Missing point estimates (propdiff) were logical in version 1.6.3 and are
  # now numeric
  est_cols <- c("est_mean", "est_median", "est_mode")
  ref$point_est[est_cols] <- lapply(ref$point_est[est_cols], as.numeric)

  # Version 1.8.0 uses a logit-uniform quantile grid for location-scale,
  # variance and correlation types (rather than a uniform linear grid) and
  # masks p_one and s_val consistently with p_two < p_cutoff. Verify that the
  # new curve agrees with the 1.6.3 values by interpolating on each estimate.
  quantile_grid_types <- c(
    "ttest", "linreg", "gammareg", "general_t",
    "logreg", "poisreg", "coxreg", "general_z",
    "spearman", "kendall", "pearson", "var"
  )

  if (args$type %in% quantile_grid_types) {
    for (v in levels(ref$res_frame$variable)) {
      ref_v <- ref$res_frame[ref$res_frame$variable == v, ]
      res_v <- res$res_frame[res$res_frame$variable == v, ]

      ref_ok <- ref_v[!is.na(ref_v$values) & !is.na(ref_v$p_two), ]
      res_ok <- res_v[!is.na(res_v$values) & !is.na(res_v$p_two), ]

      in_range <- ref_ok$values >= min(res_ok$values) &
        ref_ok$values <= max(res_ok$values)
      ref_ok <- ref_ok[in_range, ]

      # Interpolate CDF (smooth monotone) with a cubic spline and derive p_two
      # from it so coarse fixtures (e.g. pearson n_values = 40) do not suffer
      # piecewise-linear chord error.
      interp_cdf <- spline(
        res_ok$values,
        res_ok$conf_dist,
        xout = ref_ok$values,
        ties = mean
      )$y
      interp_p <- 2 * pmin(interp_cdf, 1 - interp_cdf)

      expect_equal(interp_p, ref_ok$p_two, tolerance = 2e-2, label = paste(name, v, "p_two"))
      expect_equal(interp_cdf, ref_ok$conf_dist, tolerance = 2e-2, label = paste(name, v, "conf_dist"))
    }
  } else if (args$type == "propdiff") {
    check_difference_curve(name, res$res_frame, ref$res_frame)
  } else {
    # prop keeps the same grid, except p_one and s_val are now masked
    # consistently with p_two < p_cutoff
    check_proportion_curve(name, res, ref$res_frame)
  }

  expect_equal(
    res$conf_frame,
    ref$conf_frame,
    tolerance = 1e-6,
    label = paste(name, "conf_frame")
  )
  expect_equal(
    res$counternull_frame,
    ref$counternull_frame,
    tolerance = 1e-6,
    label = paste(name, "counternull_frame")
  )
  expect_equal(
    res$point_est,
    ref$point_est,
    tolerance = 1e-6,
    label = paste(name, "point_est")
  )
  # AUCC and p_above_null are now much more accurate (quantile grid + exact
  # split at null_values). For `var` (n_values = 100), version 1.6.3's coarse
  # linear grid had p_above_null = 0.778 instead of the true ~0.950.
  if (name == "var") {
    expect_equal(res$aucc_frame$aucc, ref$aucc_frame$aucc, tolerance = 5e-2)
    expect_equal(res$aucc_frame$p_above_null, 0.95, tolerance = 1e-2)
  } else {
    expect_equal(
      res$aucc_frame[names(ref$aucc_frame)],
      ref$aucc_frame,
      tolerance = 5e-2,
      label = paste(name, "aucc_frame")
    )
  }
}

test_that("results are unchanged compared with version 1.6.3", {
  # The exact distribution of Pearson's correlation is tested separately
  fast <- setdiff(names(configs), c("pearson", "pearson_one_sided"))

  for (name in fast) {
    check_configuration(name)
  }
})

test_that("exact Pearson results are unchanged compared with version 1.6.3", {
  skip_on_cran()

  check_configuration("pearson")
  check_configuration("pearson_one_sided")
})

test_that("the reference fixture covers all configurations", {
  expect_setequal(names(reference), names(configs))
})
