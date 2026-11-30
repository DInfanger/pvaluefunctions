# Area under the confidence curve (AUCC), see Berrar (2017) Mach Learn
# 106:911-949.

# Internal helper: trapezoidal integration of y over x after removing missing
# values and sorting by x.
trapz_sorted <- function(x, y) {
  not_missing <- which(!is.na(x) & !is.na(y))
  x <- x[not_missing]
  y <- y[not_missing]
  ordered <- order(x, decreasing = FALSE)

  x <- x[ordered]
  y <- y[ordered]
  sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
}

# Internal helper: AUCC of the two-sided p-value function of every estimate.
# If null values are given, the proportion of the AUCC above each null value
# is calculated as well. When a null value lies between grid points (e.g.
# inside the continuity-correction gap of propdiff), the piecewise-linear
# curve is linearly interpolated at the null value so the split is exact.
compute_aucc <- function(res_frame, n_estimates, null_values) {
  if (is.null(null_values)) {
    aucc_frame <- data.frame(
      variable = seq_len(n_estimates),
      aucc = NA_real_
    )
  } else {
    aucc_frame <- data.frame(
      variable = rep(seq_len(n_estimates), each = length(null_values)),
      aucc = NA_real_,
      null = rep(null_values, times = n_estimates),
      p_above_null = NA_real_
    )
  }

  for (i in seq_len(n_estimates)) {
    x_raw <- res_frame$values[res_frame$variable == i]
    y_raw <- res_frame$p_two[res_frame$variable == i]

    not_missing <- which(!is.na(x_raw) & !is.na(y_raw))
    x <- x_raw[not_missing]
    y <- y_raw[not_missing]
    ordered <- order(x, decreasing = FALSE)
    x <- x[ordered]
    y <- y[ordered]

    total_aucc <- sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
    aucc_frame$aucc[aucc_frame$variable == i] <- total_aucc

    for (j in seq_along(null_values)) {
      null_val <- null_values[j]

      if (length(x) < 2L || total_aucc == 0) {
        aucc_above_null <- NA_real_
      } else if (null_val <= x[1]) {
        aucc_above_null <- total_aucc
      } else if (null_val >= x[length(x)]) {
        aucc_above_null <- 0
      } else {
        above <- which(x >= null_val)
        x_above <- x[above]
        y_above <- y[above]

        # Prepend the linearly interpolated value at null_val if it is not
        # already a grid knot, avoiding a missing strip above null_val.
        if (x_above[1] > null_val) {
          y_at_null <- approx(x, y, xout = null_val, ties = mean)$y
          x_above <- c(null_val, x_above)
          y_above <- c(y_at_null, y_above)
        }

        aucc_above_null <- sum(
          diff(x_above) * (y_above[-1] + y_above[-length(y_above)]) / 2
        )
      }

      is_row <- aucc_frame$variable == i & aucc_frame$null == null_val
      aucc_frame$p_above_null[is_row] <- if (is.na(aucc_above_null)) {
        NA_real_
      } else {
        aucc_above_null / total_aucc
      }
    }
  }

  aucc_frame
}
