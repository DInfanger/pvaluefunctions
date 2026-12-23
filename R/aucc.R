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
# is calculated as well. The AUCC ratio is the difference between the areas above
# and below the peak of the curve (`centre`), divided by the AUCC (Held et al.
# 2025). When a null value or the peak lies between grid points (e.g.
# inside the continuity-correction gap of propdiff), the piecewise-linear
# curve is linearly interpolated at the null value so the split is exact.
compute_aucc <- function(
  res_frame, n_estimates, null_values, centre, area_fun = NULL
) {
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

  aucc_frame$aucc_ratio <- NA_real_

  for (i in seq_len(n_estimates)) {
    # Use a full-support integral where available, otherwise integrate
    # only the original grid. The peak and each null split the same total.
    if (is.null(area_fun)) {
      rows <- res_frame$variable == i
      area <- grid_area(res_frame[rows, ], c(centre[i], null_values))
    } else {
      area <- area_fun(i, c(centre[i], null_values))
    }

    rows <- aucc_frame$variable == i
    aucc_frame$aucc[rows] <- area$total
    aucc_frame$aucc_ratio[rows] <- 2 * area$fraction[1] - 1
    if (!is.null(null_values)) {
      aucc_frame$p_above_null[rows] <- area$fraction[seq_along(null_values) + 1L]
    }
  }
  aucc_frame
}

# Integrate a single curve after removing gaps and extra evaluation points.
# The same ordered, unique coordinates define both the area and its split.
grid_area <- function(curve, null_values) {
  keep <- is.finite(curve$values) & is.finite(curve$p_two)
  if (!is.null(curve$on_grid)) keep <- keep & curve$on_grid == 1
  x <- curve$values[keep]
  y <- curve$p_two[keep]
  idx <- order(x, -y)
  idx <- idx[!duplicated(x[idx])]
  x <- x[idx]
  y <- y[idx]
  # Curves without a finite area have no points on the grid
  if (length(x) == 0L) return(list(total = NA_real_, fraction = NA_real_))
  total <- trapz_sorted(x, y)

  fraction_above <- function(h) {
    if (!is.finite(total) || total <= 0) return(NA_real_)
    if (h <= x[1]) return(1)
    if (h >= x[length(x)]) return(0)

    # Interpolate through the continuity-correction gap of propdiff.
    above <- x > h
    at_null <- approx(x, y, xout = h, ties = "ordered")$y
    trapz_sorted(c(h, x[above]), c(at_null, y[above])) / total
  }

  list(total = total, fraction = vapply(null_values, fraction_above, numeric(1)))
}

# For a symmetric p-value curve, integrate one tail by subtracting the
# rectangle z * P(T > z) from the truncated first moment E[T; T > z].
# The normal distribution is the df = Inf limit. Divergent areas are
# undefined even when the finite grid happens to give a finite sum.
location_area <- function(estimate, stderr, df, null_values) {
  if (df <= 1) return(list(total = NA_real_, fraction = NA_real_))

  z <- abs(null_values - estimate) / stderr
  if (is.infinite(df)) {
    first <- dnorm(0)
    moment <- dnorm(z)
  } else {
    first <- dt(0, df) * (df / (df - 1))
    # Compute log(1 + z^2 / df) without overflowing the square.
    log_ratio <- 2 * log(z) - log(df)
    decay <- pmax(log_ratio, 0) + log1p(exp(-abs(log_ratio)))
    moment <- first * exp(-0.5 * (df - 1) * decay)
  }
  rectangle <- exp(log(z) + pt(-z, df, log.p = TRUE))
  rectangle[is.infinite(z)] <- 0
  tail <- pmax(0, moment - rectangle) / (2 * first)
  fraction <- ifelse(null_values < estimate, 1 - tail, tail)
  list(total = 4 * stderr * first, fraction = fraction)
}

# For V = df * estimate / X, X chi-squared with df degrees of freedom,
# weighting the density by V changes the chi-square df to df - 2.
# Integrate either side of the median using these partial first moments.
variance_area <- function(estimate, df, null_values) {
  if (df <= 2) return(list(total = NA_real_, fraction = NA_real_))

  scale <- estimate * df
  mean_v <- scale / (df - 2)
  median_x <- qchisq(0.5, df)
  total <- 2 * mean_v * (2 * pchisq(median_x, df - 2) - 1)
  x <- scale / null_values
  right <- mean_v * pchisq(x, df - 2) - null_values * pchisq(x, df)
  left <- null_values * pchisq(x, df, lower.tail = FALSE) -
    mean_v * pchisq(x, df - 2, lower.tail = FALSE)
  fraction <- ifelse(x <= median_x, 2 * right / total, 1 - 2 * left / total)
  list(total = total, fraction = pmax(0, pmin(1, fraction)))
}
