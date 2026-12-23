# Confidence distributions for proportions and differences of proportions.

wilson_ci <- function(estimate, n, conf_level) {
  z <- qnorm((1 - conf_level) / 2, lower.tail = FALSE)

  p1 <- estimate + (1 / 2) * z^2 / n
  p2 <- z * sqrt((estimate * (1 - estimate) + (1 / 4) * z^2 / n) / n)
  p3 <- 1 + z^2 / n

  # At the boundaries cancellation can otherwise put a grid endpoint just
  # outside [0, 1], where the score contains a negative square root.
  lower <- pmax(0, (p1 - p2) / p3)
  upper <- pmin(1, (p1 + p2) / p3)
  if (estimate == 0) lower[] <- 0
  if (estimate == 1) upper[] <- 1
  c(lower, upper)
}

# The z-score can be given directly for p-values that are too small for
# `conf_level` to differ from 1.
wilson_cicc <- function(
  estimate, n, conf_level,
  z = qnorm((1 - conf_level) / 2, lower.tail = FALSE)
) {
  x <- round(estimate * n) # To get number of successes/failures
  p <- x / n # Proportion consistent with rounded success count
  p_compl <- 1 - p

  # The limits are 0 for x = 0 and 1 for x = n by definition (Newcombe 1998).
  # The formulas would take the square root of a negative number there.
  if (x == 0) {
    lower <- 0
  } else {
    lower <- max(
      0,
      (2 *
        x +
        z^2 -
        1 -
        z * sqrt(z^2 - 2 - 1 / n + 4 * p * (n * p_compl + 1))) /
        (2 * (n + z^2))
    )
  }

  if (x == n) {
    upper <- 1
  } else {
    upper <- min(
      1,
      (2 *
        x +
        z^2 +
        1 +
        z * sqrt(z^2 + 2 - 1 / n + 4 * p * (n * p_compl - 1))) /
        (2 * (n + z^2))
    )
  }

  c(lower, upper)
}

wilson_cicc_diff <- function(
  estimate, n, conf_level,
  z = qnorm((1 - conf_level) / 2, lower.tail = FALSE)
) {
  est_diff <- (estimate[1] - estimate[2])

  res1 <- wilson_cicc(estimate = estimate[1], n = n[1], z = z)
  res2 <- wilson_cicc(estimate = estimate[2], n = n[2], z = z)

  l1 <- res1[1]
  u1 <- res1[2]
  l2 <- res2[1]
  u2 <- res2[2]

  lim1 <- max(-1, est_diff - sqrt((estimate[1] - l1)^2 + (u2 - estimate[2])^2))
  lim2 <- min(1, est_diff + sqrt((u1 - estimate[1])^2 + (estimate[2] - l2)^2))

  sort(c(lim1, lim2), decreasing = FALSE)
}

cdist_prop1 <- function(
  estimate = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL,
  markers = FALSE
) {
  # Auxiliary functions: the z-score of Wilson's interval as a function of the
  # true proportion x and its derivative with respect to x

  # For an estimate of 0 or 1, the grid contains x = p at the boundary, where
  # the formulas give 0 / 0. The z-score tends to 0 there and the density
  # diverges.
  cdf_fun <- function(x, n, p) {
    ifelse(x == p, 0, sqrt(n) * (x - p) / sqrt(x * (1 - x)))
  }

  deriv_fun <- function(x, n, p) {
    ifelse(
      x * (1 - x) == 0,
      Inf,
      sqrt(n) * (x + p - 2 * p * x) / (2 * (x * (1 - x))^1.5)
    )
  }

  # Inverse of the z-score: the true proportion x with z-score z (a limit of
  # Wilson's interval). Rounding can push it just outside of [0, 1] for
  # estimates of 0 or 1.
  wilson_inverse <- function(z, n, p) {
    x <- (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) /
      (1 + z^2 / n)
    pmin(pmax(x, 0), 1)
  }

  eps <- 1e-10

  res_list <- list()

  conf_list <- list()

  counternull_list <- list()

  for (i in seq_along(estimate)) {
    limits <- wilson_ci(estimate = estimate[i], n = n[i], conf_level = 1 - eps)

    # Counternulls

    if (!is.null(null_values)) {
      # For boundary estimates (0 or 1), the p-value function is strictly
      # monotonic on [0, 1], so no value on the opposite side has the same
      # p-value as a null value in (0, 1).
      if (estimate[i] == 0 || estimate[i] == 1) {
        cn_tmp <- rep(NA_real_, length(null_values))
      } else {
        # Reflect the null on the log-odds scale. This is the exact inverse of
        # the Wilson score equation and avoids cancellation in the quadratic
        # inverse when the counternull is extremely close to a boundary.
        cn_tmp <- plogis(2 * qlogis(estimate[i]) - qlogis(null_values))
        cn_tmp[cn_tmp %in% c(0, 1)] <- NA_real_
      }

      counternull_list[[length(counternull_list) + 1]] <-
        cdist_counternull_matrix(
          null_values = null_values,
          counternull = cn_tmp,
          i = i
        )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    x_calc <- c(estimate[i], seq(limits[1], limits[2], length.out = n_values), extra)

    z_calc <- cdf_fun(x = x_calc, n = n[i], p = estimate[i])
    cdf_calc <- pnorm(z_calc)

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = cdf_calc,
      dens = dnorm(z_calc) * deriv_fun(x = x_calc, n = n[i], p = estimate[i]),
      i = i,
      log_tail = pnorm(-abs(z_calc), log.p = TRUE),
      n_extra = length(extra)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      conf_list[[length(conf_list) + 1]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = wilson_ci(
          estimate = estimate[i],
          n = n[i],
          conf_level = two_sided_level(conf_level, alternative)
        ),
        i = i
      )
    }
  }

  frames <- assemble_cdist_frames(
    res_list = res_list,
    conf_list = conf_list,
    counternull_list = counternull_list,
    conf_level = conf_level,
    null_values = null_values
  )

  # Point estimators

  point_est_frame <- empty_point_est_frame(length(estimate))

  # The mean is E[x(Z)] with Z ~ N(0, 1). Integrating on the z scale cannot
  # miss the peak of a narrow density (large n) and also covers the point mass
  # of 1/2 at the boundary for estimates of 0 or 1. The median is the estimate
  # (z = 0).
  point_est_frame$est_median <- estimate

  for (i in seq_along(estimate)) {
    point_est_frame$est_mean[i] <- integrate(
      function(z) wilson_inverse(z, n = n[i], p = estimate[i]) * dnorm(z),
      lower = -10,
      upper = 10,
      rel.tol = 1e-10
    )$value
    point_est_frame$est_mode[i] <- point_est_mode(
      frames$res_frame, i,
      function(x) {
        dnorm(cdf_fun(x, n[i], estimate[i])) * deriv_fun(x, n[i], estimate[i])
      }
    )
  }

  c(frames, list(point_est = point_est_frame))
}

cdist_propdiff <- function(
  estimate = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL,
  markers = FALSE
) {
  eps <- 1e-15
  est_diff <- estimate[1] - estimate[2]

  # Two-sided p-values only: each confidence level gives the two values at
  # which the p-value function equals 1 - level. The p-values are spaced
  # evenly on the logit scale (see prob_grid()) so that both tails are covered.
  # Ensure at least two levels even when n_values = 2.
  n_levels <- max(2L, ceiling(n_values / 2))
  conf_levels <- 1 - 2 * plogis(seq(0, qlogis(eps / 2), length.out = n_levels))
  x_calc <- vapply(
    conf_levels,
    wilson_cicc_diff,
    estimate = estimate,
    n = n,
    FUN.VALUE = double(2L)
  )

  # The continuity correction leaves a gap around the estimate even for a
  # confidence level of (almost) 0. It is filled with values without p-values.
  # Its ends belong to the curve: a missing p-value there would cut off the tip.
  n_gap <- 100L
  gap <- wilson_cicc_diff(estimate, n, conf_level = eps)
  z_max <- 1e7
  outer_limits <- wilson_cicc_diff(estimate, n, z = z_max)
  gap_values <- seq(gap[1], gap[2], length.out = n_gap + 2L)[-c(1L, n_gap + 2L)]
  values <- c(x_calc[1, ], x_calc[2, ], gap_values)
  p_two <- c(1 - conf_levels, 1 - conf_levels, rep(NA, n_gap))

  # No confidence distribution and density for this one
  # A collapsed branch denotes the observed extreme difference. Retain
  # only the highest p-value there, independent of the ordering of ties.
  keep <- !duplicated(values) | is.na(p_two)
  curve <- cbind(values, NA, NA, p_two, p_two / 2, 1, -log2(p_two), 1)
  curve <- curve[keep, , drop = FALSE]

  # Confidence intervals

  conf_list <- list()

  if (!is.null(conf_level)) {
    limits <- vapply(
      two_sided_level(conf_level, alternative),
      wilson_cicc_diff,
      estimate = estimate,
      n = n,
      FUN.VALUE = double(2L)
    )

    conf_list[[1]] <- cdist_conf_matrix(
      conf_level = conf_level,
      limits = c(limits[1, ], limits[2, ]),
      i = 1
    )
  }

  # P-values at the null values and counternulls: find the z-score at which one
  # limit equals the null value; the counternull is then the other limit. The
  # curve has no p-value inside the gap. Null values beyond every possible limit
  # have a p-value of 0. Neither of them has a counternull, and nor do null
  # values whose opposite branch is collapsed onto the boundary (-1 or 1).
  # Returns the counternull and the log of the two-sided p-value.

  null_point <- function(null_value) {
    if (null_value > gap[1] && null_value < gap[2]) {
      return(c(NA_real_, NA_real_))
    }
    if (null_value %in% gap) return(c(NA_real_, 0))

    side <- if (null_value > est_diff) 2L else 1L
    other_side <- 3L - side
    if (null_value <= outer_limits[1] || null_value >= outer_limits[2]) {
      return(c(NA_real_, -Inf))
    }

    z <- uniroot(
      function(z) wilson_cicc_diff(estimate, n, z = z)[side] - null_value,
      lower = 0,
      upper = z_max,
      tol = 1e-12
    )$root

    # If the opposite branch is constant (e.g. estimate = c(1, 0) where the
    # upper limit is always 1), no counternull exists on that side.
    collapsed <- gap[other_side] == outer_limits[other_side]
    c(
      if (collapsed) NA_real_ else wilson_cicc_diff(estimate, n, z = z)[other_side],
      log(2) + pnorm(-z, log.p = TRUE)
    )
  }

  counternull_list <- list()
  if (!is.null(null_values)) {
    points <- vapply(null_values, null_point, double(2L))
    counternull_list[[1]] <- cdist_counternull_matrix(
      null_values, points[1, ], 1
    )
    if (markers) curve <- add_difference_points(curve, points)
  }

  res_list <- list(curve)
  frames <- assemble_cdist_frames(
    res_list = res_list,
    conf_list = conf_list,
    counternull_list = counternull_list,
    conf_level = conf_level,
    null_values = null_values
  )
  if (!is.null(null_values)) {
    log_p <- points[2, ]
    frames$counternull_frame$p_two <- exp(log_p)
    frames$counternull_frame$p_one <- exp(log_p) / 2
    frames$counternull_frame$s_val <- -log_p / log(2)
  }

  c(frames, list(point_est = empty_point_est_frame(1)))
}

# Add only new marker coordinates and exclude them from AUCC integration.
add_difference_points <- function(curve, points) {
  x <- points[1, ]
  keep <- is.finite(x) & !duplicated(x) & !x %in% curve[, 1]
  if (!any(keep)) return(curve)
  log_p <- points[2, keep]
  p <- exp(log_p)
  rbind(curve, cbind(x[keep], NA, NA, p, p / 2, 1, -log_p / log(2), 0))
}
