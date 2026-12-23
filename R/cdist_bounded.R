# P-value function of a normally distributed estimate whose parameter has a known
# lower or upper bound (Wu & Neale 2012; Reiersrud et al. 2026).
#
# All calculations use the distance from a lower bound in standard errors: x for
# the estimate and d >= 0 for the parameter. An upper bound is reflected. The
# likelihood ratio statistic is t = (x - d)^2 - (x - max(x, 0))^2 and the p-value
# is P(T >= t). There is no confidence distribution.

# Log p-value of d, given d >= 0. For d < x / 2, a statistic of this size can
# only occur in the lower tail with an estimate beyond the bound, whose
# statistic is d^2 - 2 * d * x.
log_p_bounded <- function(d, x) {
  if (x >= 0) {
    root <- abs(x - d)
    other <- ifelse(d > x / 2, root, x^2 / (2 * d) - x + d)
  } else {
    root <- sqrt(d * (d - 2 * x))
    other <- d - x
  }
  log_a <- pnorm(-root, log.p = TRUE)
  log_b <- pnorm(-other, log.p = TRUE)
  log_p <- pmax(log_a, log_b) + log1p(exp(-abs(log_a - log_b)))
  log_p[is.infinite(log_b)] <- log_a[is.infinite(log_b)]
  # At the bound, the statistic of an estimate beyond it is the smallest possible
  log_p[d == max(x, 0)] <- 0
  log_p
}

# Value of d with the given log p-value, below or above the peak of the curve at
# max(x, 0). The lower one is the bound if the p-value of the bound is larger.
root_bounded <- function(log_p, x, upper) {
  if (log_p >= 0) return(max(x, 0))
  z <- -qnorm(log_p - log(2), log.p = TRUE)
  if (x >= 0) {
    if (upper) return(x + z)
    if (x - z >= x / 2) return(x - z)
    if (log_p <= log_p_bounded(0, x)) return(0)
    # The lower root is on an x-squared scale when x is very small.
    root_tol <- max(.Machine$double.xmin, 1e-13 * x * min(1, x))
    return(uniroot(
      function(d) log_p_bounded(d, x) - log_p,
      lower = 0, upper = x / 2, tol = root_tol
    )$root)
  }
  # The curve jumps from 1 at the bound to its limit next to the bound
  if (!upper || log_p >= log(0.5 + pnorm(x))) return(0)
  s <- uniroot(
    function(s) log_p_bounded(distance_bounded(s, x), x) - log_p,
    lower = 0, upper = z * (1 + 1e-8), tol = 1e-13 * z
  )$root
  distance_bounded(s, x)
}

# Solution of s^2 = d^2 - 2 * d * x for x < 0, without cancellation
distance_bounded <- function(s, x) s * (s / (sqrt(x^2 + s^2) - x))

# Values with the same p-value on the other side of the peak, if there are any
counternull_bounded <- function(d, x) {
  if (x <= 0) return(NA_real_)
  if (d == x) return(x)
  log_p <- log_p_bounded(d, x)
  if (d > x && log_p < log_p_bounded(0, x)) return(NA_real_)
  root_bounded(log_p, x, upper = d < x)
}

grid_bounded <- function(x, n_values) {
  z <- seq(0, -qnorm(1e-10 / 2), length.out = max(2L, ceiling(n_values / 2)))
  if (x < 0) {
    # The second value draws the jump next to the bound.
    return(c(0, distance_bounded(c(1e-8, z[-1]), x)))
  }
  if (x == 0) return(z)
  if (x >= max(z)) return(c(x - z[-1], x + z))

  # Below x / 2 the second normal tail depends on x^2 / (2 * d).
  # Space points on that scale near the bound, reaching d = 0 at t = 1.
  # From x / 2 to the peak and beyond, ordinary linear spacing suffices.
  n_near <- max(2L, ceiling(length(z) / 2))
  t <- seq(0, 1, length.out = n_near)
  near_bound <- (x / 2) * (x / (x + max(z) * t)) * (1 - t)
  middle <- seq(x / 2, x, length.out = n_near)
  c(near_bound, middle[-1], x + z[-1])
}

cdist_bounded <- function(
  estimate,
  stderr,
  bounds,
  n_values,
  conf_level,
  null_values,
  alternative,
  markers = FALSE
) {
  side <- if (is.finite(bounds[1])) 1 else -1
  bound <- bounds[is.finite(bounds)]

  res_list <- list()
  conf_list <- list()
  counternull_list <- list()

  for (i in seq_along(estimate)) {
    x <- side * (estimate[i] - bound) / stderr[i]
    to_values <- function(d) {
      # Return the estimate and the bound exactly
      ifelse(d == x, estimate[i], bound + side * d * stderr[i])
    }
    to_distance <- function(values) {
      ifelse(values == estimate[i], x, side * (values - bound) / stderr[i])
    }

    # Counternulls

    if (!is.null(null_values)) {
      counternull <- vapply(
        to_distance(null_values), counternull_bounded, numeric(1), x = x
      )
      counternull_list[[i]] <- cdist_counternull_matrix(
        null_values = null_values,
        counternull = to_values(counternull),
        i = i
      )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    d <- grid_bounded(x, n_values)
    log_p <- log_p_bounded(c(d, to_distance(extra)), x)

    # The peak above the jump has no area. It must not be used for the AUCC as
    # the next value can be equal to it after rounding.
    on_grid <- c(d > 0 | x >= 0, rep(FALSE, length(extra)))

    res_list[[i]] <- cbind(
      c(to_values(d), extra), NA, NA, exp(log_p), NA, i, -log_p / log(2), on_grid
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      limits <- vapply(c(FALSE, TRUE), function(upper) {
        vapply(log1p(-conf_level), root_bounded, numeric(1), x = x, upper = upper)
      }, numeric(length(conf_level)))
      # A reflected interval has its limits in the reverse order
      limits <- matrix(limits, ncol = 2)
      if (side < 0) limits <- limits[, 2:1]

      conf_list[[i]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = to_values(limits),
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

  c(frames, list(point_est = empty_point_est_frame(length(estimate))))
}
