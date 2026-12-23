# Confidence distributions of the relative effect P(X < Y) + P(X = Y) / 2.

# Estimate, its standard error with the degrees of freedom of the
# Brunner-Munzel test and the sample size `n` for which the interval of the C2
# test is Wilson's interval.
relative_effect <- function(x, y) {
  # Products of integers can overflow
  nx <- as.numeric(length(x))
  ny <- as.numeric(length(y))
  in_x <- seq_len(nx)

  # Number of values of the other group below each value
  below <- rank(c(x, y)) - c(rank(x), rank(y))
  below_x <- below[in_x]
  below_y <- below[-in_x]
  estimate <- mean(below_y) / nx

  # Brunner & Munzel (2000)
  parts <- c(stats::var(below_x) / ny^2 / nx, stats::var(below_y) / nx^2 / ny)
  df <- sum(parts)^2 / sum(parts^2 / (c(nx, ny) - 1))

  # Unbiased variance (Brunner & Konietschke 2025). `ties` is the proportion of
  # pairs with equal values.
  extent <- function(v) {
    mean(rank(v, ties.method = "max")[in_x] - rank(v, ties.method = "min")[in_x])
  }
  ties <- (extent(c(x, y)) - extent(x)) / ny
  squares <- sum((below_x - mean(below_x))^2) + sum((below_y - mean(below_y))^2)
  variance <- (squares - nx * ny * (estimate * (1 - estimate) - ties / 4)) /
    (nx * (nx - 1) * ny * (ny - 1))

  # Schueuerhuis et al. (2025): variance as a fraction of estimate * (1 -
  # estimate). If the estimated variance is 0, use its upper bound.
  n <- if (squares == 0) min(nx, ny) else estimate * (1 - estimate) / variance

  list(estimate = estimate, stderr = sqrt(sum(parts)), df = df, n = n)
}

# Normal distribution on the logit scale. The standard error is on the original
# scale.
cdist_logit <- function(estimate, stderr, null_values, ...) {
  centre <- qlogis(estimate)
  scale <- stderr / (estimate * (1 - estimate))
  res <- cdist_location_scale(
    estimate = centre, stderr = scale,
    null_values = if (!is.null(null_values)) qlogis(null_values), ...
  )

  # Density on the original scale
  res$res_frame$conf_dens <- res$res_frame$conf_dens / stats::dlogis(res$res_frame$values)
  res$res_frame$values <- plogis(res$res_frame$values)
  limits <- c("lwr", "upr")
  if (!is.null(res$conf_frame)) {
    res$conf_frame[limits] <- lapply(res$conf_frame[limits], plogis)
  }
  if (!is.null(null_values)) {
    res$counternull_frame$null_value <- null_values
    res$counternull_frame$counternull <- plogis(res$counternull_frame$counternull)
  }

  density <- function(x) dnorm(qlogis(x), centre, scale) / (x * (1 - x))
  res$point_est$est_median <- estimate
  res$point_est$est_mean <- integrate(
    function(z) plogis(centre + scale * z) * dnorm(z), -Inf, Inf, rel.tol = 1e-10
  )$value
  res$point_est$est_mode <- point_est_mode(res$res_frame, 1, density)
  res
}
