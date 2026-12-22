# Confidence distribution for Cohen's d of one sample or two independent groups.
#
# The t-statistic d * f, f = 1 / sqrt(sum(1 / n)) over the groups, follows a
# noncentral t-distribution with noncentrality delta * f. The confidence distribution
# P(T >= d * f | delta) is therefore the distribution function of d * S + Z / f
# with Z ~ N(0, 1) and S^2 ~ chi-squared(df) / df. Its tails and density are
# integrals of pnorm() and dnorm() over S. Base R's pt(ncp = ) is not used: it is
# inaccurate in the tails and approximate for a noncentrality above 37.6.

# Log of the lower tail, upper tail or density at each value of delta.
log_cohensd <- function(delta, d, f, df, what = c("lower", "upper", "density")) {
  what <- match.arg(what)
  mills <- function(u) exp(dnorm(u, log = TRUE) - pnorm(u, log.p = TRUE))
  kernel <- switch(
    what,
    lower = list(
      log = function(u) pnorm(u, log.p = TRUE),
      slope = mills,
      curvature = function(u) mills(u) * (mills(u) + u)
    ),
    upper = list(
      log = function(u) pnorm(-u, log.p = TRUE),
      slope = function(u) -mills(-u),
      curvature = function(u) mills(-u) * (mills(-u) - u)
    ),
    density = list(
      log = function(u) dnorm(u, log = TRUE) + log(f),
      slope = function(u) -u,
      curvature = function(u) 1
    )
  )
  shifted <- function(y) f * (delta - d * exp(y))

  # Log-integrand over y = log(S), which has a single peak. The normalising
  # constant is taken from dgamma(), which stays accurate for large df.
  log_const <- log(df) + dgamma(df / 2, df / 2, log = TRUE)
  integrand <- function(y) {
    log_const + df * (y - expm1(2 * y) / 2) + kernel$log(shifted(y))
  }

  # The peak lies near that of the density, which has a closed form, or between
  # it and 0. It only places the nodes, so bisection needs few steps.
  b <- f^2 * d * delta
  s <- sqrt(b^2 + 4 * df * (df + f^2 * d^2))
  s <- ifelse(b > 0, (b + s) / (2 * (df + f^2 * d^2)), 2 * df / (s - b))
  low <- pmin(log(s), 0) - 3
  high <- pmax(log(s), 0) + 3
  for (step in 1:40) {
    y <- (low + high) / 2
    rising <- df * -expm1(2 * y) - f * d * exp(y) * kernel$slope(shifted(y)) > 0
    low <- ifelse(rising, y, low)
    high <- ifelse(rising, high, y)
  }
  curvature <- pmin(pmax(kernel$curvature(shifted(y)), 0), 1)
  width <- 1 / sqrt(df * (1 + exp(2 * y)) + (f * d * exp(y))^2 * curvature)

  # Trapezoidal rule after a sinh substitution, relative to the peak.
  h <- 0.1
  peak <- integrand(y)
  total <- 0
  for (v in seq(-6, 6, by = h)) {
    total <- total + exp(integrand(y + width * sinh(v)) - peak) * cosh(v)
  }
  peak + log(total * h * width)
}

# Value of delta with the given log tail probability.
quantile_cohensd <- function(log_p, d, f, df, upper) {
  what <- if (upper) "upper" else "lower"
  side <- if (upper) 1 else -1
  # Standardised distance from d of the quantile of a normal approximation
  sd <- sqrt(1 / f^2 + d^2 / (2 * df))
  guess <- d - side * qnorm(log_p, log.p = TRUE) * sd
  uniroot(
    function(delta) log_cohensd(delta, d, f, df, what) - log_p,
    interval = guess + c(-1, 1) * sd,
    extendInt = if (upper) "downX" else "upX",
    tol = 1e-12 * max(sd, abs(guess)),
    maxiter = 2000
  )$root
}

cdist_cohensd <- function(
  estimate,
  n,
  n_values,
  conf_level,
  null_values,
  alternative,
  markers = FALSE
) {
  # One column per estimate with the size of the sample or of both groups
  sizes <- matrix(n, ncol = length(estimate))
  f <- 1 / sqrt(colSums(1 / sizes))
  df <- colSums(sizes) - nrow(sizes)

  eps <- 1e-10
  grid <- prob_grid(n_values, eps = eps)
  z_grid <- qnorm(grid$p_tail) / qnorm(eps)

  res_list <- list()
  conf_list <- list()
  counternull_list <- list()
  point_est_frame <- empty_point_est_frame(length(estimate))

  for (i in seq_along(estimate)) {
    log_curve <- function(delta, what) {
      log_cohensd(delta, estimate[i], f[i], df[i], what)
    }
    quantiles <- function(log_p, upper) {
      vapply(
        log_p, quantile_cohensd, numeric(1),
        d = estimate[i], f = f[i], df = df[i], upper = upper
      )
    }
    centre <- quantiles(log(0.5), upper = FALSE)

    # Counternulls: equal tail probabilities on both sides, on the log scale

    if (!is.null(null_values)) {
      above <- null_values > centre
      target <- ifelse(
        above, log_curve(null_values, "upper"), log_curve(null_values, "lower")
      )
      counternull <- numeric(length(null_values))
      counternull[above] <- quantiles(target[above], upper = FALSE)
      counternull[!above] <- quantiles(target[!above], upper = TRUE)

      counternull_list[[i]] <- cdist_counternull_matrix(
        null_values = null_values,
        counternull = counternull,
        i = i
      )
    }

    # Stretch normal quantiles on either side of the median to the exact ends
    ends <- c(quantiles(log(eps), FALSE), quantiles(log(eps), TRUE))
    x_grid <- centre + z_grid * (ifelse(grid$is_lower, ends[1], ends[2]) - centre)

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    x_calc <- c(estimate[i], x_grid, extra)
    log_lower <- log_curve(x_calc, "lower")
    log_upper <- log_curve(x_calc, "upper")

    res_list[[i]] <- cdist_res_matrix(
      x = x_calc,
      cdf = exp(log_lower),
      dens = exp(log_curve(x_calc, "density")),
      i = i,
      log_tail = pmin(log_lower, log_upper),
      n_extra = length(extra)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      log_tail <- log(limit_tail(conf_level, alternative))

      conf_list[[i]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = c(quantiles(log_tail, FALSE), quantiles(log_tail, TRUE)),
        i = i
      )
    }

    # The mean is d * E[S]
    point_est_frame$est_mean[i] <- estimate[i] * sqrt(2 / df[i]) *
      exp(lgamma((df[i] + 1) / 2) - lgamma(df[i] / 2))
    point_est_frame$est_median[i] <- centre
    point_est_frame$est_mode[i] <- point_est_mode(
      as.data.frame(list(
        values = x_calc, conf_dens = res_list[[i]][, 3], variable = i
      )),
      i,
      function(x) exp(log_curve(x, "density"))
    )
  }

  frames <- assemble_cdist_frames(
    res_list = res_list,
    conf_list = conf_list,
    counternull_list = counternull_list,
    conf_level = conf_level,
    null_values = null_values
  )

  c(frames, list(point_est = point_est_frame))
}
