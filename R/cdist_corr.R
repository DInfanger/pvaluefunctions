# Confidence distributions for correlation coefficients.

# Internal helper: power series of the Gauss hypergeometric function, summed
# backwards (Horner). The number of terms is set by the largest x.
hyperg_series <- function(a, b, c, x) {
  top <- max(x)
  term <- total <- 1
  last <- 0
  while (abs(term) > 1e-17 * abs(total) && last < 20000) {
    term <- term * (a + last) * (b + last) / ((c + last) * (last + 1)) * top
    total <- total + term
    last <- last + 1
  }
  result <- 1
  for (k in last:0) {
    result <- 1 + (a + k) * (b + k) / ((c + k) * (k + 1)) * x * result
  }
  result
}

# Internal helper: Gauss hypergeometric function for 0 <= x < 1 and c > a + b.
# The series converges slowly near x = 1 if c is small. It is then reflected to
# 1 - x (Abramowitz & Stegun 15.3.6), which is undefined if c - a - b is an
# integer (half-integer sample sizes): use the mean of two neighbours there.
hyperg_2f1 <- function(a, b, c, x) {
  reflected <- function(x, c) {
    d <- c - a - b
    gamma(c) * (
      gamma(d) / (gamma(c - a) * gamma(c - b)) *
        hyperg_series(a, b, 1 - d, 1 - x) +
        (1 - x)^d * gamma(-d) / (gamma(a) * gamma(b)) *
          hyperg_series(c - a, c - b, 1 + d, 1 - x)
    )
  }
  far <- x > 0.5 & c <= 7
  result <- x
  if (!all(far)) result[!far] <- hyperg_series(a, b, c, x[!far])
  if (any(far)) {
    excess <- c - a - b
    shift <- if (abs(excess - round(excess)) < 1e-5) 2e-5 else 0
    result[far] <- (reflected(x[far], c - shift) + reflected(x[far], c + shift)) / 2
  }
  result
}

cdist_corr <- function(
  estimate = NULL,
  stderr = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL,
  markers = FALSE
) {
  eps <- 1e-10
  grid <- prob_grid(n_values, eps = eps)
  q_tail <- qnorm(grid$p_tail)
  z_grid <- ifelse(grid$is_lower, q_tail, -q_tail)

  res_list <- list()

  conf_list <- list()

  counternull_list <- list()

  for (i in seq_along(estimate)) {
    # Map the logit-uniform probability grid through Fisher's z transform so
    # narrow correlation distributions (large n or |r| close to 1) keep dense
    # grid coverage around the estimate.
    x_grid <- tanh(atanh(estimate[i]) + z_grid * stderr[i])

    # Counternulls

    if (!is.null(null_values)) {
      counternull_list[[length(counternull_list) + 1]] <-
        cdist_counternull_matrix(
          null_values = null_values,
          counternull = tanh(2 * atanh(estimate[i]) - atanh(null_values)),
          i = i
        )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    extra <- extra[abs(extra) < 1]
    x_grid <- x_grid[abs(x_grid) < 1]
    x_calc <- c(estimate[i], x_grid, extra)

    z_calc <- (1 / stderr[i]) * (atanh(estimate[i]) - atanh(x_calc))

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = pnorm(-z_calc),
      dens = dnorm(z_calc) / (stderr[i] * (1 - x_calc^2)),
      i = i,
      log_tail = pnorm(-abs(z_calc), log.p = TRUE),
      n_extra = length(extra)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      lower <- qnorm(limit_tail(conf_level, alternative))

      conf_list[[length(conf_list) + 1]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = tanh(c(lower, -lower) * stderr[i] + atanh(estimate[i])),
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

  # The mean is E[tanh(Z)] with Z ~ N(atanh(estimate), stderr). Integrating
  # over +-10 standard errors on Fisher's z scale cannot miss the peak of the
  # density, unlike integrating over (-1, 1) for small standard errors.
  mean_fun <- function(estimate, stderr) {
    centre <- atanh(estimate)
    integrate(
      function(z) tanh(z) * dnorm(z, mean = centre, sd = stderr),
      lower = centre - 10 * stderr,
      upper = centre + 10 * stderr,
      rel.tol = 1e-10
    )$value
  }

  # Fisher's z is symmetric around atanh(estimate), so the median is the
  # estimate
  point_est_frame$est_median <- estimate

  for (i in seq_along(estimate)) {
    point_est_frame$est_mean[i] <- mean_fun(estimate[i], stderr[i])
    point_est_frame$est_mode[i] <- point_est_mode(
      frames$res_frame, i,
      function(x) {
        z <- (atanh(x) - atanh(estimate[i])) / stderr[i]
        dnorm(z) / (stderr[i] * (1 - x^2))
      }
    )
  }

  c(frames, list(point_est = point_est_frame))
}

cdist_corr_exact <- function(
  estimate = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL,
  markers = FALSE
) {
  # Define function for the exact density (see Taraldsen 2020)
  # The prefactor is computed on the log scale because gamma() overflows to Inf
  # for n > 172, which would result in NaN
  log_density <- function(rho, r, n) {
    nu <- (n - 1)

    log_prefactor <- log(nu) +
      log(nu - 1) +
      lgamma(nu - 1) -
      log(sqrt(2 * pi)) -
      lgamma(nu + (1 / 2)) +
      ((nu - 1) / 2) * log1p(-r^2) +
      ((nu - 2) / 2) * log1p(-rho^2) +
      ((1 - 2 * nu) / 2) * log1p(-r * rho)

    log_prefactor + log_hypergeom(rho, r, n)
  }

  # Separate the smooth hypergeometric factor from the powers that change
  # rapidly near the endpoints of the parameter space.
  log_hypergeom <- function(rho, r, n) {
    log(hyperg_2f1(-1 / 2, 3 / 2, n - 0.5, (1 + r * rho) / 2))
  }

  conf_dens_corr <- function(rho, r, n) {
    exp(log_density(rho, r, n))
  }

  # Tail probabilities P(rho < z) (the cdf) or P(rho > z) by numerical
  # integration of the pdf. The integration error can push the result
  # slightly outside of [0, 1], which gives negative p-values.
  tail_prob <- function(z, r, n, upper = FALSE) {
    probs <- vapply(
      z,
      function(z) {
        integrate_around_peak(
          conf_dens_corr,
          lower = if (upper) z else -1,
          upper = if (upper) 1 else z,
          r = r,
          n = n
        )
      },
      double(1L)
    )
    pmin(pmax(probs, 0), 1)
  }

  # For large n and |r| close to 1, the density is so narrow that integrate()
  # can miss its peak entirely and return 0 for the whole range. Splitting
  # the range at points around the peak (approximate standard deviations on
  # the correlation scale) avoids that. Setting abs.tol = 0 with a tight
  # rel.tol forces subdivision in extreme tails rather than stopping early
  # once the error drops below the default absolute tolerance (~1.2e-4).
  # Pieces far in the tails can trigger "roundoff error"; their (tiny)
  # estimates are kept via stop.on.error = FALSE.
  integrate_around_peak <- function(
    f,
    lower,
    upper,
    r,
    n,
    rel.tol = 1e-10,
    abs.tol = 0,
    ...
  ) {
    if (lower >= upper) {
      return(0)
    }

    spread <- (1 - r^2) / sqrt(n - 3)
    # Near either boundary, even the tail beyond ten standard deviations
    # can be concentrated at one end of a very wide interval. Subdivide it
    # geometrically so the quadrature samples every order of magnitude.
    extent <- max(abs(c(lower, upper) - r))
    steps <- max(0, ceiling(log(extent / (10 * spread), base = 4)))
    offsets <- c(3, 10 * 4^seq.int(0, steps))
    breaks <- r + c(-rev(offsets), 0, offsets) * spread
    points <- c(lower, breaks[breaks > lower & breaks < upper], upper)

    sum(vapply(
      seq_len(length(points) - 1L),
      function(k) {
        piece <- integrate(
          f,
          lower = points[k],
          upper = points[k + 1L],
          r = r,
          n = n,
          subdivisions = 1000L,
          rel.tol = rel.tol,
          abs.tol = abs.tol,
          stop.on.error = FALSE,
          ...
        )
        # Ignore representational roundoff only on negligible pieces.
        if (piece$message != "OK" && piece$abs.error > 1e-8) {
          cli::cli_warn("Pearson integration: {piece$message}")
        }
        piece$value
      },
      double(1L)
    ))
  }

  # Evaluate CDF and smaller tail probability incrementally over all grid points.
  # Points at or below `r` accumulate from -1 upward; points above `r`
  # accumulate from 1 downward. This preserves full precision in both tails
  # and avoids redundant overlapping integrations.
  grid_cdf_and_tail <- function(x_calc, r, n) {
    ux <- sort(unique(x_calc))
    cdf_u <- numeric(length(ux))
    p_one_u <- numeric(length(ux))

    lo_idx <- which(ux <= r)
    if (length(lo_idx) > 0L) {
      lo_bounds <- c(-1, ux[lo_idx])
      lo_inc <- vapply(
        seq_along(lo_idx),
        function(k) {
          integrate_around_peak(
            conf_dens_corr,
            lower = lo_bounds[k],
            upper = lo_bounds[k + 1L],
            r = r,
            n = n
          )
        },
        double(1L)
      )
      lo_cdf <- pmin(pmax(cumsum(lo_inc), 0), 1)
      cdf_u[lo_idx] <- lo_cdf
      p_one_u[lo_idx] <- ifelse(lo_cdf <= 0.5, lo_cdf, 1 - lo_cdf)
    }

    hi_idx <- which(ux > r)
    if (length(hi_idx) > 0L) {
      hi_bounds <- c(ux[hi_idx], 1)
      hi_inc <- vapply(
        seq_along(hi_idx),
        function(k) {
          integrate_around_peak(
            conf_dens_corr,
            lower = hi_bounds[k],
            upper = hi_bounds[k + 1L],
            r = r,
            n = n
          )
        },
        double(1L)
      )
      hi_upper <- pmin(pmax(rev(cumsum(rev(hi_inc))), 0), 1)
      cdf_u[hi_idx] <- pmax(1 - hi_upper, 0)
      p_one_u[hi_idx] <- ifelse(hi_upper <= 0.5, hi_upper, 1 - hi_upper)
    }

    idx <- match(x_calc, ux)
    list(cdf = cdf_u[idx], p_one = p_one_u[idx])
  }

  # Function to find confidence intervals based on direct lower/upper tail
  # probabilities so extreme confidence levels avoid 1 - prob cancellation.
  find_ci <- function(conf_level, r, n, alternative) {
    alpha_tail <- limit_tail(conf_level, alternative)

    lwr <- uniroot(
      function(z) tail_prob(z, r = r, n = n, upper = FALSE) - alpha_tail,
      interval = c(-1, 1),
      tol = 1e-12,
      maxiter = 2000
    )$root

    upr <- uniroot(
      function(z) tail_prob(z, r = r, n = n, upper = TRUE) - alpha_tail,
      interval = c(-1, 1),
      tol = 1e-12,
      maxiter = 2000
    )$root

    c(lwr, upr)
  }

  # In remote tails, integrate relative to the density at the endpoint z.
  # A local decay length based on the log-density slope concentrates the
  # quadrature nodes near z. The change of variable t = u / (1 - u) also
  # covers the entire remaining distance to the support boundary.
  log_tail_prob <- function(z, r, n, upper) {
    if (abs(z) == 1) return(if (upper == (z == 1)) -Inf else 0)
    prob <- tail_prob(z, r, n, upper)
    if (prob > 1e-250) return(log(prob))

    direction <- if (upper) 1 else -1
    width <- (1 - z^2) * (1 - r * z) / ((n - 3) * abs(z - r))
    distance <- 1 - direction * z
    offset <- log_density(z, r, n)
    # Work with displacements before adding them to z. Near |z| = 1,
    # rounding rho first loses digits in 1 - rho^2 and stalls quadrature.
    base_log <- log_hypergeom(z, r, n)
    scaled <- function(u) {
      delta <- direction * width * u / (1 - u)
      log_ratio <- (n - 3) / 2 *
        (log1p(-delta / (1 - z)) + log1p(delta / (1 + z))) +
        (1.5 - n) * log1p(-r * delta / (1 - r * z)) +
        log_hypergeom(z + delta, r, n) - base_log
      exp(log_ratio) / (1 - u)^2
    }
    mass <- integrate(
      scaled, 0, distance / (width + distance), rel.tol = 1e-9
    )$value
    offset + log(width) + log(mass)
  }

  # Only remote points require a second, rescaled integration.
  grid_log_tail <- function(x, p_one, r, n) {
    small <- which(p_one <= 1e-250)
    result <- log(p_one)
    result[small] <- vapply(small, function(k) {
      log_tail_prob(x[k], r, n, upper = x[k] > r)
    }, numeric(1))
    result
  }

  # Function to find counternull values.
  # The counternull is the value for which P(rho > x) = P(rho < null value).
  # Solving on the log-probability scale keeps relative accuracy even when
  # tail probabilities are far below machine epsilon (e.g. 1e-100).
  find_counternulls <- function(null_values, r, n) {
    if (null_values <= -1) {
      return(1)
    }
    if (null_values >= 1) {
      return(-1)
    }

    # The distribution is symmetric when the observed correlation is zero.
    if (r == 0) return(-null_values)

    upper <- tail_prob(null_values, r, n) > 0.5
    target <- log_tail_prob(null_values, r, n, upper)
    zero_fun <- function(x) {
      # Only the exact support boundary has log probability -Inf. A finite
      # bracket keeps uniroot's interpolation well defined at that endpoint.
      pmax(log_tail_prob(x, r, n, !upper), target - 1000) - target
    }

    # At a counternull very close to one, even a 1e-12 change in the
    # coefficient can change the tail probability by several orders.
    uniroot(
      zero_fun,
      interval = c(-1, 1),
      tol = .Machine$double.eps,
      maxiter = 2000
    )$root
  }

  eps <- 1e-10
  grid <- prob_grid(n_values, eps = eps)
  q_tail <- qnorm(grid$p_tail)
  z_grid <- ifelse(grid$is_lower, q_tail, -q_tail)

  res_list <- list()

  conf_list <- list()

  counternull_list <- list()

  for (i in seq_along(estimate)) {
    # Use Fisher's z approximate quantiles to concentrate grid points around
    # the distribution peak even for large n or |r| close to 1.
    se_approx <- 1 / sqrt(n[i] - 3)
    x_grid <- tanh(atanh(estimate[i]) + z_grid * se_approx)

    # Counternulls

    if (!is.null(null_values)) {
      counternulls_tmp <- vapply(
        null_values,
        find_counternulls,
        r = estimate[i],
        n = n[i],
        FUN.VALUE = double(1L)
      )

      counternull_list[[length(counternull_list) + 1]] <-
        cdist_counternull_matrix(
          null_values = null_values,
          counternull = counternulls_tmp,
          i = i
        )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    extra <- extra[abs(extra) < 1]
    x_grid <- x_grid[abs(x_grid) < 1]
    x_calc <- c(estimate[i], x_grid, extra)

    grid_probs <- grid_cdf_and_tail(x_calc, r = estimate[i], n = n[i])

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = grid_probs$cdf,
      dens = conf_dens_corr(x_calc, r = estimate[i], n = n[i]),
      i = i,
      log_tail = grid_log_tail(x_calc, grid_probs$p_one, estimate[i], n[i]),
      n_extra = length(extra)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      limits_tmp <- vapply(
        conf_level,
        FUN = find_ci,
        r = estimate[i],
        n = n[i],
        alternative = alternative,
        FUN.VALUE = double(2L)
      )

      conf_list[[length(conf_list) + 1]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = c(limits_tmp[1, ], limits_tmp[2, ]),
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

  # The mean is obtained by numerical integration
  mean_fun <- function(r, n) {
    int_fun <- function(rho, r, n) {
      rho * conf_dens_corr(rho = rho, r = r, n = n)
    }
    integrate_around_peak(
      int_fun,
      lower = -1,
      upper = 1,
      r = r,
      n = n,
      rel.tol = 1e-10
    )
  }

  # The median is found by numerical root-finding using the cdf
  median_fun <- function(r, n) {
    zero_fun <- function(x, r, n) {
      tail_prob(x, r = r, n = n) - (1 / 2)
    }
    uniroot(zero_fun, r = r, n = n, interval = c(-1, 1), tol = 1e-12)$root
  }

  # Find the root of the derivative of the pdf numerically.
  # The strictly positive prefactor is dropped unconditionally: it does not
  # change the roots, avoids underflow/overflow for large n, and stays finite
  # across the entire closed interval [-1, 1] because |r| < 1 keeps
  # (1 + r * rho) / 2 strictly inside (0, 1).
  mode_fun <- function(r, n) {
    nu <- (n - 1)
    gamma_ratio_1 <- exp(lgamma(nu - 1) - lgamma(1 / 2 + nu))
    gamma_ratio_2 <- exp(lgamma(nu - 1) - lgamma(3 / 2 + nu))

    pdf_deriv_core <- function(rho) {
      -(4 *
        (2 * (nu - 2) * rho + r * (1 - 2 * nu + 3 * rho^2)) *
        hyperg_2f1(-1 / 2, 3 / 2, 1 / 2 + nu, 1 / 2 * (1 + r * rho)) *
        gamma_ratio_1 +
        3 *
          r *
          (r * rho - 1) *
          (rho^2 - 1) *
          hyperg_2f1(1 / 2, 5 / 2, 3 / 2 + nu, 1 / 2 * (1 + rho * r)) *
          gamma_ratio_2)
    }

    uniroot(
      pdf_deriv_core,
      lower = -1,
      upper = 1,
      tol = 1e-12,
      maxiter = 2000
    )$root
  }

  for (i in seq_along(estimate)) {
    point_est_frame$est_mean[i] <- mean_fun(r = estimate[i], n = n[i])
    point_est_frame$est_median[i] <- median_fun(r = estimate[i], n = n[i])
    point_est_frame$est_mode[i] <- mode_fun(r = estimate[i], n = n[i])
  }

  c(frames, list(point_est = point_est_frame))
}
