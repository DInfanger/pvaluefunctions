# Confidence distributions for correlation coefficients.

cdist_corr <- function(
  estimate = NULL,
  stderr = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL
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

    x_calc <- c(
      estimate[i],
      null_values,
      x_grid
    )
    x_calc <- x_calc[abs(x_calc) < 1]

    z_calc <- (1 / stderr[i]) * (atanh(estimate[i]) - atanh(x_calc))

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = pnorm(-z_calc),
      dens = dnorm(z_calc) / (stderr[i] * (1 - x_calc^2)),
      i = i,
      p_one = pnorm(-abs(z_calc))
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      quants_tmp <- conf_limit_probs(conf_level, alternative)

      conf_list[[length(conf_list) + 1]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = tanh(qnorm(quants_tmp) * stderr[i] + atanh(estimate[i])),
        i = i
      )
    }

    # Counternulls

    if (!is.null(null_values)) {
      counternull_list[[length(counternull_list) + 1]] <-
        cdist_counternull_matrix(
          null_values = null_values,
          counternull = tanh(2 * atanh(estimate[i]) - atanh(null_values)),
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
    point_est_frame$est_mode[i] <- point_est_mode(frames$res_frame, i)
  }

  c(frames, list(point_est = point_est_frame))
}

cdist_corr_exact <- function(
  estimate = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL
) {
  # Define function for the exact density (see Taraldsen 2020)
  # The prefactor is computed on the log scale because gamma() overflows to Inf
  # for n > 172, which would result in NaN
  conf_dens_corr <- function(rho, r, n) {
    nu <- (n - 1)

    log_prefactor <- log(nu) +
      log(nu - 1) +
      lgamma(nu - 1) -
      log(sqrt(2 * pi)) -
      lgamma(nu + (1 / 2)) +
      ((nu - 1) / 2) * log1p(-r^2) +
      ((nu - 2) / 2) * log1p(-rho^2) +
      ((1 - 2 * nu) / 2) * log1p(-r * rho)

    exp(log_prefactor) *
      gsl::hyperg_2F1(
        -1 / 2,
        3 / 2,
        nu + (1 / 2),
        (1 + r * rho) / 2,
        strict = FALSE
      )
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
    breaks <- r + c(-10, -3, 0, 3, 10) * spread
    points <- c(lower, breaks[breaks > lower & breaks < upper], upper)

    sum(vapply(
      seq_len(length(points) - 1L),
      function(k) {
        integrate(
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
        )$value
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
    quants_tmp <- conf_limit_probs(conf_level, alternative)
    # Lower tail probability equals the upper tail probability for both
    # two-sided and one-sided limits because both intervals are symmetric in p
    alpha_tail <- quants_tmp[1]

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

    tiny <- .Machine$double.xmin
    safe_log <- function(p) log(pmax(p, tiny))

    lower_tail_null <- tail_prob(null_values, r = r, n = n)

    if (lower_tail_null <= 1 / 2) {
      if (lower_tail_null <= tiny) {
        return(1)
      }
      log_target <- log(lower_tail_null)
      zero_fun <- function(x) {
        safe_log(tail_prob(x, r = r, n = n, upper = TRUE)) - log_target
      }
    } else {
      upper_tail_null <- tail_prob(null_values, r = r, n = n, upper = TRUE)
      if (upper_tail_null <= tiny) {
        return(-1)
      }
      log_target <- log(upper_tail_null)
      zero_fun <- function(x) {
        safe_log(tail_prob(x, r = r, n = n, upper = FALSE)) - log_target
      }
    }

    uniroot(
      zero_fun,
      interval = c(-1, 1),
      tol = 1e-12,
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

    x_calc <- c(
      estimate[i],
      null_values,
      x_grid
    )
    x_calc <- x_calc[abs(x_calc) < 1]

    grid_probs <- grid_cdf_and_tail(x_calc, r = estimate[i], n = n[i])

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = grid_probs$cdf,
      dens = conf_dens_corr(x_calc, r = estimate[i], n = n[i]),
      i = i,
      p_one = grid_probs$p_one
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
        gsl::hyperg_2F1(
          -1 / 2,
          3 / 2,
          1 / 2 + nu,
          1 / 2 * (1 + r * rho),
          strict = FALSE
        ) *
        gamma_ratio_1 +
        3 *
          r *
          (r * rho - 1) *
          (rho^2 - 1) *
          gsl::hyperg_2F1(
            1 / 2,
            5 / 2,
            3 / 2 + nu,
            1 / 2 * (1 + rho * r),
            strict = FALSE
          ) *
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
