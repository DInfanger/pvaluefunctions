# Confidence distributions for variances.

cdist_var <- function(
  estimate = NULL,
  n = NULL,
  n_values = NULL,
  conf_level = NULL,
  null_values = NULL,
  alternative = NULL,
  markers = FALSE
) {
  eps <- 1e-10
  grid <- prob_grid(n_values, eps = eps)

  df <- (n - 1)

  res_list <- list()

  conf_list <- list()

  counternull_list <- list()

  for (i in seq_along(estimate)) {
    # Map the logit-uniform probability grid through the chi-squared quantile
    # function using each half's exact tail probability so right-skewed
    # variance distributions (small n) retain dense bulk coverage.
    chisq_grid <- ifelse(
      grid$is_lower,
      qchisq(grid$p_tail, df = df[i], lower.tail = FALSE),
      qchisq(grid$p_tail, df = df[i], lower.tail = TRUE)
    )

    # Counternulls: equate the smaller tail on the log scale so extreme null
    # values never underflow to 0 or overflow to Inf.

    if (!is.null(null_values)) {
      chisq_null <- df[i] * estimate[i] / null_values
      is_lower_null <- pchisq(chisq_null, df = df[i], lower.tail = FALSE) <= 0.5

      chisq_cn <- ifelse(
        is_lower_null,
        qchisq(
          pchisq(chisq_null, df = df[i], lower.tail = FALSE, log.p = TRUE),
          df = df[i],
          lower.tail = TRUE,
          log.p = TRUE
        ),
        qchisq(
          pchisq(chisq_null, df = df[i], lower.tail = TRUE, log.p = TRUE),
          df = df[i],
          lower.tail = FALSE,
          log.p = TRUE
        )
      )

      counternull_list[[length(counternull_list) + 1]] <-
        cdist_counternull_matrix(
          null_values = null_values,
          counternull = estimate[i] * df[i] / chisq_cn,
          i = i
        )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    x_calc <- c(estimate[i], estimate[i] * df[i] / chisq_grid, extra)

    chisq_calc <- df[i] * estimate[i] / x_calc

    # Compute lower and upper tails directly to avoid cancellation near 0 and 1
    cdf_lower <- pchisq(chisq_calc, df = df[i], lower.tail = FALSE)
    log_tail <- pmin(
      pchisq(chisq_calc, df = df[i], log.p = TRUE),
      pchisq(chisq_calc, df = df[i], lower.tail = FALSE, log.p = TRUE)
    )

    res_list[[length(res_list) + 1]] <- cdist_res_matrix(
      x = x_calc,
      cdf = cdf_lower,
      dens = dchisq(chisq_calc, df = df[i]) * ((df[i] * estimate[i]) / x_calc^2),
      i = i,
      log_tail = log_tail,
      n_extra = length(extra)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      tail <- limit_tail(conf_level, alternative)

      conf_list[[length(conf_list) + 1]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = (estimate[i] * df[i]) /
          c(qchisq(tail, df[i], lower.tail = FALSE), qchisq(tail, df[i])),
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

  # The mean of the scaled inverse chi-squared distribution only exists for
  # df > 2
  point_est_frame$est_mean <- ifelse(
    df > 2,
    estimate * df / (df - 2),
    NA_real_
  )
  point_est_frame$est_median <- estimate * df / qchisq(0.5, df = df)
  point_est_frame$est_mode <- exp((log(estimate) + log(df)) - (log(2 + df)))

  c(frames, list(point_est = point_est_frame))
}
