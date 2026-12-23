# Confidence distribution of the ratio of two Poisson rates (Cunen & Hjort 2015).
#
# Given the totals z, the events of the first group follow independent binomial
# distributions with odds r * exp(phi), r = ratio of the exposures and phi = log
# rate ratio. Their sum B has probabilities proportional to w_b * exp(b * phi),
# an exponential family. The confidence distribution at phi is
# P(B > b) + P(B = b) / 2 for the observed sum b.

# Everything about one study or a set of pooled studies that does not depend on
# the rate ratio. The weights are taken from the distribution of B at phi0, where
# its mean is close to b: `down` and `up` are the probabilities of b - 1, b - 2,
# ... and b + 1, b + 2, ... relative to the probability of b.
rateratio_model <- function(events, exposure) {
  used <- rowSums(events) > 0
  z <- rowSums(events)[used]
  r <- (exposure[, 1] / exposure[, 2])[used]
  b <- sum(events[used, 1])

  # Without events in the first group, phi would be minus infinity
  target <- max(b, 0.5)
  start <- log(target / (sum(z) - target)) - log(range(r))
  phi0 <- if (diff(start) == 0) start[1] else uniroot(
    function(phi) sum(z * plogis(log(r) + phi)) - target,
    interval = sort(start), tol = 1e-12, extendInt = "upX"
  )$root

  dist <- list(from = 0, prob = 1)
  for (j in seq_along(z)) {
    dist <- add_binomial(dist, z[j], plogis(log(r[j]) + phi0))
  }
  at <- b - dist$from + 1
  prob <- dist$prob / dist$prob[at]

  list(
    estimate = if (b == 0) 0 else exp(phi0),
    b = b, z = z, r = r, phi0 = phi0,
    log_prob = log(dist$prob[at]),
    down = rev(prob[seq_len(at - 1)]),
    up = prob[-seq_len(at)]
  )
}

# Distribution of the sum of a variable and an independent binomial variable.
# Probabilities too small to matter are dropped on both sides. Only positive
# numbers are added, so that small probabilities keep their relative accuracy.
add_binomial <- function(dist, size, prob) {
  tiny <- 1e-40
  range <- c(
    qbinom(tiny, size, prob), qbinom(tiny, size, prob, lower.tail = FALSE)
  )
  k <- seq(range[1], range[2])
  p <- dbinom(k, size, prob)
  short <- if (length(p) < length(dist$prob)) p else dist$prob
  long <- if (length(p) < length(dist$prob)) dist$prob else p

  total <- numeric(length(short) + length(long) - 1)
  for (i in seq_along(short)) {
    at <- seq(i, length.out = length(long))
    total[at] <- total[at] + short[i] * long
  }
  keep <- range(which(total > tiny * max(total)))
  list(
    from = dist$from + range[1] + keep[1] - 1,
    prob = total[keep[1]:keep[2]]
  )
}

# Sum of coef[k] * x^k and of k * coef[k] * x^k, k = 1, 2, ...
power_sums <- function(coef, x) {
  total <- 0 * x
  weighted <- total
  for (k in rev(seq_along(coef))) {
    total <- x * (total + coef[k])
    weighted <- x * (weighted + k * coef[k])
  }
  list(total = total, weighted = weighted)
}

# Log of the lower tail (the confidence distribution), of the upper tail and the
# density at each value of phi. The sums only run away from b on the side of phi0
# on which their terms decrease. The other tail is the complement.
rateratio_curve <- function(phi, model) {
  # log(1 + r * exp(phi)) without overflow
  log_odds1 <- function(phi, r) {
    t <- log(r) + phi
    pmax(t, 0) + log1p(exp(-abs(t)))
  }
  log_prob <- model$log_prob
  if (model$b > 0) log_prob <- log_prob + model$b * (phi - model$phi0)
  mean_b <- 0
  for (j in seq_along(model$z)) {
    change <- log_odds1(phi, model$r[j]) - log_odds1(model$phi0, model$r[j])
    log_prob <- log_prob - model$z[j] * change
    mean_b <- mean_b + model$z[j] * plogis(log(model$r[j]) + phi)
  }

  right <- phi >= model$phi0
  x <- exp(-abs(phi - model$phi0))
  down <- power_sums(model$down, x[right])
  up <- power_sums(model$up, x[!right])
  total <- weighted <- numeric(length(phi))
  total[right] <- down$total
  total[!right] <- up$total
  weighted[right] <- down$weighted
  weighted[!right] <- up$weighted

  tail <- log_prob + log(0.5 + total)
  other <- log1p(-exp(tail))
  # The mean of B lies on the same side of b as phi of phi0, except for b = 0
  slope <- abs(mean_b - model$b) * (0.5 + total)
  if (model$b == 0) slope[!right] <- -slope[!right]
  list(
    lower = ifelse(right, other, tail),
    upper = ifelse(right, tail, other),
    log_density = log_prob + log(slope + weighted)
  )
}

# Log rate ratio with the given log tail probability. Without events in the first
# group, half of the confidence lies at a rate ratio of 0.
quantile_rateratio <- function(log_p, model, upper) {
  if (model$b == 0 && !(upper && log_p < log(0.5))) return(-Inf)
  side <- if (upper) 1 else -1
  what <- if (upper) "upper" else "lower"
  p <- plogis(log(model$r) + model$phi0)
  sd <- 1 / sqrt(sum(model$z * p * (1 - p)))
  guess <- model$phi0 - side * qnorm(log_p, log.p = TRUE) * sd
  uniroot(
    function(phi) rateratio_curve(phi, model)[[what]] - log_p,
    interval = guess + c(-1, 1) * sd,
    extendInt = if (upper) "downX" else "upX",
    tol = 1e-13 * max(1, abs(guess)),
    maxiter = 2000
  )$root
}

rateratio_quantiles <- function(log_p, model, upper) {
  exp(vapply(log_p, quantile_rateratio, numeric(1), model = model, upper = upper))
}

# Values with the same tail probability as the null values on the other side of
# the median. Missing without events in the first group or beyond the range of
# numbers.
rateratio_counternull <- function(null_values, model) {
  counternull <- rep(NA_real_, length(null_values))
  if (model$b == 0) return(counternull)
  at_null <- rateratio_curve(log(null_values), model)
  above <- at_null$upper < at_null$lower
  counternull[above] <- rateratio_quantiles(at_null$upper[above], model, FALSE)
  counternull[!above] <- rateratio_quantiles(at_null$lower[!above], model, TRUE)
  replace(counternull, counternull %in% c(0, Inf), NA_real_)
}

# Stretch normal quantiles of the log rate ratio on either side of the median to
# the exact ends. The curve starts at 0 if there are no events in the first group.
rateratio_grid <- function(model, n_values) {
  eps <- 1e-10
  upper <- rateratio_quantiles(log(eps), model, TRUE)
  if (model$b == 0) {
    scale <- mean(model$r)
    return(expm1(seq(0, log1p(upper * scale), length.out = n_values)) / scale)
  }
  grid <- prob_grid(n_values, eps = eps)
  centre <- rateratio_quantiles(log(0.5), model, FALSE)
  side <- rep(upper, length(grid$p_tail))
  side[grid$is_lower] <- rateratio_quantiles(log(eps), model, FALSE)
  centre * (side / centre)^(qnorm(grid$p_tail) / qnorm(eps))
}

# Density of the rate ratio. The limit at 0 is only positive with less than two
# events in the first group.
rateratio_density <- function(x, model) {
  at_zero <- if (model$b < 2) 0.5 * sum(model$z * model$r) else 0
  dens <- exp(rateratio_curve(log(x), model)$log_density) / x
  replace(dens, x == 0, at_zero)
}

rateratio_mode <- function(x, model) {
  curve <- data.frame(
    values = x, conf_dens = rateratio_density(x, model), variable = 1
  )
  if (rateratio_density(0, model) >= max(curve$conf_dens)) return(0)
  point_est_mode(curve, 1, function(x) rateratio_density(x, model))
}

# The mean is the integral of the upper tail over the rate ratio. It does not
# exist if there is only one event in the reference group.
rateratio_mean <- function(model) {
  reference <- sum(model$z) - model$b
  if (reference < 2) return(NA_real_)

  tryCatch({
    if (all(model$r == model$r[1])) {
      # Equal exposure ratios reduce the sum to a single binomial. The mid-p
      # distribution averages two beta distributions in probability, mapped to
      # odds and divided by the exposure ratio. Zero numerator events give a
      # point mass at zero in the first component.
      mean_odds <- (model$b / reference + (model$b + 1) / (reference - 1)) / 2
      result <- mean_odds / model$r[1]
    } else {
      result <- rateratio_pooled_mean(model)
    }
    if (!is.finite(result) || result <= 0) {
      stop("The mean is outside the numeric range.", call. = FALSE)
    }
    result
  }, error = function(err) {
    warning(
      "Could not calculate the rate ratio mean. ", conditionMessage(err),
      call. = FALSE
    )
    NA_real_
  })
}

# Integrate the model's upper tail on the log scale and return its mean on the
# original rate ratio scale. The Jacobian adds phi to the log upper tail.
rateratio_pooled_mean <- function(model) {
  log_integrand <- function(phi) rateratio_curve(phi, model)$upper + phi

  # Below the lower endpoint, the integral is bounded by exp(lower). At the
  # upper endpoint, all studies are far into their right tails, where the
  # integrand decays at least exponentially because there are two or more
  # reference events.
  log_exposure <- log(model$r)
  lower <- model$phi0 - 40
  upper <- max(model$phi0, -log_exposure) + log(sum(model$z)) + 40
  regular_breaks <- seq(lower, upper, length.out = ceiling((upper - lower) / 8) + 1)

  # Resolve narrow transitions near the estimate. Regular breaks also cover
  # distant contributions when exposure ratios differ by orders of magnitude.
  log_odds <- log_exposure + model$phi0
  information <- sum(model$z * plogis(log_odds) * plogis(-log_odds))
  width <- min(8, 10 / sqrt(information))
  local_breaks <- model$phi0 + c(-width, 0, width)
  breaks <- sort(unique(c(regular_breaks, local_breaks)))

  # Keep quadrature on a comparable scale across different exposure units.
  log_scale <- max(log_integrand(breaks))
  integrand <- function(phi) exp(log_integrand(phi) - log_scale)
  parts <- vapply(seq_len(length(breaks) - 1L), function(i) {
    integrate(
      integrand, breaks[i], breaks[i + 1L], rel.tol = 1e-9, abs.tol = 1e-11
    )$value
  }, numeric(1))
  exp(log(sum(parts)) + log_scale)
}

cdist_rateratio <- function(
  estimate,
  n_values,
  conf_level,
  null_values,
  alternative,
  markers = FALSE,
  models
) {
  res_list <- list()
  conf_list <- list()
  counternull_list <- list()
  point_est_frame <- empty_point_est_frame(length(estimate))

  for (i in seq_along(estimate)) {
    model <- models[[i]]

    # Counternulls

    if (!is.null(null_values)) {
      counternull_list[[i]] <- cdist_counternull_matrix(
        null_values = null_values,
        counternull = rateratio_counternull(null_values, model),
        i = i
      )
    }

    extra <- evaluation_points(null_values, counternull_list, i, markers)
    x_calc <- c(estimate[i], rateratio_grid(model, n_values), extra)
    curve <- rateratio_curve(log(x_calc), model)
    # With one event in the reference group, the area under the curve is
    # infinite. No point is then used for the AUCC.
    finite_area <- sum(model$z) - model$b > 1

    res_list[[i]] <- cdist_res_matrix(
      x = x_calc,
      cdf = exp(curve$lower),
      dens = rateratio_density(x_calc, model),
      i = i,
      log_tail = pmin(curve$lower, curve$upper),
      n_extra = if (finite_area) length(extra) else length(x_calc)
    )

    # Confidence intervals

    if (!is.null(conf_level)) {
      log_tail <- log(limit_tail(conf_level, alternative))

      conf_list[[i]] <- cdist_conf_matrix(
        conf_level = conf_level,
        limits = c(
          rateratio_quantiles(log_tail, model, FALSE),
          rateratio_quantiles(log_tail, model, TRUE)
        ),
        i = i
      )
    }

    point_est_frame$est_mean[i] <- rateratio_mean(model)
    point_est_frame$est_median[i] <- rateratio_quantiles(log(0.5), model, FALSE)
    point_est_frame$est_mode[i] <- rateratio_mode(x_calc, model)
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
