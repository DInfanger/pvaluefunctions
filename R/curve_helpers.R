# Normalize display options without changing the arguments used for inference.
usable_levels <- function(conf_level, alternative) {
  # Confidence levels that are too low for the alternative cannot be displayed
  if (!is.null(conf_level)) {
    conf_level_too_low <- switch(
      alternative,
      two_sided = (1 - conf_level) >= 1,
      one_sided = (2 - 2 * conf_level) >= 1
    )

    if (any(conf_level_too_low)) {
      cli::cli_inform(
        "Ignoring confidence levels that are too low for the {.val {alternative}} alternative: {.val {conf_level[conf_level_too_low]}}."
      )
      conf_level <- conf_level[!conf_level_too_low]
    }
  }

  # No confidence levels left is the same as none requested
  if (length(conf_level) == 0L) {
    conf_level <- NULL
  }
  conf_level
}

curve_transform <- function(type, trans, trans_caller_env) {
  if (
    type %in%
      c("pearson", "spearman", "kendall", "var", "prop", "propdiff") &&
      !is_identity_trans(trans)
  ) {
    trans <- "identity"
    cli::cli_inform("Transformation changed to identity.")
  }

  resolve_trans(trans, env = trans_caller_env)
}

resolve_x_scale <- function(x_scale, trans) {
  # match.arg() returns the full option name but the code below uses "log"
  if (x_scale == "logarithm") {
    x_scale <- "log"
  }
  if ((trans %in% "exp") && (x_scale %in% "default")) {
    x_scale <- "log"
  }
  x_scale
}

# Curves whose data do not fit the arguments of conf_dist(). The exported
# functions for these data validate them and pass this object as the type. `fun`
# is called with the common options and the list `data`.
curve_type <- function(name, fun, data) {
  structure(name, fun = fun, data = data, class = "curve_type")
}

is_curve_type <- function(type) inherits(type, "curve_type")

# Select a distribution and pass only the family-specific arguments it uses.
# The common options include the grid resolution and exact marker request.
calculate_curves <- function(
  type, estimate, n, df, stderr, n_values, conf_level, null_values,
  alternative, markers, bounds = NULL
) {
  args <- list(
    estimate = estimate, n_values = n_values, conf_level = conf_level,
    null_values = null_values, alternative = alternative, markers = markers
  )
  if (is_curve_type(type)) {
    return(do.call(attr(type, "fun"), c(args, attr(type, "data"))))
  }
  if (type %in% c(t_types, z_types)) {
    args$stderr <- stderr
    if (!is.null(bounds)) return(do.call(cdist_bounded, c(args, list(bounds = bounds))))
    if (type %in% t_types) args$df <- df
    return(do.call(cdist_location_scale, args))
  }

  args$n <- n
  if (type %in% c("spearman", "kendall")) {
    args$stderr <- switch(
      type,
      spearman = sqrt((1 + estimate^2 / 2) / (n - 3)),
      kendall = sqrt(0.437 / (n - 4))
    )
    return(do.call(cdist_corr, args))
  }
  fun <- switch(
    type,
    pearson = cdist_corr_exact,
    var = cdist_var,
    prop = cdist_prop1,
    propdiff = cdist_propdiff,
    cohensd = cdist_cohensd,
    cohensd_one = cdist_cohensd
  )
  do.call(fun, args)
}

# Return an integrator for estimate i and nulls h, or NULL for grid integration.
full_area_function <- function(type, estimate, stderr, df, n, bounds = NULL) {
  if (!is.null(bounds)) return(NULL)
  if (type == "var") {
    return(function(i, h) variance_area(estimate[i], n[i] - 1, h))
  }
  if (type %in% c(t_types, z_types)) {
    if (type %in% z_types) df <- rep(Inf, length(estimate))
    return(function(i, h) location_area(estimate[i], stderr[i], df[i], h))
  }
  NULL
}

# Use the displayed part of each curve and all requested nulls for automatic
# limits. Explicit limits always refer to the original parameter scale.
curve_limits <- function(rows, xlim, null_values, p_cutoff) {
  if (!is.null(xlim)) return(sort(xlim))
  visible <- which(rows$p_two >= p_cutoff)
  range(rows$values[visible], null_values, finite = TRUE)
}

# Peak of every two-sided curve. Bounded curves have no median. They peak at the
# estimate or, if it lies beyond the bound, at the bound.
curve_peaks <- function(type, estimate, median, bounds = NULL) {
  if (!is.null(bounds)) return(pmin(pmax(estimate, bounds[1]), bounds[2]))
  if (type == "propdiff") estimate else median
}

# Split one-sided curves at their medians, including skewed distributions.
curve_hypotheses <- function(rows, split, alternative) {
  side <- rep(NA_character_, nrow(rows))
  if (alternative == "one_sided") {
    below <- rows$values < split[rows$variable]
    side <- ifelse(below, "greater", "less")
  }
  factor(side, levels = c("less", "greater"))
}

# Direction of the finite values y along a sorted parameter: 1 (increasing),
# -1 (decreasing) or NA if y reverses by more than rounding error.
monotone_direction <- function(y) {
  if (any(!is.finite(y))) return(NA_real_)
  direction <- sign(y[length(y)] - y[1])
  tolerance <- 8 * .Machine$double.eps * max(abs(y))
  if (direction == 0 || any(direction * diff(y) < -tolerance)) return(NA_real_)
  direction
}

# Check the parameter values that are displayed or returned as results.
# A finite grid can detect a reversal but cannot prove global monotonicity.
is_decreasing <- function(x, fun) {
  x <- sort(unique(x[is.finite(x)]))
  y <- fun(x)
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) != length(x)) {
    cli::cli_abort("{.arg trans} must return a numeric vector of the input length.")
  }
  if (any(!is.finite(y))) {
    cli::cli_abort(c(
      "{.arg trans} must give finite values on the displayed range.",
      i = "The range can be reduced with {.arg xlim} or a larger {.arg plot_p_limit}. Confidence limits, null values and counternulls must also be finite."
    ))
  }
  direction <- monotone_direction(y)
  if (is.na(direction)) {
    cli::cli_abort("{.arg trans} must be monotone over the displayed range.")
  }
  direction < 0
}

# The grid extends far beyond the displayed range `xlim`. If the function is
# not finite and monotone out there, the values outside of `xlim` are missing.
transform_values <- function(x, trans_fun, xlim) {
  y <- suppressWarnings(trans_fun(x))
  if (is.na(monotone_direction(y[order(x)]))) {
    y[x < xlim[1] | x > xlim[2]] <- NA_real_
  }
  y
}

# Transform estimates and intervals pointwise. A decreasing function also
# reverses the CDF and the directional hypotheses. Keep small tails directly.
transform_curves <- function(res, trans_fun, xlim) {
  x <- res$res_frame$values
  decreasing <- is_decreasing(c(
    x[x >= xlim[1] & x <= xlim[2]], xlim, res$point_est$est_median,
    res$conf_frame$lwr, res$conf_frame$upr,
    res$counternull_frame$null_value, res$counternull_frame$counternull
  ), trans_fun)
  if (decreasing) {
    d <- res$res_frame
    res$res_frame$conf_dist <- ifelse(
      d$conf_dist >= 0.5, d$p_one, 1 - d$conf_dist
    )
    levels(res$res_frame$hypothesis) <- c("greater", "less")
    res$res_frame$hypothesis <- factor(
      res$res_frame$hypothesis, levels = c("less", "greater")
    )
  }

  res$res_frame$values <- transform_values(x, trans_fun, xlim)

  point_est_cols <- c("est_mean", "est_median", "est_mode")
  res$point_est[point_est_cols] <- lapply(
    res$point_est[point_est_cols],
    trans_fun
  )

  if (!is.null(res$conf_frame)) {
    lwr_trans <- trans_fun(res$conf_frame$lwr)
    upr_trans <- trans_fun(res$conf_frame$upr)
    # Ensure lwr <= upr even for decreasing transformations (e.g. 1 - HR)
    res$conf_frame$lwr <- pmin(lwr_trans, upr_trans)
    res$conf_frame$upr <- pmax(lwr_trans, upr_trans)
  }

  if (!is.null(res$counternull_frame)) {
    res$counternull_frame$counternull <- trans_fun(
      res$counternull_frame$counternull
    )
    res$counternull_frame$null_value <- trans_fun(
      res$counternull_frame$null_value
    )
  }
  res
}

# Preserve exact marker coordinates even if several land in one grid cell.
# Mark only one row per coordinate. The markers share the curve's cutoff.
prepare_curve_rows <- function(rows, counternulls, plot_type, p_cutoff, markers) {
  if (!plot_type %in% c("p_val", "s_val")) return(rows)
  masked <- which(rows$p_two < p_cutoff)
  rows[masked, c("values", "p_two", "p_one", "s_val")] <- NA_real_

  if (markers) {
    rows$counternull <- NA_real_
    height <- if (plot_type == "s_val") rows$s_val else rows$p_two
    for (i in unique(rows$variable)) {
      cn <- counternulls$counternull[counternulls$variable == i]
      idx <- which(rows$variable == i)
      matches <- match(cn[is.finite(cn)], rows$values[idx], nomatch = 0L)
      at <- idx[matches]
      rows$counternull[at] <- height[at]
    }
  }
  rows
}

# Assign estimate names consistently after all numeric indexing is complete.
label_estimates <- function(res, est_names) {
  res$point_est$variable <- factor(res$point_est$variable, labels = est_names)
  res$res_frame$variable <- factor(res$res_frame$variable, labels = est_names)
  res$aucc_frame$variable <- est_names[res$aucc_frame$variable]

  if (!is.null(res$conf_frame)) {
    res$conf_frame$variable <- factor(
      res$conf_frame$variable,
      labels = est_names
    )
  }
  if (!is.null(res$counternull_frame)) {
    res$counternull_frame$variable <- factor(
      res$counternull_frame$variable,
      labels = est_names
    )
  }
  res
}
