# Internal helpers shared by the cdist_*() functions.

# Internal helper: empty point-estimates data frame for n estimates.
empty_point_est_frame <- function(n) {
  data.frame(
    est_mean = rep(NA_real_, n),
    est_median = rep(NA_real_, n),
    est_mode = rep(NA_real_, n),
    variable = seq_len(n)
  )
}

# Internal helper: assemble the shared result, confidence-interval and
# counternull data frames from the per-estimate matrices accumulated in the
# cdist_* functions.
assemble_cdist_frames <- function(
  res_list,
  conf_list,
  counternull_list,
  conf_level,
  null_values
) {
  res_frame <- as.data.frame(do.call(rbind, res_list))
  names(res_frame) <- c(
    "values",
    "conf_dist",
    "conf_dens",
    "p_two",
    "p_one",
    "variable",
    "s_val",
    "on_grid"
  )

  if (!is.null(conf_level)) {
    conf_frame <- as.data.frame(do.call(rbind, conf_list))
    names(conf_frame) <- c("conf_level", "lwr", "upr", "variable")
  } else {
    conf_frame <- NULL
  }

  if (!is.null(null_values)) {
    counternull_frame <- as.data.frame(do.call(rbind, counternull_list))
    names(counternull_frame) <- c("null_value", "counternull", "variable")
    counternull_frame <- add_null_p_values(counternull_frame, res_frame)
  } else {
    counternull_frame <- NULL
  }

  list(
    res_frame = res_frame,
    conf_frame = conf_frame,
    counternull_frame = counternull_frame
  )
}

# Read the p-values and s-values at the null values off the curves, which are
# evaluated at every null value. Only correlations of -1 and 1 are left out:
# their p-value is 0.
add_null_p_values <- function(counternull_frame, res_frame) {
  p_cols <- c("p_two", "p_one", "s_val")
  counternull_frame[p_cols] <- rep(list(0, Inf), c(2, 1))
  for (i in unique(counternull_frame$variable)) {
    rows <- which(counternull_frame$variable == i)
    curve <- res_frame[res_frame$variable == i, ]
    at <- match(counternull_frame$null_value[rows], curve$values)
    found <- !is.na(at)
    counternull_frame[rows[found], p_cols] <- curve[at[found], p_cols]
  }
  counternull_frame
}

# Internal helper: mode of the confidence density of estimate i. The highest
# grid point is refined between its neighbours using the density function. An
# infinite density (proportions of 0 or 1) has its mode at that grid point.
point_est_mode <- function(res_frame, i, density) {
  rows <- res_frame[res_frame$variable == i, ]
  top <- which.max(rows$conf_dens)
  mode <- rows$values[top]
  if (is.infinite(rows$conf_dens[top])) return(mode)

  x <- sort(unique(rows$values))
  at <- match(mode, x)
  around <- range(x[max(1, at - 1)], x[min(length(x), at + 1)])
  optimize(density, around, maximum = TRUE, tol = 1e-6 * diff(around))$maximum
}

# Each limit uses the same small tail. Never form the larger probability
# before calling a quantile function, since it can round to exactly one.
limit_tail <- function(conf_level, alternative) {
  if (alternative == "two_sided") (1 - conf_level) / 2 else 1 - conf_level
}

# Return lower then upper probabilities for CDF guide lines.
conf_limit_probs <- function(conf_level, alternative) {
  tail <- limit_tail(conf_level, alternative)
  c(tail, 1 - tail)
}

# Requested nulls and optional exact marker coordinates are evaluated after
# the integration grid. They must never stretch a trapezoid into a remote tail.
evaluation_points <- function(null_values, counternull_list, i, markers) {
  if (!markers || is.null(null_values)) {
    return(as.numeric(null_values))
  }
  cn <- counternull_list[[i]][, 2]
  c(null_values, setdiff(cn[is.finite(cn)], null_values))
}

# Internal helper: the two-sided confidence level whose limits are the limits
# of the requested confidence levels. A one-sided level l corresponds to a
# two-sided interval of level 2 * l - 1.
two_sided_level <- function(conf_level, alternative) {
  switch(
    alternative,
    two_sided = conf_level,
    one_sided = 2 * conf_level - 1
  )
}

# Internal helper: symmetric logit-uniform probability grid in (eps, 1 - eps).
# Returns a list with:
#   is_lower: logical vector, TRUE for points in the lower half (p <= 0.5)
#   p_tail:   smaller tail probability min(p, 1 - p), avoiding 1 - p cancellation
# Uniform spacing on the logit scale puts ~33% of grid points in the bulk
# (p_two >= 0.001) and log-spaces points evenly across every tail decade,
# keeping plots and trapezoidal AUCC accurate even for heavy-tailed or narrow
# distributions.
prob_grid <- function(n_values, eps = 1e-10) {
  lo <- qlogis(eps)
  z <- seq(lo, -lo, length.out = n_values)

  list(
    is_lower = z <= 0,
    p_tail = plogis(-abs(z))
  )
}

# Build one curve. Keep the log of the smaller tail for surprisal even
# where the ordinary probability underflows. Extra evaluation points follow
# the integration grid and are marked for exclusion from numerical AUCC.
cdist_res_matrix <- function(x, cdf, dens, i, log_tail, n_extra) {
  log_tail <- pmin(log_tail, log(0.5))
  p_one <- exp(log_tail)
  cbind(
    x, pmin(pmax(cdf, 0), 1), dens, 2 * p_one, p_one, i,
    -(log_tail + log(2)) / log(2), seq_along(x) <= length(x) - n_extra
  )
}

# Internal helper: confidence interval matrix for estimate i. `limits` contains
# all lower limits followed by all upper limits (see conf_limit_probs()).
cdist_conf_matrix <- function(conf_level, limits, i) {
  limits <- matrix(limits, ncol = 2)

  matrix(
    c(conf_level, limits[, 1], limits[, 2], rep(i, length(conf_level))),
    ncol = 4
  )
}

# Internal helper: counternull matrix for estimate i.
cdist_counternull_matrix <- function(null_values, counternull, i) {
  matrix(c(null_values, counternull, rep(i, length(null_values))), ncol = 3)
}
