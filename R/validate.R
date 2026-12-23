# Input validation for conf_dist().
#
# `validate_args()` only checks the arguments (it signals errors and warnings
# but never modifies anything). Normalising the arguments (e.g. dropping
# confidence levels that are too low, sorting `xlim`, ...) is done in
# conf_dist() after the validation.

t_types <- c("ttest", "linreg", "gammareg", "general_t")
z_types <- c("logreg", "poisreg", "coxreg", "general_z")

corr_types <- c("pearson", "spearman", "kendall")
cohensd_types <- c("cohensd", "cohensd_one")
valid_types <- c(
  t_types, z_types, corr_types, "var", "prop", "propdiff", cohensd_types
)

# Arguments of conf_dist() that a function derives from its own input
check_fixed_args <- function(args, source, call = rlang::caller_env()) {
  fixed <- c("estimate", "stderr", "df", "n", "tstat", "type")
  given <- intersect(names(args), fixed)
  if (length(given) > 0L) {
    cli::cli_abort(
      "{.arg {given}} {?is/are} taken from {source} and cannot be given.",
      call = call
    )
  }
}

# Scalar TRUE or FALSE
check_flag <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!(is.logical(x) && length(x) == 1L && !is.na(x))) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be either {.code TRUE} or {.code FALSE}.",
        x = "You supplied {.cls {class(x)}} of length {length(x)}."
      ),
      call = call
    )
  }

  invisible(x)
}

# Single finite number within [lower, upper] (or (lower, upper) if open)
check_number <- function(
  x,
  lower = -Inf,
  upper = Inf,
  lower_open = FALSE,
  upper_open = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x)

  if (ok) {
    ok <- inside_bounds(x, lower, upper, lower_open, upper_open)
  }

  if (!ok) {
    range_text <- paste0(
      if (lower_open) "(" else "[",
      lower,
      ", ",
      upper,
      if (upper_open) ")" else "]"
    )

    cli::cli_abort(
      c(
        "{.arg {arg}} must be a single number in {range_text}.",
        x = "You supplied {.val {x}}."
      ),
      call = call
    )
  }

  invisible(x)
}

# Numeric vector without missing values (and without infinite values unless
# `finite = FALSE`). With `lower`, all values must be larger than that bound.
check_numeric <- function(
  x,
  finite = TRUE,
  lower = NULL,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!is.numeric(x) || length(x) == 0L) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be a numeric vector.",
        x = "You supplied {.cls {class(x)}} of length {length(x)}."
      ),
      call = call
    )
  }

  if (anyNA(x) || (finite && !all(is.finite(x)))) {
    cli::cli_abort(
      "{.arg {arg}} must not contain missing{if (finite) ' or infinite'} values.",
      call = call
    )
  }

  if (!is.null(lower) && any(x <= lower)) {
    cli::cli_abort(
      c(
        "All values of {.arg {arg}} must be larger than {lower}.",
        x = "You supplied {.val {x}}."
      ),
      call = call
    )
  }

  invisible(x)
}

# Optional single positive whole number (e.g. `nrow` and `ncol`)
check_count <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (is.null(x)) {
    return(invisible(x))
  }

  if (
    !(is.numeric(x) &&
      length(x) == 1L &&
      is.finite(x) &&
      x >= 1 &&
      x == round(x))
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be {.code NULL} or a single whole number >= 1.",
      call = call
    )
  }

  invisible(x)
}

# Evaluate the endpoints only after confirming that x is a finite scalar.
inside_bounds <- function(x, lower, upper, lower_open, upper_open) {
  above <- if (lower_open) x > lower else x >= lower
  below <- if (upper_open) x < upper else x <= upper
  above && below
}

validate_args <- function(
  estimate,
  n,
  df,
  stderr,
  tstat,
  type,
  plot_type,
  n_values,
  est_names,
  conf_level,
  null_values,
  alternative,
  log_yaxis,
  cut_logyaxis,
  xlab,
  xlim,
  together,
  plot_legend,
  same_color,
  col,
  nrow,
  ncol,
  plot_p_limit,
  plot_counternull,
  inverted,
  plot,
  bounds = NULL,
  call = rlang::caller_env()
) {
  check_estimate(estimate, type, call)
  if (!is_curve_type(type)) type <- tolower(type)
  check_flag(log_yaxis, call = call)
  check_flag(together, call = call)
  check_flag(plot_legend, call = call)
  check_flag(same_color, call = call)
  check_flag(plot_counternull, call = call)
  check_flag(inverted, call = call)
  check_flag(plot, call = call)

  check_grid(n_values, plot_p_limit, cut_logyaxis, log_yaxis, alternative, call)
  check_levels(conf_level, null_values, call)
  check_axes(xlab, xlim, call)
  check_colour(col, call)
  check_bounds(bounds, type, null_values, plot_type, alternative, call)
  if (is_curve_type(type)) {
    # The data were validated by the function that created the type
    check_layout(type, estimate, est_names, together, nrow, ncol, call)
    return(invisible(NULL))
  }
  check_required(type, n, df, stderr, tstat, call)
  check_inputs(type, n, df, stderr, tstat, call)
  check_lengths(type, estimate, n, df, stderr, tstat, call)
  check_layout(type, estimate, est_names, together, nrow, ncol, call)
  check_nulls(type, null_values, call)

  if (type == "ttest") check_tstat(estimate, tstat, call)
  if (type == "var") check_variance(estimate, n, call)
  if (type %in% cohensd_types) check_group_sizes(type, estimate, n, call)
  if (type %in% c("prop", "propdiff")) {
    check_proportions(type, estimate, n, plot_type, call)
  }
  if (type %in% corr_types) check_correlation(type, estimate, n, call)
  invisible(NULL)
}

# Keep the original call in errors from each validation step.
check_estimate <- function(estimate, type, call) {
  if (is.null(estimate)) {
    cli::cli_abort("Please provide an estimate.", call = call)
  }

  if (length(type) == 0L) {
    cli::cli_abort("Please provide the type of the estimate(s).", call = call)
  }

  if (
    !is_curve_type(type) &&
      (!is.character(type) ||
        length(type) != 1L ||
        !tolower(type) %in% valid_types)
  ) {
    cli::cli_abort(
      c(
        "{.arg type} must be one of {.val {valid_types}}.",
        x = "You supplied {.val {type}}."
      ),
      call = call
    )
  }
  check_numeric(estimate, call = call)
}

# Grid resolution and the mixed logarithmic scale share the same cutoffs.
check_grid <- function(
  n_values, plot_p_limit, cut_logyaxis, log_yaxis, alternative, call
) {
  check_number(n_values, lower = 2, call = call)
  if (n_values != round(n_values)) {
    cli::cli_abort(
      "{.arg n_values} must be a whole number >= 2.",
      call = call
    )
  }
  check_number(
    plot_p_limit,
    lower = 0,
    upper = 1,
    upper_open = TRUE,
    call = call
  )
  check_number(
    cut_logyaxis,
    lower = 0,
    upper = 1,
    lower_open = TRUE,
    call = call
  )
  plot_p_limit <- round(plot_p_limit, 10)
  cut_logyaxis <- round(cut_logyaxis, 10)

  if (plot_p_limit == 0 && isTRUE(log_yaxis)) {
    cli::cli_abort("Cannot plot 0 on logarithmic axis.", call = call)
  }

  if (cut_logyaxis == 0 && isTRUE(log_yaxis)) {
    cli::cli_abort(
      "{.arg cut_logyaxis} is too small (rounds to 0 at 10 decimal places) for a logarithmic y-axis.",
      call = call
    )
  }

  if (plot_p_limit >= 0.5 && alternative %in% "one_sided") {
    cli::cli_abort(
      "Plot limit must be below 0.5 for one-sided hypotheses.",
      call = call
    )
  }
}

check_levels <- function(conf_level, null_values, call) {
  if (length(conf_level) > 0L) {
    check_numeric(conf_level, call = call)

    # Levels that are too low for the type of the alternative are dropped
    # in conf_dist(); levels of 1 or more can never be valid.
    if (any(conf_level >= 1)) {
      cli::cli_abort(
        "All confidence levels must lie between 0 and 1.",
        call = call
      )
    }
  }

  if (!is.null(null_values)) {
    check_numeric(null_values, call = call)
  }
}

check_axes <- function(xlab, xlim, call) {
  if (!is.null(xlab) && (length(xlab) != 1L)) {
    cli::cli_abort("Length of x-axis label must be 1.", call = call)
  }

  if (!is.null(xlim)) {
    if (length(xlim) != 2L) {
      cli::cli_abort("Please provide two limits for the x-axis.", call = call)
    }

    if (!is.numeric(xlim) || anyNA(xlim) || any(!is.finite(xlim))) {
      cli::cli_abort(
        "Missing or infinite values are not allowed for x-axis limits (xlim). Please provide exactly two finite x-axis limits.",
        call = call
      )
    }

    if (xlim[1] == xlim[2]) {
      cli::cli_abort("The two x-axis limits (xlim) must differ.", call = call)
    }
  }
}

# One known bound of the parameter for estimates with a normal distribution
check_bounds <- function(bounds, type, null_values, plot_type, alternative, call) {
  if (is.null(bounds)) return(invisible(NULL))
  if (!type %in% z_types) {
    cli::cli_abort(
      "{.arg bounds} can only be used with {.arg type} {.val {z_types}}.",
      call = call
    )
  }
  if (
    !is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) ||
      sum(is.finite(bounds)) != 1L || bounds[1] >= bounds[2]
  ) {
    cli::cli_abort(
      c(
        "{.arg bounds} must contain the lower and upper bound of the parameter.",
        i = "Exactly one of them must be finite, e.g. {.code c(0, Inf)} or {.code c(-Inf, 0)}."
      ),
      call = call
    )
  }
  if (any(null_values < bounds[1] | null_values > bounds[2])) {
    cli::cli_abort("Null values must lie within {.arg bounds}.", call = call)
  }
  if (!plot_type %in% c("p_val", "s_val")) {
    cli::cli_abort(
      "Only {.val p_val} and {.val s_val} are available with {.arg bounds} because there is no confidence distribution.",
      call = call
    )
  }
  if (alternative == "one_sided") {
    cli::cli_abort(
      "{.arg bounds} can only be used with {.code alternative = \"two_sided\"}.",
      call = call
    )
  }
}

# Only the first colour is used, but all must be known to R.
check_colour <- function(col, call) {
  known <- length(col) > 0L && !anyNA(col) &&
    !inherits(try(grDevices::col2rgb(col), silent = TRUE), "try-error")
  if (!known) {
    cli::cli_abort("{.arg col} must be a valid colour.", call = call)
  }
}

# Report missing arguments before checking their numeric types and lengths.
check_required <- function(type, n, df, stderr, tstat, call) {
  if (type %in% "ttest" && (is.null(tstat) || is.null(df))) {
    cli::cli_abort(
      "Please provide the t-statistic and the degrees of freedom of the t-test.",
      call = call
    )
  }

  if (
    type %in%
      c("linreg", "gammareg", "general_t") &&
      (is.null(df) || is.null(stderr))
  ) {
    cli::cli_abort(
      "Please provide the (residual) degrees of freedom and the standard error of the estimates.",
      call = call
    )
  }

  if (type %in% z_types && is.null(stderr)) {
    cli::cli_abort(
      "Please provide the standard error of the estimates.",
      call = call
    )
  }

  if (type %in% c(corr_types, "prop", cohensd_types) && is.null(n)) {
    cli::cli_abort(
      "Please provide the sample size for correlations, proportions and Cohen's d.",
      call = call
    )
  }

  if (type %in% "propdiff" && is.null(n)) {
    cli::cli_abort(
      "Please provide exactly two estimates and two sample sizes (n) for a difference in proportions.",
      call = call
    )
  }

  if (type %in% "var" && is.null(n)) {
    cli::cli_abort(
      "Sample size must be given for variance estimates.",
      call = call
    )
  }
}

check_inputs <- function(type, n, df, stderr, tstat, call) {
  if (type %in% t_types) {
    check_numeric(df, finite = FALSE, lower = 0, call = call)
  }
  if (type == "ttest") {
    check_numeric(tstat, call = call)
  } else if (type %in% c(t_types, z_types)) {
    check_numeric(stderr, lower = 0, call = call)
  } else {
    check_numeric(n, lower = 0, call = call)
  }
}

# Each estimate requires a matching set of distribution parameters.
check_lengths <- function(type, estimate, n, df, stderr, tstat, call) {
  if (type %in% "ttest" && !same_length(df, estimate, tstat)) {
    cli::cli_abort(
      "Degrees of freedom (df) and t-statistics (tstat) must be the same length as estimates.",
      call = call
    )
  }

  if (
    type %in%
      c("linreg", "gammareg", "general_t") &&
      !same_length(stderr, df, estimate)
  ) {
    cli::cli_abort(
      "Standard errors (stderr) and degrees of freedom (df) must be the same length as estimates.",
      call = call
    )
  }

  if (type %in% z_types && !same_length(stderr, estimate)) {
    cli::cli_abort(
      "Standard errors (stderr) must be the same length as estimates.",
      call = call
    )
  }

  if (
    type %in%
      c(corr_types, "var", "prop", "cohensd_one") &&
      !same_length(n, estimate)
  ) {
    cli::cli_abort(
      "Sample sizes (n) must be the same length as estimates.",
      call = call
    )
  }

  if (type %in% "propdiff" && ((length(estimate) != 2L) || (length(n) != 2L))) {
    cli::cli_abort(
      "Please provide exactly two estimates and two sample sizes (n) for a difference in proportions.",
      call = call
    )
  }
}

# Two independent groups need two sizes per estimate: n = c(n1, n2) or
# c(n1, n2, n1, n2, ...).
check_group_sizes <- function(type, estimate, n, call) {
  if (type == "cohensd" && length(n) != 2L * length(estimate)) {
    cli::cli_abort(
      c(
        "Please provide the sizes of both groups for every Cohen's d.",
        x = "You supplied {length(estimate)} estimate{?s} and {length(n)} sample size{?s}.",
        i = "Use {.code n = c(n1, n2)} for one and {.code n = c(n1, n2, n1, n2)} for two estimates.",
        i = "For one sample or paired data, use {.code type = \"cohensd_one\"}."
      ),
      call = call
    )
  }
  if (any(n < 2)) {
    cli::cli_abort("Sample sizes for Cohen's d must be at least 2.", call = call)
  }
}

# A difference has two input proportions but only one panel and one name.
check_layout <- function(type, estimate, est_names, together, nrow, ncol, call) {
  check_count(nrow, call = call)
  check_count(ncol, call = call)
  if (
    !type %in% "propdiff" &&
      !is.null(est_names) &&
      (length(est_names) != length(estimate))
  ) {
    cli::cli_abort(
      "Length of estimates does not match length of estimate names.",
      call = call
    )
  }

  if (type %in% "propdiff" && !is.null(est_names) && (length(est_names) != 1L)) {
    cli::cli_abort(
      "Provide only one estimate name for a proportion difference.",
      call = call
    )
  }

  if (!is.null(est_names) && anyDuplicated(est_names) > 0L) {
    cli::cli_abort(
      c(
        "Estimate names must be unique.",
        x = "Duplicated name{?s}: {.val {unique(est_names[duplicated(est_names)])}}."
      ),
      call = call
    )
  }

  if (
    !type %in% "propdiff" &&
      isFALSE(together) &&
      (length(estimate) > 1L) &&
      !is.null(nrow) &&
      !is.null(ncol) &&
      (nrow * ncol < length(estimate))
  ) {
    cli::cli_abort(
      "nrow * ncol must be greater than or equal the number of estimates to be plotted if together = FALSE.",
      call = call
    )
  }
}

# Check nulls on the original parameter scale.
check_nulls <- function(type, null_values, call) {
  if (is.null(null_values)) return(invisible(NULL))
  if (type %in% corr_types && any(abs(null_values) > 1)) {
    cli::cli_abort(
      "Null values for correlations must lie between -1 and 1.",
      call = call
    )
  }

  if (type == "prop" && any(null_values <= 0 | null_values >= 1)) {
    cli::cli_abort(
      "Null values for proportions must lie between 0 and 1 (excluding).",
      call = call
    )
  }

  if (type %in% "var" && any(null_values <= 0)) {
    cli::cli_abort(
      "Null values for variances must be larger than 0.",
      call = call
    )
  }

  if (
    type %in% "propdiff" && any(abs(null_values) > 1)
  ) {
    cli::cli_abort(
      "Null values for differences of proportions must lie between -1 and 1.",
      call = call
    )
  }
}

# The implied standard error must be finite and positive.
check_tstat <- function(estimate, tstat, call) {
  stderr_implied <- estimate / tstat

  if (!all(is.finite(stderr_implied)) || any(stderr_implied <= 0)) {
    cli::cli_abort(
      c(
        "The t-statistics must be non-zero and have the same sign as the estimates.",
        i = "The standard error is calculated as {.code estimate / tstat} and must be positive."
      ),
      call = call
    )
  }
}

check_variance <- function(estimate, n, call) {
  if (any(estimate <= 0)) {
    cli::cli_abort("Variance estimates must be larger than 0.", call = call)
  }

  if (any(n <= 1)) {
    cli::cli_abort(
      "Sample sizes for variance estimates must be larger than 1.",
      call = call
    )
  }
}

check_proportions <- function(type, estimate, n, plot_type, call) {
  if (any(estimate < 0 | estimate > 1)) {
    cli::cli_abort(
      "Please provide proportion estimates as decimals between 0 and 1.",
      call = call
    )
  }

  if (type %in% "propdiff" && !plot_type %in% c("p_val", "s_val")) {
    cli::cli_abort(
      "Currently, only P-value functions (p_val) and S-value functions (s_val) are allowed for difference in proportions.",
      call = call
    )
  }

  if (any(n < 1 | n != round(n))) {
    cli::cli_abort(
      "Sample sizes for proportions must be whole numbers of at least 1.",
      call = call
    )
  }

  # Distance to the nearest integer: `%% 1` alone would flag floating point
  # results just below an integer (e.g. 0.29 * 100 = 28.999999999999996)
  counts <- estimate * n
  tolerance <- 4 * .Machine$double.eps * pmax(1, counts)
  if (type == "propdiff" && any(abs(counts - round(counts)) > tolerance)) {
    cli::cli_warn(
      "Number of successes (i.e. estimate*n) of proportions not integer! The number of successes was rounded (i.e. round(estimate*n))."
    )
  }
}

# Enforce support and sample sizes before issuing approximation warnings.
check_correlation <- function(type, estimate, n, call) {
  if (any(abs(estimate) >= 1)) {
    cli::cli_abort(
      "Correlation coefficients must lie strictly between -1 and 1.",
      call = call
    )
  }

  minimum <- if (type == "kendall") 5 else 4
  if (any(n < minimum)) {
    cli::cli_abort(
      "Sample size must be at least 4 for Pearson and Spearman and at least 5 for Kendall's correlation.",
      call = call
    )
  }

  if (type %in% "spearman" && (any(abs(estimate) >= 0.9) || any(n < 10))) {
    cli::cli_warn(
      "Approximations for Spearman's correlation are only valid for |r| < 0.9 and n >= 10. Interpret with caution."
    )
  }

  if (type %in% "kendall" && any(abs(estimate) >= 0.8)) {
    cli::cli_warn(
      "Approximations for Kendall's correlation are only valid for |r| < 0.8. Interpret with caution."
    )
  }
}
