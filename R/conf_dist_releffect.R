#' Create and Plot *P*-Value Functions for the Relative Effect of Two Groups
#'
#' Calculates the confidence distribution of the relative effect
#' P(X < Y) + P(X = Y) / 2, the probability that a random value of the second
#' group is larger than a random value of the first group (with ties counted
#' half). It is also known as Mann-Whitney effect, probabilistic index,
#' probability of superiority, common language effect size or area under the ROC
#' curve. The null value for no tendency to larger or smaller values is 0.5.
#'
#' The two samples must be independent. The relative effect only depends on
#' the ranks. The values do not have to be normally distributed, the
#' variances can differ and ties are allowed. This
#' makes it an effect size for skewed and ordinal data that fits the rank-based
#' tests. The methods do not assume equal distributions under the null hypothesis
#' so that their *p*-values differ from the Wilcoxon-Mann-Whitney test of
#' [stats::wilcox.test()].
#'
#' The following methods are available:
#'
#' * `"C2"` (default): The C\eqn{^2}{^2} test of Schüürhuis et al. (2025). It
#'   uses the unbiased variance estimator of Brunner & Konietschke (2025) and the
#'   largest possible variance for every value of the relative effect. The
#'   confidence limits are always between 0 and 1. If the groups do not overlap,
#'   the largest possible variance is used, as proposed by the authors.
#' * `"logit"`: Normal distribution on the logit scale (Beck & Bathke 2024). The
#'   confidence limits are always between 0 and 1.
#' * `"t"`: *t*-distribution with the degrees of freedom of Brunner & Munzel
#'   (2000). The *p*-value for 0.5 is that of the Brunner-Munzel test. The
#'   curve and the confidence limits can go beyond 0 and 1.
#'
#' All methods are approximations for large samples. Schüürhuis et al. (2025)
#' only studied groups with at least 15 values. The methods `"logit"` and `"t"`
#' cannot be used if the groups do not overlap or if all values are the same.
#'
#' @param x Numeric vector with the values of the first group (e.g. the control
#'   group). Must contain at least two values and no missing values. Convert
#'   ordered factors with `as.numeric()`.
#' @param y Numeric vector with the values of the second group.
#' @param method String indicating the method: `"C2"` (default), `"logit"` or
#'   `"t"`.
#' @param ... Further arguments for [conf_dist()], for example `conf_level`,
#'   `null_values` or `plot_type`. Null values must lie between 0 and 1. The
#'   arguments `estimate`, `stderr`, `df`, `n`, `tstat` and `type` cannot be
#'   given.
#' @return The same as [conf_dist()]. For `"C2"`, the counternull is `NA`
#'   if the estimate is 0 or 1 or if the counternull rounds to either endpoint.
#' @seealso [conf_dist()]
#' @references Beck J, Bathke AC. A unifying framework for rank and pseudo-rank
#' based inference using nonparametric confidence distributions. *Stat Papers.*
#' 2024;65(3):1233-1257. \doi{10.1007/s00362-023-01445-w}
#'
#' Brunner E, Konietschke F. An unbiased rank-based estimator of the Mann-Whitney
#' variance including the case of ties. *Stat Papers.* 2025;66(1):20.
#' \doi{10.1007/s00362-024-01635-0}
#'
#' Brunner E, Munzel U. The nonparametric Behrens-Fisher problem: asymptotic
#' theory and a small-sample approximation. *Biom J.* 2000;42(1):17-25.
#'
#' Schüürhuis S, Konietschke F, Brunner E. A new approach to the nonparametric
#' Behrens-Fisher problem with compatible confidence intervals. *Biom J.*
#' 2025;67(6):e70096. \doi{10.1002/bimj.70096}
#' @examples
#' #======================================================================
#' # Compare sepal widths in two iris species, counting ties as half
#' #======================================================================
#'
#' versicolor <- iris$Sepal.Width[iris$Species == "versicolor"]
#' virginica <- iris$Sepal.Width[iris$Species == "virginica"]
#'
#' conf_dist_releffect(
#'   x = versicolor,
#'   y = virginica,
#'   conf_level = 0.95,
#'   null_values = 0.5,
#'   xlab = "Relative effect on sepal width (virginica vs. versicolor)"
#' )
#'
#' #======================================================================
#' # The p-value for 0.5 of the Brunner-Munzel test
#' #======================================================================
#'
#' res <- conf_dist_releffect(
#'   x = versicolor,
#'   y = virginica,
#'   method = "t",
#'   conf_level = 0.95,
#'   null_values = 0.5,
#'   plot = FALSE
#' )
#' res$counternull_frame$p_two
#' @export
conf_dist_releffect <- function(x, y, method = c("C2", "logit", "t"), ...) {
  method <- match.arg(method)
  check_fixed_args(list(...), "the values of the two groups")
  check_group(x)
  check_group(y)

  args <- list(...)
  nulls <- args$null_values
  if (is.numeric(nulls) && any(nulls <= 0 | nulls >= 1, na.rm = TRUE)) {
    cli::cli_abort("Null values for relative effects must lie between 0 and 1 (excluding).")
  }

  effect <- relative_effect(x, y)
  if (method != "C2" && effect$stderr == 0) {
    cli::cli_abort(
      c(
        "{.code method = \"{method}\"} needs groups that overlap and values that differ.",
        i = "Use {.code method = \"C2\"} instead."
      )
    )
  }

  args$estimate <- effect$estimate
  if (method == "t") {
    args$type <- "general_t"
    args[c("stderr", "df")] <- effect[c("stderr", "df")]
  } else if (method == "logit") {
    args$type <- curve_type("releffect", cdist_logit, effect["stderr"])
  } else {
    # The test inverts Wilson's interval for a proportion
    args$type <- curve_type("releffect", cdist_prop1, effect["n"])
  }
  # Names of transformation functions are looked up where the user called.
  do.call(conf_dist, args, envir = parent.frame())
}

check_group <- function(x, arg = rlang::caller_arg(x), call = rlang::caller_env()) {
  # Infinite values have a rank
  check_numeric(x, finite = FALSE, arg = arg, call = call)
  if (length(x) < 2L) {
    cli::cli_abort("{.arg {arg}} must contain at least two values.", call = call)
  }
}
