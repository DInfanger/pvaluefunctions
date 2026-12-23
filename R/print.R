#' Print a Summary of the Results of `conf_dist()`
#'
#' Prints the point estimates, the confidence limits, the *p*-values, s-values
#' and counternulls of the null values and the AUCC. The points of the curves
#' and the plot are not printed, but they are available as `x$res_frame` and
#' `x$plot`.
#'
#' @param x The result of [conf_dist()], [conf_dist_model()],
#'   [conf_dist_rateratio()] or [conf_dist_releffect()].
#' @param digits Number of significant digits.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @seealso [conf_dist()]
#' @examples
#' res <- conf_dist(
#'   estimate = c(0.13115, 0.04913)
#'   , df = c(43, 43)
#'   , stderr = c(0.06822, 0.08351)
#'   , type = "linreg"
#'   , est_names = c("Fertility", "Examination")
#'   , conf_level = 0.95
#'   , null_values = 0
#'   , plot = FALSE
#' )
#' res
#' @export
print.conf_dist <- function(x, digits = 4, ...) {
  show <- function(title, frame, columns) {
    if (is.null(frame)) return()
    cat("\n", title, ":\n", sep = "")
    frame <- unique(frame[columns])
    names(frame) <- names(columns)
    print(frame, digits = digits, row.names = FALSE)
  }
  nulls <- x$counternull_frame
  if (!is.null(nulls)) {
    p_cols <- c("p_two", "p_one")
    nulls[p_cols] <- lapply(nulls[p_cols], format.pval, digits = digits, eps = 1e-4)
  }

  cat("Results of conf_dist() for", nrow(x$point_est), "estimate(s)\n")
  if (!all(is.na(x$point_est$est_median))) {
    show("Point estimates", x$point_est, c(
      Estimate = "variable", Mean = "est_mean", Median = "est_median", Mode = "est_mode"
    ))
  }
  show("Confidence limits", x$conf_frame, c(
    Estimate = "variable", Level = "conf_level", Lower = "lwr", Upper = "upr"
  ))
  show("Null values", nulls, c(
    Estimate = "variable", Null = "null_value", "P (two-sided)" = "p_two",
    "P (one-sided)" = "p_one", "S-value" = "s_val", Counternull = "counternull"
  ))
  show("Area under the confidence curve", x$aucc_frame, c(
    Estimate = "variable", AUCC = "aucc"
  ))
  cat("\nCurves: $res_frame", if (!is.null(x$plot)) ", plot: $plot", "\n", sep = "")
  invisible(x)
}
