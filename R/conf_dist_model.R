#' Create and Plot *P*-Value Functions for the Coefficients of a Fitted Model
#'
#' Takes the coefficients, standard errors and, if needed, the residual degrees
#' of freedom from a fitted model and passes them to [conf_dist()].
#'
#' The coefficients of linear models and of generalized linear models with an
#' estimated dispersion (e.g. `Gamma`, `gaussian` and the `quasi` families) use
#' the *t*-distribution. The normal distribution is used for generalized linear
#' models with a known dispersion (`binomial` and `poisson`) and for Cox models.
#' This is the same choice that `summary()` makes. If a Cox model was fitted
#' with robust standard errors, those are used.
#'
#' The coefficients are on the scale of the linear predictor, for example
#' log-odds ratios or log-hazard ratios. Use `trans = "exp"` to show odds ratios
#' or hazard ratios.
#'
#' The *p*-values and confidence limits are of the Wald type. For generalized
#' linear models, they differ from the profile likelihood intervals returned by
#' `confint()`.
#'
#' @param model A model fitted with [stats::lm()], [stats::glm()] or
#'   `survival::coxph()`. Objects of other classes are not accepted, even if
#'   they are based on one of these, because their standard errors can have a
#'   different meaning. Use [conf_dist()] directly for those.
#' @param parm (optional) The coefficients to use, either as names or as
#'   positions in `coef(model)`. By default, all coefficients except the
#'   intercept are used. Coefficients that could not be estimated are left out.
#' @param ... Further arguments for [conf_dist()], for example `conf_level`,
#'   `null_values`, `trans` or `plot_type`. The arguments `estimate`, `stderr`,
#'   `df`, `n`, `tstat` and `type` are taken from the model and cannot be given.
#' @return The same as [conf_dist()].
#' @seealso [conf_dist()]
#' @examples
#' #=======================================
#' # Two coefficients from a linear model
#' #=======================================
#'
#' mod <- lm(Infant.Mortality ~ Agriculture + Fertility + Examination, data = swiss)
#'
#' conf_dist_model(
#'   mod
#'   , parm = c("Fertility", "Examination")
#'   , conf_level = 0.95
#'   , null_values = 0
#'   , together = TRUE
#' )
#'
#' #=======================================
#' # Odds ratio from a logistic regression
#' #=======================================
#'
#' mod <- glm(am ~ wt, family = binomial, data = mtcars)
#'
#' conf_dist_model(mod, conf_level = 0.95, null_values = 0, trans = "exp")
#' @export
conf_dist_model <- function(model, parm = NULL, ...) {
  fixed <- c("estimate", "stderr", "df", "n", "tstat", "type")
  given <- intersect(names(list(...)), fixed)
  if (length(given) > 0L) {
    cli::cli_abort("{.arg {given}} {?is/are} taken from the model and cannot be given.")
  }

  estimates <- model_estimates(model)
  rows <- select_coefficients(rownames(estimates), names(stats::coef(model)), parm)
  estimates <- estimates[rows, , drop = FALSE]

  args <- list(
    estimate = unname(estimates[, 1]), stderr = unname(estimates[, 2]), ...,
    type = "general_z"
  )
  if (is.null(args$est_names)) args$est_names <- rownames(estimates)
  if (uses_t(model)) {
    args$type <- "general_t"
    args$df <- rep(model$df.residual, nrow(estimates))
  }
  # Names of transformation functions are looked up where the user called.
  do.call(conf_dist, args, envir = parent.frame())
}

# Matrix with the estimable coefficients and their standard errors. Classes
# derived from the three supported ones can define other standard errors.
model_estimates <- function(model, call = rlang::caller_env()) {
  estimates <- switch(
    class(model)[1],
    lm = ,
    glm = stats::coef(summary(model))[, 1:2, drop = FALSE],
    # `var` is the robust variance if there is one. It is read directly because
    # the methods for these models need the survival package to be loaded.
    coxph = if (length(model$coefficients) > 0L) {
      cbind(model$coefficients, sqrt(diag(model$var)))
    },
    cli::cli_abort(
      c(
        "{.arg model} must be fitted with {.fn lm}, {.fn glm} or {.fn survival::coxph}.",
        x = "You supplied {.cls {class(model)}}.",
        i = "Pass the estimates and standard errors to {.fn conf_dist} instead."
      ),
      call = call
    )
  )
  estimates <- estimates[!is.na(estimates[, 1]), , drop = FALSE]
  if (NROW(estimates) == 0L) {
    cli::cli_abort("{.arg model} has no estimated coefficients.", call = call)
  }
  estimates
}

uses_t <- function(model) {
  class(model)[1] == "lm" ||
    (class(model)[1] == "glm" && !model$family$family %in% c("binomial", "poisson"))
}

# Positions refer to all coefficients of the model, including those that could
# not be estimated.
select_coefficients <- function(available, all, parm, call = rlang::caller_env()) {
  if (is.null(parm)) {
    slopes <- setdiff(available, "(Intercept)")
    return(if (length(slopes) > 0L) slopes else available)
  }
  if (is.numeric(parm)) parm <- all[parm]
  missing <- setdiff(parm, available)
  if (length(parm) == 0L || length(missing) > 0L) {
    cli::cli_abort(
      c(
        "{.arg parm} must contain names or positions of estimated coefficients.",
        x = "Not available: {.val {missing}}.",
        i = "Available: {.val {available}}."
      ),
      call = call
    )
  }
  parm
}
