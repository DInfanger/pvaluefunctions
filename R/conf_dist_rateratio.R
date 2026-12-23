#' Create and Plot *P*-Value Functions for Rate Ratios
#'
#' Calculates the confidence distribution of the ratio of two Poisson rates from
#' the numbers of events and the exposures (e.g. person-years or numbers of
#' persons). Several studies can be combined into one curve. No normal
#' approximation is used, so that the function is also suitable for small
#' numbers of events.
#'
#' Given the total number of events of a study, the number of events in the
#' first group has a binomial distribution that only depends on the rate ratio.
#' If studies are pooled, the sum of the events in the first groups is used,
#' given the totals of all studies. This assumes the same rate ratio in all
#' studies, but the rates themselves can differ. Of all confidence
#' distributions, this one has the highest confidence power (Cunen & Hjort
#' 2015; Schweder & Hjort 2016).
#'
#' Because the number of events is discrete, half of the probability of the
#' observed number is assigned to each tail. The *p*-values and confidence
#' limits are therefore mid-*p* values and mid-*p* limits. They are less
#' conservative than those of the "exact" test, but the coverage of the
#' confidence intervals can be slightly below the nominal level.
#'
#' If there are no events in the first group, the estimate and all lower
#' confidence limits are 0 and there is no counternull. If there are no events
#' in the second group, the estimate would be infinite and an error is given.
#' Swap the groups in that case to get the inverse of the ratio.
#'
#' For small event probabilities, the rate ratio is close to the risk ratio and
#' the odds ratio. The numbers of persons are then used as exposures.
#'
#' @param events Numbers of events in the first group and in the second group
#'   (the reference), e.g. `c(11, 4)`. For several studies, a matrix or data
#'   frame with one row per study and two columns.
#' @param exposure Exposures of the two groups in the same form as `events`.
#'   Only their ratio within a study matters, not their unit.
#' @param pool String indicating if the studies are pooled: `"no"` (one curve
#'   per study, the default), `"only"` (only the pooled curve) or `"add"` (one
#'   curve per study and the pooled curve). Studies without any events do not
#'   contribute to the pooled curve.
#' @param ... Further arguments for [conf_dist()], for example `conf_level`,
#'   `null_values`, `est_names`, `x_scale` or `plot_type`. Null values and
#'   `xlim` refer to the rate ratio. Use `null_values = 1` for equal rates.
#'   The arguments `estimate`, `stderr`, `df`, `n`, `tstat` and `type` cannot
#'   be given.
#' @return The same as [conf_dist()]. The estimates are named after the rows of
#'   `events`, if they have names, and the pooled estimate is called "Pooled".
#'   The median of the confidence distribution is usually close to, but not the
#'   same as the ratio of the observed rates. The mean and the AUCC are `NA` if
#'   there is only one event in the second group because they do not exist.
#'   If numerical integration fails for a pooled curve, the function issues
#'   a warning and returns `NA` for that mean.
#' @seealso [conf_dist()], and [conf_dist_model()] for rate ratios from a
#'   Poisson regression.
#' @references Cunen C, Hjort NL. Optimal inference via confidence distributions
#' for two-by-two tables modelled as Poisson pairs: fixed and random effects.
#' *Proceedings of the 60th World Statistics Congress of the ISI.* 2015.
#' Available at \doi{10.48550/arXiv.2602.18087}.
#'
#' Hine LK, Laird N, Hewitt P, Chalmers TC. Meta-analytic evidence against
#' prophylactic use of lidocaine in acute myocardial infarction. *Arch Intern
#' Med.* 1989;149(12):2694-2698. \doi{10.1001/archinte.1989.00390120056011}
#'
#' Schweder T, Hjort NL. Confidence, likelihood, probability: statistical
#' inference with confidence distributions. New York, NY: Cambridge University
#' Press; 2016.
#' @examples
#' #======================================================================
#' # One study: 11 deaths in 154 patients versus 4 deaths in 146 patients
#' #======================================================================
#'
#' conf_dist_rateratio(
#'   events = c(11, 4)
#'   , exposure = c(154, 146)
#'   , conf_level = 0.95
#'   , null_values = 1
#'   , xlab = "Rate ratio"
#'   , x_scale = "logarithm"
#' )
#'
#' #======================================================================
#' # Six studies on lidocaine and mortality after a heart attack and the
#' # pooled rate ratio. Replicating Figure 1 in Cunen & Hjort (2015).
#' # Data from Hine et al. (1989)
#' #======================================================================
#'
#' deaths <- cbind(lidocaine = c(2, 4, 6, 7, 7, 11), control = c(1, 4, 4, 5, 3, 4))
#' patients <- cbind(c(39, 44, 107, 103, 110, 154), c(43, 44, 110, 100, 106, 146))
#'
#' res <- conf_dist_rateratio(
#'   events = deaths
#'   , exposure = patients
#'   , pool = "add"
#'   , est_names = c(paste("Study", 1:6), "Pooled")
#'   , conf_level = 0.95
#'   , null_values = 1
#'   , together = TRUE
#'   , xlab = "Rate ratio"
#'   , xlim = c(0.2, 8)
#'   , x_scale = "logarithm"
#' )
#' res
#' @export
conf_dist_rateratio <- function(
  events,
  exposure,
  pool = c("no", "add", "only"),
  ...
) {
  pool <- match.arg(pool)
  check_fixed_args(list(...), "the events and exposures")
  events <- two_columns(events)
  exposure <- two_columns(exposure)
  check_events(events, exposure)

  studies <- seq_len(nrow(events))
  curves <- c(
    if (pool != "only") as.list(studies),
    if (pool != "no") list(studies)
  )
  check_event_totals(events, curves, pool)

  args <- list(...)
  check_positive_nulls(args$null_values, args$xlim)
  if (is.null(args$est_names)) args$est_names <- curve_names(events, pool)

  models <- lapply(curves, function(rows) {
    rateratio_model(events[rows, , drop = FALSE], exposure[rows, , drop = FALSE])
  })
  args$estimate <- vapply(models, `[[`, numeric(1), "estimate")
  args$type <- curve_type("rateratio", cdist_rateratio, list(models = models))
  # Names of transformation functions are looked up where the user called.
  do.call(conf_dist, args, envir = parent.frame())
}

two_columns <- function(x, arg = rlang::caller_arg(x), call = rlang::caller_env()) {
  force(arg) # Before `x` changes
  if (is.null(dim(x)) && length(x) == 2L) x <- matrix(x, ncol = 2L)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || ncol(x) != 2L || nrow(x) == 0L) {
    cli::cli_abort(
      "{.arg {arg}} must contain two numbers or have two columns with one row per study.",
      call = call
    )
  }
  check_numeric(x, arg = arg, call = call)
  x
}

check_events <- function(events, exposure, call = rlang::caller_env()) {
  if (nrow(events) != nrow(exposure)) {
    cli::cli_abort(
      "{.arg events} and {.arg exposure} must have the same number of studies.",
      call = call
    )
  }
  if (any(events < 0 | events != round(events))) {
    cli::cli_abort(
      "{.arg events} must contain whole numbers of at least 0.", call = call
    )
  }
  if (any(exposure <= 0)) {
    cli::cli_abort("All values of {.arg exposure} must be larger than 0.", call = call)
  }
}

# Every curve needs at least one event in the reference group.
check_event_totals <- function(events, curves, pool, call = rlang::caller_env()) {
  reference <- vapply(curves, function(rows) sum(events[rows, 2]), numeric(1))
  if (all(reference > 0)) return(invisible(NULL))
  cli::cli_abort(
    c(
      "Rate ratios need at least one event in the second group (the reference).",
      i = "Swap the two groups to get the inverse of the ratio.",
      i = if (pool != "only" && nrow(events) > 1L) {
        "Studies without such events can only be used with {.code pool = \"only\"}."
      }
    ),
    call = call
  )
}

check_positive_nulls <- function(null_values, xlim, call = rlang::caller_env()) {
  if (is.numeric(null_values) && any(null_values <= 0, na.rm = TRUE)) {
    cli::cli_abort("Null values for rate ratios must be larger than 0.", call = call)
  }
  if (is.numeric(xlim) && any(xlim < 0, na.rm = TRUE)) {
    cli::cli_abort("{.arg xlim} must not contain negative rate ratios.", call = call)
  }
}

curve_names <- function(events, pool) {
  studies <- rownames(events)
  if (is.null(studies)) studies <- seq_len(nrow(events))
  c(if (pool != "only") studies, if (pool != "no") "Pooled")
}
