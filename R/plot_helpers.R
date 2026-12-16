# Custom y-axis transformations (logarithmic below a cutoff, linear above).

# Define new mixed scale: log for p <= interval_low, else linear

# With rev = TRUE the transformation is mirrored for an inverted y-axis.
magnify_trans <- function(
  interval_low = 0.05,
  interval_high = 1,
  reducer = 0.05,
  reducer2 = 8,
  rev = FALSE
) {
  sgn <- if (rev) -1 else 1
  # Keep the upper branch continuous at interval_high for both orientations
  offset <- interval_high

  # Apply `below` to the elements < interval_low and `above` to the elements
  # > interval_high; all other elements (and NAs) are left unchanged.
  piecewise <- function(x, below, above) {
    low <- which(x < interval_low)
    high <- which(x > interval_high)
    x[low] <- below(x[low])
    x[high] <- above(x[high])
    x
  }

  trans <- function(x) {
    sgn *
      piecewise(
        x,
        function(x) log10(x / reducer) / reducer2 + interval_low,
        function(x) {
          log10((x - interval_high) / reducer + interval_high) /
            reducer2 +
            offset
        }
      )
  }

  inv <- function(x) {
    piecewise(
      sgn * x,
      function(x) 10^(-(interval_low - x) * reducer2) * reducer,
      function(x) {
        interval_high +
          10^((x - offset) * reducer2) * reducer -
          interval_high * reducer
      }
    )
  }

  scales::new_transform(
    name = if (rev) "customlog_rev" else "customlog",
    transform = trans,
    inverse = inv,
    domain = c(1e-16, Inf)
  )
}

# Internal helper: data frame with the positions and labels of the confidence
# levels that are displayed in the plot.
make_text_frame <- function(conf_level, alternative) {
  # I(0) and I(1) are panel NPC coordinates (left/right edge) that bypass the
  # x-axis scale transformation, placing labels identically without warnings
  # on both linear and logarithmic x-axes.
  theor_values <- switch(
    alternative,
    two_sided = I(rep(0, length(conf_level))),
    one_sided = I(rep(1, length(conf_level)))
  )

  p_value <- switch(
    alternative,
    two_sided = 1 - conf_level,
    one_sided = 2 * (1 - conf_level)
  )

  data.frame(
    label = (1 - conf_level),
    theor_values = theor_values,
    p_value = p_value
  )
}

# CDF endpoints have different heights from a two-sided p-value curve.
# Filter by the same underlying two-sided cutoff before mapping the guides.
curve_guides <- function(conf_level, alternative, plot_type, p_cutoff) {
  if (is.null(conf_level) || plot_type == "pdf") return(NULL)
  frame <- make_text_frame(conf_level, alternative)
  keep <- frame$p_value >= p_cutoff
  if (plot_type == "cdf") {
    heights <- conf_limit_probs(conf_level[keep], alternative)
    return(data.frame(
      label = heights, theor_values = I(rep(0, length(heights))),
      p_value = heights
    ))
  }
  frame <- frame[keep, , drop = FALSE]
  if (plot_type == "s_val") frame$p_value <- -log2(frame$p_value)
  frame
}
