# Plot of the results of conf_dist(). `res` contains the transformed and
# labelled frames, `text_frame` the labels of the confidence levels (NULL if
# there are none) and `n_est` the number of estimates.

plot_conf_dist <- function(
  res,
  text_frame,
  n_est,
  plot_type,
  alternative,
  x_scale,
  xlim,
  xlim_supplied = FALSE,
  p_cutoff,
  log_yaxis,
  cut_logyaxis,
  inverted,
  together,
  same_color,
  plot_legend,
  col,
  nrow,
  ncol,
  title,
  xlab,
  ylab,
  ylab_sec,
  one_sided_axis = TRUE
) {
  # Set variable to be plotted on y-axis depending on the type of the plot

  y_var <- switch(
    plot_type,
    p_val = "p_two",
    cdf = "conf_dist",
    pdf = "conf_dens",
    s_val = "s_val"
  )

  # Set label of the x-axis if not provided

  if (is.null(xlab)) {
    xlab <- "Estimate"
  }
  ylab <- axis_labels(plot_type, ylab, ylab_sec)
  # Create a ggplot2-object with no geoms.
  facet <- n_est >= 2L && !together
  free_facets <- facet && !xlim_supplied
  plot_data <- visible_rows(
    res$res_frame, x_scale, p_cutoff,
    trim = free_facets && plot_type %in% c("cdf", "pdf")
  )

  p <- ggplot(
    plot_data,
    aes(x = .data$values, y = .data[[y_var]], group = .data$variable)
  ) +
    theme_bw()

  # Multiple estimates that are plotted in the same graph
  multi_together <- isTRUE(together) && n_est >= 2
  p <- add_curves(p, alternative, multi_together, same_color, col, plot_legend)
  p <- p + xlab(xlab) + ylab(ylab$primary)
  p <- add_y_axis(
    p, plot_type, alternative, log_yaxis, cut_logyaxis, p_cutoff,
    inverted, ylab$secondary
  )
  p <- add_x_axis(p, x_scale, xlim, free_facets, plot_type, nrow, ncol, facet)

  # Place horizontal guides below the vertical lines and their labels.
  if (NROW(text_frame) > 0) {
    p <- p + geom_hline(yintercept = text_frame$p_value, linetype = 2)
  }
  if (!is.null(res$counternull_frame)) {
    p <- add_null_lines(
      p, res$counternull_frame, x_scale, if (xlim_supplied) xlim,
      facet
    )
  }
  if (NROW(text_frame) > 0) p <- add_level_labels(p, text_frame)
  p <- add_markers(p, plot_data, alternative, multi_together, same_color, col)
  p <- style_curve_plot(p, title)
  if (one_sided_axis) return(p)
  p + theme(
    axis.title.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank()
  )
}

# Drop what the axes cannot show. With free x-axes, `trim` removes the extreme
# tails of cdf/pdf curves so each panel frames its own bulk.
visible_rows <- function(rows, x_scale, p_cutoff, trim) {
  if (x_scale %in% "log") rows$values[which(rows$values <= 0)] <- NA_real_
  if (trim) rows <- rows[is.na(rows$p_two) | rows$p_two >= p_cutoff, ]
  rows
}

# Fill only missing labels, preserving custom expressions.
axis_labels <- function(plot_type, ylab, ylab_sec) {
  # Set label of the primary and secondary y-axis depending on the type of the plot

  if (is.null(ylab)) {
    ylab <- switch(
      plot_type,
      p_val = expression(paste(
        italic("P"),
        "-value (two-sided) / Significance level" ~ alpha,
        sep = ""
      )),
      cdf = "Confidence distribution",
      pdf = "Confidence density",
      s_val = expression(paste(
        "Surprisal in bits (two-sided ",
        ~ italic("P"),
        "-value)",
        sep = ""
      ))
    )
  }

  if (is.null(ylab_sec)) {
    ylab_sec <- switch(
      plot_type,
      p_val = expression(paste(
        italic("P"),
        "-value (one-sided) / Significance level" ~ alpha,
        sep = ""
      )),
      s_val = expression(paste(
        "Surprisal in bits (one-sided ",
        ~ italic("P"),
        "-value)",
        sep = ""
      ))
    )
  }
  list(primary = ylab, secondary = ylab_sec)
}

# Select colours for overlaid estimates or the halves of a one-sided curve.
add_curves <- function(p, alternative, multi_together, same_color, col, plot_legend) {
  # If 2 or more estimates are plotted together, differentiate them by color (if user did not specify "same_color = TRUE")

  if (multi_together && !same_color) {
    p <- p + aes(colour = .data$variable)
  }

  if (alternative == "one_sided" && !multi_together) {
    # For only one one-sided p-value curve, set the colors to black and blue
    # (or to the specified color if "same_color = TRUE")
    curve_colours <- if (same_color) c(col, col) else c("black", "#08A9CF")

    p <- p +
      geom_line(aes(colour = .data$hypothesis), na.rm = TRUE, linewidth = 1.5) +
      scale_colour_manual(values = curve_colours) +
      theme(
        legend.position = "none"
      )
  } else if (!multi_together || isTRUE(same_color)) {
    # Single two-sided curve, faceted two-sided curves, or multiple curves
    # plotted together in a single color (two-sided or one-sided)
    p <- p + geom_line(na.rm = TRUE, linewidth = 1.5, colour = col)
  } else {
    palette <- curve_palette(nlevels(p$data$variable))
    p <- p +
      geom_line(na.rm = TRUE, linewidth = 1.5) +
      palette +
      theme(
        legend.position = if (isTRUE(plot_legend)) "top" else "none",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15)
      )
  }
  p
}

# Set1 has only nine colours. Use a scalable hue palette for larger sets.
curve_palette <- function(count) {
  if (count <= 9) return(scale_colour_brewer(palette = "Set1", name = ""))
  scale_colour_manual(values = scales::hue_pal()(count), name = "")
}

# Keep the data transformation and both axes together for each plot type.
add_y_axis <- function(
  p, plot_type, alternative, log_yaxis, cut_logyaxis, p_cutoff, inverted, ylab_sec
) {
  if (plot_type == "s_val") return(add_surprisal_axis(p, inverted, ylab_sec))
  if (plot_type %in% c("cdf", "pdf")) {
    trans <- if (plot_type == "cdf" && inverted) "reverse" else "identity"
    return(p + scale_y_continuous(
      transform = trans, breaks = scales::pretty_breaks(n = 10)
    ))
  }

  # Transform cutoff for log-y-axis if applicable

  if (alternative %in% "one_sided") {
    if (cut_logyaxis > 0.5) {
      cut_logyaxis <- 0.5
    }
    cut_logyaxis_one <- cut_logyaxis
    cut_logyaxis <- cut_logyaxis_one * 2
  } else {
    cut_logyaxis_one <- cut_logyaxis / 2
  }
  if (log_yaxis && p_cutoff < cut_logyaxis) {
    return(add_log_axis(p, p_cutoff, cut_logyaxis, cut_logyaxis_one, inverted, ylab_sec))
  }
  y_scale <- if (isTRUE(inverted)) scale_y_reverse else scale_y_continuous

  p <- p +
    y_scale(
      breaks = seq(0, 1, 0.1),
      sec.axis = sec_axis(
        ~ . * (1 / 2),
        name = ylab_sec,
        breaks = seq(0, 1, 0.1) / 2
      )
    )
  p
}

# Mixed linear/logarithmic p-value axes share a single two-sided cutoff.
add_log_axis <- function(
  p, p_cutoff, cut_logyaxis, cut_logyaxis_one, inverted, ylab_sec
) {
  # Labeller functions for custom log-scale

  lab_onesided <- Vectorize(function(x) {
    if (!is.na(x) && (x < cut_logyaxis_one) && (round((x %% 1) * 10) == 0)) {
      sprintf("%.5g", x)
    } else {
      sprintf("%.2f", x)
    }
  })

  lab_twosided <- Vectorize(function(x) {
    if (!is.na(x) && (x <= cut_logyaxis) && (round((x %% 1) * 10) == 0)) {
      sprintf("%.5g", x)
    } else {
      sprintf("%.1f", x)
    }
  })
  lower_ylim_two <- round(10^(ceiling(round(log10(p_cutoff), 5))), 10)
  lower_ylim_one <- round(10^(ceiling(round(log10(p_cutoff / 2), 5))), 10)

  # Both axes need at least one power of ten below their cutoff
  if (
    lower_ylim_two <= cut_logyaxis && lower_ylim_one <= cut_logyaxis_one
  ) {
    # Split the breaks into two parts: i) below the cutoff i.e. the logarithmic part and ii) the linear part above the cutoff

    breaks_two <- c(
      10^(seq(log10(lower_ylim_two), log10(cut_logyaxis), by = 1)),
      seq(ceiling(cut_logyaxis / 0.1) * 0.1, 1, by = 0.1)
    )
    breaks_one <- c(
      10^(seq(log10(lower_ylim_one), log10(cut_logyaxis_one), by = 1)),
      seq(ceiling(cut_logyaxis_one / 0.05) * 0.05, 0.5, 0.05)
    )
  } else {
    breaks_two <- seq(ceiling(cut_logyaxis / 0.1) * 0.1, 1, by = 0.1)
    breaks_one <- seq(ceiling(cut_logyaxis_one / 0.05) * 0.05, 0.5, 0.05)
  }

  # Remove possible duplicates

  breaks_two <- unique(breaks_two)
  breaks_one <- unique(breaks_one)

  # The inverted axis uses the reversed limits and the reversed transformation
  y_limits <- if (isTRUE(inverted)) c(1, p_cutoff) else c(p_cutoff, 1)
  y_transform <- magnify_trans(
    rev = isTRUE(inverted),
    interval_low = cut_logyaxis,
    interval_high = 1,
    reducer = cut_logyaxis,
    reducer2 = 8
  )

  p <- p +
    scale_y_continuous(
      limits = y_limits,
      breaks = breaks_two,
      labels = lab_twosided,
      transform = y_transform,
      sec.axis = sec_axis(
        transform = ~ . * (1 / 2),
        name = ylab_sec,
        breaks = breaks_one,
        labels = lab_onesided
      )
    ) +
    # I() gives panel coordinates, which bypass the x-axis transformation
    # (-Inf or 0 would be NaN or -Inf on a logarithmic x-axis)
    annotate(
      "rect",
      xmin = I(0),
      xmax = I(1),
      ymin = p_cutoff,
      ymax = cut_logyaxis,
      alpha = 0.1,
      colour = "#E6E6E6"
    )
  p
}

# Surprisal on the one-sided secondary axis is one bit higher.
add_surprisal_axis <- function(p, inverted, ylab_sec) {
  plot_data <- p$data
  # Use finite s-values only so plot_p_limit = 0 or extreme tails do not
  # produce Inf limits that crash pretty_breaks().
  finite_s <- plot_data$s_val[is.finite(plot_data$s_val)]
  s_val_max <- if (length(finite_s) > 0L) max(finite_s) else 1

  # The inverted axis is a regular axis with the limits in ascending order
  # while the default axis is a reversed axis
  if (isTRUE(inverted)) {
    y_scale <- scale_y_continuous
    y_limits <- c(0, s_val_max)
  } else {
    y_scale <- scale_y_reverse
    y_limits <- c(s_val_max, 0)
  }

  p <- p +
    y_scale(
      limits = y_limits,
      breaks = scales::pretty_breaks(n = 10)(c(0, s_val_max)),
      sec.axis = sec_axis(
        transform = ~ . + log2(2),
        name = ylab_sec,
        breaks = scales::pretty_breaks(n = 10)(c(1, s_val_max + 1))
      )
    )
  p
}

# Apply explicit limits consistently across facets, retaining automatic free
# panel scales when no limits were requested.
add_x_axis <- function(p, x_scale, xlim, free_facets, plot_type, nrow, ncol, facet) {
  if (x_scale %in% "log") {
    # Plot x-axis on a log-scale (can't set "xlim" here, because then the gray area cannot be added!)
    p <- p +
      scale_x_continuous(
        transform = "log",
        breaks = scales::pretty_breaks(n = 10)
      )
  } else {
    p <- p + scale_x_continuous(breaks = scales::pretty_breaks(n = 10))
  }

  # Set x-limits unless faceting multiple estimates with free x-scales

  if (!free_facets) {
    p <- p + coord_cartesian(xlim = xlim, expand = TRUE)
  }

  #-----------------------------------------------------------------------------
  # Facets for multiple estimates not plotted together
  #-----------------------------------------------------------------------------

  if (facet) {
    p <- p +
      facet_wrap(
        vars(.data$variable),
        nrow = nrow,
        ncol = ncol,
        scales = if (plot_type %in% "pdf") "free" else "free_x"
      )
  }
  p
}

# Automatic limits depend on the panel and may be on a transformed scale.
outside_panels <- function(p, null_lines, x_scale, facet) {
  built <- ggplot_build(p)
  panel_params <- built$layout$panel_params

  # Check each null value against its corresponding panel's x-axis range
  if (facet) {
    panel_idx <- as.integer(
      built$layout$layout$PANEL[
        match(null_lines$variable, built$layout$layout$variable)
      ]
    )
  } else {
    panel_idx <- rep(1L, nrow(null_lines))
  }

  vapply(
    seq_len(nrow(null_lines)),
    function(k) {
      x_range <- panel_params[[panel_idx[k]]]$x.range
      # On a log x-axis, panel x.range is on the natural-log scale
      plot_limits <- if (x_scale %in% "log") exp(x_range) else x_range
      val <- null_lines$null_value[k]
      is.na(val) || (val <= plot_limits[1]) || (val >= plot_limits[2])
    },
    logical(1L)
  )
}

# Explicit limits are inclusive and exclude the extra ggplot panel margin.
add_null_lines <- function(p, null_lines, x_scale, xlim, facet) {
  if (is.null(xlim)) {
    is_outside <- outside_panels(p, null_lines, x_scale, facet)
  } else {
    x <- null_lines$null_value
    is_outside <- is.na(x) | x < xlim[1] | x > xlim[2]
  }
  null_outside_plot <- which(is_outside)

  if (length(null_outside_plot) > 0) {
    # Print a message that shows which null values were outside of the x-axis limits.
    # With separate panels, a null value can still be shown in another panel.
    nulls_outside <- setdiff(
      null_lines$null_value[null_outside_plot],
      null_lines$null_value[-null_outside_plot]
    )
    if (length(nulls_outside) > 0) {
      cli::cli_inform(
        "The following null values are outside of the x-axis range and are not shown: {.val {nulls_outside}}"
      )
    }

    null_lines <- null_lines[-null_outside_plot, , drop = FALSE]
  }

  if (nrow(null_lines) > 0L) {
    p <- p +
      geom_vline(
        data = null_lines,
        aes(xintercept = .data$null_value),
        linetype = 1,
        linewidth = 0.5
      )
  }
  p
}

# Place labels in panel coordinates so a log x-axis needs no special case.
add_level_labels <- function(p, text_frame) {
  # Boxes without border; `label.size` was deprecated in ggplot2 4.0.0
  border_args <- if (utils::packageVersion("ggplot2") >= "4.0.0") {
    list(linewidth = 0)
  } else {
    list(label.size = NA)
  }

  p <- p +
    do.call(
      geom_label,
      c(
        list(
          data = text_frame,
          mapping = aes(
            x = .data$theor_values,
            y = .data$p_value,
            label = .data$label
          ),
          inherit.aes = FALSE,
          parse = TRUE,
          size = 5.5,
          hjust = "inward"
        ),
        border_args
      )
    )
  p
}

# Draw the exact evaluated marker rows as a separate point layer.
add_markers <- function(p, rows, alternative, multi_together, same_color, col) {
  points <- rows[!is.na(rows$counternull) & !is.na(rows$values), , drop = FALSE]
  if (!nrow(points)) return(p)
  # Markers have the colour of their curve (see add_curves())
  by_half <- alternative == "one_sided" && !multi_together
  if (by_half || (multi_together && !same_color)) {
    colour_by <- if (by_half) "hypothesis" else "variable"
    p <- p +
      geom_point(
        data = points,
        aes(x = .data$values, y = .data$counternull, colour = .data[[colour_by]]),
        size = 4,
        shape = 21,
        fill = "white",
        stroke = 1.7
      ) +
      guides(colour = guide_legend(override.aes = list(pch = NA)))
  } else {
    p <- p +
      geom_point(
        data = points,
        aes(x = .data$values, y = .data$counternull),
        colour = col,
        size = 4,
        shape = 21,
        fill = "white",
        stroke = 1.7
      )
  }
  p
}

# Common typography for all four plot types.
style_curve_plot <- function(p, title) {
  p <- p +
    theme(
      axis.title.y.left = element_text(
        colour = "black",
        size = 17,
        hjust = 0.5,
        margin = margin(0, 10, 0, 0)
      ),
      axis.title.y.right = element_text(
        colour = "black",
        size = 17,
        hjust = 0.5,
        margin = margin(0, 0, 0, 10)
      ),
      axis.title.x = element_text(colour = "black", size = 17),
      axis.text.x = element_text(colour = "black", size = 15),
      axis.text.y = element_text(colour = "black", size = 15),
      panel.grid.minor.y = element_blank(),
      plot.title = element_text(face = "bold"),
      strip.text.x = element_text(size = 15)
    )

  #-----------------------------------------------------------------------------
  # Add title and labels if specified
  #-----------------------------------------------------------------------------

  if (!is.null(title)) {
    p <- p + ggtitle(title)
  }

  p
}
