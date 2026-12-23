## NEWS and changes for the pvaluefunctions package

1.9.0
-------------

New features

  * New function `conf_dist_model()`: creates the plots directly from models fitted with `lm()`, `glm()` or `survival::coxph()`. The estimates, standard errors and degrees of freedom no longer have to be copied by hand.
  * New types `cohensd` and `cohensd_one`: exact confidence distributions for Cohen's d of two independent groups and of one sample or paired differences, based on the noncentral *t*-distribution. The help page of `conf_dist()` explains how to use them for Hedges' g.
  * New function `conf_dist_rateratio()`: confidence distribution for the ratio of two Poisson rates from the numbers of events and the exposures, without a normal approximation. Several studies can be pooled into one curve (Cunen & Hjort 2015).
  * New function `conf_dist_releffect()`: confidence distribution for the relative effect of two groups (Mann-Whitney effect, probability of superiority) with the C^2^ test of Schüürhuis et al. (2025), a normal approximation on the logit scale or the Brunner-Munzel test.
  * New argument `bounds` for `conf_dist()`: *p*-value and s-value functions for parameters with a known lower or upper bound, for estimates with a normal distribution (Wu & Neale 2012; Reiersrud et al. 2026).
  * `counternull_frame` now also contains the two-sided *p*-value (`p_two`), the one-sided *p*-value (`p_one`) and the s-value (`s_val`) of every null value. With the equivalence bounds as null values, this also gives the *p*-value of an equivalence test (see the help page of `conf_dist()`).
  * `aucc_frame` now also contains the AUCC ratio (`aucc_ratio`), a measure of the skewness of the *p*-value function (Held et al. 2025).
  * The help page of `conf_dist()` and the vignette now explain how to calculate S-intervals (Rovetta 2024).
  * Printing the results now shows a short summary instead of all points of the curves. The result is still a list and can be used as before.

Bug fixes

  * Differences of proportions: extreme null values (*p*-values below 1e-15) now also have a counternull. Previously it was `NA`.
  * Proportions: counternulls very close to 0 or 1 are now accurate. Previously they could be rounded to 0 or 1. They are `NA` if they are too close to 0 or 1 to be represented as a number between them.

1.8.1
-------------

This version was not released on CRAN.

Bug fixes

  * Pearson's correlation coefficient: half-integer sample sizes from 4.5 to 10.5 (e.g. effective sample sizes) no longer give wrong results or an error. They were caused by inaccurate values of `gsl::hyperg_2F1()`.
  * Pearson's correlation coefficient: counternulls of extreme null values are now accurate far in the tails.
  * S-values stay finite and confidence limits stay accurate for extremely small tail probabilities.
  * Differences of proportions: the curve now extends down to `plot_p_limit`. Previously it could stop early because the points were spaced too coarsely in the tails. This also makes the AUCC more accurate for small `n_values`.
  * Differences of proportions: all calculations now use the rounded success counts, and the AUCC no longer changes if the groups are reversed.
  * Proportions: Wilson limits for estimates of 0 or 1 no longer fall slightly outside of the unit interval because of rounding error. This gave `NaN` *p*-values for some sample sizes.
  * The AUCC of types based on the t- and normal distribution and of variances is now calculated by exact integration over the full range. Extremely remote null values no longer change it slightly, and it is `NA` whenever it does not exist, even for very small degrees of freedom.
  * The modes for Spearman's and Kendall's correlation and for proportions no longer depend on `n_values`.
  * Decreasing transformations (e.g. `100 * (1 - exp(x))`) now also reverse the confidence distribution and the one-sided hypotheses.
  * Plots of the confidence distribution (`plot_type = "cdf"`): the horizontal lines for the confidence levels now mark the probabilities at both confidence limits.
  * Plotting fixes: counternulls are drawn at their exact position and, on one-sided curves, in the colour of their half. Null values outside of an explicit `xlim` are no longer drawn in the margin of the plot. Null values that are shown in at least one panel are no longer reported as not shown. More than nine curves can be plotted together in different colours. Logarithmic x-axes no longer give the warning "NaNs produced" if a curve includes values of zero or less.

Changes

  * The gsl package and the GNU Scientific Library are no longer needed. The hypergeometric function for Pearson's correlation coefficient is now calculated in base R, which is also faster.
  * `trans` must now be finite and monotone over the displayed range and for all returned confidence limits, null values and counternulls. Otherwise, an error is given. If this only fails beyond the displayed range, the transformed values there are `NA`.
  * Invalid colours (`col`) and two identical x limits (`xlim`) now give a clear error.

Internal changes

  * The code for the validation, the preparation of the curves, the AUCC and the plots was split into smaller functions.
  * `grDevices` was moved from the suggested to the imported packages.

1.8.0
-------------

Bug fixes

  * Point estimates for types based on the t- and normal distribution: the median is now exactly the estimate. Previously it was read off a coarse grid and could be far off, especially for small degrees of freedom. The mean is `NA` for `df <= 1` because it does not exist.
  * The shaded logarithmic part of the y-axis (`log_yaxis = TRUE`) now spans the whole logarithmic x-axis. Previously it stopped at x = 100.
  * The warnings for the approximations of Spearman's and Kendall's correlation now also apply to negative estimates.
  * Variances: the mean of the confidence distribution is now `NA` for `n <= 3` because it does not exist. Previously it was `Inf` for `n = 3` and a meaningless finite value for `n = 2`.
  * Differences of proportions: null values close to the estimated difference (inside the gap left by the continuity correction) no longer fail with "f() values at end points not of opposite sign". Their counternull is `NA`.
  * A logarithmic y-axis (`log_yaxis = TRUE`) no longer fails with "wrong sign in 'by' argument" if `plot_p_limit` is close to `cut_logyaxis` (e.g. one-sided with `plot_p_limit = 0.02`).
  * Pearson's correlation coefficient: the exact confidence distribution no longer exceeds 1 because of integration error close to r = 1. This gave negative *p*-values, `NaN` s-values and the warning "NaNs produced".
  * Pearson's correlation coefficient: very narrow distributions (large `n` and estimates close to -1 or 1, e.g. `estimate = 0.99` with `n = 500`) no longer fail with "f() values at end points not of opposite sign". The numerical integration missed the peak of the density.
  * The mean of the confidence distribution is now correct for narrow distributions of Spearman's and Kendall's correlation and of proportions. Previously, the numerical integration could miss the peak of the density and returned 0 (e.g. `type = "prop"` with `n = 1e6`).
  * Proportions of exactly 0 or 1 (`type = "prop"`) no longer give `NaN` *p*-values and s-values. Their mean now includes the probability mass at the boundary.
  * Differences of proportions with 0 or `n` successes no longer give the warning "NaNs produced".
  * Pearson's correlation coefficient: confidence limits, counternulls, median and mode are now found with a much smaller tolerance. Previously they could be noticeably off for narrow distributions (e.g. `estimate = 0.99` with `n = 500`: the tail probabilities at the limits of the 95% interval were 0.027 and 0.976 instead of 0.025 and 0.975).
  * Spearman's and Kendall's correlation and proportions: the median is now exactly the estimate. Previously it was read off the grid.
  * Proportions: the counternull is now computed exactly. Previously it was read off the grid and was inaccurate for small `n_values`.
  * Pearson's correlation coefficient: numerical integration now uses `abs.tol = 0` and `rel.tol = 1e-10`, counternulls are solved on the log-probability scale, the grid CDF is integrated incrementally from both tails, and `mode_fun()` searches the full `[-1, 1]` interval. This fixes severe tail inaccuracies for extreme counternulls, upper-tail cancellation (`p_two = 0`, `s_val = Inf`), and failures when `|estimate| > 0.99999`.
  * Extreme tail cancellation in `p_two`, `p_one` and `s_val` is eliminated across all distribution types by computing tail probabilities directly from the smaller tail rather than via `1 - 2 * abs(cdf - 0.5)`.
  * Variances: counternulls for extreme null values are now computed on the log-probability scale so they no longer overflow to `Inf` or underflow to `0`.
  * Heavy-tailed and narrow distributions (small `df` for *t*-based types, small `n` for variances, and narrow correlation distributions) now use a logit-uniform probability grid mapped through the quantile function so plots and AUCC remain accurate instead of starving the bulk.
  * AUCC is now `NA` when it does not exist (`df <= 1` for *t*-based types and `n <= 3` for variances), and `p_above_null` includes or linearly interpolates the null value so the split is exact (including inside the continuity-correction gap of `propdiff`).
  * Decreasing transformations (e.g. `100 * (1 - exp(x))`) now return ordered confidence limits (`lwr <= upr`) in `conf_frame`.
  * Boundary proportions (`estimate = 0` or `1` for `prop`, or degenerate boundary branches for `propdiff`) now return `NA` for the counternull because no opposite-side value shares the null's *p*-value.
  * `wilson_cicc()` now uses the proportion consistent with the rounded success count inside the square root, and `propdiff` with `n_values = 2` now spans both endpoints.
  * For `plot_type = "p_val"`, `p_one` and `s_val` are now masked on the exact same rows as `values` and `p_two` (`p_two < p_cutoff`).
  * Plotting fixes: `plot_type = "s_val"` no longer crashes when `plot_p_limit = 0`, `magnify_trans()` is now continuous and invertible above 1 for `inverted = FALSE`, confidence level labels now follow `x_scale` rather than `trans`, `alternative = "one_sided"` with `together = TRUE` and `same_color = TRUE` now respects `col`, one-sided Pearson curves now split colors at the median rather than the estimate, and faceted plots (`together = FALSE`) without an explicit `xlim` now preserve per-panel free x-axes and per-panel null-line filtering.
  * Input validation now rejects non-integer `n_values`, `cut_logyaxis` values that round to `0` at 10 decimal places when `log_yaxis = TRUE`, empty `est_names` for `propdiff`, and gives a clear error when `n` is omitted for `propdiff`.

Changes

  * `conf_dist()` now returns its results invisibly. The plot is still printed if `plot = TRUE`, but calling `conf_dist()` without assigning the result no longer prints all data frames to the console.
  * With `plot = FALSE`, the plot is no longer built in the background. As a consequence, the message about null values outside of the x-axis range only appears if a plot is created.

Documentation

  * The help page of `conf_dist()` now lists all returned elements. `aucc_frame` is always returned, not only if `plot = TRUE`.
  * The dependencies listed in the README and the vignette are up to date.
  * The help page of `conf_dist()` now states that the exact distribution is used for Pearson's correlation coefficient.
  * Fixed the inverted description of `same_color` in the help page and vignette, updated `trans` and `point_est` descriptions, fixed typos and a deprecated `size` aesthetic in the vignette, updated `README.md`, and fixed a minor punctuation typo in `DESCRIPTION`.

Internal changes

  * The plotting code of `conf_dist()` is now in a separate internal function.
  * `devtools` was removed from the suggested packages.
  * Generated vignette files and IDE workspace files are excluded from the package build.

1.7.0
-------------

Bug fixes

  * `x_scale = "logarithm"` is now honored. Previously only the automatic logarithmic scale for `trans = "exp"` worked.
  * Pearson's correlation coefficient: the exact distribution no longer fails with `n` larger than about 172 (overflow of the gamma function), and the counternull is now computed accurately for extreme tail probabilities. Several Pearson estimates in one call (`n` and `estimate` of length > 1) no longer fail.
  * The lengths of `stderr`, `df`, `tstat` and `estimate` are now checked correctly. Previously a mismatch of the third argument went unnoticed.
  * `trans` can now be a function as documented, not only the name of a function. Names are no longer forced to lower case when looking up the function (a lower case name is still tried as a fallback), functions defined inside the calling function are found, and the transformation function does not need an argument named `x`.
  * An invalid `type` now gives an informative error message.
  * One-sided confidence limits for proportions (`type = "prop"`) now use the matching two-sided level (`2 * conf_level - 1`) like all other types. Previously, the two-sided interval of level `conf_level` was returned.
  * The labels for the confidence levels no longer trigger a deprecation warning with ggplot2 4.0.0 or later (`label.size`).
  * Null values that are outside of the plotting area or whose counternull is missing no longer cause errors when plotting.

Input validation

  * Inputs are now validated up front and give informative errors, e.g. for missing values, non-positive standard errors, degrees of freedom or sample sizes, non-logical flags, an invalid `n_values`, `plot_p_limit`, `cut_logyaxis`, `nrow` or `ncol`, and duplicated `est_names`.
  * Correlation coefficients of exactly -1 or 1 are rejected. The minimum sample size is 4 for Pearson's correlation (n = 3 never worked).
  * t-statistics must be non-zero and have the same sign as the estimates.
  * A message is printed if confidence levels are ignored because they are too low for the alternative.

Internal changes

  * Code is split into several files, duplicated code was removed and imports are now explicit. `ggplot2 (>= 3.5.0)` and `scales (>= 1.3.0)` are now required (`transform` instead of `trans`, `new_transform()`).
  * `README.Rmd` and tooling files are now correctly excluded from the package build.
  * Added a testthat test suite (closed-form checks against `stats`, input validation, plot properties and regression tests against the results of version 1.6.3).

1.6.3
-------------

  * Deprecated arguments in ggplot2 were changed, such as "size" in "geom_line". No more messages should appear now.
  * Small changes in the references in the vignette.

1.6.2
-------------

  * The calculations for Pearson's correlation coefficient now use the exact distribution described in a preprint by Gunnar Taraldsen (2020). This makes the use of the gsl package necessary because the calculations involve the Gaussian hypergeometric function (2F1). Warning: This can make the calculations drastically longer if a high value of `n_values` is used.
  * The function `conf_dist` now also calculates the proportion of the AUCC that lies above any specified null values.
  * Small changes in the help page for `conf_dist`.

1.6.1
-------------

  * Fixed a bug concerning the calculation of Newcombe's Wilson score interval with continuity correction for the difference of two proportions.
  * Removed the "cairo" device from pngs in the vignette.

1.6.0
-------------

  * The returned data frame is now sorted for convenience; this is purely cosmetic.
  * Dependence on R increased to R version 3.5.0
  * Added an option `same_color` to specify whether curves should be distinguished by colors or not if they are plotted together in the same graph. Can be useful if there are many curves plotted together.
  * Added an option `plot_legend` to specify whether a legend should be drawn if multiple curves are plotted together and distinguished by color (i.e. `same_color = FALSE` and `together = TRUE`).
  * Added an option `col` to specify the color of the curves if they are not to be distinguished by color (i.e. `same_color = FALSE`).
  * Areas under the confidence curves (AUCC) according to Berrar (2017) are now calculated and returned. They offer a way to compare multiple estimates with respect to their precision. The AUCC is calculated on the untransformed scale using numerical integration (trapezoidal integration) implemented in the `pracma` package which is now imported.
  * Removed data link to external data (UCLA) in an example (odds ratio). Certificates for this site apparently expired.


1.5.0
-------------

  * Vignette, README and DESCRIPTION updated to reflect that the newest version of ggplot2 (3.2.1) fixes the former bug with `sec_axis`.
  * Added an option `plot` to `conf_dist` that controls whether a plot is created or not. If users want to create their own plots, they can set this option to `FALSE` and use the returned data (`res_frame`) which is the basis for the plots to create them.
  

1.4.0
-------------
  
  * Added option `inverted` which allows users to plot p-value functions, s-value functions and confidence distributions with the y-axis inverted.
  * Added a new example showing a *p*-value function for an odds ratio with an inverted y-axis (cf. Bender et al. 2005).
  * The option `xlim` is now strictly enforced: Any null values that are outside of the specified x-axis-limits are not plotted and a corresponding message is printed out as information.
  * Added new option `x_scale` to manually force the scaling of the x-axis.
  * Added two more examples in the vignette replicating Figure 1 and Figure 2 from Bender et al. (2005).
  * Various smaller bug fixes and improvements: Fixed some checks, fixed plotting vertical lines for null values.

1.3.0
-------------

  * NEWS file was converted to an .md file.
  * Users can now provide a title for the plot (option `title`).
  * Users can now provide titles for the primary and secondary y-axis (options `ylab` and `ylab_sec`).
  * Users can now specify the number of rows `nrow` and columns `ncol` to be used in `facet_wrap` (ggplot2) when multiple estimates are plotted separately (option `together = FALSE`).
  * Changed some of the examples: Changed option `log_yaxis = TRUE` to `log_yaxis = FALSE`.
  * Code: Changed logical checks `x == TRUE` and `x == FALSE` to `isTRUE(x)` and to `isFALSE(x)`.
  * Code: Checked and improved/fixed some of the initial consistency/input checks that are performed at the beginning of the function.

1.2.0
-------------

  * Added option `plot_counternull` to plot the counternull value(s) on the graphics if applicable and possible.
  * Effect sizes on the log-scale (e.g. Odds ratio, Hazard ratio, Incidence rate ratio) are now plotted on a logarithmic x-axis so that the p-value function is symmetric around the point estimate.
  * The default is now to omit a logarithmic part of the y-axis.
  * Warnings from ggplot2 are now suppressed during the function call.
  * Not interesting for practitioners: Source code for creating the plots was cleaned up and more comments were added.

1.1.0
-------------

  * Improved vignette with reduced figure size and several orthographic errors fixed. Added a new example (difference between proportions)
  * New estimate type implemented: Difference between two independent proportions (`type = "propdiff"`) based on Wilson's interval (see Newcombe (1998) for details)

1.0.0
-------------

  * Initial release
