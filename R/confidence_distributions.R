#========================================================================
# Construct confidence distributions, densities and p-value functions
# Author: Denis Infanger
# Creation date (dd.mm.yyyy): 22.09.2018
#========================================================================

#' Create and Plot \emph{P}-Value Functions, S-Value Functions, Confidence Distributions and Confidence Densities
#'
#' The function \code{conf_dist} generates confidence distributions (cdf), confidence densities (pdf), Shannon surprisal (s-value) functions and \emph{p}-value functions for several commonly used estimates. In addition, counternulls (see Rosenthal et al. 1994), point estimates and the area under the confidence curve (AUCC) are calculated.
#'
#' \emph{P}-value functions and confidence intervals are calculated based on the \emph{t}-distribution for \emph{t}-tests, linear regression coefficients, and gamma regression models (GLM). The normal distribution is used for logistic regression, Poisson regression and Cox regression models. For Pearson's correlation coefficient, the exact confidence distribution is used (see Taraldsen 2023). For Spearman's and Kendall's correlation coefficients, Fisher's transform is used using the corresponding variances (see Bonett et al. 2000). \emph{P}-value functions and confidence intervals for variances are constructed using the chi-squared distribution. Finally, Wilson's score intervals are used for one proportion. For differences of proportions, the Wilson score interval with continuity correction is used (Newcombe 1998). For Cohen's d of one sample or two independent groups, the exact confidence distribution based on the noncentral \emph{t}-distribution is used (Cumming & Finch 2001). It assumes normally distributed values and, for two groups, equal variances.
#'
#' @param estimate Numerical vector containing the estimate(s). For `propdiff`, all calculations use the rounded success counts `round(estimate * n)` divided by the corresponding sample sizes. For `cohensd`, the mean difference divided by the pooled standard deviation. For `cohensd_one`, the difference between the mean and its reference value divided by the standard deviation. Both without a correction for small samples (see the section on Hedges' g).
#' @param n Numerical vector containing the sample size(s). Required for correlations, variances, proportions, differences between proportions and Cohen's d. Must be equal to the number of estimates, except for `cohensd`, which needs the sizes of both groups for every estimate, e.g. `n = c(n1, n2)` for one and `n = c(n1, n2, n1, n2)` for two estimates. Must be whole numbers for proportions and differences between proportions.
#' @param df Numerical vector containing the degrees of freedom. Required for statistics based on the \emph{t}-distribution (e.g. linear regression) and \emph{t}-tests. Must be equal to the number of estimates.
#' @param stderr Numerical vector containing the standard error(s) of the estimate(s). Required for statistics based on the \emph{t}-distribution (e.g. linear regression) and the normal distribution (e.g. logistic regression). Must be equal to the number of estimates.
#' @param tstat Numerical vector containing the \emph{t}-statistic(s). Required for \emph{t}-tests (means and mean differences). Must be equal to the number of estimates.
#' @param type String indicating the type of the estimate. Must be one of the following: \code{ttest}, \code{linreg}, \code{gammareg}, \code{general_t}, \code{logreg}, \code{poisreg}, \code{coxreg}, \code{general_z}, \code{pearson}, \code{spearman}, \code{kendall}, \code{var}, \code{prop}, \code{propdiff}, \code{cohensd} (two independent groups), \code{cohensd_one} (one sample or paired data).
#' @param plot_type String indicating the type of plot. Must be one of the following: \code{cdf} (confidence distribution), \code{pdf} (confidence density), \code{p_val} (\emph{p}-value function, the default), \code{s_val} (Surprisal value functions). For differences between independent proportions, only \emph{p}-value functions and Surprisal values are available.
#' @param n_values (optional) Integer indicating the number of points that are used to generate the graphics. Must be a whole number of at least 2. The higher this number, the higher the computation time and resolution.
#' @param est_names (optional) String vector indicating the names of the estimate(s). Must be equal to the number of estimates (or length 1 for \code{propdiff}).
#' @param conf_level (optional) Numerical vector indicating the confidence level(s). Must be between 0 and 1. On CDF plots, horizontal lines show the probabilities at the lower and upper limits.
#' @param null_values (optional) Numerical vector indicating the null value(s) in the plot on the \emph{untransformed (original)} scale. Null values must be positive for variances, lie strictly between 0 and 1 for single proportions, and lie between -1 and 1 for correlations and differences of proportions. For example: The null value for an odds ratio of 1 is 0 on the log-odds scale. If x limits are specified with \code{xlim}, all null values outside of the specified x limits are ignored for plotting and a message is printed.
#' @param trans (optional) Transformation function applied to the parameter values, confidence limits, counternulls and point estimates. Can be a function or the name of a function (as a string), e.g. \code{"exp"} for an exponential transformation of log-odds in logistic regression. A custom function must be vectorized and receives the values to be transformed as its first argument. The function must be monotone and return one finite value per input over the displayed range (see \code{plot_p_limit} and \code{xlim}). If it does not beyond that range, the values there are missing in the returned data. A decreasing transformation reverses the confidence distribution and the one-sided hypotheses. Ignored (reset to \code{"identity"}) for correlations, variances, proportions and differences of proportions. Note that \code{trans} is applied pointwise (the confidence density \code{conf_dens} is not Jacobian-adjusted, and for nonlinear transformations \code{est_mean} and \code{est_mode} are transformed pointwise from the untransformed scale).
#' @param alternative String indicating if the confidence level(s) are two-sided or one-sided. Must be one of the following: \code{two_sided}, \code{one_sided}.
#' @param log_yaxis Logical. Indicating if a portion of the y-axis should be displayed on the logarithmic scale.
#' @param cut_logyaxis Numerical value indicating the threshold below which the y-axis will be displayed logarithmically. Must lie between 0 and 1.
#' @param xlim (optional) Optional numerical vector of length 2 (x1, x2) indicating the limits of the x-axis on the \emph{untransformed} scale if \code{trans} is not \code{identity}. The scale of the x-axis set by \code{x_scale} does not affect the x limits. For example: If you want to plot \emph{p}-value functions for odds ratios from logistic regressions, the limits have to be given on the log-odds scale if \code{trans = "exp"}. Note that x1 > x2 is allowed but then x2 will be the left limit and x1 the right limit (i.e. the limits are sorted before plotting). Null values (specified in \code{null_values}) that are outside of the specified limits are ignored and a message is printed.
#' @param together Logical. Indicating if graphics for multiple estimates should be displayed together or on separate plots.
#' @param plot_legend Logical. Indicating if a legend should be plotted if multiple curves are plotted together with different colors (i.e. \code{together = TRUE} and \code{same_color = FALSE}).
#' @param same_color Logical. Indicating if curves should be drawn in the same color instead of being distinguished by color when plotted together (i.e. \code{together = TRUE}). Setting this to \code{TRUE} also disables the default behavior that the two halves of a curve are plotted in different colors for a one-sided alternative.
#' @param col String indicating the colour of the curves. Only relevant for single curves, multiple curves not plotted together (i.e. \code{together = FALSE}) and multiple curves plotted together but with the option \code{same_color} set to \code{TRUE}.
#' @param nrow (optional) Integer greater than 0 indicating the number of rows when \code{together = FALSE} is specified for multiple estimates. Used in \code{facet_wrap} in ggplot2.
#' @param ncol (optional) Integer greater than 0 indicating the number of columns when \code{together = FALSE} is specified for multiple estimates. Used in \code{facet_wrap} in ggplot2.
#' @param plot_p_limit Numerical value indicating the lower limit of the y-axis. Must be greater than 0 for a logarithmic scale (i.e. \code{log_yaxis = TRUE}). The default is to omit plotting \emph{p}-values smaller than 1 - 0.999 = 0.001.
#' @param plot_counternull Logical. Indicating if the counternull should be plotted as a point. Only available for \emph{p}-value functions and s-value functions. Counternull values that are outside of the plotted functions are not shown.
#' @param title (optional) String containing a title of the plot.
#' @param xlab (optional) String indicating the label of the x-axis.
#' @param ylab (optional) String indicating the title for the primary (left) y-axis.
#' @param ylab_sec (optional) String indicating the title for the secondary (right) y-axis.
#' @param inverted Logical. Indicating the orientation of the y-axis for the \emph{P}-value function (\code{p_val}), S-value function (\code{s_val}) and the confidence distribution (\code{cdf}). By default (i.e. \code{inverted = FALSE}) small \emph{P}-values are plotted at the bottom and large ones at the top so that the cusp of the \emph{P}-value function is at the top. By setting \code{inverted = TRUE}, the y-axis is inverted. Ignored for confidence densities.
#' @param x_scale String indicating the scaling of the x-axis. The default is to scale the x-axis logarithmically if the transformation specified in \code{trans} is "exp" (exponential) and linearly otherwise. The option \code{linear} (can be abbreviated) forces a linear scaling and the option \code{logarithm} (can be abbreviated) forces a logarithmic scaling, regardless what has been specified in \code{trans}. A logarithmic x-axis requires positive x limits.
#' @param plot Logical. Should a plot be created (\code{TRUE}, the default) or not (\code{FALSE}). \code{FALSE} can be useful if users want to create their own plots using the returned data from the function. If \code{FALSE}, no ggplot2 object is returned.
#' @param bounds (optional) Numerical vector of length 2 with the lowest and highest possible value of the parameter on the \emph{untransformed} scale, of which exactly one must be finite, e.g. `c(0, Inf)` for a variance component that was estimated without constraints. Only for `logreg`, `poisreg`, `coxreg` and `general_z` (see the section on bounded parameters).

#' @return \code{conf_dist} invisibly returns a list with the following elements:
#'   * `res_frame`: A data frame with the parameter values (e.g. mean differences, odds ratios etc.), \emph{p}-values (one- and two-sided), s-values, confidence distributions and densities, variable names and type of hypothesis. If \code{plot_counternull = TRUE}, \code{null_values} is specified and \code{plot_type} is \code{"p_val"} or \code{"s_val"}, it also contains the counternulls to plot.
#'   * `conf_frame`: A data frame with the specified confidence level(s), the corresponding lower and upper limits and the variable names. \code{NULL} if \code{conf_level} was not specified.
#'   * `counternull_frame`: A data frame with the null values and their counternulls, two-sided \emph{p}-values (`p_two`), one-sided \emph{p}-values (`p_one`, the smaller of the two) and s-values (`s_val`, based on `p_two`). \code{NULL} if \code{null_values} were not specified. For proportions, the counternull is `NA` if the estimate is 0 or 1 or if the counternull rounds to either endpoint. For differences of proportions, null values so close to the estimate that the continuity-corrected curve has a gap there have no \emph{p}-value (`NA`).
#'   * `point_est`: A data frame with the mean, median and mode of the confidence densities.
#'   * `aucc_frame`: A data frame with the AUCC (area under the confidence curve, see Berrar 2017), calculated on the untransformed scale using full-support integrals for normal, Student's t and variance curves, and trapezoidal integration for the remaining types (`NA` when the AUCC does not exist, i.e. `df <= 1` for \emph{t}-based types or `n <= 3` for variances). When \code{null_values} is specified, it also contains the proportion of the AUCC that lies above each null value (`p_above_null`). The AUCC ratio (`aucc_ratio`, see Held et al. 2025) measures the skewness of the \emph{p}-value function. It is the difference between the areas above and below the peak of the curve, divided by the AUCC. It lies between -1 and 1. Symmetric curves have a ratio of 0 and curves with a longer tail towards larger values have a positive ratio. Like the AUCC, it refers to the untransformed scale.
#'   * `plot`: A ggplot2 object. Only if \code{plot = TRUE} was specified.
#'
#' The list has the class `conf_dist`, so that printing it shows a summary instead of all points of the curves (see [print.conf_dist()]).
#' @section Cohen's d for paired data:
#' Use `type = "cohensd_one"` if the mean of the paired differences was divided by the standard deviation of these differences (often called d_z), with the number of pairs as `n`. Versions that divide by the standard deviation of the measurements (e.g. d_av) have a different distribution and are not supported.
#' @section Hedges' g:
#' Hedges' g is Cohen's d multiplied by a correction factor J for small samples (Hedges 1981). Both estimate the same standardized mean difference and lead to the same \emph{p}-value function. If only g is known, convert it back with `d = g / J` and use `cohensd` or `cohensd_one`. The factor depends on the degrees of freedom `df`, which are `n1 + n2 - 2` for two groups and `n - 1` for one sample: `J <- exp(lgamma(df / 2) - lgamma((df - 1) / 2)) / sqrt(df / 2)`. If g was calculated with the approximation `J = 1 - 3 / (4 * df - 1)`, use that instead. The \emph{p}-value function has its peak close to d and not at g.
#' @section Bounded parameters:
#' If a parameter cannot be smaller (or larger) than a known value, `bounds` gives \emph{p}-values and confidence intervals that take this into account. They are based on the likelihood ratio test with its exact distribution for a normally distributed estimate (Wu & Neale 2012; Reiersrud et al. 2026). The intervals are never empty and have at least their nominal coverage.
#'
#' Supply `estimate` and `stderr` from an unconstrained analysis. If the estimate lies within the allowed range, the bounded and usual two-sided \emph{p}-values agree for parameter values at least half as far from the bound as the estimate.
#'
#' If the estimate lies beyond the bound, the curve peaks at the bound. Moving into the allowed range, the \emph{p}-value drops immediately from 1 to a value of at least 0.5. At low confidence levels, both confidence limits then equal the bound.
#'
#' There is no confidence distribution for these curves. Only the plot types `p_val` and `s_val` and two-sided alternatives are available, and `conf_dist`, `conf_dens`, `p_one` and the point estimates are missing (`NA`). There is no secondary y-axis. Null values without a value of the same \emph{p}-value on the other side of the peak have no counternull (`NA`).
#' @section S-intervals:
#' An S-interval contains the parameter values that are less surprising than S consecutive heads in tosses of a fair coin, given the data and all background assumptions (Rovetta 2024). It is the confidence interval with the confidence level 1 - 2^(-S). To calculate S-intervals, use \code{conf_level = 1 - 2^-S}, for example \code{conf_level = 1 - 2^-c(3, 4, 5)} for S = 3, 4 and 5.
#' @section Equivalence tests:
#' To test if a parameter lies within the equivalence bounds -b and b, use \code{null_values = c(-b, b)}. If the point estimate lies between the bounds, the \emph{p}-value of the two one-sided tests (TOST) is the larger of the two values of `p_one` in `counternull_frame`. If it does not, the data do not support equivalence.
#' @seealso [conf_dist_model()] to use the coefficients of a fitted model, [conf_dist_rateratio()] for the ratio of two Poisson rates and [conf_dist_releffect()] for the relative effect (Mann-Whitney effect) of two groups.
#' @references Bender R, Berg G, Zeeb H. Tutorial: using confidence curves in medical research. \emph{Biom J.} 2005;47(2):237-247.
#'
#' Berrar D. Confidence curves: an alternative to null hypothesis significance testing for the comparison of classifiers. \emph{Mach Learn.} 2017;106:911-949.
#'
#' Bonett DG, Wright TA. Sample size requirements for estimating Pearson, Kendall and Spearman correlations. \emph{Psychometrika.} 2000;65(1):23-28.
#'
#' Cole SR, Edwards JK, Greenland S. Surprise! \emph{Am J Epidemiol.} 2021;190(2):191-193.
#'
#' Cumming G, Finch S. A primer on the understanding, use, and calculation of confidence intervals that are based on central and noncentral distributions. \emph{Educ Psychol Meas.} 2001;61(4):532-574.
#'
#' Hedges LV. Distribution theory for Glass's estimator of effect size and related estimators. \emph{J Educ Stat.} 1981;6(2):107-128.
#'
#' Held L, Hofmann F, Pawel S. A comparison of combined \emph{p}-value functions for meta-analysis. \emph{Res Synth Methods.} 2025;16(5):758-785. \doi{10.1017/rsm.2025.26}
#'
#' Infanger D, Schmidt-Trucksäss A. \emph{P} value functions: An underused method to present research results and to promote quantitative reasoning. \emph{Stat Med.} 2019;38:4189-4197.
#'
#' Newcombe RG. Interval estimation for the difference between independent proportions: comparison of eleven methods. \emph{Stat Med.} 1998;17:873-890.
#'
#' Poole C. Confidence intervals exclude nothing. \emph{Am J Public Health.} 1987;77(4):492-493.
#'
#' Poole C. Beyond the confidence interval. \emph{Am J Public Health.} 1987;77(2):195-199.
#'
#' Rafi Z, Greenland S. Semantic and cognitive tools to aid statistical science: replace confidence and significance by compatibility and surprise. \emph{BMC Med Res Methodol} 2020;20:244.
#'
#' Reiersrud HB, Bertinelli Salucci C, De Bin R, Brazzale AR. Likelihood-based confidence curves for bounded parameters. \emph{arXiv.} 2026. \doi{10.48550/arXiv.2610.28235}
#'
#' Rosenthal R, Rubin D. The counternull value of an effect size: a new statistic. \emph{Psychological Science.} 1994;5(6):329-334.
#'
#' Rothman KJ, Greenland S, Lash TL. Modern epidemiology. 3rd ed. Philadelphia, PA: Wolters Kluwer; 2008.
#'
#' Rovetta A. Multiple confidence intervals and surprisal intervals to avoid significance fallacy. \emph{Cureus.} 2024;16(1):e51964. \doi{10.7759/cureus.51964}
#'
#' Schweder T, Hjort NL. Confidence, likelihood, probability: statistical inference with confidence distributions. New York, NY: Cambridge University Press; 2016.
#'
#' Sullivan KM, Foster DA. Use of the confidence interval function. \emph{Epidemiology.} 1990;1(1):39-42.
#'
#' Taraldsen G. The confidence density for correlation. \emph{Sankhya A.} 2023;85(1):600-616.
#'
#' Wu H, Neale MC. Adjusted confidence intervals for a bounded parameter. \emph{Behav Genet.} 2012;42(6):886-898. \doi{10.1007/s10519-012-9560-z}
#'
#' Xie Mg, Singh K. Confidence distribution, the frequentist distribution estimator of a parameter: A review. \emph{Internat Statist Rev.} 2013;81(1):3-39.
#'
#' @examples
#'
#' #======================================================================================
#' # Create a p-value function for an estimate using the normal distribution
#' #======================================================================================
#'
#' res <- conf_dist(
#'   estimate = c(-0.13)
#'   , stderr = c(0.224494)
#'   , type = "general_z"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , est_names = c("Parameter value")
#'   , log_yaxis = FALSE
#'   , cut_logyaxis = 0.05
#'   , conf_level = c(0.95)
#'   , null_values = c(0)
#'   , trans = "identity"
#'   , alternative = "two_sided"
#'   , xlab = "Var"
#'   , xlim = c(-1, 1)
#'   , together = TRUE
#'   , plot_p_limit = 1 - 0.9999
#'   , plot_counternull = TRUE
#'   , title = NULL
#'   , ylab = NULL
#'   , ylab_sec = NULL
#'   , inverted = FALSE
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' #======================================================================================
#' # P-value function for a single regression coefficient (Agriculture in the model below)
#' #======================================================================================
#'
#' mod <- lm(Infant.Mortality~Agriculture + Fertility + Examination, data = swiss)
#' summary(mod)
#'
#' res <- conf_dist(
#'   estimate = c(-0.02143)
#'   , df = c(43)
#'   , stderr = (0.02394)
#'   , type = "linreg"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , conf_level = c(0.95, 0.90, 0.80)
#'   , null_values = c(0)
#'   , trans = "identity"
#'   , alternative = "two_sided"
#'   , log_yaxis = TRUE
#'   , cut_logyaxis = 0.05
#'   , xlab = "Coefficient Agriculture"
#'   , together = FALSE
#'   , plot_p_limit = 1 - 0.999
#'   , plot_counternull = FALSE
#'   , title = NULL
#'   , ylab = NULL
#'   , ylab_sec = NULL
#'   , inverted = FALSE
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' #======================================================================================
#' # S-value function of the same coefficient with the S-intervals for S = 3, 4 and 5
#' #======================================================================================
#'
#' S <- c(3, 4, 5)
#'
#' res <- conf_dist(
#'   estimate = c(-0.02143)
#'   , df = c(43)
#'   , stderr = (0.02394)
#'   , type = "linreg"
#'   , plot_type = "s_val"
#'   , conf_level = 1 - 2^-S
#'   , xlab = "Coefficient Agriculture"
#' )
#' data.frame(S = S, res$conf_frame[c("lwr", "upr")])
#'
#' #=======================================================================================
#' # P-value function for an odds ratio (logistic regression), plotted with inverted y-axis
#' #=======================================================================================
#'
#' res <- conf_dist(
#'   estimate = c(0.804037549)
#'   , stderr = c(0.331819298)
#'   , type = "logreg"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , est_names = c("GPA")
#'   , conf_level = c(0.95, 0.90, 0.80)
#'   , null_values = c(log(1)) # null value on the log-odds scale
#'   , trans = "exp"
#'   , alternative = "two_sided"
#'   , log_yaxis = FALSE
#'   , cut_logyaxis = 0.05
#'   , xlab = "Odds Ratio (GPA)"
#'   , xlim = log(c(0.7, 5.2)) # axis limits on the log-odds scale
#'   , together = FALSE
#'   , plot_p_limit = 1 - 0.999
#'   , plot_counternull = TRUE
#'   , title = NULL
#'   , ylab = NULL
#'   , ylab_sec = NULL
#'   , inverted = TRUE
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' #======================================================================================
#' # Difference between two independent proportions: Newcombe with continuity correction
#' #======================================================================================
#'
#' res <- conf_dist(
#'   estimate = c(68/100, 98/150)
#'   , n = c(100, 150)
#'   , type = "propdiff"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , conf_level = c(0.95, 0.90, 0.80)
#'   , null_values = c(0)
#'   , trans = "identity"
#'   , alternative = "two_sided"
#'   , log_yaxis = FALSE
#'   , cut_logyaxis = 0.05
#'   , xlab = "Difference between proportions"
#'   , together = FALSE
#'   , col = "#A52A2A" # Color curve in auburn
#'   , plot_p_limit = 1 - 0.9999
#'   , plot_counternull = FALSE
#'   , title = NULL
#'   , ylab = NULL
#'   , ylab_sec = NULL
#'   , inverted = FALSE
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' #======================================================================================
#' # Difference between two independent proportions: Agresti & Caffo
#' #======================================================================================
#'
#' # First proportion
#' x1 <- 8
#' n1 <- 40
#'
#' # Second proportion
#' x2 <- 11
#' n2 <- 30
#'
#' # Apply the correction
#' p1hat <- (x1 + 1) / (n1 + 2)
#' p2hat <- (x2 + 1) / (n2 + 2)
#'
#' # The original estimator
#' est0 <- (x1 / n1) - (x2 / n2)
#'
#' # The modified estimator and its standard error using the correction
#'
#' est <- p1hat - p2hat
#' se <- sqrt(((p1hat * (1 - p1hat)) / (n1 + 2)) + ((p2hat * (1 - p2hat)) / (n2 + 2)))
#'
#' res <- conf_dist(
#'   estimate = c(est)
#'   , stderr = c(se)
#'   , type = "general_z"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , log_yaxis = FALSE
#'   , cut_logyaxis = 0.05
#'   , conf_level = c(0.95, 0.99)
#'   , null_values = c(0, 0.3)
#'   , trans = "identity"
#'   , alternative = "two_sided"
#'   , xlab = "Difference of proportions"
#'   , together = FALSE
#'   , plot_p_limit = 1 - 0.9999
#'   , plot_counternull = FALSE
#'   , title = "P-value function for the difference of two independent proportions"
#'   , ylab = NULL
#'   , ylab_sec = NULL
#'   , inverted = FALSE
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' #======================================================================================
#' # Cohen's d for two independent groups
#' #======================================================================================
#'
#' res <- conf_dist(
#'   estimate = 0.5
#'   , n = c(30, 35)
#'   , type = "cohensd"
#'   , conf_level = 0.95
#'   , null_values = 0
#'   , xlab = "Cohen's d"
#'   , plot_counternull = TRUE
#' )
#' res # Summary with the p-value and s-value of the null value
#'
#' # The same if only Hedges' g is known
#'
#' g <- 0.494
#' df <- 30 + 35 - 2
#' J <- exp(lgamma(df / 2) - lgamma((df - 1) / 2)) / sqrt(df / 2)
#'
#' res <- conf_dist(
#'   estimate = g / J
#'   , n = c(30, 35)
#'   , type = "cohensd"
#'   , conf_level = 0.95
#'   , null_values = 0
#'   , xlab = "Standardized mean difference"
#' )
#'
#' #======================================================================================
#' # Parameter that cannot be negative with an estimate below 0
#' #======================================================================================
#'
#' res <- conf_dist(
#'   estimate = -0.4
#'   , stderr = 1
#'   , type = "general_z"
#'   , bounds = c(0, Inf)
#'   , conf_level = c(0.95, 0.80)
#'   , null_values = 1
#'   , xlab = "Variance component"
#' )
#'
#' #========================================================================================
#' # P-value function and confidence distribution for the relative survival effect (1 - HR%)
#' # Replicating Figure 1 in Bender et al. (2005)
#' #========================================================================================
#'
#' # Define the transformation function and its inverse for the relative survival effect
#'
#' rse_fun <- function(x){ # x is the log-hazard ratio
#'   100 * (1 - exp(x))
#' }
#'
#' rse_fun_inv <- function(x){
#'   log(1 - (x / 100))
#' }
#'
#' res <- conf_dist(
#'   estimate = log(0.72)
#'   , stderr = 0.187618
#'   , type = "coxreg"
#'   , plot_type = "p_val"
#'   , n_values = 1e4L
#'   , est_names = c("RSE")
#'   , conf_level = c(0.95, 0.8, 0.5)
#'   , null_values = rse_fun_inv(0)
#'   , trans = "rse_fun"
#'   , alternative = "two_sided"
#'   , log_yaxis = FALSE
#'   , cut_logyaxis = 0.05
#'   , xlab = "Relative survival effect (1 - HR%)"
#'   , xlim = rse_fun_inv(c(-30, 60))
#'   , together = FALSE
#'   , plot_p_limit = 1 - 0.999
#'   , plot_counternull = TRUE
#'   , inverted = TRUE
#'   , title = "Figure 1 in Bender et al. (2005)"
#'   , x_scale = "default"
#'   , plot = TRUE
#' )
#'
#' @export

conf_dist <- function(
  estimate = NULL,
  n = NULL,
  df = NULL,
  stderr = NULL,
  tstat = NULL,
  type = NULL,
  plot_type = c("p_val", "s_val", "cdf", "pdf"),
  n_values = 1e4L,
  est_names = NULL,
  conf_level = NULL,
  null_values = NULL,
  trans = "identity",
  alternative = c("two_sided", "one_sided"),
  log_yaxis = FALSE,
  cut_logyaxis = 0.05,
  xlab = NULL,
  xlim = NULL,
  together = FALSE,
  plot_legend = TRUE,
  same_color = FALSE,
  col = "black",
  nrow = NULL,
  ncol = NULL,
  plot_p_limit = (1 - 0.999),
  plot_counternull = FALSE,
  title = NULL,
  ylab = NULL,
  ylab_sec = NULL,
  inverted = FALSE,
  x_scale = c("default", "linear", "logarithm"),
  plot = TRUE,
  bounds = NULL
) {
  #-----------------------------------------------------------------------------
  # Safety checks and clean ups
  #-----------------------------------------------------------------------------

  trans_caller_env <- parent.frame()
  alternative <- match.arg(alternative)
  plot_type <- match.arg(plot_type)
  x_scale <- match.arg(x_scale)

  validate_args(
    estimate = estimate,
    n = n,
    df = df,
    stderr = stderr,
    tstat = tstat,
    type = type,
    plot_type = plot_type,
    n_values = n_values,
    est_names = est_names,
    conf_level = conf_level,
    null_values = null_values,
    alternative = alternative,
    log_yaxis = log_yaxis,
    cut_logyaxis = cut_logyaxis,
    xlab = xlab,
    xlim = xlim,
    together = together,
    plot_legend = plot_legend,
    same_color = same_color,
    col = col,
    nrow = nrow,
    ncol = ncol,
    plot_p_limit = plot_p_limit,
    plot_counternull = plot_counternull,
    inverted = inverted,
    plot = plot,
    bounds = bounds
  )

  if (!is_curve_type(type)) type <- tolower(type)
  plot_p_limit <- round(plot_p_limit, 10)
  cut_logyaxis <- round(cut_logyaxis, 10)

  conf_level <- usable_levels(conf_level, alternative)
  trans_spec <- curve_transform(type, trans, trans_caller_env)
  x_scale <- resolve_x_scale(x_scale, trans_spec$name)
  xlim_supplied <- !is.null(xlim)

  if (length(col) > 1) {
    cli::cli_warn("Only first color is used: {col[1]}")
    col <- col[1]
  }

  # All calculations for the difference, including branch labels, must use
  # the same counts as the continuity-corrected Wilson intervals.
  if (type == "propdiff") estimate <- round(estimate * n) / n
  if (type == "ttest") stderr <- estimate / tstat
  markers <- plot_counternull && !is.null(null_values) &&
    plot_type %in% c("p_val", "s_val")

  #-----------------------------------------------------------------------------
  # Calculate the confidence distributions/densities and p-value curves
  #-----------------------------------------------------------------------------
  res <- calculate_curves(
    type, estimate, n, df, stderr, n_values, conf_level, null_values,
    alternative, markers, bounds
  )
  if (type == "propdiff") estimate <- estimate[1] - estimate[2]
  if (is.null(est_names)) est_names <- seq_along(estimate)

  split <- curve_peaks(type, estimate, res$point_est$est_median, bounds)

  # Integrate on the original scale, before trimming or transforming values.
  res$aucc_frame <- compute_aucc(
    res$res_frame, length(estimate), null_values, centre = split,
    area_fun = full_area_function(type, estimate, stderr, df, n, bounds)
  )
  res$res_frame$on_grid <- NULL

  p_cutoff <- if (alternative == "two_sided") plot_p_limit else 2 * plot_p_limit
  xlim <- curve_limits(res$res_frame, xlim, null_values, p_cutoff)
  res$res_frame$hypothesis <- curve_hypotheses(res$res_frame, split, alternative)

  if (trans_spec$name != "identity") {
    res <- transform_curves(res, trans_spec$fun, xlim)
    xlim <- sort(trans_spec$fun(xlim))
  }

  if (isTRUE(plot) && x_scale %in% "log" && xlim[1] <= 0) {
    cli::cli_abort(
      c(
        "A logarithmic x-axis can only show positive values.",
        i = "Use {.code x_scale = \"linear\"} or choose {.arg xlim} so that the plotted values are positive."
      )
    )
  }

  res$res_frame <- prepare_curve_rows(
    res$res_frame, res$counternull_frame, plot_type, p_cutoff, markers
  )
  res <- label_estimates(res, est_names)

  #-----------------------------------------------------------------------------
  # Plot using ggplot2
  #-----------------------------------------------------------------------------

  if (isTRUE(plot)) {
    res$plot <- plot_conf_dist(
      res = res,
      text_frame = curve_guides(conf_level, alternative, plot_type, p_cutoff),
      n_est = length(estimate),
      plot_type = plot_type,
      alternative = alternative,
      x_scale = x_scale,
      xlim = xlim,
      xlim_supplied = xlim_supplied,
      p_cutoff = p_cutoff,
      log_yaxis = log_yaxis,
      cut_logyaxis = cut_logyaxis,
      inverted = inverted,
      together = together,
      same_color = same_color,
      plot_legend = plot_legend,
      col = col,
      nrow = nrow,
      ncol = ncol,
      title = title,
      xlab = xlab,
      ylab = ylab,
      ylab_sec = ylab_sec,
      one_sided_axis = is.null(bounds)
    )
    print(res$plot)
  }

  #-----------------------------------------------------------------------------
  # Sort the data frame for convenience
  #-----------------------------------------------------------------------------

  res$res_frame <- res$res_frame[order(res$res_frame$values), ]

  class(res) <- c("conf_dist", "list")
  invisible(res)
}
