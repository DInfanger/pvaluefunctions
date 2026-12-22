# conf_dist_model(): coefficients from fitted models.

cm <- function(...) {
  conf_dist_model(..., n_values = 50L, plot_p_limit = 0, plot = FALSE)
}

test_that("linear models give the results of summary() and confint()", {
  mod <- lm(Infant.Mortality ~ Agriculture + Fertility + Examination, swiss)
  res <- cm(mod, conf_level = 0.95, null_values = 0)

  # All coefficients but the intercept
  expect_equal(res$point_est$est_median, unname(coef(mod)[-1]))
  expect_equal(as.character(res$conf_frame$variable), names(coef(mod))[-1])
  expect_equal(
    unname(as.matrix(res$conf_frame[c("lwr", "upr")])), unname(confint(mod)[-1, ])
  )
  expect_equal(
    res$counternull_frame$p_two, unname(coef(summary(mod))[-1, "Pr(>|t|)"])
  )
})

test_that("generalized linear models use the distribution of summary()", {
  d <- data.frame(y = c(2, 3, 6, 7, 8, 9, 10, 12, 15, 11), x = 1:10)
  d$above <- as.numeric(c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1))
  models <- list(
    glm(above ~ x, binomial, d), glm(y ~ x, poisson, d),
    glm(y ~ x, quasipoisson, d), glm(y ~ x, Gamma("log"), d), glm(y ~ x, data = d)
  )
  for (mod in models) {
    res <- cm(mod, null_values = 0)
    expect_equal(res$counternull_frame$p_two, coef(summary(mod))["x", 4])
  }
})

test_that("Cox models use the reported standard errors, robust or not", {
  skip_if_not_installed("survival")
  lung <- survival::lung
  models <- list(
    survival::coxph(survival::Surv(time, status) ~ age + sex, lung),
    survival::coxph(survival::Surv(time, status) ~ age + sex, lung, cluster = inst)
  )
  for (mod in models) {
    res <- cm(mod, null_values = 0, trans = "exp")
    expect_equal(
      res$counternull_frame$p_two, unname(coef(summary(mod))[, "Pr(>|z|)"])
    )
    expect_equal(res$point_est$est_median, unname(exp(coef(mod))))
  }
})

test_that("coefficients are selected by name or position", {
  mod <- lm(mpg ~ wt + hp, mtcars)
  by_name <- cm(mod, parm = c("hp", "(Intercept)"))
  expect_equal(by_name, cm(mod, parm = c(3, 1)))
  expect_equal(by_name$point_est$est_median, unname(coef(mod)[c(3, 1)]))

  expect_error(cm(mod, parm = "cyl"), "cyl")
  expect_error(cm(mod, parm = 4), "parm")
  expect_error(cm(mod, parm = character()), "parm")

  # The intercept is used if there is nothing else
  expect_equal(
    cm(lm(mpg ~ 1, mtcars))$point_est$est_median, mean(mtcars$mpg)
  )
})

test_that("coefficients that could not be estimated are left out", {
  mod <- lm(mpg ~ wt + I(2 * wt) + hp, mtcars)
  expect_equal(cm(mod)$point_est$est_median, unname(coef(mod)[c("wt", "hp")]))
  # Positions still refer to coef()
  expect_equal(cm(mod, parm = 4)$point_est$est_median, unname(coef(mod)["hp"]))
  expect_error(cm(mod, parm = 3), "2 \\* wt")
})

test_that("arguments are passed on to conf_dist()", {
  mod <- lm(mpg ~ wt, mtcars)
  local_trans <- function(x) 10 * x
  res <- conf_dist_model(
    mod, est_names = "Weight", trans = "local_trans", conf_level = 0.9, plot = FALSE
  )
  expect_equal(as.character(res$conf_frame$variable), "Weight")
  expect_equal(res$conf_frame$lwr, 10 * confint(mod, level = 0.9)[2, 1])

  expect_error(conf_dist_model(mod, stderr = 1), "stderr")
  expect_error(conf_dist_model(mod, conf_level = 2), "confidence levels")
})

test_that("other models are rejected", {
  expect_error(cm(aov(mpg ~ wt, mtcars)), "conf_dist")
  expect_error(cm(lm(cbind(mpg, hp) ~ wt, mtcars)), "conf_dist")
  expect_error(cm(1), "conf_dist")
  expect_error(cm(lm(mpg ~ 0, mtcars)), "no estimated coefficients")
})
