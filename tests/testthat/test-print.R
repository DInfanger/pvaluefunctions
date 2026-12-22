# Printed summary of the results.

test_that("printing shows a summary without the curves", {
  res <- cd(
    estimate = c(0.3, -0.5), stderr = c(0.1, 0.4), type = "general_z",
    est_names = c("First", "Second"), conf_level = c(0.95, 0.9), null_values = c(0, 0.1)
  )
  out <- capture.output(returned <- withVisible(print(res)))

  expect_lt(length(out), 40)
  for (text in c("First", "Second", "Confidence limits", "S-value", "Counternull", "AUCC")) {
    expect_true(any(grepl(text, out, fixed = TRUE)), label = text)
  }
  expect_true(any(grepl("0.0027", out, fixed = TRUE)))
  expect_false(returned$visible)
  expect_identical(returned$value, res)
})

test_that("printing works without optional parts and for all types", {
  minimal <- capture.output(print(cd(estimate = 0, stderr = 1, type = "general_z")))
  expect_false(any(grepl("Null values|Confidence limits|plot", minimal)))

  # A difference of proportions has no point estimates
  difference <- capture.output(print(cd(
    estimate = c(0.4, 0.3), n = c(60, 60), type = "propdiff", null_values = c(0, 0.1)
  )))
  expect_false(any(grepl("Point estimates", difference)))
  expect_true(any(grepl("NA", difference)))

  with_plot <- conf_dist_quiet(estimate = 0, stderr = 1, type = "general_z", n_values = 50)
  expect_true(any(grepl("$plot", capture.output(print(with_plot)), fixed = TRUE)))
})

test_that("the result is still a list", {
  res <- cd(estimate = 0, stderr = 1, type = "general_z")
  expect_type(res, "list")
  expect_s3_class(res, "conf_dist")
  expect_true(inherits(res, "list"))
})
