# Continuous outcome (regression)

test_that("dynforest (numeric) matches reference", {
  skip_on_cran()
  res <- fixture_numeric()
  expect_s3_class(res, "dynforest")
  expect_reference(canon_forest(res), "numeric_forest")
})

test_that("compute_ooberror (numeric) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  oob <- compute_ooberror(fixture_numeric(), ncores = 2)
  expect_reference(canon_oob(oob), "numeric_oob")
})

test_that("compute_vimp (numeric) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  vimp <- compute_vimp(fixture_numeric(), ncores = 2, seed = 1234)
  expect_reference(canon_vimp(vimp), "numeric_vimp")
})

test_that("predict (numeric) matches reference", {
  skip_on_cran()
  d <- numeric_inputs()
  pred <- predict(fixture_numeric(), timeData = d$timeData_test,
                  fixedData = d$fixedData_test,
                  idVar = "id", timeVar = "time")
  expect_reference(canon_pred(pred), "numeric_pred")
})

test_that("print and summary methods run (numeric)", {
  skip_on_cran()
  expect_output(print(fixture_numeric()))
  expect_output(summary(fixture_numeric()))
})
