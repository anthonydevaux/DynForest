# Categorical outcome (classification)

test_that("dynforest (factor) matches reference", {
  skip_on_cran()
  res <- fixture_factor()
  expect_s3_class(res, "dynforest")
  expect_reference(canon_forest(res), "factor_forest")
})

test_that("compute_ooberror (factor) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  oob <- compute_ooberror(fixture_factor(), ncores = 2)
  expect_reference(canon_oob(oob), "factor_oob")
})

test_that("compute_vimp (factor) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  vimp <- compute_vimp(fixture_factor(), ncores = 2, seed = 1234)
  expect_reference(canon_vimp(vimp), "factor_vimp")
})

test_that("predict (factor) matches reference", {
  skip_on_cran()
  d <- factor_inputs()
  pred <- predict(fixture_factor(), timeData = d$timeData_test,
                  fixedData = d$fixedData_test,
                  idVar = "id", timeVar = "time", t0 = 4)
  expect_reference(canon_pred(pred), "factor_pred")
})
