# Survival outcome with a single event (logrank splitting rule),
# using nsplit_option = "sample"

test_that("dynforest (single event) matches reference", {
  skip_on_cran()
  res <- fixture_surv_single()
  expect_s3_class(res, "dynforest")
  expect_false(res$data$Y$comp)
  expect_reference(canon_forest(res), "surv_single_forest")
})

test_that("compute_ooberror (single event) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  oob <- compute_ooberror(fixture_surv_single(), ncores = 2)
  expect_reference(canon_oob(oob), "surv_single_oob")
})

test_that("compute_vimp (single event) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  vimp <- compute_vimp(fixture_surv_single(), ncores = 2, seed = 1234)
  expect_reference(canon_vimp(vimp), "surv_single_vimp")
})

test_that("predict (single event) matches reference", {
  skip_on_cran()
  d <- surv_inputs(single_event = TRUE)
  pred <- predict(fixture_surv_single(), timeData = d$timeData_test,
                  fixedData = d$fixedData_test,
                  idVar = "id", timeVar = "time", t0 = 2)
  expect_reference(canon_pred(pred), "surv_single_pred_t0")
})
