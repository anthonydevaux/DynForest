# Survival outcome with competing events (Fine & Gray splitting rule)

test_that("dynforest (competing risks) matches reference", {
  skip_on_cran()
  res <- fixture_surv_cr()
  expect_s3_class(res, "dynforest")
  expect_true(res$data$Y$comp)
  expect_reference(canon_forest(res), "surv_cr_forest")
})

test_that("forest is identical whatever the number of cores", {
  skip_on_cran()
  skip_if_dev_build()
  res_par <- fit_surv(single_event = FALSE, ncores = 2)
  expect_equal(canon_forest(res_par), canon_forest(fixture_surv_cr()))
})

test_that("compute_ooberror (competing risks) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  res <- fixture_surv_cr()
  oob <- compute_ooberror(res, ncores = 2)
  expect_s3_class(oob, "dynforestoob")
  expect_reference(canon_oob(oob), "surv_cr_oob")

  oob_landmark <- compute_ooberror(res, IBS.min = 1, IBS.max = 5, ncores = 2)
  expect_reference(canon_oob(oob_landmark), "surv_cr_oob_landmark")
})

test_that("compute_vimp (competing risks) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  vimp <- compute_vimp(fixture_surv_cr(), ncores = 2, seed = 1234)
  expect_s3_class(vimp, "dynforestvimp")
  expect_reference(canon_vimp(vimp), "surv_cr_vimp")
})

test_that("compute_gvimp (competing risks) matches reference", {
  skip_on_cran()
  skip_if_dev_build()
  group <- list(liver = c("serBilir", "SGOT", "albumin"),
                patient = c("age", "drug", "sex"))
  gvimp <- compute_gvimp(fixture_surv_cr(), group = group,
                         ncores = 2, seed = 1234)
  expect_s3_class(gvimp, "dynforestgvimp")
  expect_reference(canon_gvimp(gvimp), "surv_cr_gvimp")
})

test_that("compute_vardepth (competing risks) matches reference", {
  skip_on_cran()
  depth <- compute_vardepth(fixture_surv_cr())
  expect_s3_class(depth, "dynforestvardepth")
  expect_reference(unclass(depth), "surv_cr_vardepth")
})

test_that("get_tree and get_treenodes match reference", {
  skip_on_cran()
  res <- fixture_surv_cr()
  expect_reference(get_tree(res, tree = 1), "surv_cr_get_tree1")
  expect_reference(get_treenodes(res, tree = 2), "surv_cr_get_treenodes2")
})

test_that("predict (competing risks) matches reference", {
  skip_on_cran()
  d <- surv_inputs(single_event = FALSE)
  res <- fixture_surv_cr()

  pred <- predict(res, timeData = d$timeData_test, fixedData = d$fixedData_test,
                  idVar = "id", timeVar = "time")
  expect_s3_class(pred, "dynforestpred")
  expect_reference(canon_pred(pred), "surv_cr_pred")

  pred_t0 <- predict(res, timeData = d$timeData_test,
                     fixedData = d$fixedData_test,
                     idVar = "id", timeVar = "time", t0 = 2)
  expect_reference(canon_pred(pred_t0), "surv_cr_pred_t0")
})

test_that("print and summary methods run", {
  skip_on_cran()
  res <- fixture_surv_cr()
  expect_output(print(res))
  expect_output(summary(res))
})
