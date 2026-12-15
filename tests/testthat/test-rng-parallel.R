# Guarantees of the parallel / RNG design:
# * results do not depend on the backend or number of workers,
# * the caller's RNG state and future plan are left untouched,
# * every seed (including 0) gives a proper random forest.

# `d` must be built before recording the caller's RNG state: the fixture
# helpers call set.seed() themselves.
fit_numeric_quick <- function(seed = 1234, ncores = 1, ntree = 3,
                              d = numeric_inputs()) {
  suppressWarnings(dynforest(
    timeData = d$timeData, fixedData = d$fixedData,
    timeVar = "time", idVar = "id", timeVarModel = simu_time_model,
    Y = d$Y, ntree = ntree, mtry = 3, nodesize = 3,
    ncores = ncores, seed = seed, verbose = FALSE
  ))
}

test_that("dynforest leaves the caller's RNG state untouched", {
  skip_on_cran()
  d <- numeric_inputs()
  set.seed(42)
  state <- .Random.seed
  fit_numeric_quick(d = d)
  expect_identical(.Random.seed, state)
  expect_identical(RNGkind()[1], "Mersenne-Twister")
})

test_that("compute_vimp leaves the caller's RNG state untouched", {
  skip_on_cran()
  res <- fit_numeric_quick()
  set.seed(42)
  state <- .Random.seed
  compute_vimp(res, ncores = 1, seed = 1)
  expect_identical(.Random.seed, state)
})

test_that("seed = 0 grows different trees", {
  skip_on_cran()
  res <- fit_numeric_quick(seed = 0)
  boots <- lapply(seq_len(ncol(res$rf)), function(t) res$rf[, t]$boot)
  expect_false(identical(boots[[1]], boots[[2]]))
})

test_that("same seed gives the same forest, different seeds do not", {
  skip_on_cran()
  a <- canon_forest(fit_numeric_quick(seed = 1))
  b <- canon_forest(fit_numeric_quick(seed = 1))
  c <- canon_forest(fit_numeric_quick(seed = 2))
  expect_identical(a, b)
  expect_false(identical(a$trees, c$trees))
})

test_that("trees no longer store a copy of the outcome", {
  skip_on_cran()
  res <- fixture_numeric()
  expect_null(res$rf[, 1]$Y)
})

test_that("the user's future plan is used with ncores = NULL and restored", {
  skip_on_cran()
  skip_if_dev_build()
  old_plan <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old_plan), add = TRUE)

  res <- fit_surv(single_event = FALSE, ncores = NULL)
  expect_equal(res$ncores, 2L)
  expect_equal(canon_forest(res), canon_forest(fixture_surv_cr()))
  expect_true(inherits(future::plan(), "multisession"))
})

test_that("ncores temporarily overrides the plan, which is then restored", {
  skip_on_cran()
  skip_if_dev_build()
  old_plan <- future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  oob <- compute_ooberror(fixture_numeric(), ncores = 2)
  expect_s3_class(oob, "dynforestoob")
  expect_true(inherits(future::plan(), "sequential"))
})

test_that("invalid ncores is rejected", {
  skip_on_cran()
  expect_error(fit_numeric_quick(ncores = 0), "ncores")
  expect_error(fit_numeric_quick(ncores = "two"), "ncores")
})
