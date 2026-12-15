test_that("leaf_cif returns zero incidence for a cause absent from the leaf", {
  tree <- list(Y_pred = list(
    "14" = list("1" = data.frame(times = c(0, 1, 2), traj = c(0, 0.2, 0.5)))
  ))
  expect_equal(DynForest:::leaf_cif(tree, "14", cause = 1, n_times = 3),
               c(0, 0.2, 0.5))
  expect_equal(DynForest:::leaf_cif(tree, "14", cause = 2, n_times = 3),
               c(0, 0, 0))
})

test_that("permute_column keeps length and draws only observed values", {
  set.seed(1)
  x <- c(1, NA, 3, 4, NA)
  long <- DynForest:::permute_column(x, "Longitudinal")
  expect_length(long, length(x))
  expect_true(all(long %in% c(1, 3, 4)))
  expect_setequal(DynForest:::permute_column(1:5, "Numeric"), 1:5)
})

test_that("combine_times matches the merge + LOCF definition", {
  reference <- function(pred, newtimes, type) {
    newtimes <- unique(sort(c(0, newtimes, pred$times)))
    out <- merge(data.frame(times = newtimes), pred, all.x = TRUE)
    for (i in seq_len(nrow(out))[-1]) {
      if (is.na(out$traj[i])) out$traj[i] <- out$traj[i - 1]
    }
    out$traj[is.na(out$traj)] <- if (type == "surv") 1 else 0
    out
  }
  set.seed(3)
  for (type in c("surv", "risk")) {
    pred <- data.frame(times = sort(runif(8, 1, 10)), traj = sort(runif(8)))
    pred$traj[c(3, 6)] <- NA
    newtimes <- c(runif(15, 0, 12), pred$times[2])
    expect_equal(DynForest:::combine_times(pred, newtimes, type),
                 reference(pred, newtimes, type))
  }
})

test_that("is_rowwise_formula detects data-dependent terms", {
  f <- function(fixed, random) list(fixed = fixed, random = random)
  expect_true(DynForest:::is_rowwise_formula(f(y ~ time + I(time^2), ~ time)))
  expect_true(DynForest:::is_rowwise_formula(f(log(y) ~ sqrt(time), ~ 1)))
  expect_false(DynForest:::is_rowwise_formula(f(y ~ splines::ns(time, 2), ~ time)))
  expect_false(DynForest:::is_rowwise_formula(f(y ~ time, ~ poly(time, 2))))
})

test_that("dropping subjects together gives the same leaves as one by one", {
  skip_on_cran()
  for (res in list(fixture_surv_cr(), fixture_numeric(), fixture_factor())) {
    inputs <- res$data[c("Longitudinal", "Numeric", "Factor")]
    ids <- unique(res$data$Y$id)
    for (t in seq_len(ncol(res$rf))) {
      tree <- res$rf[, t]
      together <- DynForest:::predict_leaves(tree, inputs, ids, timeVar = res$timeVar)
      one_by_one <- vapply(ids, function(id) {
        DynForest:::predict_leaves(tree, inputs, id, timeVar = res$timeVar)
      }, numeric(1))
      expect_identical(together, unname(one_by_one))
    }
  }
})

test_that("is_degenerate_feature flags random effects equal up to noise", {
  set.seed(2)
  noise <- rnorm(8, sd = 5e-14)   # variance of the random effect estimated at 0
  signal <- rnorm(8, sd = 0.005)  # smallest genuine spread seen in practice
  expect_true(DynForest:::is_degenerate_feature(noise, scale = 1, sigma = 0.19))
  expect_false(DynForest:::is_degenerate_feature(signal, scale = 1, sigma = 0.19))
  expect_true(DynForest:::is_degenerate_feature(c(1, NA, NA), scale = 1, sigma = 1))
})

test_that("the degeneracy criterion does not depend on the time unit", {
  set.seed(4)
  data <- data.frame(id = rep(1:10, each = 4), time = rep(0:3, 10))
  slopes_per_year <- rnorm(10, sd = 0.01)
  years <- DynForest:::random_effect_scale(~ time, data, 2)
  days <- DynForest:::random_effect_scale(~ time, transform(data, time = time * 365.25), 2)
  expect_equal(days[2], years[2] * 365.25)
  # a slope per day is 365.25 times smaller, its scale 365.25 times larger
  expect_false(DynForest:::is_degenerate_feature(slopes_per_year, years[2], sigma = 1))
  expect_false(DynForest:::is_degenerate_feature(slopes_per_year / 365.25, days[2], sigma = 1))
})

test_that("random-intercept-only mixed models are supported", {
  skip_on_cran()
  d <- numeric_inputs()
  model <- lapply(simu_time_model, function(m) list(fixed = m$fixed, random = ~ 1))
  res <- suppressWarnings(dynforest(
    timeData = d$timeData, fixedData = d$fixedData,
    timeVar = "time", idVar = "id", timeVarModel = model,
    Y = d$Y, ntree = 2, mtry = 3, nodesize = 3,
    ncores = 1, seed = 1, verbose = FALSE
  ))
  expect_s3_class(res, "dynforest")
  n_long <- sum(vapply(seq_len(ncol(res$rf)), function(t) {
    sum(res$rf[, t]$V_split$type == "Longitudinal")
  }, numeric(1)))
  expect_gt(n_long, 0)
  pred <- predict(res, timeData = d$timeData_test, fixedData = d$fixedData_test,
                  idVar = "id", timeVar = "time")
  expect_false(anyNA(pred$pred_indiv))
})
