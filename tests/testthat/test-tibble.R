# Tidyverse inputs: tibbles, grouped tibbles and character columns (as read
# by readr::read_csv()) must give the same results as data frames.

as_tidy <- function(x, kind) {
  x <- tibble::as_tibble(x)
  switch(kind,
    tibble = x,
    grouped = dplyr::group_by(x, dplyr::across(dplyr::all_of("id"))),
    character = dplyr::mutate(x, dplyr::across(dplyr::where(is.factor), as.character))
  )
}

for (kind in c("tibble", "grouped", "character")) {
  test_that(paste("dynforest and predict accept", kind, "inputs"), {
    skip_on_cran()
    skip_if_not_installed("tibble")
    skip_if_not_installed("dplyr")
    d <- factor_inputs()
    Y <- d$Y
    Y$Y <- as_tidy(Y$Y, kind)

    res <- suppressWarnings(dynforest(
      timeData = as_tidy(d$timeData, kind), fixedData = as_tidy(d$fixedData, kind),
      timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
      Y = Y, ntree = 6, mtry = 3, nodesize = 3,
      ncores = 1, seed = 1234, verbose = FALSE
    ))
    # with character columns, the categories of the factor splits are stored
    # as character instead of factor
    labels_as_character <- function(forest) {
      forest$trees <- lapply(forest$trees, function(tree) {
        tree$hist_nodes <- lapply(tree$hist_nodes, function(h) {
          if (is.factor(h)) as.character(h) else h
        })
        tree
      })
      forest
    }
    expect_equal(
      labels_as_character(canon_forest(res)),
      labels_as_character(canon_forest(fixture_factor()))
    )

    pred <- predict(res,
      timeData = as_tidy(d$timeData_test, kind),
      fixedData = as_tidy(d$fixedData_test, kind),
      idVar = "id", timeVar = "time", t0 = 4
    )
    expected <- predict(fixture_factor(),
      timeData = d$timeData_test, fixedData = d$fixedData_test,
      idVar = "id", timeVar = "time", t0 = 4
    )
    expect_equal(canon_pred(pred), canon_pred(expected))
  })
}

test_that("character and factor identifiers give the same forest as numeric ones", {
  skip_on_cran()
  d <- factor_inputs()
  # labels whose alphabetical order is the numeric order (zero-padded), so
  # that the subjects are sorted, hence drawn, in the same order
  relabel <- function(x, as_factor = FALSE) {
    x$id <- sprintf("P%04d", x$id)
    if (as_factor) x$id <- factor(x$id)
    x
  }
  for (as_factor in c(FALSE, TRUE)) {
    Y <- d$Y
    Y$Y <- relabel(Y$Y, as_factor)
    res <- suppressWarnings(dynforest(
      timeData = relabel(d$timeData, as_factor),
      fixedData = relabel(d$fixedData, as_factor),
      timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
      Y = Y, ntree = 6, mtry = 3, nodesize = 3,
      ncores = 1, seed = 1234, verbose = FALSE
    ))
    pred <- predict(res,
      timeData = relabel(d$timeData_test, as_factor),
      fixedData = relabel(d$fixedData_test, as_factor),
      idVar = "id", timeVar = "time", t0 = 4
    )
    expected <- predict(fixture_factor(),
      timeData = d$timeData_test, fixedData = d$fixedData_test,
      idVar = "id", timeVar = "time", t0 = 4
    )
    expect_equal(unname(pred$pred_indiv), unname(expected$pred_indiv))
    expect_equal(names(pred$pred_indiv), sprintf("P%04d", as.numeric(names(expected$pred_indiv))))
  }
})

test_that("identifiers must have the same type in all the datasets", {
  d <- factor_inputs()
  fixed <- d$fixedData
  fixed$id <- as.character(fixed$id)
  expect_error(
    dynforest(
      timeData = d$timeData, fixedData = fixed,
      timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
      Y = d$Y, ntree = 2, ncores = 1
    ),
    "must all be numeric or all be character"
  )
})

test_that("datasets must contain the same subjects", {
  d <- factor_inputs()
  Y <- d$Y
  Y$Y$id[1] <- -1 # same number of subjects, but not the same ones
  expect_error(
    dynforest(
      timeData = d$timeData, fixedData = d$fixedData,
      timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
      Y = Y, ntree = 2, ncores = 1
    ),
    "must contain the same subjects"
  )
})
