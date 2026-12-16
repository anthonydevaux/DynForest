# The survival splitting rules are computed by DynForest for all the
# candidate partitions at once. They must reproduce cmprsk::crr() (Fine &
# Gray) and survival::survdiff() (log-rank).

random_node <- function(n) {
  time <- round(stats::rexp(n, 0.3), sample(0:2, 1)) + 0.01 # with ties
  status <- sample(0:2, n, replace = TRUE, prob = c(0.4, 0.35, 0.25))
  groups <- matrix(sample(1:2, n * 6, replace = TRUE), nrow = n)
  list(time = time, status = status, groups = groups)
}

crr_pvalue <- function(time, status, z, cause) {
  fit <- tryCatch(
    suppressMessages(cmprsk::crr(time, status, z, failcode = cause)),
    error = function(e) list(converged = FALSE)
  )
  if (!fit$converged) {
    return(Inf)
  }
  2 * stats::pnorm(abs(fit$coef) / sqrt(fit$var[1, 1]), lower.tail = FALSE)
}

test_that("Fine & Gray p-values match cmprsk::crr()", {
  skip_if_not_installed("cmprsk")
  set.seed(42)
  for (n in c(10, 30, 80, 150)) {
    node <- random_node(n)
    for (cause in 1:2) {
      expected <- apply(node$groups, 2, function(z) {
        crr_pvalue(node$time, node$status, z, cause)
      })
      expect_equal(
        DynForest:::fine_gray_pvalues(node$time, node$status, node$groups, cause),
        expected,
        tolerance = 1e-8
      )
    }
  }
})

test_that("log-rank statistics match survival::survdiff()", {
  set.seed(43)
  for (n in c(5, 30, 150)) {
    node <- random_node(n)
    status <- pmin(node$status, 1)
    expected <- apply(node$groups, 2, function(g) {
      survival::survdiff(survival::Surv(node$time, status) ~ g)$chisq
    })
    expect_equal(
      DynForest:::logrank_chisq(node$time, status, node$groups),
      expected,
      tolerance = 1e-10
    )
  }
})

test_that("impurity_splits leaves out subjects with a missing group", {
  set.seed(44)
  node <- random_node(40)
  Y <- list(
    type = "surv", comp = TRUE,
    Y = survival::Surv(node$time, factor(node$status))
  )
  splits <- node$groups
  splits[c(3, 7), 1:3] <- NA
  impur <- vapply(DynForest:::impurity_splits(Y, splits, cause = 1), `[[`, numeric(1), "impur")
  for (k in c(1, 5)) {
    keep <- !is.na(splits[, k])
    expect_equal(
      impur[k],
      DynForest:::fine_gray_pvalues(node$time[keep], node$status[keep], splits[keep, k], 1)
    )
  }
})

test_that("which_min_tied breaks near ties by the first element", {
  expect_identical(DynForest:::which_min_tied(c(3, 1 + 1e-15, 1, 2)), 2L)
  expect_identical(DynForest:::which_min_tied(c(3, 1.1, 1, 2)), 3L)
  expect_identical(DynForest:::which_min_tied(c(Inf, 0, 0)), 2L)
  expect_identical(DynForest:::which_min_tied(c(Inf, Inf)), 1L)
})
