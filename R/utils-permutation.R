#' Permute the values of one predictor
#'
#' Longitudinal predictors are drawn with replacement among the observed
#' values (to avoid propagating missing values); time-fixed predictors are
#' permuted.
#'
#' @param x Vector of values.
#' @param input Type of predictor: "Longitudinal", "Numeric" or "Factor".
#'
#' @keywords internal
#' @noRd
permute_column <- function(x, input) {
  if (input == "Longitudinal") {
    sample(x = stats::na.omit(x), size = length(x), replace = TRUE)
  } else {
    sample(x)
  }
}

#' Apply a set of permuted columns to the predictor lists
#'
#' @param inputs Named list with elements `Longitudinal`, `Numeric`, `Factor`.
#' @param changes List of changes, each a list with `input`, `column` (name or
#'   index) and `values`.
#'
#' @keywords internal
#' @noRd
apply_permutation <- function(inputs, changes) {
  for (change in changes) {
    inputs[[change$input]]$X[, change$column] <- change$values
  }
  inputs
}

#' OOB error of every tree for a list of permutation scenarios
#'
#' All (scenario x tree) combinations are evaluated in a single parallel call,
#' so every worker stays busy whatever the number of predictors or groups.
#'
#' @param rf A `dynforest` object.
#' @param scenarios List of permutation scenarios (see `apply_permutation()`).
#'   An empty scenario (`list()`) gives the error on the original data.
#' @param IBS.min,IBS.max Range of the integrated Brier score.
#'
#' @return A matrix with one row per tree and one column per scenario.
#'
#' @keywords internal
#' @noRd
oob_error_scenarios <- function(rf, scenarios, IBS.min, IBS.max) {
  inputs <- list(Longitudinal = rf$data$Longitudinal,
                 Numeric = rf$data$Numeric,
                 Factor = rf$data$Factor)
  ntree <- ncol(rf$rf)
  grid <- expand.grid(tree = seq_len(ntree), scenario = seq_along(scenarios))

  err <- parallel_lapply(seq_len(nrow(grid)), function(j) {
    perm_inputs <- apply_permutation(inputs, scenarios[[grid$scenario[j]]])
    OOB.tree(rf$rf[, grid$tree[j]],
             Longitudinal = perm_inputs$Longitudinal,
             Numeric = perm_inputs$Numeric,
             Factor = perm_inputs$Factor,
             Y = rf$data$Y, timeVar = rf$timeVar,
             IBS.min = IBS.min, IBS.max = IBS.max, cause = rf$cause)
  })

  matrix(unlist(err), nrow = ntree, ncol = length(scenarios))
}
