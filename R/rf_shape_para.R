#' Grow the trees of the random forest in parallel
#'
#' Trees are grown with `parallel_lapply()`, so the backend is the current
#' `future::plan()` (see `with_ncores()`).
#'
#' @param Longitudinal A list of longitudinal predictors which should contain: \code{X} a dataframe with one row for repeated measurement and as many columns as markers; \code{id} is the vector of the identifiers for the repeated measurements contained in \code{X}; \code{time} is the vector of the measurement times contained in \code{X}.
#' @param Numeric A list of numeric predictors which should contain: \code{X} a dataframe with as many columns as numeric predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Factor A list of categorical predictors which should contain: \code{X} a dataframe with as many columns as categorical predictors; \code{id} is the vector of the identifiers for each individual.
#' @param timeVar A character indicating the name of time variable
#' @param Y A list of output which should contain: \code{type} defines the nature of the output, can be "\code{surv}", "\code{numeric}" or "\code{factor}"; \code{Y} is the outcome variable; \code{id} is the vector of the identifiers for each individuals, they should be the same as the identifiers of the inputs.
#' @param mtry Number of candidate variables randomly drawn at each node of the trees. This parameter should be tuned by minimizing the OOB error. Default is `NULL`.
#' @param ntree Number of trees to grow. Default value set to 200.
#' @param nsplit_option A character indicates how the values are chosen to build the two groups for the splitting rule (only for continuous predictors). Values are chosen using deciles (\code{nsplit_option}="quantile") or randomly (\code{nsplit_option}="sample"). Default value is "quantile".
#' @param nodesize Minimal number of subjects required in both child nodes to split. Cannot be smaller than 1.
#' @param minsplit (Only with survival outcome) Minimal number of events required to split the node. Cannot be smaller than 2.
#' @param cause (Only with competing events) Number indicates the event of interest.
#' @param seed Seed from which one random number stream per tree is derived
#' @param verbose A logical controlling the function progress. Default is \code{TRUE}
#'
#' @importFrom splines ns
#'
#' @keywords internal
#' @noRd
rf_shape_para <- function(Longitudinal = NULL, Numeric = NULL, Factor = NULL,
                          timeVar = NULL, Y, mtry, ntree,
                          nsplit_option = "quantile", nodesize = 1, minsplit = 2, cause = 1,
                          seed = 1234, verbose = TRUE){

  grow <- function(i) {
    grow_tree(Y = Y, Longitudinal = Longitudinal, Numeric = Numeric, Factor = Factor,
              timeVar = timeVar, mtry = mtry, nsplit_option = nsplit_option,
              nodesize = nodesize, minsplit = minsplit, cause = cause)
  }

  # One independent L'Ecuyer-CMRG stream per tree, derived from `seed`:
  # results do not depend on the number of workers
  trees <- parallel_lapply(seq_len(ntree), grow, seed = seed,
                           progress = verbose)

  simplify2array(trees, higher = FALSE)
}
