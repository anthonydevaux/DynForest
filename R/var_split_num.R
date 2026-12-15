#' Split function to build the two daughter nodes from numeric predictors
#'
#' @param X Input data
#' @param Y Outcome data
#' @param nsplit_option A character indicates how the values are chosen to build the two groups for the splitting rule (only for continuous predictors). Values are chosen using deciles (\code{nsplit_option}="quantile") or randomly (\code{nsplit_option}="sample"). Default value is "quantile".
#' @param cause (Only with competing events) Number indicates the event of interest.
#' @param nodesize Minimal number of subjects required in both child nodes to split. Cannot be smaller than 1.
#'
#' @return `list(Pure = TRUE)` when no valid partition exists, otherwise the
#'   best partition over the predictors (see `best_threshold()`) with the
#'   index of the predictor (`variable`).
#'
#' @keywords internal
#' @noRd
var_split_num <- function(X, Y, nsplit_option = "quantile",
                          cause = 1, nodesize = 1) {

  n_pred <- ncol(X$X)
  best_by_pred <- vector("list", n_pred)

  for (i in seq_len(n_pred)) {
    if (!all(is.na(X$X[, i]))) {
      best_by_pred[i] <- list(best_threshold(X$X[, i], Y,
                                             nsplit_option = nsplit_option,
                                             cause = cause, nodesize = nodesize))
    }
  }

  select_best_split(best_by_pred)
}

#' Select the best split among candidate predictors (or features)
#'
#' @param candidates List with, for each candidate, `NULL` (no valid
#'   partition) or the output of `best_threshold()`.
#' @param variable_summary Optional vector giving, for each candidate, the
#'   index of the feature used (longitudinal predictors).
#'
#' @return `list(Pure = TRUE)` when there is no valid candidate, otherwise the
#'   best partition with the index of the candidate (`variable`). Ties are
#'   broken by the first candidate.
#'
#' @keywords internal
#' @noRd
select_best_split <- function(candidates, variable_summary = NULL) {

  impurities <- vapply(candidates, function(cand) {
    if (is.null(cand)) Inf else cand$impur
  }, numeric(1))

  if (all(impurities == Inf)) {
    return(list(Pure = TRUE))
  }

  best <- which.min(impurities)
  list(split = candidates[[best]]$split,
       impur = min(impurities),
       impur_list = candidates[[best]]$imp_list,
       variable = best,
       variable_summary = if (is.null(variable_summary)) NA else variable_summary[best],
       threshold = candidates[[best]]$threshold,
       Pure = FALSE)
}
