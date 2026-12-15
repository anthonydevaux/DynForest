#' Extend predictions for new times
#'
#' @param pred Prediction matrix
#' @param newtimes Numeric vector of new times
#' @param type Character indicating survival function (\code{type}="surv") or risk function (\code{type}="risk")
#'
#' @return A data frame with the sorted union of `0`, `newtimes` and
#'   `pred$times`, and the step function `traj` evaluated at these times (last
#'   value carried forward; 1 for survival and 0 for risk before the first
#'   time of `pred`).
#'
#' @keywords internal
#' @noRd
combine_times <- function(pred, newtimes, type = "surv") {
  newtimes <- unique(sort(c(0, newtimes, pred$times)))

  traj <- pred$traj[match(newtimes, pred$times)]

  # last observation carried forward
  last_obs <- cummax(seq_along(traj) * !is.na(traj))
  traj[last_obs > 0] <- traj[last_obs[last_obs > 0]]

  if (any(is.na(traj))) {
    if (type == "surv") {
      traj[which(is.na(traj))] <- 1
    }
    if (type == "risk") {
      traj[which(is.na(traj))] <- 0
    }
  }

  data.frame(times = newtimes, traj = traj)
}

#' Cumulative incidence curve of a given cause in a leaf
#'
#' A leaf in which no event of `cause` was observed stores no curve for that
#' cause: its cumulative incidence is then 0 at all times (as in
#' `predict.dynforest()`).
#'
#' @param tree A tree of the random forest.
#' @param node Character identifier of the leaf.
#' @param cause Cause of interest.
#' @param n_times Number of time points of the curves.
#'
#' @return A numeric vector of length `n_times`.
#'
#' @keywords internal
#' @noRd
leaf_cif <- function(tree, node, cause, n_times) {
  traj <- tree$Y_pred[[node]][[as.character(cause)]]$traj
  if (is.null(traj)) {
    return(rep(0, n_times))
  }
  traj
}
