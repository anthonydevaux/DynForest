#' Split function to build the two daughter nodes from factor predictor
#'
#' @param X Input data
#' @param Y Outcome data
#' @param cause (Only with competing events) Number indicates the event of interest.
#' @param nodesize Minimal number of subjects required in both child nodes to split. Cannot be smaller than 1.
#'
#' @keywords internal
#' @noRd
var_split_factor <- function(X, Y, cause = 1, nodesize = 1) {
  X_ncol <- ncol(X$X)
  all_imp_var <- split_var <- vector("list", X_ncol)
  impur_var <- rep(Inf, X_ncol)
  Pure <- FALSE

  for (i in 1:X_ncol) {
    if (length(unique(X$X[, i])) > 1) {
      L <- Fact.partitions(X$X[, i], X$id)

      # Find best partition (all the valid partitions are evaluated at once)
      splits <- vapply(L, function(level_ids) {
        split <- rep(2, length(X$id))
        split[which(X$id %in% level_ids)] <- 1
        split
      }, numeric(length(X$id)))
      splits <- matrix(splits, nrow = length(X$id))
      valid <- apply(splits, 2, function(split) {
        length(unique(split)) > 1 && all(table(split) >= nodesize)
      })

      evaluated <- rep(list(list(impur = Inf, imp_list = list(Inf, Inf))), length(L))
      if (any(valid)) {
        evaluated[valid] <- impurity_splits(Y, splits[, valid, drop = FALSE], cause = cause)
      }
      partition_impur <- vapply(evaluated, function(x) x$impur, numeric(1))

      if (any(partition_impur != Inf)) {
        best_part <- which_min_tied(partition_impur)
        split_var[[i]] <- splits[, best_part]
        impur_var[i] <- partition_impur[best_part]
        all_imp_var[[i]] <- evaluated[[best_part]]$imp_list
      }
    }
  }

  if (all(impur_var == Inf)) {
    return(list(Pure = TRUE))
  }

  var_split <- which_min_tied(impur_var)

  return(list(
    split = split_var[[var_split]], impur = impur_var[var_split],
    impur_list = all_imp_var[[var_split]],
    variable = var_split, variable_summary = NA, threshold = NA,
    Pure = Pure
  ))
}
