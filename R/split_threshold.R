#' Best binary partition of the subjects according to a continuous feature
#'
#' Candidate thresholds are the deciles of the feature (`nsplit_option =
#' "quantile"`) or values drawn among its observations (`nsplit_option =
#' "sample"`), at most 10 of them; with two distinct values, the threshold is
#' their mean. Subjects with `x <= threshold` form group 1 (left child node),
#' the others group 2. Partitions leaving fewer than `nodesize` subjects in a
#' group are discarded.
#'
#' @param x Values of the feature, one per subject.
#' @param Y Outcome data at the node.
#' @param nsplit_option "quantile" or "sample".
#' @param cause (Only with competing events) Event of interest.
#' @param nodesize Minimal number of subjects in each child node.
#'
#' @return `NULL` if no valid partition exists, otherwise a list with the
#'   `split` (1/2 group of each subject), its `impur` (impurity), `imp_list`
#'   (impurity of each group) and the `threshold`.
#'
#' @keywords internal
#' @noRd
best_threshold <- function(x, Y, nsplit_option = "quantile", cause = 1,
                           nodesize = 1) {
  n_values <- length(unique(stats::na.omit(x)))
  nsplit <- min(n_values, 10)
  if (nsplit <= 1) {
    return(NULL)
  }

  if (nsplit > 2) {
    probs <- seq(0, 1, 1 / nsplit)[-c(1, nsplit + 1)]
    thresholds <- switch(nsplit_option,
      quantile = unique(stats::quantile(x, probs = probs, na.rm = TRUE)),
      sample = unique(sample(x, nsplit)),
      cli_abort("{.arg nsplit_option} must be {.val quantile} or {.val sample}.")
    )
  } else {
    thresholds <- mean(unique(x))
  }

  # remove partitions leaving fewer than nodesize subjects in a group
  # (can happen with tied values)
  nodesize_ok <- vapply(thresholds, function(threshold) {
    !any(table(x <= threshold) < nodesize)
  }, logical(1))
  thresholds <- thresholds[nodesize_ok]
  if (length(thresholds) == 0) {
    return(NULL)
  }

  splits <- vapply(
    thresholds, function(threshold) ifelse(x <= threshold, 1, 2),
    numeric(length(x))
  )
  splits <- matrix(splits, nrow = length(x))
  valid <- apply(splits, 2, function(split) {
    length(unique(split)) > 1 && all(table(split) >= nodesize)
  })

  # all the valid partitions are evaluated at once
  partitions <- rep(list(list(impur = Inf, imp_list = list(Inf, Inf))), length(thresholds))
  if (any(valid)) {
    partitions[valid] <- impurity_splits(Y, splits[, valid, drop = FALSE], cause = cause)
  }

  impurities <- vapply(partitions, function(p) p$impur, numeric(1))
  if (!any(impurities != Inf)) {
    return(NULL)
  }

  best <- which_min_tied(impurities)
  c(
    list(split = splits[, best]), partitions[[best]][c("impur", "imp_list")],
    threshold = unname(thresholds[best])
  )
}
