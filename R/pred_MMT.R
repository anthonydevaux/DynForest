#' Predict the leaf by dropping down the subjects in the tree
#'
#' All subjects are dropped down the tree together: at each node, the
#' random effects of the subjects sitting in that node are computed in a
#' single call to `predRE()`. The routing rule is, for a subject with value
#' `x` of the splitting feature:
#' * numeric predictors: left child if `x <= threshold` (as when the tree was
#'   grown), right child otherwise;
#' * longitudinal predictors: same rule, values within a relative 1e-8 of the
#'   threshold being considered as ties (random effects are recomputed);
#' * factor predictors: right child only if the category belongs to the right
#'   child and not to the left one;
#' * missing feature (e.g. random effects that cannot be computed): `NA`.
#'
#' @param tree Tree object resulting from `grow_tree()`
#' @param Longitudinal A list of longitudinal predictors which should contain: \code{X} a dataframe with one row for repeated measurement and as many columns as markers; \code{id} is the vector of the identifiers for the repeated measurements contained in \code{X}; \code{time} is the vector of the measurement times contained in \code{X}.
#' @param Numeric A list of numeric predictors which should contain: \code{X} a dataframe with as many columns as numeric predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Factor A list of factor predictors which should contain: \code{X} a dataframe with as many columns as factor predictors; \code{id} is the vector of the identifiers for each individual.
#' @param timeVar A character indicating the name of time variable
#'
#' @return A numeric vector with the leaf reached by each subject, in the
#'   order of the identifiers of the first non-NULL predictor list.
#'
#' @keywords internal
#' @noRd
pred.MMT <- function(tree, Longitudinal=NULL, Numeric=NULL, Factor=NULL,
                     timeVar = NULL){

  inputs <- list(Longitudinal = Longitudinal, Numeric = Numeric, Factor = Factor)
  Inputs <- c(Longitudinal$type, Numeric$type, Factor$type)
  id.pred <- unique(inputs[[Inputs[1]]]$id)

  V_split <- tree$V_split
  node <- rep(1, length(id.pred))

  repeat {

    active <- which(!is.na(node) & !(node %in% tree$leaves))
    if (length(active) == 0) break

    for (current_node in unique(node[active])) {

      at <- active[node[active] == current_node]
      ids <- id.pred[at]

      split_row <- which(V_split[,2] == current_node)
      type <- as.character(V_split[split_row, 1])
      var.split <- as_number(V_split[split_row, 3])
      var.split.sum <- as_number(V_split[split_row, 4])
      threshold <- as_number(V_split[split_row, 5])
      X <- inputs[[type]]

      if (type == "Longitudinal") {
        RE <- node_random_effects(X, var.split = var.split, ids = ids,
                                  param = tree$model_param[[as.character(current_node)]][[1]],
                                  timeVar = timeVar)
        # Random effects are recomputed here while the tree was grown with
        # those of lcmm::hlme: values within numerical precision of the
        # threshold are ties and go left, as when the tree was grown.
        go_left <- RE[, var.split.sum] <= threshold + 1e-8 * max(1, abs(threshold))
      }

      if (type == "Numeric") {
        go_left <- X$X[match(ids, X$id), var.split] <= threshold
      }

      if (type == "Factor") {
        x <- X$X[match(ids, X$id), var.split]
        meanG <- tree$hist_nodes[[as.character(2*current_node)]]
        meanD <- tree$hist_nodes[[as.character(2*current_node+1)]]
        distG <- -1*(x %in% meanG)
        distD <- -1*(x %in% meanD)
        go_left <- distG <= distD
      }

      node[at] <- ifelse(go_left, 2*current_node, 2*current_node + 1)
    }
  }

  node
}

#' Numeric value of a split characteristic stored in `V_split`
#'
#' Thresholds must keep full precision: a round trip through
#' `as.character()` (15 significant digits) could send a subject whose value
#' equals the threshold to the wrong child node. Factor columns (objects
#' created with `stringsAsFactors = TRUE`) are converted through their labels.
#'
#' @keywords internal
#' @noRd
as_number <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  as.numeric(x)
}

#' Random effects of a set of subjects for the mixed model of a node
#'
#' @param X Longitudinal predictor list.
#' @param var.split Index of the marker used to split the node.
#' @param ids Identifiers of the subjects.
#' @param param Parameters of the mixed model estimated at the node.
#' @param timeVar Name of the time variable.
#'
#' @return A matrix of random effects with one row per element of `ids`
#'   (`NA` when they cannot be computed).
#'
#' @keywords internal
#' @noRd
node_random_effects <- function(X, var.split, ids, param, timeVar) {

  formula <- X$model[[var.split]]
  model_var <- unique(c(all.vars(formula$fixed), all.vars(formula$random)))

  w <- which(X$id %in% ids)
  # subjects are identified by their position in `ids`
  data_model <- data.frame(id = match(X$id[w], ids), time = X$time[w],
                           X$X[w, , drop = FALSE])
  colnames(data_model)[which(colnames(data_model)=="time")] <- timeVar
  data_model <- data_model[, c("id", model_var)]

  n_re <- sum(param$idea0)
  RE <- matrix(NA_real_, nrow = length(ids), ncol = n_re)

  if (is_rowwise_formula(formula)) {
    # one design matrix for all subjects
    bi <- predRE(param, formula, data_model)$bi
    RE[as.integer(rownames(bi)), ] <- bi
  } else {
    # terms such as ns() or poly() depend on the data they are evaluated on:
    # keep one design matrix per subject
    for (k in unique(data_model$id)) {
      RE[k, ] <- predRE(param, formula, data_model[data_model$id == k, , drop = FALSE])$bi
    }
  }

  RE
}

#' Does a mixed model only use row-wise transformations of the data?
#'
#' For such formulas, the design matrix of several subjects is the
#' concatenation of the design matrices of each subject.
#'
#' @param formula List with `fixed` and `random` formulas.
#'
#' @keywords internal
#' @noRd
is_rowwise_formula <- function(formula) {
  rowwise <- c("~", "+", "-", "*", "/", "^", "(", ":", "I",
               "log", "log2", "log10", "log1p", "exp", "expm1", "sqrt", "abs")
  fns <- unlist(lapply(formula[c("fixed", "random")], function(f) {
    setdiff(all.names(f), all.vars(f))
  }))
  all(fns %in% rowwise)
}

#' Keep the predictors of a set of subjects
#'
#' @param inputs Named list with elements `Longitudinal`, `Numeric`, `Factor`.
#' @param ids Identifiers of the subjects to keep.
#' @param time_max If not `NULL`, only the longitudinal measurements up to
#'   `time_max` are kept.
#'
#' @keywords internal
#' @noRd
subset_inputs <- function(inputs, ids, time_max = NULL) {
  out <- list(Longitudinal = NULL, Numeric = NULL, Factor = NULL)

  if (!is.null(inputs$Longitudinal)) {
    L <- inputs$Longitudinal
    keep <- L$id %in% ids
    if (!is.null(time_max)) keep <- keep & L$time <= time_max
    w <- which(keep)
    out$Longitudinal <- list(type = "Longitudinal", X = L$X[w, , drop = FALSE],
                             id = L$id[w], time = L$time[w], model = L$model)
  }

  for (input in c("Numeric", "Factor")) {
    if (!is.null(inputs[[input]])) {
      x <- inputs[[input]]
      w <- which(x$id %in% ids)
      out[[input]] <- list(type = input, X = x$X[w, , drop = FALSE], id = x$id[w])
    }
  }

  out
}

#' Leaf reached by each subject in a tree
#'
#' Subjects are dropped down the tree together. Should this fail, each subject
#' is dropped down separately and a subject whose prediction fails gets `NA`.
#'
#' @param tree A tree of the random forest.
#' @param inputs Named list with elements `Longitudinal`, `Numeric`, `Factor`.
#' @param ids Identifiers of the subjects.
#' @param timeVar Name of the time variable.
#' @param time_max If not `NULL`, only the longitudinal measurements up to
#'   `time_max` are used.
#'
#' @return A numeric vector of leaves aligned with `ids`.
#'
#' @keywords internal
#' @noRd
predict_leaves <- function(tree, inputs, ids, timeVar, time_max = NULL) {

  drop_down <- function(ids) {
    sub <- subset_inputs(inputs, ids, time_max)
    first <- Filter(Negate(is.null), sub)[[1]]
    nodes <- pred.MMT(tree, Longitudinal = sub$Longitudinal,
                      Numeric = sub$Numeric, Factor = sub$Factor,
                      timeVar = timeVar)
    as.numeric(nodes)[match(ids, unique(first$id))]
  }

  leaves <- tryCatch(drop_down(ids), error = function(e) NULL)

  if (is.null(leaves)) {
    leaves <- vapply(ids, function(id) {
      tryCatch(drop_down(id), error = function(e) NA_real_)
    }, numeric(1))
  }

  unname(leaves)
}
