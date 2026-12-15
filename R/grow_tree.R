#' Grow a tree of the random forest
#'
#' The tree is grown on a bootstrap sample of the subjects. At each node,
#' `mtry` candidate predictors are drawn and the best binary split is searched
#' among factor, longitudinal and numeric candidates (in this order, which also
#' breaks ties). A node becomes a leaf when it cannot be split:
#' * survival outcome: fewer than `minsplit` events of interest or fewer than
#'   `2 * nodesize` subjects;
#' * numeric or factor outcome: fewer than `2 * nodesize` subjects or a pure
#'   node (null impurity).
#'
#' Random numbers (bootstrap sample, candidate predictors, thresholds with
#' `nsplit_option = "sample"`, ties of the majority vote) are drawn from the
#' current RNG stream, set per tree by the caller.
#'
#' @param Y A list of output which should contain: \code{type} defines the nature of the outcome, can be "\code{surv}", "\code{numeric}" or "\code{factor}"; \code{Y} is the output variable; \code{id} is the vector of the identifiers for each individuals, they should be the same as the identifiers of the inputs.
#' @param Longitudinal A list of longitudinal predictors which should contain: \code{X} a dataframe with one row for repeated measurement and as many columns as markers; \code{id} is the vector of the identifiers for the repeated measurements contained in \code{X}; \code{time} is the vector of the measurement times contained in \code{X}.
#' @param Numeric A list of numeric predictors which should contain: \code{X} a dataframe with as many columns as numeric predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Factor A list of factor predictors which should contain: \code{X} a dataframe with as many columns as factor predictors; \code{id} is the vector of the identifiers for each individual.
#' @param timeVar A character indicating the name of time variable
#' @param mtry Number of candidate variables randomly drawn at each node of the trees.
#' @param nsplit_option A character indicates how the values are chosen to build the two groups for the splitting rule (only for continuous predictors). Values are chosen using deciles (\code{nsplit_option}="quantile") or randomly (\code{nsplit_option}="sample"). Default value is "quantile".
#' @param nodesize Minimal number of subjects required in both child nodes to split. Cannot be smaller than 1.
#' @param minsplit (Only with survival outcome) Minimal number of events required to split the node. Cannot be smaller than 2.
#' @param cause (Only with competing events) Number indicates the event of interest.
#'
#' @return A list describing the tree: `leaves` (node of each bootstrap
#'   subject), `idY` (their identifiers), `Ytype`, `V_split` (one row per
#'   node), `hist_nodes` (categories or means of the child nodes), `Y_pred`
#'   (prediction of each leaf), `boot` (bootstrap sample), `conv_issue` and
#'   `model_param` (mixed models of the longitudinal splits).
#'
#' @import prodlim
#'
#' @keywords internal
#' @noRd
grow_tree <- function(Y, Longitudinal = NULL, Numeric = NULL, Factor = NULL,
                      timeVar = NULL, mtry = 1, nsplit_option = "quantile",
                      nodesize = 1, minsplit = 2, cause = 1) {

  is_surv <- Y$type == "surv"
  inputs <- list(Longitudinal = Longitudinal, Numeric = Numeric, Factor = Factor)
  input_types <- names(Filter(Negate(is.null), inputs))
  # one element per predictor, giving its type
  pred_types <- unlist(lapply(input_types, function(type) {
    rep(type, ncol(inputs[[type]]$X))
  }))

  # Bootstrap sample (each subject at most once)
  id_boot <- unique(sample(unique(Y$id), length(unique(Y$id)), replace = TRUE))
  boot <- subset_inputs(inputs, id_boot)
  in_boot <- which(Y$id %in% id_boot)
  Y_boot <- list(type = Y$type, Y = Y$Y[in_boot], id = Y$id[in_boot])
  if (is_surv) Y_boot$comp <- Y$comp

  node <- rep(1, length(Y_boot$id)) # current node of each subject
  leaves <- NULL
  current_nodes <- 1
  Y_pred <- hist_nodes <- list()
  split_rows <- list()
  model_init <- model_param <- conv_issue <- list()

  # impurity of the nodes, used to stop on pure nodes (numeric/factor outcome)
  node_impurity <- list()
  if (!is_surv) node_impurity[["1"]] <- impurity(Y)

  # each level of the tree splits at least one subject from the others
  for (level in seq_along(unique(Y_boot$id))) {

    if (length(current_nodes) == 0) break

    for (current_node in current_nodes) {

      node_chr <- as.character(current_node)

      # mtry candidate predictors
      mtry_types <- sample(pred_types, mtry)

      # data of the subjects at the current node
      in_node <- which(node == current_node)
      Y_current <- list(type = Y_boot$type, Y = Y_boot$Y[in_node], id = Y_boot$id[in_node])
      if (is_surv) Y_current$comp <- Y$comp
      N_current <- length(Y_current$id)
      Nevent_current <- if (is_surv) sum(Y_current$Y[, 2] == cause) else NULL

      can_split <- if (is_surv) {
        Nevent_current >= minsplit && N_current >= nodesize * 2
      } else {
        N_current >= nodesize * 2 && node_impurity[[node_chr]] > 0
      }

      candidates <- list() # best split for each type of candidate predictor
      drawn <- list()      # candidate predictors drawn for each type
      node_data <- list()  # data of the candidate predictors at the node

      if (can_split) {

        node_ids <- unique(Y_boot$id[in_node])

        for (type in c("Longitudinal", "Numeric", "Factor")) {
          if (!type %in% mtry_types) next
          drawn[[type]] <- sample(1:ncol(inputs[[type]]$X), sum(mtry_types == type))
          node_data[[type]] <- select_node_data(boot[[type]], node_ids, drawn[[type]])

          if (type == "Longitudinal") {
            # initial values of the mixed models: estimates of the parent nodes
            if (current_node > 1) {
              model_init <- getParamMM(current_node = current_node,
                                       markers = colnames(node_data$Longitudinal$X),
                                       params = model_init)
            } else {
              model_init[[node_chr]] <- lapply(Longitudinal$model, function(x) x$init.param)
            }
          }
        }

        if (!is.null(node_data$Factor)) {
          split <- var_split_factor(X = node_data$Factor, Y = Y_current,
                                    cause = cause, nodesize = nodesize)
          if (!split$Pure) candidates$Factor <- split
        }

        if (!is.null(node_data$Longitudinal)) {
          split <- var_split_long(X = node_data$Longitudinal, Y = Y_current,
                                  timeVar = timeVar, nsplit_option = nsplit_option,
                                  cause = cause, nodesize = nodesize,
                                  init = model_init[[node_chr]])
          if (!split$Pure) {
            model_init[[node_chr]] <- split$init # update initial values at current node
            candidates$Longitudinal <- split
            conv_issue[[node_chr]] <- split$conv_issue
          }
        }

        if (!is.null(node_data$Numeric)) {
          split <- var_split_num(X = node_data$Numeric, Y = Y_current,
                                 nsplit_option = nsplit_option,
                                 cause = cause, nodesize = nodesize)
          if (!split$Pure) candidates$Numeric <- split
        }
      }

      is_leaf <- length(candidates) == 0

      if (!is_leaf) {
        impurities <- vapply(candidates, function(cand) cand$impur, numeric(1))
        best_type <- names(candidates)[which.min(impurities)]
        best <- candidates[[best_type]]
        X_best <- node_data[[best_type]]
        best_pred <- drawn[[best_type]][best$variable]

        left_id <- unique(Y_current$id)[which(best$split == 1)]
        right_id <- unique(Y_current$id)[which(best$split == 2)]
        is_leaf <- length(left_id) < nodesize || length(right_id) < nodesize
      }

      if (is_leaf) {
        leaves <- c(leaves, current_node)
        split_rows[[length(split_rows) + 1]] <- split_row(
          "Leaf", current_node, NA, NA, NA, N_current, Nevent_current
        )
        next
      }

      if (!is_surv) {
        node_impurity[[as.character(2 * current_node)]] <- best$impur_list[[1]]
        node_impurity[[as.character(2 * current_node + 1)]] <- best$impur_list[[2]]
      }

      split_rows[[length(split_rows) + 1]] <- split_row(
        best_type, current_node, best_pred, best$variable_summary,
        best$threshold, N_current, Nevent_current
      )
      model_param[[node_chr]] <- best$model_param

      # subjects whose split feature is missing leave the tree
      if (anyNA(best$split)) {
        na_id <- unique(Y_current$id)[which(is.na(best$split))]
        node[which(Y_boot$id %in% na_id)] <- NA
      }
      node[which(Y_boot$id %in% left_id)] <- 2 * current_node
      node[which(Y_boot$id %in% right_id)] <- 2 * current_node + 1

      # categories (factor) or means (numeric) of the split predictor in the
      # child nodes
      x_left <- X_best$X[which(X_best$id %in% left_id), best$variable]
      x_right <- X_best$X[which(X_best$id %in% right_id), best$variable]
      hist_nodes[[as.character(2 * current_node)]] <- switch(
        best_type, Longitudinal = NA, Factor = unique(x_left), Numeric = mean(x_left)
      )
      hist_nodes[[as.character(2 * current_node + 1)]] <- switch(
        best_type, Longitudinal = NA, Factor = unique(x_right), Numeric = mean(x_right)
      )
    }

    current_nodes <- setdiff(unique(stats::na.omit(node)), leaves)
  }

  # one row per node, ordered by node, with its depth
  V_split <- do.call(rbind, c(list(split_row_template(is_surv)), split_rows))
  V_split <- V_split[order(V_split$id_node), ]
  V_split$depth <- floor(log(V_split$id_node, base = 2)) + 1
  if (nrow(V_split) > 0) {
    rownames(V_split) <- seq(nrow(V_split))
  }

  # prediction of each leaf
  for (q in sort(unique(stats::na.omit(node)))) {
    in_leaf <- which(node == q)
    Y_pred[[as.character(q)]] <- switch(
      Y$type,
      numeric = mean(Y_boot$Y[in_leaf]),
      # majority vote, ties broken at random
      factor = {
        counts <- table(Y_boot$Y[in_leaf])
        sample(names(which(counts == max(counts))), 1)
      },
      surv = leaf_cif_curves(Y_boot$Y[in_leaf], cause = cause,
                             times = unique(Y$Y[, 1]))
    )
  }

  list(leaves = node, idY = Y_boot$id, Ytype = Y_boot$type, V_split = V_split,
       hist_nodes = hist_nodes, Y_pred = Y_pred, boot = id_boot,
       conv_issue = conv_issue, model_param = model_param)
}

#' Data of some predictors for the subjects of a node
#'
#' @param input A predictor list (longitudinal, numeric or factor).
#' @param ids Identifiers of the subjects of the node.
#' @param columns Indices of the predictors to keep.
#'
#' @keywords internal
#' @noRd
select_node_data <- function(input, ids, columns) {
  w <- which(input$id %in% ids)
  out <- list(type = input$type, X = input$X[w, columns, drop = FALSE],
              id = input$id[w])
  if (input$type == "Longitudinal") {
    out$time <- input$time[w]
    out$model <- input$model[columns]
  }
  out
}

#' Empty `V_split` table
#'
#' @param is_surv Survival outcome? (adds the number of events `Nevent`)
#'
#' @keywords internal
#' @noRd
split_row_template <- function(is_surv) {
  out <- data.frame(type = character(), id_node = integer(), var_split = integer(),
                    feature = integer(), threshold = numeric(), N = integer(),
                    stringsAsFactors = FALSE)
  if (is_surv) out$Nevent <- integer()
  out
}

#' One row of the `V_split` table
#'
#' @keywords internal
#' @noRd
split_row <- function(type, id_node, var_split, feature, threshold, N, Nevent = NULL) {
  out <- data.frame(type = type, id_node = id_node, var_split = var_split,
                    feature = feature, threshold = threshold, N = N,
                    stringsAsFactors = FALSE)
  if (!is.null(Nevent)) out$Nevent <- Nevent
  out
}

#' Cumulative incidence curves of a leaf (survival outcome)
#'
#' Aalen-Johansen estimator of the cumulative incidence of each cause observed
#' in the leaf (1 - Kaplan-Meier with a single cause), evaluated at `times`.
#' A leaf without any event gets a null incidence of the cause of interest.
#'
#' @param y `Surv` object of the subjects of the leaf.
#' @param cause Cause of interest.
#' @param times Times at which the curves are evaluated.
#'
#' @return A named list (one element per cause) of data frames with columns
#'   `times` and `traj`.
#'
#' @keywords internal
#' @noRd
leaf_cif_curves <- function(y, cause, times) {

  datasurv <- data.frame(time_event = y[, 1], event = y[, 2])
  fit <- prodlim(Hist(time_event, event) ~ 1, data = datasurv, type = "risk")

  if (!is.null(fit$cuminc)) {
    # Aalen-Johansen estimator
    pred <- lapply(fit$cuminc, function(x) data.frame(times = fit$time, traj = x))
  } else if (all(unique(datasurv$event) == 0)) {
    # no event: no risk
    pred <- list()
    pred[[as.character(cause)]] <- data.frame(times = fit$time, traj = 0)
  } else {
    # a single cause observed in the leaf: 1 - Kaplan-Meier
    observed <- unique(datasurv$event)
    pred <- list(data.frame(times = fit$time, traj = 1 - fit$surv))
    names(pred) <- as.character(observed[observed != 0])
  }

  lapply(pred, function(x) combine_times(pred = x, newtimes = times, type = "risk"))
}
