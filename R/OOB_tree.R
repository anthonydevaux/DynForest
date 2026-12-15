#' Compute Out-Of-Bag error on the tree
#'
#' @param tree Tree object resulting from `grow_tree()`
#' @param Longitudinal A list of longitudinal predictors which should contain: \code{X} a dataframe with one row for repeated measurement and as many columns as markers; \code{id} is the vector of the identifiers for the repeated measurements contained in \code{X}; \code{time} is the vector of the measurement times contained in \code{X}.
#' @param Numeric A list of numeric predictors which should contain: \code{X} a dataframe with as many columns as numeric predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Factor A list of factor predictors which should contain: \code{X} a dataframe with as many columns as factor predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Y A list of output which should contain: \code{type} defines the nature of the outcome, can be "\code{surv}", "\code{numeric}" or "\code{factor}"; \code{Y} is the output variable; \code{id} is the vector of the identifiers for each individuals, they should be the same as the identifiers of the Inputs.
#' @param timeVar A character indicating the name of time variable
#' @param IBS.min (Only with survival outcome) Minimal time to compute the Integrated Brier Score. Default value is set to 0.
#' @param IBS.max (Only with survival outcome) Maximal time to compute the Integrated Brier Score. Default value is set to the maximal time-to-event found.
#' @param cause (Only with competing events) Number indicates the event of interest.
#'
#' @import pec
#' @import prodlim
#'
#' @keywords internal
#' @noRd
OOB.tree <- function(tree, Longitudinal = NULL, Numeric = NULL, Factor = NULL, Y,
                     timeVar = NULL, IBS.min = 0, IBS.max = NULL, cause = 1) {
  inputs <- list(Longitudinal = Longitudinal, Numeric = Numeric, Factor = Factor)

  BOOT <- tree$boot
  OOB <- setdiff(unique(Y$id), BOOT)

  if (Y$type == "surv") { # survival outcome
    allTimes <- sort(unique(c(0, Y$Y[, 1])))

    if (is.null(IBS.max)) {
      IBS.max <- max(allTimes)
    }

    Y.surv <- data.frame(
      id = Y$id,
      time.event = Y$Y[, 1],
      event = ifelse(Y$Y[, 2] == cause, 1, 0)
    )

    Y.surv <- Y.surv[order(Y.surv$time.event, -Y.surv$event), ]

    allTimes_IBS <- allTimes[which(allTimes >= IBS.min & allTimes <= IBS.max)]

    Y.surv <- Y.surv[which(Y.surv$time.event >= IBS.min), ]

    # KM estimate of the survival function for the censoring
    G <- pec::ipcw(
      formula = Surv(time.event, event) ~ 1,
      data = Y.surv,
      method = "marginal",
      times = allTimes_IBS,
      subjectTimes = allTimes_IBS
    )

    OOB_IBS <- sort(Y.surv$id[which(Y.surv$id %in% OOB & Y.surv$time.event >= IBS.min)])

    # Leaves of all OOB subjects at once (only measurements until IBS.min
    # when IBS.min > 0); NA when the prediction fails (e.g. permutation issue)
    leaves <- predict_leaves(tree, inputs, OOB_IBS,
      timeVar = timeVar,
      time_max = if (IBS.min == 0) NULL else IBS.min
    )

    xerror <- rep(NA, length(OOB_IBS))

    for (k in which(!is.na(leaves))) {
      i <- OOB_IBS[k]
      id_wY <- which(Y$id == i)
      pred_current_chr <- as.character(leaves[k])

      # IPCW
      Wi_event <- (ifelse(Y$Y[id_wY, 1] <= allTimes_IBS, 1, 0) * ifelse(Y$Y[id_wY, 2] != 0, 1, 0)) / (G$IPCW.subjectTimes[which(Y.surv$id == i)])
      Wi_censored <- ifelse(Y$Y[id_wY, 1] > allTimes_IBS, 1, 0) / (G$IPCW.times)
      Wi <- Wi_event + Wi_censored

      # CIF
      if (IBS.min == 0) {
        pi_t <- leaf_cif(tree, pred_current_chr, cause, length(allTimes))[which(allTimes %in% allTimes_IBS)]
      } else {
        pi_t <- leaf_cif(tree, pred_current_chr, cause, length(allTimes))[which(allTimes %in% allTimes_IBS)] # pi(t)
        pi_s <- leaf_cif(tree, pred_current_chr, cause, length(allTimes))[sum(allTimes < IBS.min)] # pi(s)
        s_s <- 1 - sum(unlist(lapply(tree$Y_pred[[pred_current_chr]], FUN = function(x) {
          return(x$traj[sum(allTimes < IBS.min)])
        }))) # s(s)
        pi_t <- (pi_t - pi_s) / s_s # P(S<T<S+t|T>S)
      }

      # Individual Brier Score
      Di <- ifelse(Y$Y[id_wY, 1] <= allTimes_IBS, 1, 0) * ifelse(Y$Y[id_wY, 2] == cause, 1, 0) # D(t) = 1(s<Ti<s+t, event = cause)
      pec.res <- list()
      pec.res$AppErr$matrix <- Wi * (Di - pi_t)^2 # BS(t)
      pec.res$models <- "matrix"
      pec.res$time <- allTimes_IBS
      class(pec.res) <- "pec"

      xerror[k] <- pec::ibs(pec.res, start = IBS.min, times = max(allTimes_IBS))[1] # IBS
    }
  }

  if (Y$type == "factor" || Y$type == "numeric") {
    w_y <- which(Y$id %in% OOB)
    leaves <- predict_leaves(tree, inputs, Y$id[w_y], timeVar = timeVar)

    pred_current_chr <- as.character(leaves)

    pred <- unlist(sapply(pred_current_chr, FUN = function(x) {
      ifelse(!is.null(tree$Y_pred[[x]]), tree$Y_pred[[x]], NA)
    }))

    if (Y$type == "numeric") {
      xerror <- (Y$Y[w_y] - pred)^2
    }
    if (Y$type == "factor") {
      xerror <- 1 * (pred != Y$Y[w_y])
    }
  }

  return(mean(xerror, na.rm = TRUE))
}
