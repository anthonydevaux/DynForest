#' Compute the Out-Of-Bag error on the random survival forest
#'
#' @param rf Trees object resulting from \code{rf_shape_para} function
#' @param Longitudinal A list of longitudinal predictors which should contain: \code{X} a dataframe with one row for repeated measurement and as many columns as markers; \code{id} is the vector of the identifiers for the repeated measurements contained in \code{X}; \code{time} is the vector of the measurement times contained in \code{X}.
#' @param Numeric A list of numeric predictors which should contain: \code{X} a dataframe with as many columns as numeric predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Factor A list of factor predictors which should contain: \code{X} a dataframe with as many columns as factor predictors; \code{id} is the vector of the identifiers for each individual.
#' @param Y A list of output which should contain: \code{type} defines the nature of the output, can be "\code{surv}", "\code{numeric}" or "\code{factor}"; \code{Y} is the output variable; \code{id} is the vector of the identifiers for each individuals, they should be the same as the identifiers of the Inputs.
#' @param timeVar A character indicating the name of time variable
#' @param IBS.min (Only with survival outcome) Minimal time to compute the Integrated Brier Score. Default value is set to 0.
#' @param IBS.max (Only with survival outcome) Maximal time to compute the Integrated Brier Score. Default value is set to the maximal time-to-event found.
#' @param cause (Only with competing events) Number indicates the event of interest.
#'
#' @import pec
#'
#' @keywords internal
#' @noRd
OOB.rfshape <- function(rf, Longitudinal = NULL, Numeric = NULL, Factor = NULL, Y,
                        timeVar = NULL, IBS.min = 0, IBS.max = NULL, cause = 1){

  inputs <- list(Longitudinal = Longitudinal, Numeric = Numeric, Factor = Factor)
  ntree <- ncol(rf$rf)

  # Leaf reached by each subject of `ids` in each tree where it is out-of-bag
  # (one row per tree, one column per subject, NA when in-bag). Each tree
  # drops down all its out-of-bag subjects at once.
  oob_leaves <- function(ids, time_max = NULL) {
    leaves <- parallel_lapply(seq_len(ntree), function(t) {
      tree <- rf$rf[,t]
      out <- rep(NA_real_, length(ids))
      oob <- which(!ids %in% tree$boot)
      if (length(oob) > 0) {
        out[oob] <- predict_leaves(tree, inputs, ids[oob], timeVar = timeVar,
                                   time_max = time_max)
      }
      out
    })
    do.call(rbind, leaves)
  }

  # Prediction of a tree for a leaf (numeric and factor outcomes)
  leaf_value <- function(t, leaf) {
    leaf_chr <- as.character(leaf)
    ifelse(!is.null(rf$rf[,t]$Y_pred[[leaf_chr]]), rf$rf[,t]$Y_pred[[leaf_chr]], NA)
  }

  if (Y$type=="surv"){

    allTimes <- sort(unique(c(0,Y$Y[,1])))

    if (is.null(IBS.max)){
      IBS.max <- max(allTimes)
    }

    Y.surv <- data.frame(id = Y$id,
                         time.event = Y$Y[,1],
                         event = ifelse(Y$Y[,2]==cause,1,0))

    Y.surv <- Y.surv[order(Y.surv$time.event, -Y.surv$event),]

    allTimes_IBS <- allTimes[which(allTimes>=IBS.min&allTimes<=IBS.max)]

    Y.surv <- Y.surv[which(Y.surv$time.event>=IBS.min),]

    # KM estimate of the survival function for the censoring
    G <- pec::ipcw(formula = Surv(time.event, event) ~ 1,
                   data = Y.surv,
                   method = "marginal",
                   times=allTimes_IBS,
                   subjectTimes=allTimes_IBS)

    OOB_IBS <- sort(Y.surv$id[which(Y.surv$time.event>=IBS.min)])

    # with IBS.min > 0, only measurements until IBS.min are used
    leaves <- oob_leaves(OOB_IBS, time_max = if (IBS.min == 0) NULL else IBS.min)

    res.oob <- lapply(seq_along(OOB_IBS), function(i) {

        indiv <- OOB_IBS[i]
        w_y <- which(Y$id==indiv)

        pred.mat <- matrix(NA, nrow = ntree, ncol = length(allTimes_IBS))

        for (t in which(!is.na(leaves[,i]))){

          pred_node_chr <- as.character(leaves[t,i])

          if (IBS.min == 0){
            pi_t <- leaf_cif(rf$rf[,t], pred_node_chr, cause, length(allTimes))[which(allTimes%in%allTimes_IBS)]
            pred.mat[t,] <- pi_t
          }else{
            pi_t <- leaf_cif(rf$rf[,t], pred_node_chr, cause, length(allTimes))[which(allTimes%in%allTimes_IBS)] # pi(t)
            pi_s <- leaf_cif(rf$rf[,t], pred_node_chr, cause, length(allTimes))[sum(allTimes<IBS.min)] # pi(s)
            s_s <- 1 - sum(unlist(lapply(rf$rf[,t]$Y_pred[[pred_node_chr]], FUN = function(x){
              return(x$traj[sum(allTimes<IBS.min)])
            }))) # s(s)
            pred.mat[t,] <- (pi_t - pi_s)/s_s # P(S<T<S+t|T>S)
          }
        }

        oob.pred <- apply(pred.mat, 2, mean, na.rm = TRUE)

        # IPCW
        Wi_event <- (ifelse(Y$Y[w_y,1] <= allTimes_IBS, 1, 0)*ifelse(Y$Y[w_y,2]!=0,1,0))/(G$IPCW.subjectTimes[which(Y.surv$id==indiv)])
        Wi_censored <- ifelse(Y$Y[w_y,1] > allTimes_IBS, 1, 0)/(G$IPCW.times)
        Wi <- Wi_event + Wi_censored

        # Individual Brier Score
        Di <- ifelse(Y$Y[w_y,1] <= allTimes_IBS, 1, 0)*ifelse(Y$Y[w_y,2]==cause,1,0) # D(t) = 1(s<Ti<s+t, event = cause)
        pec.res <- list()
        pec.res$AppErr$matrix <- Wi*(Di-oob.pred)^2 # BS(t)
        pec.res$models <- "matrix"
        pec.res$time <- allTimes_IBS
        class(pec.res) <- "pec"

        err <- pec::ibs(pec.res, start = IBS.min, times = max(allTimes_IBS))[1] # IBS

        return(list(err=err,oob.pred=oob.pred))
      })

    return(list(err = as.vector(do.call(rbind, lapply(res.oob, `[[`, "err"))),
                oob.pred = do.call(rbind, lapply(res.oob, `[[`, "oob.pred"))))
  }

  # Numeric and factor outcomes
  leaves <- oob_leaves(Y$id)

  res.oob <- lapply(seq_along(Y$id), function(i) {

    w_y <- which(Y$id==Y$id[i])
    tree_preds <- rep(NA, ntree)
    for (t in which(!is.na(leaves[,i]))){
      tree_preds[t] <- leaf_value(t, leaves[t,i])
    }

    if (all(is.na(tree_preds))){
      return(list(err = NA, oob.pred = NA))
    }

    if (Y$type=="numeric"){
      oob.pred <- mean(tree_preds, na.rm = TRUE)
      err <- (oob.pred-Y$Y[w_y])^2
    }else{
      oob.pred <- names(which.max(table(tree_preds)))
      err <- 1*(oob.pred!=Y$Y[w_y])
    }

    return(list(err = err, oob.pred = oob.pred))
  })

  list(err = as.vector(do.call(rbind, lapply(res.oob, `[[`, "err"))),
       oob.pred = do.call(rbind, lapply(res.oob, `[[`, "oob.pred"))[,1])
}
