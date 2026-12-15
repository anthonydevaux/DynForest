#' Split function to build the two daughter nodes from longitudinal predictors
#'
#' @param X Input data
#' @param Y Outcome data
#' @param timeVar A character indicating the name of time variable
#' @param nsplit_option A character indicates how the values are chosen to build the two groups for the splitting rule (only for continuous predictors). Values are chosen using deciles (\code{nsplit_option}="quantile") or randomly (\code{nsplit_option}="sample"). Default value is "quantile".
#' @param cause (Only with competing events) Number indicates the event of interest.
#' @param nodesize Minimal number of subjects required in both child nodes to split. Cannot be smaller than 1.
#' @param init (Optional) Initial values for linear mixed models
#'
#' @import lcmm
#' @importFrom splines ns
#'
#' @keywords internal
#' @noRd
var_split_long <- function(X, Y, timeVar = NULL, nsplit_option = "quantile",
                           cause = 1, nodesize = 1, init = NULL) {

  n_markers <- ncol(X$X)
  best_by_marker <- vector("list", n_markers)
  best_feature <- rep(NA_integer_, n_markers)
  model_param <- vector("list", n_markers)
  conv_issue <- NULL

  # subjects are identified by their position among the subjects of the node
  # (works whatever the type of the identifiers)
  node_ids <- unique(Y$id)

  for (i in seq_len(n_markers)) {

    marker <- colnames(X$X)[i]
    model <- X$model[[i]]
    model_var <- unique(c(all.vars(model$fixed), all.vars(model$random)))

    data_model <- data.frame(id = match(X$id, node_ids), time = X$time,
                             X$X[, , drop = FALSE])
    colnames(data_model)[which(colnames(data_model) == "time")] <- timeVar
    data_model <- data_model[, c("id", model_var)]

    if (is.null(init[[marker]][[1]])) {
      init[[marker]][[1]] <- NA
    }

    fit <- fit_node_model(model, data_model, init = init[[marker]])

    if (is.null(fit) || fit$gconv[1] > 1e-04 || fit$gconv[2] > 1e-04) {
      conv_issue <- c(conv_issue, marker) # estimation error or no convergence
      next
    }

    init[[marker]] <- fit$best
    model_param[[i]] <- node_model_param(fit)

    # Random effects of the subjects of the node (NA when they cannot be
    # computed), one column per random effect
    re <- fit$predRE
    RE <- as.data.frame(matrix(NA_real_, nrow = length(node_ids), ncol = ncol(re) - 1,
                               dimnames = list(NULL, colnames(re)[-1])))
    RE[re$id, ] <- re[, -1]

    # Scale of each random effect on the marker, to detect degenerate ones
    re_scale <- random_effect_scale(model$random, data_model, ncol(RE))
    sigma <- abs(utils::tail(fit$best, n = 1)) # residual standard error

    best_by_feature <- vector("list", ncol(RE))
    for (k in seq_len(ncol(RE))) {
      if (!all(is.na(RE[, k])) &&
          !is_degenerate_feature(RE[, k], re_scale[k], sigma)) {
        best_by_feature[k] <- list(best_threshold(RE[, k], Y,
                                                  nsplit_option = nsplit_option,
                                                  cause = cause, nodesize = nodesize))
      }
    }

    best <- select_best_split(best_by_feature)
    if (!best$Pure) {
      best_feature[i] <- best$variable
      best_by_marker[[i]] <- list(split = best$split, impur = best$impur,
                                  imp_list = best$impur_list,
                                  threshold = best$threshold)
    }
  }

  out <- select_best_split(best_by_marker, variable_summary = best_feature)
  if (out$Pure) {
    return(out)
  }

  c(out, list(model_param = list(model_param[[out$variable]]),
              conv_issue = conv_issue, init = init))
}

#' Fit the mixed model of a marker at a node
#'
#' The model is first estimated from the initial values `init` (estimates of
#' the parent node), then from the default initial values of `lcmm::hlme()`
#' if this fails (e.g. Cholesky decomposition issue).
#'
#' @param model List with the `fixed` and `random` formulas.
#' @param data Data of the subjects of the node (`id` column).
#' @param init Initial values, or a list whose first element is `NA`.
#'
#' @return The `hlme` object, or `NULL` if the estimation failed.
#'
#' @keywords internal
#' @noRd
fit_node_model <- function(model, data, init) {

  fit <- function(B = NULL) {
    tryCatch(
      if (is.null(B)) {
        hlme(fixed = model$fixed, random = model$random, subject = "id",
             data = data, maxiter = 100, verbose = FALSE)
      } else {
        hlme(fixed = model$fixed, random = model$random, subject = "id",
             data = data, B = B, maxiter = 100, verbose = FALSE)
      },
      error = function(e) NULL
    )
  }

  out <- NULL
  if (!is.na(init[[1]])) {
    out <- fit(init)
  }
  if (is.null(out)) {
    out <- fit()
  }
  out
}

#' Parameters of a node mixed model needed to compute random effects
#'
#' @param fit An `hlme` object.
#'
#' @return A list with the fixed effects (`beta`), the variance-covariance
#'   parameters of the random effects (`varcov`), the residual standard error
#'   (`stderr`) and the indicator of random effects (`idea0`).
#'
#' @keywords internal
#' @noRd
node_model_param <- function(fit) {
  n <- fit$N
  list(beta = fit$best[(n[1] + 1):n[2]],
       varcov = fit$best[(n[1] + n[2] + 1):(n[1] + n[2] + n[3])],
       stderr = utils::tail(fit$best, n = 1),
       idea0 = fit$idea0)
}

#' Scale of each random effect on the marker
#'
#' Root mean square of each column of the random-effect design matrix, so
#' that `sd(b_k) * scale_k` is the typical contribution of random effect `k`
#' to the marker, whatever the time unit (e.g. for a random slope).
#'
#' @param random Formula of the random part of the mixed model.
#' @param data Data used to fit the mixed model.
#' @param n_re Number of random effects.
#'
#' @keywords internal
#' @noRd
random_effect_scale <- function(random, data, n_re) {
  Z <- tryCatch(stats::model.matrix(random, data), error = function(e) NULL)
  if (is.null(Z) || ncol(Z) != n_re) {
    return(rep(1, n_re))
  }
  sqrt(colMeans(Z^2))
}

#' Is a random-effect feature numerically constant?
#'
#' When the variance of a random effect is estimated at (nearly) zero, all
#' subjects get the same random effect up to floating-point noise. Splitting
#' on such a feature would split on noise, so it is not a candidate. The
#' feature is considered degenerate when its contribution to the marker is
#' negligible compared with the residual error:
#' `sd(x) * scale <= sqrt(.Machine$double.eps) * sigma`.
#'
#' @param x Values of the feature (random effects of the subjects).
#' @param scale Scale of the random effect on the marker
#'   (see `random_effect_scale()`).
#' @param sigma Residual standard error of the mixed model.
#'
#' @keywords internal
#' @noRd
is_degenerate_feature <- function(x, scale, sigma) {
  spread <- stats::sd(x, na.rm = TRUE)
  if (is.na(spread)) {
    return(TRUE)
  }
  spread * scale <= sqrt(.Machine$double.eps) * sigma
}
