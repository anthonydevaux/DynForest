#' Function to compute individual random effects using hlme output parameters
#'
#' @param model output object from hlme function
#' @param formula list of formula for fixed and random part
#' @param data data to compute random effect
#'
#' @import lcmm
#' @importFrom splines ns
#'
#' @return A table of random-effects in column by subjects in row
#'
#' @keywords internal
#' @noRd
predRE <- function(model, formula, data) {
  subject <- "id"
  dataNA <- na.omit(data)
  beta <- model$beta

  # Variance-covariance matrix of the random-effects

  B <- matrix(0, ncol = sum(model$idea0), nrow = sum(model$idea0))
  B[upper.tri(B, diag = TRUE)] <- model$varcov
  B <- t(B)
  B[upper.tri(B, diag = TRUE)] <- model$varcov

  se <- model$stderr^2 # residual variance error
  Z <- model.matrix(formula$random, dataNA) # random design matrix

  X <- model.matrix(formula$fixed, dataNA) # fixed design matrix

  Y <- model.matrix(
    reformulate(as.character(formula$fixed)[2], intercept = FALSE),
    dataNA
  ) # outcome

  ids <- unique(data$id)
  bi <- matrix(NA,
    nrow = length(ids), ncol = ncol(B),
    dimnames = list(ids, colnames(Z))
  )

  # rows of each subject among the complete observations
  rows_by_id <- split(seq_len(nrow(dataNA)), factor(dataNA$id, levels = ids))

  for (k in seq_along(ids)) {
    row.id <- rows_by_id[[k]]
    Zi <- Z[row.id, , drop = FALSE]
    Xi <- X[row.id, ]
    Yi <- Y[row.id, ]
    Vi <- Zi %*% B %*% t(Zi) + se * diag(length(row.id))
    b <- tryCatch(B %*% t(Zi) %*% solve(Vi) %*% (Yi - Xi %*% beta),
      error = function(e) {
        return(rep(NA, ncol(B)))
      }
    ) # solve issue

    bi[k, ] <- b
  }

  return(list(bi = bi))
}
