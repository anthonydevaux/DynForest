#' Impurity of a partition of the subjects of a node
#'
#' @param Y Outcome data
#' @param split Vector containing the subjects groups
#' @param cause (Only with competing events) Number indicates the event of interest.
#'
#' @keywords internal
#' @noRd
impurity_split <- function(Y, split, cause = 1) {
  if (Y$type == "surv") {
    return(impurity_splits(Y, matrix(split), cause = cause)[[1]])
  }

  impur <- 0
  imp <- list()
  n_subjects <- length(unique(Y$id))
  for (i in 1:2) {
    fils <- unique(Y$id)[which(split == i)]
    w <- which(Y$id %in% fils)
    imp[[i]] <- impurity(list(type = Y$type, Y = Y$Y[w], id = Y$id[w]))
    impur <- impur + imp[[i]] * length(fils) / n_subjects
  }
  list(impur = impur, imp_list = imp)
}

#' Impurity of several partitions of the subjects of a node
#'
#' With a survival outcome, the impurity of a partition is
#' * with competing events (Fine & Gray splitting rule), the p-value of the
#'   Wald test of the subdistribution hazard ratio between the two groups,
#'   as given by `cmprsk::crr()` (see `fine_gray_pvalues()`);
#' * otherwise (log-rank splitting rule), `1 / (1 + chisq)` with `chisq` the
#'   log-rank statistic of `survival::survdiff()` (see `logrank_chisq()`).
#'
#' All the partitions are evaluated at once, which is much faster than one
#' model per partition. Subjects with a missing group are left out of the
#' corresponding partition.
#'
#' @param Y Outcome data at the node.
#' @param splits Matrix with one row per subject of the node and one column
#'   per partition, giving the group (1 or 2) of each subject.
#' @param cause (Only with competing events) Event of interest.
#'
#' @return A list with, for each partition, its `impur` (impurity) and
#'   `imp_list` (impurity of each group; empty with a survival outcome).
#'
#' @keywords internal
#' @noRd
impurity_splits <- function(Y, splits, cause = 1) {
  splits <- as.matrix(splits)
  if (Y$type != "surv") {
    return(lapply(seq_len(ncol(splits)), function(k) {
      impurity_split(Y, splits[, k], cause = cause)
    }))
  }

  impur <- rep(Inf, ncol(splits))
  # partitions sharing the same missing groups are evaluated together
  na_pattern <- apply(is.na(splits), 2, function(x) paste(which(x), collapse = ","))
  for (cols in split(seq_len(ncol(splits)), na_pattern)) {
    rows <- which(!is.na(splits[, cols[1]]))
    groups <- splits[rows, cols, drop = FALSE]
    two_groups <- apply(groups, 2, function(g) length(unique(g)) == 2)
    cols <- cols[two_groups]
    if (length(cols) == 0) next
    groups <- groups[, two_groups, drop = FALSE]

    time <- Y$Y[rows, 1]
    status <- Y$Y[rows, 2]
    impur[cols] <- if (isTRUE(Y$comp)) {
      fine_gray_pvalues(time, status, groups, cause = cause)
    } else {
      chisq <- logrank_chisq(time, status, groups)
      ifelse(is.na(chisq), Inf, 1 / (1 + chisq))
    }
  }
  impur[is.nan(impur)] <- Inf

  lapply(impur, function(x) list(impur = x, imp_list = list()))
}

#' Fine & Gray test of several partitions of the subjects
#'
#' Fits, for each column of `Z`, the Fine & Gray model of the subdistribution
#' hazard of `cause` with the column as single covariate and returns the
#' p-value of the Wald test of its coefficient. This reproduces
#' `cmprsk::crr()` (same Newton-Raphson iterations and convergence criterion,
#' same robust variance) restricted to a single time-fixed covariate, but the
#' quantities shared by all the partitions (risk-set weights, censoring
#' distribution) are computed once.
#'
#' @param time,status Event times and status (0 = censored).
#' @param Z Matrix of covariates, one column per partition.
#' @param cause Event of interest.
#' @param gtol,maxiter Convergence criterion and maximal number of
#'   iterations, as in `cmprsk::crr()`.
#'
#' @return The p-values, `Inf` when the model cannot be estimated or does
#'   not converge (`cmprsk::crr()` error or `converged = FALSE`).
#'
#' @keywords internal
#' @noRd
fine_gray_pvalues <- function(time, status, Z, cause, gtol = 1e-06,
                              maxiter = 10) {
  Z <- as.matrix(Z)
  n_part <- ncol(Z)
  pval <- rep(Inf, n_part)

  fstatus <- ifelse(status == cause, 1L, ifelse(status == 0, 0L, 2L))
  fail_times <- sort(unique(time[fstatus == 1]))
  if (length(fail_times) == 0) {
    return(pval)
  }

  # Censoring survival function just before each time, G(T-), as in crr()
  censored <- fstatus == 0
  G <- censoring_survival(time, censored)
  G_fail <- G[match(fail_times, time)]

  # Weights of the subjects in the risk set of each failure time: 1 while
  # still at risk, G(t-) / G(T-) after a competing event, 0 after censoring
  W <- outer(time, fail_times, ">=") + 0
  competing <- which(fstatus == 2)
  if (length(competing) > 0) {
    W[competing, ] <- W[competing, ] +
      outer(time[competing], fail_times, "<") * outer(1 / G[competing], G_fail)
  }
  dN <- (outer(time, fail_times, "==") & fstatus == 1) + 0
  n_fail <- colSums(dN)
  Z_fail <- crossprod(dN, Z) # sum of the covariate over the failures

  # Each partition has two values: the score and the information are
  # computed from the weight of each group in the risk sets, which is
  # numerically stable when one group dominates (as in crr())
  lo <- apply(Z, 2, min)
  hi <- apply(Z, 2, max)
  H <- sweep(Z, 2, hi, "==") + 0 # subjects with the higher value
  H_fail <- crossprod(dN, H) # number of failures with the higher value

  # minus the log partial likelihood of the partitions k at coefficients b
  minus_loglik <- function(b, k, S0 = NULL) {
    if (is.null(S0)) {
      S0 <- crossprod(W, exp(Z[, k, drop = FALSE] * rep(b, each = nrow(Z))))
    }
    B <- rep(b, each = length(n_fail))
    -colSums(Z_fail[, k, drop = FALSE] * B - n_fail * log(S0))
  }
  # minus the log likelihood (f), its derivative (u) and information (h)
  score <- function(b, k) {
    E <- exp(Z[, k, drop = FALSE] * rep(b, each = nrow(Z)))
    S_hi <- crossprod(W, H[, k, drop = FALSE] * E)
    S_lo <- crossprod(W, (1 - H[, k, drop = FALSE]) * E)
    S0 <- S_hi + S_lo
    D <- rep(hi[k] - lo[k], each = length(n_fail))
    fail_hi <- H_fail[, k, drop = FALSE]
    fail_lo <- n_fail - fail_hi
    list(
      f = minus_loglik(b, k, S0 = S0),
      u = -colSums(D * (fail_hi * S_lo - fail_lo * S_hi) / S0),
      h = colSums(n_fail * D^2 * (S_lo / S0) * (S_hi / S0))
    )
  }

  # Newton-Raphson with step halving, as in crr()
  b <- rep(0, n_part)
  converged <- rep(NA, n_part) # NA while iterating
  for (iter in 0:maxiter) {
    k <- which(is.na(converged))
    if (length(k) == 0) break
    s <- score(b[k], k)
    done <- abs(s$u) * pmax(abs(b[k]), 1) < pmax(abs(s$f), 1) * gtol
    failed <- is.na(done) | (!done & (is.na(s$h) | s$h == 0)) # crr() error
    converged[k[failed]] <- FALSE
    converged[k[done %in% TRUE]] <- TRUE
    go <- !failed & !done
    k <- k[go]
    if (length(k) == 0) next
    if (iter == maxiter) {
      converged[k] <- FALSE
      break
    }

    f <- s$f[go]
    u <- s$u[go]
    step <- -u / s$h[go]
    b_new <- b[k] + step
    f_new <- minus_loglik(b_new, k)
    halve <- is.na(f_new) | f_new > f + 1e-04 * step * u
    n_halve <- 0
    while (any(halve)) {
      n_halve <- n_halve + 1
      step[halve] <- step[halve] * 0.5
      b_new[halve] <- b[k[halve]] + step[halve]
      f_new[halve] <- minus_loglik(b_new[halve], k[halve])
      if (n_halve > 20) {
        converged[k[halve]] <- FALSE
        break
      }
      halve <- halve & (is.na(f_new) | f_new > f + 1e-04 * step * u)
    }
    ok <- !(k %in% which(converged %in% FALSE))
    b[k[ok]] <- b_new[ok]
  }

  for (k in which(converged %in% TRUE)) {
    var_b <- fine_gray_variance(b[k], Z[, k], time, censored, competing,
      fail_times = fail_times, W = W, dN = dN, n_fail = n_fail
    )
    if (is.finite(var_b)) {
      pval[k] <- 2 * stats::pnorm(abs(b[k]) / sqrt(var_b), lower.tail = FALSE)
    }
  }
  pval[is.nan(pval)] <- Inf
  pval
}

#' Censoring survival function just before each time
#'
#' Kaplan-Meier estimator of the censoring distribution evaluated just
#' before each time, computed as in `cmprsk::crr()`.
#'
#' @param time Event times.
#' @param censored Censoring indicator.
#'
#' @keywords internal
#' @noRd
censoring_survival <- function(time, censored) {
  km_time <- sort(unique(time))
  n_risk <- length(time) - findInterval(km_time, sort(time), left.open = TRUE)
  n_cens <- tabulate(match(time[censored], km_time), length(km_time))
  km_surv <- cumprod(1 - n_cens / n_risk)
  eps <- .Machine$double.eps
  stats::approx(
    c(min(0, km_time) - 10 * eps, km_time, max(km_time) * (1 + 10 * eps)),
    c(1, km_surv, 0),
    xout = time * (1 - 100 * eps), method = "constant", f = 0, rule = 2
  )$y
}

#' Robust variance of the Fine & Gray coefficient
#'
#' Sandwich estimator of Fine & Gray (1999), with the correction for the
#' estimation of the censoring distribution, as in `cmprsk::crr()`.
#'
#' @param b Estimated coefficient.
#' @param z Covariate.
#' @param time,censored Event times and censoring indicator.
#' @param competing Indices of the subjects with a competing event.
#' @param fail_times,W,dN,n_fail Failure times of interest, risk-set weights,
#'   failure indicators and number of failures (see `fine_gray_pvalues()`).
#'
#' @return The variance, `Inf` when the information is null.
#'
#' @keywords internal
#' @noRd
fine_gray_variance <- function(b, z, time, censored, competing, fail_times,
                               W, dN, n_fail) {
  e <- exp(b * z)
  is_hi <- z == max(z)
  S_hi <- drop(crossprod(W, is_hi * e))
  S_lo <- drop(crossprod(W, (!is_hi) * e))
  S0 <- S_hi + S_lo
  D <- max(z) - min(z)
  info <- sum(n_fail * D^2 * (S_lo / S0) * (S_hi / S0))
  if (!is.finite(info) || info == 0) {
    return(Inf)
  }
  d_lambda <- n_fail / S0

  # z_i - mean of z in the risk set of each failure time (subjects x times)
  centred <- outer(z, drop(crossprod(W, z * e)) / S0, "-")

  # score residuals
  eta <- rowSums(centred * (dN - W * e * rep(d_lambda, each = length(z))))

  # correction for the estimation of the censoring distribution
  psi <- 0
  cens_times <- sort(unique(time[censored]))
  if (length(cens_times) > 0 && length(competing) > 0) {
    n_risk <- vapply(cens_times, function(u) sum(time >= u), numeric(1))
    n_cens <- tabulate(match(time[censored], cens_times), length(cens_times))
    after_u <- outer(fail_times, cens_times, ">=")
    terms <- centred[competing, , drop = FALSE] * W[competing, , drop = FALSE]
    a <- (terms * e[competing]) %*% (d_lambda * after_u)
    q <- colSums(outer(time[competing], cens_times, "<") * a)
    dM_cens <- (outer(time, cens_times, "==") & censored) -
      outer(time, cens_times, ">=") * rep(n_cens / n_risk, each = length(time))
    psi <- drop(dM_cens %*% (q / n_risk))
  }

  sum((eta + psi)^2) / info^2
}

#' Log-rank statistic of several partitions of the subjects
#'
#' Two-group log-rank statistic, as given by `survival::survdiff()`, for
#' each column of `groups`.
#'
#' @param time,status Event times and status (0 = censored, 1 = event).
#' @param groups Matrix of groups (two values), one column per partition.
#'
#' @return The statistics, `NA` when the variance is null (`survdiff()`
#'   error).
#'
#' @keywords internal
#' @noRd
logrank_chisq <- function(time, status, groups) {
  groups <- as.matrix(groups)
  event_times <- sort(unique(time[status == 1]))
  if (length(event_times) == 0) {
    return(rep(0, ncol(groups)))
  }
  at_risk <- outer(time, event_times, ">=") + 0
  events <- (outer(time, event_times, "==") & status == 1) + 0
  n <- colSums(at_risk)
  d <- colSums(events)

  in_group1 <- sweep(groups, 2, groups[1, ], "==") + 0
  n1 <- crossprod(at_risk, in_group1)
  observed <- colSums(crossprod(events, in_group1))
  expected <- colSums(d * n1 / n)
  tie_factor <- ifelse(n > 1, (n - d) / (n - 1), 0)
  variance <- colSums(d * tie_factor * (n1 / n) * (1 - n1 / n))

  chisq <- (observed - expected)^2 / variance
  chisq[variance == 0] <- NA
  # a group with no expected event: the statistic is set to 0 by survdiff()
  chisq[expected <= 0 | sum(d) - expected <= 0] <- 0
  chisq
}
