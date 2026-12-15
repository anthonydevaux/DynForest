#' Compute the importance of variables (VIMP) statistic
#'
#' @param dynforest_obj dynforest_obj \code{dynforest} object
#' @param IBS.min (Only with survival outcome) Minimal time to compute the Integrated Brier Score. Default value is set to 0.
#' @param IBS.max (Only with survival outcome) Maximal time to compute the Integrated Brier Score. Default value is set to the maximal time-to-event found.
#' @param ncores Number of cores used for parallel computation. If `NULL` (default), the parallel backend set with `future::plan()` is used or, when no backend has been set, all available cores but one (`future::availableCores(omit = 1)`). Results do not depend on the number of cores.
#' @param seed Seed used to draw the permutations, to replicate results. The random number generator of the R session is left untouched.
#'
#' @importFrom methods is
#' @importFrom stats na.omit
#'
#' @return \code{compute_vimp()} function returns a list with the following elements:\tabular{ll}{
#'    \code{Inputs} \tab A list of 3 elements: \code{Longitudinal}, \code{Numeric} and \code{Factor}. Each element contains the names of the predictors \cr
#'    \tab \cr
#'    \code{Importance} \tab A list of 3 elements: \code{Longitudinal}, \code{Numeric} and \code{Factor}. Each element contains a numeric vector of VIMP statistic predictor in \code{Inputs} value \cr
#'    \tab \cr
#'    \code{tree_oob_err} \tab A numeric vector containing the OOB error for each tree needed to compute the VIMP statistic \cr
#'    \tab \cr
#'    \code{IBS.range} \tab A vector containing the IBS min and max \cr
#' }
#'
#' @export
#'
#' @seealso [dynforest()]
#'
#' @examples
#' \donttest{
#' data(pbc2)
#'
#' # Get Gaussian distribution for longitudinal predictors
#' pbc2$serBilir <- log(pbc2$serBilir)
#' pbc2$SGOT <- log(pbc2$SGOT)
#' pbc2$albumin <- log(pbc2$albumin)
#' pbc2$alkaline <- log(pbc2$alkaline)
#'
#' # Sample 100 subjects
#' set.seed(1234)
#' id <- unique(pbc2$id)
#' id_sample <- sample(id, 100)
#' id_row <- which(pbc2$id%in%id_sample)
#'
#' pbc2_train <- pbc2[id_row,]
#'
#  Build longitudinal data
#' timeData_train <- pbc2_train[,c("id","time",
#'                                 "serBilir","SGOT",
#'                                 "albumin","alkaline")]
#'
#' # Create object with longitudinal association for each predictor
#' timeVarModel <- list(serBilir = list(fixed = serBilir ~ time,
#'                                      random = ~ time),
#'                      SGOT = list(fixed = SGOT ~ time + I(time^2),
#'                                  random = ~ time + I(time^2)),
#'                      albumin = list(fixed = albumin ~ time,
#'                                     random = ~ time),
#'                      alkaline = list(fixed = alkaline ~ time,
#'                                      random = ~ time))
#'
#' # Build fixed data
#' fixedData_train <- unique(pbc2_train[,c("id","age","drug","sex")])
#'
#' # Build outcome data
#' Y <- list(type = "surv",
#'           Y = unique(pbc2_train[,c("id","years","event")]))
#'
#' # Run dynforest function
#' res_dyn <- dynforest(timeData = timeData_train, fixedData = fixedData_train,
#'                      timeVar = "time", idVar = "id",
#'                      timeVarModel = timeVarModel, Y = Y,
#'                      ntree = 50, nodesize = 5, minsplit = 5,
#'                      cause = 2, ncores = 2, seed = 1234)
#'
#' # Compute VIMP statistic
#' res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, ncores = 2, seed = 1234)
#'
#' }
compute_vimp <- function(dynforest_obj, IBS.min = 0, IBS.max = NULL,
                         ncores = NULL, seed = 1234){

  if (!methods::is(dynforest_obj,"dynforest")){
    cli_abort(c(
      "{.var dynforest_obj} must be a dynforest object",
      "x" = "You've supplied a {.cls {class(dynforest_obj)}} object"
    ))
  }

  if (dynforest_obj$type=="surv"){
    if (is.null(IBS.max)){
      IBS.max <- max(dynforest_obj$data$Y$Y[,1])
    }
  }

  rf <- dynforest_obj
  Inputs <- names(rf$Inputs[!sapply(rf$Inputs,is.null)])

  # One permutation scenario per predictor: list(input, column, values).
  # Permutations are drawn in the main session so that results do not depend
  # on the parallel backend.
  scenarios <- list()
  with_seed(seed, {
    for (input in intersect(c("Longitudinal", "Numeric", "Factor"), Inputs)) {
      X <- rf$data[[input]]$X
      for (p in seq_len(ncol(X))) {
        scenarios[[length(scenarios) + 1]] <- list(
          list(input = input, column = p,
               values = permute_column(X[, p], input))
        )
      }
    }
  })
  scenario_input <- vapply(scenarios, function(s) s[[1]]$input, character(1))

  # OOB error of each tree on original data (first column) and permuted data
  err <- with_ncores(ncores, {
    oob_error_scenarios(rf, c(list(list()), scenarios),
                        IBS.min = IBS.min, IBS.max = IBS.max)
  })
  tree_oob_err <- err[, 1]
  vimp <- apply(err[, -1, drop = FALSE], 2, function(e) mean(e - tree_oob_err))

  importance_of <- function(input) {
    if (!is.element(input, Inputs)) return(NULL)
    as.vector(vimp[scenario_input == input])
  }

  Importance <- list(Longitudinal = importance_of("Longitudinal"),
                     Numeric = importance_of("Numeric"),
                     Factor = importance_of("Factor"))

  out <- list(Inputs = dynforest_obj$Inputs,
              Importance = Importance,
              tree_oob_err = tree_oob_err,
              IBS.range = c(IBS.min, IBS.max))

  class(out) <- c("dynforestvimp")

  return(out)

}
