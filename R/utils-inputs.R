#' Columns of a data frame except some
#'
#' @param data A data frame.
#' @param exclude Names of the columns to drop.
#'
#' @keywords internal
#' @noRd
drop_columns <- function(data, exclude) {
  data[, setdiff(names(data), exclude), drop = FALSE]
}

#' Longitudinal predictor list from a data frame in long format
#'
#' @param timeData Data frame with one row per measurement.
#' @param idVar,timeVar Names of the identifier and time variables.
#' @param model List of mixed model formulas (one per marker).
#'
#' @return A list with the `type`, the markers `X`, the identifiers `id`, the
#'   measurement times `time` and the mixed models `model`.
#'
#' @keywords internal
#' @noRd
longitudinal_input <- function(timeData, idVar, timeVar, model) {
  list(
    type = "Longitudinal",
    X = drop_columns(timeData, c(idVar, timeVar)),
    id = timeData[, idVar],
    time = timeData[, timeVar],
    model = model
  )
}

#' Numeric and factor predictor lists from a data frame of time-fixed data
#'
#' Character and factor columns are factor predictors, numeric and integer
#' columns are numeric predictors.
#'
#' @param fixedData Data frame with one row per subject.
#' @param idVar Name of the identifier variable.
#'
#' @return A list with elements `Numeric` and `Factor`, each `NULL` when there
#'   is no predictor of that type.
#'
#' @keywords internal
#' @noRd
fixed_inputs <- function(fixedData, idVar) {
  X <- drop_columns(fixedData, idVar)
  is_factor <- vapply(X, function(x) inherits(x, c("character", "factor")), logical(1))
  is_numeric <- vapply(X, function(x) inherits(x, c("numeric", "integer")), logical(1))

  make_input <- function(type, columns) {
    if (!any(columns)) {
      return(NULL)
    }
    list(type = type, X = X[, columns, drop = FALSE], id = fixedData[, idVar])
  }

  list(
    Numeric = make_input("Numeric", is_numeric),
    Factor = make_input("Factor", is_factor)
  )
}

#' Standardise the input data
#'
#' Tibbles are converted to data frames and factor identifiers to character,
#' so that identifiers can be numeric, integer, character or factor.
#'
#' @param data A data frame or tibble, or `NULL`.
#' @param idVar Name of the identifier variable.
#'
#' @keywords internal
#' @noRd
standardise_data <- function(data, idVar) {
  if (is.null(data)) {
    return(NULL)
  }
  data <- as.data.frame(data)
  valid_id <- tryCatch(is.character(idVar) && length(idVar) == 1, error = function(e) FALSE)
  if (valid_id && is.factor(data[[idVar]])) {
    data[[idVar]] <- as.character(data[[idVar]])
  }
  data
}
