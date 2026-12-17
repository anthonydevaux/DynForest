# Prediction using dynamic random forests

Prediction using dynamic random forests

## Usage

``` r
# S3 method for class 'dynforest'
predict(
  object,
  timeData = NULL,
  fixedData = NULL,
  idVar,
  timeVar,
  t0 = NULL,
  ...
)
```

## Arguments

- object:

  `dynforest` object containing the dynamic random forest used on train
  data

- timeData:

  A data.frame (or tibble) containing the id and time measurements
  variables and the time-dependent predictors.

- fixedData:

  A data.frame (or tibble) containing the id variable and the time-fixed
  predictors. Non-continuous variables should be characterized as factor
  or character.

- idVar:

  A character indicating the name of variable to identify the subjects.
  Identifiers can be numeric, character or factor, with the same type in
  `timeData` and `fixedData`.

- timeVar:

  A character indicating the name of time variable

- t0:

  Landmark time for dynamic prediction. If t0=NULL, the function
  computes the predicted probability of event at any time from 0 using
  all the available information at all times. Else, the function
  computes the predicted probability of event from t0 using all the
  available information before t0.

- ...:

  Optional parameters to be passed to the low level function

## Value

Return the outcome of interest for the new subjects: matrix of
probability of event of interest in survival mode, average value in
regression mode and most likely value in classification mode

## See also

[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md)

## Examples

``` r
# \donttest{
data(pbc2)

# Get Gaussian distribution for longitudinal predictors
pbc2$serBilir <- log(pbc2$serBilir)
pbc2$SGOT <- log(pbc2$SGOT)
pbc2$albumin <- log(pbc2$albumin)
pbc2$alkaline <- log(pbc2$alkaline)

# Sample 100 subjects
set.seed(1234)
id <- unique(pbc2$id)
id_sample <- sample(id, 100)
id_row <- which(pbc2$id %in% id_sample)

pbc2_train <- pbc2[id_row, ]

# Build longitudinal data
timeData_train <- pbc2_train[, c(
  "id", "time",
  "serBilir", "SGOT",
  "albumin", "alkaline"
)]

# Create object with longitudinal association for each predictor
timeVarModel <- list(
  serBilir = list(
    fixed = serBilir ~ time,
    random = ~time
  ),
  SGOT = list(
    fixed = SGOT ~ time + I(time^2),
    random = ~ time + I(time^2)
  ),
  albumin = list(
    fixed = albumin ~ time,
    random = ~time
  ),
  alkaline = list(
    fixed = alkaline ~ time,
    random = ~time
  )
)

# Build fixed data
fixedData_train <- unique(pbc2_train[, c("id", "age", "drug", "sex")])

# Build outcome data
Y <- list(
  type = "surv",
  Y = unique(pbc2_train[, c("id", "years", "event")])
)

# Run dynforest function
res_dyn <- dynforest(
  timeData = timeData_train, fixedData = fixedData_train,
  timeVar = "time", idVar = "id",
  timeVarModel = timeVarModel, Y = Y,
  ntree = 50, nodesize = 5, minsplit = 5,
  cause = 2, ncores = 2, seed = 1234
)

# Sample 5 subjects to predict the event
set.seed(123)
id_pred <- sample(id, 5)

# Create predictors objects
pbc2_pred <- pbc2[which(pbc2$id %in% id_pred), ]
timeData_pred <- pbc2_pred[, c("id", "time", "serBilir", "SGOT", "albumin", "alkaline")]
fixedData_pred <- unique(pbc2_pred[, c("id", "age", "drug", "sex")])

# Predict the CIF function for the new subjects with landmark time at 4 years
pred_dyn <- predict(
  object = res_dyn,
  timeData = timeData_pred, fixedData = fixedData_pred,
  idVar = "id", timeVar = "time",
  t0 = 4
)
# }
```
