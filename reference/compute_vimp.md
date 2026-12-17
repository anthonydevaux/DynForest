# Compute the importance of variables (VIMP) statistic

Compute the importance of variables (VIMP) statistic

## Usage

``` r
compute_vimp(
  dynforest_obj,
  IBS.min = 0,
  IBS.max = NULL,
  ncores = NULL,
  seed = 1234
)
```

## Arguments

- dynforest_obj:

  dynforest_obj `dynforest` object

- IBS.min:

  (Only with survival outcome) Minimal time to compute the Integrated
  Brier Score. Default value is set to 0.

- IBS.max:

  (Only with survival outcome) Maximal time to compute the Integrated
  Brier Score. Default value is set to the maximal time-to-event found.

- ncores:

  Number of cores used for parallel computation. If `NULL` (default),
  the parallel backend set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  is used or, when no backend has been set, all available cores but one
  (`parallelly::availableCores(omit = 1)`). Results do not depend on the
  number of cores.

- seed:

  Seed used to draw the permutations, to replicate results. The random
  number generator of the R session is left untouched.

## Value

`compute_vimp()` function returns a list with the following elements:

|  |  |
|----|----|
| `Inputs` | A list of 3 elements: `Longitudinal`, `Numeric` and `Factor`. Each element contains the names of the predictors |
|  |  |
| `Importance` | A list of 3 elements: `Longitudinal`, `Numeric` and `Factor`. Each element contains a numeric vector of VIMP statistic predictor in `Inputs` value |
|  |  |
| `tree_oob_err` | A numeric vector containing the OOB error for each tree needed to compute the VIMP statistic |
|  |  |
| `IBS.range` | A vector containing the IBS min and max |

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

# Compute VIMP statistic
res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, ncores = 2, seed = 1234)
# }
```
