# Print function

This function displays a brief summary regarding the trees (for class
`dynforest`), a data frame with variable importance (for class
`dynforestvimp`) or the grouped variable importance (for class
`dynforestgvimp`).

## Usage

``` r
# S3 method for class 'dynforest'
print(x, ...)

# S3 method for class 'dynforestvimp'
print(x, ...)

# S3 method for class 'dynforestgvimp'
print(x, ...)

# S3 method for class 'dynforestvardepth'
print(x, ...)

# S3 method for class 'dynforestoob'
print(x, ...)

# S3 method for class 'dynforestpred'
print(x, ...)
```

## Arguments

- x:

  Object inheriting from classes `dynforest`, `dynforestvimp` or
  `dynforestgvimp`.

- ...:

  Optional parameters to be passed to the low level function

## See also

[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md)
[`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md)
[`compute_vimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_vimp.md)
[`compute_gvimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_gvimp.md)
[`compute_vardepth()`](https://anthonydevaux.github.io/DynForest/reference/compute_vardepth.md)
[`predict.dynforest()`](https://anthonydevaux.github.io/DynForest/reference/predict.dynforest.md)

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

# Print function
print(res_dyn)
#> dynforest in survival (competing risk) mode 
#> ---------------- 
#>  Average depth per tree: 4.04 
#>  Average number of leaves per tree: 6.52 
#>  Average number of subjects per leaf: 9.85 
#>  Average number of events of interest per leaf: 4.08 
#> ---------------- 

# Compute VIMP statistic
res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, ncores = 2, seed = 1234)

# Print function
print(res_dyn_VIMP)
#>   Predictors         Type          VIMP
#> 1   serBilir Longitudinal  0.0374244519
#> 2       SGOT Longitudinal  0.0100294126
#> 3    albumin Longitudinal  0.0325277130
#> 4   alkaline Longitudinal -0.0013766609
#> 5        age      Numeric  0.0147091069
#> 6       drug       Factor -0.0003787658
#> 7        sex       Factor  0.0000000000

# Compute gVIMP statistic
res_dyn_gVIMP <- compute_gvimp(
  dynforest_obj = res_dyn,
  group = list(
    group1 = c("serBilir", "SGOT"),
    group2 = c("albumin", "alkaline")
  ),
  ncores = 2, seed = 1234
)

# Print function
print(res_dyn_gVIMP)
#>    Group         Predictors      gVIMP
#> 1 group1    serBilir / SGOT 0.04620104
#> 2 group2 albumin / alkaline 0.03107254

# Run var_depth function
res_varDepth <- compute_vardepth(res_dyn)

# Print function
print(res_varDepth)
#>             var    depth rank
#> 4   albumin.bi0 2.666667    7
#> 5   albumin.bi1 2.250000    3
#> 6  alkaline.bi0 2.684211    8
#> 7  alkaline.bi1 2.888889    9
#> 8  serBilir.bi0 2.117647    1
#> 9  serBilir.bi1 2.285714    4
#> 1      SGOT.bi0 2.400000    5
#> 2      SGOT.bi1 2.900000   10
#> 3      SGOT.bi2 2.600000    6
#> 11          age 2.172414    2
#> 21         drug 3.000000   11
# }
```
