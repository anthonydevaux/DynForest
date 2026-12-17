# DynForest

## Description

`DynForest` is a R package aiming to predict an outcome using
multivariate longitudinal predictors. The method is based on random
forest principle where the longitudinal predictors are modeled through
the random forest. `DynForest` currently supports continuous,
categorical and survival outcome. The methodology is fully described for
a survival outcome in the paper:

> Devaux A., Helmer C., Genuer R. and Proust-Lima C. (2023). Random
> survival forests with multivariate longitudinal endogenous covariates.
> *Statistical Methods in Medical Research*.
> [\<doi:10.1177/09622802231206477\>](https://doi.org/10.1177/09622802231206477)

`DynForest` user guide is also available in the paper:

> Devaux A., Proust-Lima C. and Genuer R. (2023). Random Forests for
> time-fixed and time-dependent predictors: The DynForest R package.
> *arXiv*.
> [\<doi:10.48550/arXiv.2302.02670\>](https://doi.org/10.48550/arXiv.2302.02670)

## Installation

The released version of `DynForest` can be installed from
[CRAN](https://cran.r-project.org/package=DynForest) with:

``` r

install.packages("DynForest")
```

The latest version of `DynForest` (1.3.0) is available from
[GitHub](https://github.com/anthonydevaux/DynForest) with:

``` r

# install.packages("devtools")
devtools::install_github("anthonydevaux/DynForest")
```

Version 1.3.0 brings, among others (see
[NEWS](https://anthonydevaux.github.io/DynForest/NEWS.md) for details):

- results that are reproducible whatever the number of cores, with one
  random number stream per tree derived from `seed`. Forests grown with
  a given `seed` therefore differ from those of previous versions;
- parallel computation based on the
  [`future`](https://future.futureverse.org/) framework, which can run
  on several machines or HPC clusters;
- faster survival forests, with the splitting tests computed for all the
  candidate splits of a node at once;
- several bug fixes, in particular in the computation of the out-of-bag
  error and the variable importance.

## Quick example with survival outcome

### Manage data

``` r

library(DynForest)
data(pbc2)

# Get Gaussian distribution for longitudinal predictors
pbc2$serBilir <- log(pbc2$serBilir)
pbc2$SGOT <- log(pbc2$SGOT)
pbc2$albumin <- log(pbc2$albumin)
pbc2$alkaline <- log(pbc2$alkaline)
```

### Build DynForest objects

``` r

# Build longitudinal data
timeData <- pbc2[,c("id","time",
                    "serBilir","SGOT",
                    "albumin","alkaline")]

# Create object with longitudinal association for each predictor
timeVarModel <- list(serBilir = list(fixed = serBilir ~ time,
                                     random = ~ time),
                     SGOT = list(fixed = SGOT ~ time + I(time^2),
                                 random = ~ time + I(time^2)),
                     albumin = list(fixed = albumin ~ time,
                                    random = ~ time),
                     alkaline = list(fixed = alkaline ~ time,
                                     random = ~ time))
# Build fixed data
fixedData <- unique(pbc2[,c("id","age","drug","sex")])

# Build outcome data
Y <- list(type = "surv",
          Y = unique(pbc2[,c("id","years","event")]))
```

### Run `dynforest()` function

``` r

# Run DynForest function
res_dyn <- dynforest(timeData = timeData, fixedData = fixedData,
                     timeVar = "time", idVar = "id",
                     timeVarModel = timeVarModel, Y = Y,
                     ntree = 50, nodesize = 5, minsplit = 5,
                     cause = 2, seed = 1234)
```

### Get summary

``` r

summary(res_dyn)
#> dynforest executed for survival (competing risk) outcome 
#>  Splitting rule: Fine & Gray statistic test 
#>  Out-of-bag error type: Integrated Brier Score 
#>  Leaf statistic: Cumulative incidence function 
#> ---------------- 
#> Input 
#>  Number of subjects: 312 
#>  Longitudinal: 4 predictor(s) 
#>  Numeric: 1 predictor(s) 
#>  Factor: 2 predictor(s) 
#> ---------------- 
#> Tuning parameters 
#>  mtry: 3 
#>  nodesize: 5 
#>  minsplit: 5 
#>  ntree: 50 
#> ---------------- 
#> ---------------- 
#> dynforest summary 
#>  Average depth per tree: 6.1 
#>  Average number of leaves per tree: 20.28 
#>  Average number of subjects per leaf: 9.8 
#>  Average number of events of interest per leaf: 4.4 
#> ---------------- 
#> Computation time 
#>  Number of cores used: 15 
#>  Time difference of 52.00753 secs
#> ----------------
```

## Parallel computation

By default (`ncores = NULL`),
[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md),
[`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md),
[`compute_vimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_vimp.md)
and
[`compute_gvimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_gvimp.md)
use all the available cores but one. The number of cores can be set with
the `ncores` argument, or any parallel backend can be set with
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
(several local processes as below, or a cluster of machines with
[`future::cluster`](https://future.futureverse.org/reference/cluster.html)):

``` r

future::plan(future::multisession, workers = 4)
res_dyn <- dynforest(...) # ncores = NULL (default) uses this plan
```

Results only depend on `seed`, not on the number of cores or on the
backend.
