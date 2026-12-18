# Changelog

## DynForest (development version)

## DynForest 1.3.0

CRAN release: 2026-12-17

### Breaking changes

- Each tree now has its own random number stream derived from `seed`:
  results no longer depend on the number of cores, but differ from
  previous versions. Forests grown with previous versions can still be
  used.

### New features

- Parallel computation now relies on the `future` framework, and uses
  all available cores but one by default.
- Faster survival forests.
- Subject identifiers can now be character or factor (e.g. `"P001"`),
  and tidyverse inputs (tibbles, grouped tibbles, character columns) are
  supported.

### Bug fixes

- [`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md),
  [`compute_vimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_vimp.md)
  and
  [`compute_gvimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_gvimp.md)
  with leaves without event of interest.
- Subjects equal to a split threshold in
  [`predict()`](https://rdrr.io/r/stats/predict.html) and related
  functions.
- Splits on random effects with (nearly) zero variance.
- Mixed models with a single random effect.
- Integer identifiers in
  [`get_tree()`](https://anthonydevaux.github.io/DynForest/reference/get_tree.md),
  [`get_treenodes()`](https://anthonydevaux.github.io/DynForest/reference/get_treenodes.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
- Code of the regression and classification vignettes.

## DynForest 1.2.1

### Minor changes

- Fixed bug when `tibble` object is defined in `timeData`, `fixedData`
  or `Y$Y`.

## DynForest 1.2.0

CRAN release: 2024-10-23

### Breaking changes

- `DynForest()`, `compute_OOBerror()`, `compute_VIMP()`,
  `compute_gVIMP()`, `var_depth()`, `getTree()`, `getTreeNodes()` are
  now depreciated and replaced by
  [`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md),
  [`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md),
  [`compute_vimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_vimp.md),
  [`compute_gvimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_gvimp.md),
  [`compute_vardepth()`](https://anthonydevaux.github.io/DynForest/reference/compute_vardepth.md),
  [`get_tree()`](https://anthonydevaux.github.io/DynForest/reference/get_tree.md),
  [`get_treenodes()`](https://anthonydevaux.github.io/DynForest/reference/get_treenodes.md),
  respectively.

## DynForest 1.1.3

CRAN release: 2024-03-22

- Improved `DynForest()` computation time function with survival outcome

## DynForest 1.1.2

CRAN release: 2023-12-11

- Added `conv_issue` return object for each tree providing information
  regarding convergence of the longitudinal data
- Added S3 method [`print()`](https://rdrr.io/r/base/print.html) for
  class `DynForest`, `DynForestVIMP`, `DynForestgVIMP` and
  `DynForestVarDepth`
- Added S3 method
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to replace
  `plot_nodeCIF()` and `plot_CIF()`

## DynForest 1.1.1

CRAN release: 2023-02-11

- Fixed bugs with `Inputs` object in `compute_VIMP()` and
  `compute_gVIMP()` functions (thanks to ChenXinaha GitHub user)
- Fixed an issue with single event in survival mode (thanks to
  Dr. Labruère Chazal)
- Fixed bug with time variable name in formula (thanks to Dr. Labruère
  Chazal)
- Added `getTree()` function to extract split information from a tree
  specified by user
- Added `getTreeNodes()` function to extract nodes identifiers for a
  given tree
- Added `plot_nodeCIF()` function to plot estimated CIF for given tree
  nodes

## DynForest 1.1.0

CRAN release: 2022-11-18

- Added S3 method
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to replace
  `plot_mindepth()`, `plot_VIMP()` and `plot_gVIMP()` functions
- Added a vignette to introduce `DynForest` methodology
- Added a vignette for each outcome (survival, categorical and
  continuous)
- Output names `Curve` and `Scalar` were replaced by `Longitudinal` and
  `Numeric`, respectively
- Improved permutation process in `compute_VIMP()` and `compute_gVIMP()`
  functions
