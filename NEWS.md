# DynForest (development version)

# DynForest 1.3.0

## Breaking changes

*   Each tree now has its own random number stream derived from `seed`:
    results no longer depend on the number of cores, but differ from previous
    versions. Forests grown with previous versions can still be used.

## New features

*   Parallel computation now relies on the `future` framework, and uses all
    available cores but one by default.
*   Faster survival forests.
*   Subject identifiers can now be character or factor (e.g. `"P001"`), and
    tidyverse inputs (tibbles, grouped tibbles, character columns) are
    supported.

## Bug fixes

*   `compute_ooberror()`, `compute_vimp()` and `compute_gvimp()` with leaves
    without event of interest.
*   Subjects equal to a split threshold in `predict()` and related functions.
*   Splits on random effects with (nearly) zero variance.
*   Mixed models with a single random effect.
*   Integer identifiers in `get_tree()`, `get_treenodes()` and `plot()`.
*   Code of the regression and classification vignettes.

# DynForest 1.2.1

## Minor changes

*   Fixed bug when `tibble` object is defined in `timeData`, `fixedData` or `Y$Y`.

# DynForest 1.2.0

## Breaking changes

*   `DynForest()`, `compute_OOBerror()`, `compute_VIMP()`, `compute_gVIMP()`, `var_depth()`, `getTree()`, `getTreeNodes()` are now depreciated and replaced by `dynforest()`, `compute_ooberror()`, `compute_vimp()`, `compute_gvimp()`, `compute_vardepth()`, `get_tree()`, `get_treenodes()`, respectively.

# DynForest 1.1.3

*   Improved `DynForest()` computation time function with survival outcome

# DynForest 1.1.2

*   Added `conv_issue` return object for each tree providing information regarding convergence of the longitudinal data
*   Added S3 method `print()` for class `DynForest`, `DynForestVIMP`, `DynForestgVIMP` and `DynForestVarDepth`
*   Added S3 method `plot()` to replace `plot_nodeCIF()` and `plot_CIF()`

# DynForest 1.1.1

*   Fixed bugs with `Inputs` object in `compute_VIMP()` and `compute_gVIMP()` functions (thanks to ChenXinaha GitHub user)
*   Fixed an issue with single event in survival mode (thanks to Dr. Labruère Chazal)
*   Fixed bug with time variable name in formula (thanks to Dr. Labruère Chazal)
*   Added `getTree()` function to extract split information from a tree specified by user
*   Added `getTreeNodes()` function to extract nodes identifiers for a given tree
*   Added `plot_nodeCIF()` function to plot estimated CIF for given tree nodes

# DynForest 1.1.0

*   Added S3 method `plot()` to replace `plot_mindepth()`, `plot_VIMP()` and `plot_gVIMP()` functions
*   Added a vignette to introduce `DynForest` methodology
*   Added a vignette for each outcome (survival, categorical and continuous)
*   Output names `Curve` and `Scalar` were replaced by `Longitudinal` and `Numeric`, respectively
*   Improved permutation process in `compute_VIMP()` and `compute_gVIMP()` functions
