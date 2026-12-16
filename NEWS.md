# DynForest 1.3.0

## Breaking changes

*   Random number generation now uses one independent L'Ecuyer-CMRG stream per
    tree, derived from `seed`. Results are reproducible whatever the number of
    cores, but forests grown with a given `seed` differ from those of
    previous versions. `seed = 0` no longer gives identical trees.
*   Forests grown with previous versions can still be used with all the
    functions of the package. Their predictions can differ slightly for
    subjects reaching a node split on a random effect estimated at (nearly)
    zero variance: such splits are on floating-point noise (see Bug fixes),
    so a new subject could be sent either way.

## Performance

*   With a survival outcome, the splitting tests (Fine & Gray test for
    competing events, log-rank test otherwise) are now computed by
    `DynForest` for all the candidate partitions of a node at once, instead
    of one call to `cmprsk::crr()` or `survival::survdiff()` per partition.
    They give the same statistics (to rounding), and the Fine & Gray part of
    tree building is about 6 times faster. `cmprsk` is no longer a
    dependency.
*   Candidate splits whose impurities are equal up to rounding errors are now
    always resolved in favour of the first candidate. Previously, the choice
    between such splits (e.g. the same partition obtained from two
    predictors) depended on the last bits of the statistic, so a few nodes of
    survival forests may differ from previous versions.

## Parallel computation

*   Parallel computation now relies on the `future` framework (`future.apply`)
    instead of `parallel`/`doParallel`/`foreach`/`doRNG`/`pbapply`. Any
    `future::plan()` can be used (several machines, HPC schedulers...).
*   `ncores = NULL` (default) uses the backend set with `future::plan()`, or
    all available cores but one (`parallelly::availableCores(omit = 1)`, which
    respects scheduler limits) when no backend has been set.
*   `compute_vimp()` and `compute_gvimp()` now evaluate all (predictor x tree)
    combinations in a single parallel call, so all cores are used whatever
    the number of predictors.
*   Worker processes are always shut down, even when an error occurs.
*   The progress bar of `dynforest()` is now provided by `progressr`.

## Bug fixes

*   `compute_ooberror()` failed, and `compute_vimp()`/`compute_gvimp()` computed
    an invalid error, when an out-of-bag subject fell in a leaf without any
    event of the cause of interest. The cumulative incidence of that cause is
    now 0 in such leaves, as in `predict()`.
*   Subjects whose value equals a split threshold are now sent to the same
    child node as when the tree was grown (left child, `x <= threshold`).
    Previously, `predict()`, `compute_ooberror()`, `compute_vimp()` and
    `compute_gvimp()` used `x < threshold`, and thresholds were rounded to 15
    significant digits, so such subjects could reach another leaf. This
    changes results slightly, mainly with `nsplit_option = "sample"`.
*   Random effects whose variance is estimated at (nearly) zero at a node are
    no longer candidate splitting features: all subjects then have the same
    random effect up to floating-point noise, and the tree used to split on
    that noise.
*   `dynforest()` failed with mixed models including a single random effect
    (e.g. `random = ~ 1`).
*   `get_tree()`, `get_treenodes()` and `plot()` rejected integer tree and node
    identifiers (e.g. `tree = 1L`).
*   Fixed the code of the regression vignette (unnamed `timeVarModel`) and of
    the classification vignette (`compute_vimp()` called on a
    `compute_ooberror()` object), and updated all vignette outputs.

## Minor changes

*   DynForest functions no longer modify the random number generator state of
    the R session.
*   Trees no longer store a copy of the outcome, making `dynforest` objects
    smaller and faster to send to parallel workers.
*   `plot()` no longer uses the deprecated `ggplot2::aes_string()`.
*   Added a regression test suite (`tests/testthat`, run with
    `Rscript dev/run_tests.R`).

# DynForest 1.2.1

## Minor changes

*   Fixed bug when `tibble` object is defined in `timeData`, `fixedData` or `Y$Y`.

# DynForest 1.2.0 (CRAN version)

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
