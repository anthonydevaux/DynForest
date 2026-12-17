# Reference ("golden master") helpers -------------------------------------
#
# The regression tests freeze the outputs of the current implementation so
# that refactoring can be checked against them. References are stored as RDS
# files in tests/testthat/_refs/.
#
# * A missing reference is created on first run (the test is then skipped).
# * Set the environment variable DYNFOREST_UPDATE_REFS=true to deliberately
#   overwrite all references (e.g. after an intended change of RNG streams).
#
# References depend on the numerical libraries of the machine that produced
# them (lcmm/BLAS), so these tests are skipped on CRAN.
#
# Trees (`expect_forest_reference()`, `expect_tree_reference()`) are compared
# so that the tests pass on every platform (Windows, Linux, macOS). The
# random effects come from lcmm::hlme() estimates, which agree across
# platforms only up to hlme's convergence tolerance, and poorly identified
# ones much less (e.g. a split threshold of -0.00073 on Windows and -0.00065
# on Linux, for the same partition of the subjects). So:
# * the thresholds of the splits on random effects and the mixed-model
#   estimates stored in the trees (`model_param`) are left out;
# * everything else is compared with `forest_tolerance`: split variables and
#   features, thresholds on time-fixed predictors, node sizes and events,
#   leaves of the subjects and leaf predictions. Any change of the trees
#   changes these by far more than the tolerance.
# The estimates are still tested through the predictions (compared at 1e-8),
# and whole forests are compared exactly on the same machine
# (test-rng-parallel.R, test-tibble.R).

forest_tolerance <- 1e-4

ref_path <- function(name) {
  testthat::test_path("_refs", paste0(name, ".rds"))
}

expect_reference <- function(object, name, tolerance = 1e-8) {
  path <- ref_path(name)
  update <- identical(tolower(Sys.getenv("DYNFOREST_UPDATE_REFS")), "true")

  if (update) {
    # Overwrite and carry on, so that every reference of the test is updated
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    saveRDS(object, path, version = 3)
    return(testthat::succeed(paste0("Reference '", name, "' updated")))
  }

  if (!file.exists(path)) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    saveRDS(object, path, version = 3)
    testthat::skip(paste0("Reference '", name, "' written to ", path))
  }

  testthat::expect_equal(object, readRDS(path), tolerance = tolerance)
}

# Split table of a tree (V_split or get_tree()) without the thresholds of the
# splits on random effects
drop_random_effect_thresholds <- function(splits) {
  splits$threshold[splits$type == "Longitudinal"] <- NA
  splits
}

cross_platform_forest <- function(forest) {
  forest$trees <- lapply(forest$trees, function(tree) {
    tree$model_param <- NULL
    tree$V_split <- drop_random_effect_thresholds(tree$V_split)
    tree
  })
  forest
}

# Compare `prepare(object)` with `prepare(reference)`. The reference file
# itself keeps the full object.
expect_portable_reference <- function(object, name, prepare) {
  path <- ref_path(name)
  update <- identical(tolower(Sys.getenv("DYNFOREST_UPDATE_REFS")), "true")
  if (update || !file.exists(path)) {
    return(expect_reference(object, name))
  }
  testthat::expect_equal(
    prepare(object), prepare(readRDS(path)),
    tolerance = forest_tolerance
  )
}

expect_forest_reference <- function(forest, name) {
  expect_portable_reference(canon_forest(forest), name, cross_platform_forest)
}

expect_tree_reference <- function(tree, name) {
  expect_portable_reference(tree, name, drop_random_effect_thresholds)
}

# Parallel code in DynForest starts PSOCK workers that load the *installed*
# package. When the package is loaded with pkgload::load_all() the workers
# would silently run another version of the code, so these tests require an
# installed build (see dev/run_tests.R).
skip_if_dev_build <- function() {
  ns_path <- getNamespaceInfo(asNamespace("DynForest"), "path")
  from_source <- file.exists(file.path(ns_path, "DESCRIPTION")) &&
    dir.exists(file.path(ns_path, "R")) &&
    file.exists(file.path(ns_path, "R", "DynForest.R"))
  if (from_source) {
    testthat::skip(paste(
      "DynForest is loaded from source (load_all): parallel workers would use",
      "a different installed version. Run dev/run_tests.R instead."
    ))
  }
}

# Canonical views of package objects ---------------------------------------
#
# Only the parts that define the statistical result are compared; volatile
# fields (computation time, number of cores) are dropped.

tree_fields <- c(
  "leaves", "idY", "Ytype", "V_split", "hist_nodes",
  "Y_pred", "boot", "conv_issue", "model_param"
)

canon_forest <- function(x) {
  trees <- lapply(seq_len(ncol(x$rf)), function(t) x$rf[, t][tree_fields])
  list(
    trees = trees,
    type = x$type,
    times = x$times,
    cause = x$cause,
    causes = x$causes,
    levels = x$levels,
    Inputs = x$Inputs,
    param = x$param
  )
}

canon_oob <- function(x) {
  list(oob.err = x$oob.err, oob.pred = x$oob.pred, IBS.range = x$IBS.range)
}

canon_vimp <- function(x) {
  list(
    Importance = x$Importance, tree_oob_err = x$tree_oob_err,
    IBS.range = x$IBS.range
  )
}

canon_gvimp <- function(x) {
  list(
    gVIMP = x$gVIMP, tree_oob_err = x$tree_oob_err,
    IBS.range = x$IBS.range
  )
}

canon_pred <- function(x) unclass(x)
