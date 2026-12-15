# Run the regression test suite against an installed build of the current
# source tree.
#
# Why: DynForest's parallel code starts PSOCK workers that load the
# *installed* package, so devtools::test() / load_all() would mix the source
# code (main process) with an older installed version (workers).
#
# Usage (from the package root):
#   Rscript dev/run_tests.R            # compare against stored references
#   Rscript dev/run_tests.R --update   # overwrite references deliberately

args <- commandArgs(trailingOnly = TRUE)
if ("--update" %in% args) Sys.setenv(DYNFOREST_UPDATE_REFS = "true")

lib <- file.path(tempdir(), "dynforest-lib")
dir.create(lib, showWarnings = FALSE)

r_bin <- file.path(R.home("bin"), "R")
status <- system2(r_bin, c("CMD", "INSTALL", "--no-docs", "--no-multiarch",
                           "--no-test-load", paste0("--library=", shQuote(lib)),
                           "."))
if (status != 0) stop("Installation of DynForest failed")

# Make the fresh build visible to this process and to parallel workers
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = .Platform$path.sep),
           NOT_CRAN = "true")

res <- testthat::test_local(".", load_package = "installed",
                            reporter = testthat::ProgressReporter$new(show_praise = FALSE),
                            stop_on_failure = FALSE)
df <- as.data.frame(res)
cat(sprintf("\nTotal time: %.1f s\n", sum(df$real)))
if (any(df$failed > 0) || any(df$error)) quit(status = 1)
