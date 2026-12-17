## R CMD check results

0 errors | 0 warnings | 0 notes (win-builder, R devel)

* With `--run-donttest`, a note reports the elapsed time of the \donttest
  examples. Each one grows a small random forest in parallel
  (`ncores = 2`): most of the elapsed time is spent starting the parallel
  workers, and the CPU time is under 3 seconds per example.

## Test environments

* local Windows Server 2022, R 4.6.2
* GitHub Actions: macOS (R release), Windows (R release),
  Ubuntu (R devel, release and oldrel-1)
* win-builder (R devel)

## Reverse dependencies

There are currently no reverse dependencies.

## Changes in this version

This is an update of DynForest 1.2.0. Each tree now uses its own random
number stream derived from `seed`, so results no longer depend on the
number of cores, but results for a given seed differ from version 1.2.0.
This is documented in NEWS.md. `cmprsk` moved from Imports to Suggests.
