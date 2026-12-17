# Regenerating the vignette outputs

The code chunks of the vignettes are not evaluated when the package is built
(`eval = FALSE`), because growing the forests takes too long: their outputs
and figures are pasted in. These scripts run that code and produce:

* the printed outputs, in `dev/vignettes/out/*.txt` (ignored by git), to
  paste in the vignettes;
* the figures, written directly in `vignettes/Figures/`.

## Steps

1. Install the current version of the package (the parallel workers use the
   installed package), from the package root:

   ```r
   devtools::install()
   ```

2. Run each script from the package root, in a fresh R session, ideally on
   an otherwise idle machine (the computation times are printed in the
   outputs):

   ```bash
   Rscript dev/vignettes/regression.R      # about 8 min with 15 cores
   Rscript dev/vignettes/classification.R  # about 4 min
   Rscript dev/vignettes/survival.R        # about 26 min (7 forests for the mtry tuning)
   ```

3. Paste the outputs of `dev/vignettes/out/` in the vignettes and update the
   numbers quoted in the text (see below).

## Numbers quoted in the text

* `regression.Rmd`: depth, MSE and computation time (`reg_summary`), the
  predictions of subjects 1 to 3 (`reg_pred`).
* `classification.Rmd`: error rate, subjects per leaf and depth
  (`class_summary`), the prediction table and the probabilities quoted
  (`class_pred`), the VIMP of serBilir in % (`class_vimp_pct`), the numbers
  of trees in the minimal depth paragraph (read on the figure or with
  `compute_vardepth()`).
* `survival.Rmd`: summary values (`surv_summary`), the `get_tree()` tables,
  the leaf of Figure 1 with its numbers of subjects and events (the text
  describes the leaf at row 56 of the `get_tree()` tail; redraw Figure 1
  for it if the script picked another one)
  (`surv_tree1_leaves`, the script prints the leaf it used), the root split
  threshold (`surv_tree_head`), the IBS (`surv_oob`), the best `mtry` and
  the computation times (`surv_oob_by_mtry`), the risk ratio of subjects 260
  and 102 (printed in the console), the VIMP and gVIMP in %
  (`surv_vimp_pct`, `surv_gvimp_pct`) and the numbers of trees using each
  feature (`surv_depth_ntrees`).

Saved forests (`out/surv_forest_*.rds`) are reused when the survival script
is run again; delete them to grow the forests again.
