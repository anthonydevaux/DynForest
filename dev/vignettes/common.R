# Shared setup of the vignette scripts (run from the package root, see README.md)
library(DynForest)
library(ggplot2)
library(cowplot)
cat("DynForest", as.character(packageVersion("DynForest")), "from", find.package("DynForest"), "\n")

out <- file.path("dev", "vignettes", "out") # text outputs and saved forests
figures <- file.path("vignettes", "Figures") # figures included in the vignettes
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# print an output and save it to out/<name>.txt, to paste in the vignette
show <- function(name, expr) {
  txt <- utils::capture.output(expr)
  writeLines(txt, file.path(out, paste0(name, ".txt")))
  cat("=====", name, "\n")
  writeLines(txt)
}

# save a figure of the vignettes (7 inches wide, 300 dpi)
save_fig <- function(p, file, height) {
  ggsave(file.path(figures, file), p, width = 7, height = height, dpi = 300)
  cat("figure written:", file, "\n")
}
