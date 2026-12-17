# Outputs and figures of vignettes/survival.Rmd
#
# The 7 forests of the mtry tuning (mtry = 1 to 7) are the longest part: each
# one is saved in out/ as soon as it is grown, so an interrupted run resumes
# where it stopped. Delete out/surv_forest_*.rds to grow them again.
source(file.path("dev", "vignettes", "common.R"))

data(pbc2)
set.seed(1234)
id <- unique(pbc2$id)
id_sample <- sample(id, length(id) * 2 / 3)
id_row <- which(pbc2$id %in% id_sample)
pbc2_train <- pbc2[id_row, ]
pbc2_pred <- pbc2[-id_row, ]

timeData_train <- pbc2_train[, c("id", "time", "serBilir", "SGOT", "albumin", "alkaline")]
fixedData_train <- unique(pbc2_train[, c("id", "age", "drug", "sex")])
timeVarModel <- list(
  serBilir = list(fixed = serBilir ~ time, random = ~time),
  SGOT = list(fixed = SGOT ~ time + I(time^2), random = ~ time + I(time^2)),
  albumin = list(fixed = albumin ~ time, random = ~time),
  alkaline = list(fixed = alkaline ~ time, random = ~time)
)
Y <- list(type = "surv", Y = unique(pbc2_train[, c("id", "years", "event")]))

fit <- function(mtry) {
  dynforest(
    timeData = timeData_train, fixedData = fixedData_train,
    timeVar = "time", idVar = "id", timeVarModel = timeVarModel, Y = Y,
    ntree = 200, mtry = mtry, nodesize = 2, minsplit = 3, cause = 2,
    seed = 1234
  )
}

forests <- list()
for (m in 1:7) {
  f <- file.path(out, paste0("surv_forest_", m, ".rds"))
  if (file.exists(f)) {
    forests[[m]] <- readRDS(f)
    next
  }
  forests[[m]] <- fit(m)
  saveRDS(forests[[m]], f)
  cat("mtry", m, "grown in", format(forests[[m]]$comput.time), "\n")
}

# Forest of the vignette (mtry = 3) -----------------------------------------
res_dyn <- forests[[3]]
show("surv_summary", summary(res_dyn))

tree1 <- get_tree(dynforest_obj = res_dyn, tree = 1)
show("surv_tree_head", head(tree1))
show("surv_tree_tail", tail(tree1))

# Leaf of Figure 1: pick one with a few subjects and events, and update its
# number (and its numbers of subjects/events) in the text and in the caption
leaves <- tree1[tree1$type == "Leaf", c("id_node", "N", "Nevent", "depth")]
show("surv_tree1_leaves", leaves[order(-leaves$Nevent, -leaves$N), ])
leaf <- leaves$id_node[order(-leaves$Nevent, -leaves$N)][1]
cat("leaf used for Figure 1:", leaf, "\n")
save_fig(plot(res_dyn, tree = 1, nodes = leaf), "DynForestR_surv_CIF.png", 5)
save_fig(plot(res_dyn, id = 104, max_tree = 9), "DynForestR_surv_CIF9.png", 7)

# OOB error and mtry tuning ---------------------------------------------------
oob <- lapply(forests, compute_ooberror)
res_dyn_OOB <- oob[[3]]
show("surv_oob", res_dyn_OOB)
oob_err <- sapply(oob, function(o) mean(o$oob.err, na.rm = TRUE))
show("surv_oob_by_mtry", print(data.frame(
  mtry = 1:7, oob = oob_err,
  minutes = sapply(forests, function(f) as.numeric(f$comput.time, units = "mins"))
)))
p_mtry <- ggplot(data.frame(mtry = 1:7, oob = oob_err), aes(mtry, oob)) +
  geom_line(colour = "red") +
  geom_point(colour = "red") +
  labs(y = "OOB error") +
  theme_bw() +
  theme(axis.title = element_text(face = "bold", size = 14))
save_fig(p_mtry, "DynForestR_surv_mtrytuned.png", 7)

# Predictions -----------------------------------------------------------------
id_pred <- unique(pbc2_pred$id[which(pbc2_pred$years > 4)])
pbc2_pred_tLM <- pbc2_pred[which(pbc2_pred$id %in% id_pred), ]
timeData_pred <- pbc2_pred_tLM[, c("id", "time", "serBilir", "SGOT", "albumin", "alkaline")]
fixedData_pred <- unique(pbc2_pred_tLM[, c("id", "age", "drug", "sex")])
pred_dyn <- predict(
  object = res_dyn, timeData = timeData_pred, fixedData = fixedData_pred,
  idVar = "id", timeVar = "time", t0 = 4
)
save_fig(plot(pred_dyn, id = c(102, 260)), "DynForestR_surv_predCIF.png", 7)
# risk of subjects 102 and 260 (the text quotes their ratio)
times <- pred_dyn$times
for (h in c(5, 14)) {
  k <- max(which(times <= h))
  cat(sprintf(
    "t = %s: subject 102 = %.3f, subject 260 = %.3f, ratio = %.2f\n", h,
    pred_dyn$pred_indiv["102", k], pred_dyn$pred_indiv["260", k],
    pred_dyn$pred_indiv["260", k] / pred_dyn$pred_indiv["102", k]
  ))
}

# Variable importance ---------------------------------------------------------
res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, seed = 123)
show("surv_vimp", res_dyn_VIMP$Importance)
vimp_pct <- unlist(res_dyn_VIMP$Importance) * 100 / mean(res_dyn_VIMP$tree_oob_err, na.rm = TRUE)
names(vimp_pct) <- unlist(res_dyn_VIMP$Inputs)
show("surv_vimp_pct", round(sort(vimp_pct, decreasing = TRUE), 1))

group <- list(group1 = c("serBilir", "SGOT"), group2 = c("albumin", "alkaline"))
res_dyn_gVIMP <- compute_gvimp(dynforest_obj = res_dyn, group = group, seed = 123)
show("surv_gvimp", res_dyn_gVIMP$gVIMP)
show("surv_gvimp_pct", round(res_dyn_gVIMP$gVIMP * 100 /
  mean(res_dyn_gVIMP$tree_oob_err, na.rm = TRUE), 1))
p1 <- plot(res_dyn_VIMP, PCT = TRUE)
p2 <- plot(res_dyn_gVIMP, PCT = TRUE)
save_fig(plot_grid(p1, p2, labels = c("A", "B")), "DynForestR_surv_VIMP_gVIMP.png", 7)

# Minimal depth (forest with mtry = 7) ----------------------------------------
depth_dyn <- compute_vardepth(dynforest_obj = forests[[7]])
show("surv_depth", depth_dyn$min_depth)
# number of trees using each predictor/feature (quoted in the text)
n_trees <- rowSums(!is.na(depth_dyn$var_node_depth[, -1]))
names(n_trees) <- depth_dyn$var_node_depth[, 1]
show("surv_depth_ntrees", n_trees)
p1 <- plot(depth_dyn, plot_level = "predictor")
p2 <- plot(depth_dyn, plot_level = "feature")
save_fig(plot_grid(p1, p2, labels = c("A", "B")), "DynForestR_surv_mindepth.png", 5)
cat("DONE\n")
