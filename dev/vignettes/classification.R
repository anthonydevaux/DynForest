# Outputs and figures of vignettes/classification.Rmd
source(file.path("dev", "vignettes", "common.R"))

data(pbc2)
pbc2 <- pbc2[which(pbc2$years > 4 & pbc2$time <= 4), ]
pbc2$event <- ifelse(pbc2$event == 2, 1, 0)
pbc2$event[which(pbc2$years > 10)] <- 0
set.seed(1234)
id <- unique(pbc2$id)
id_sample <- sample(id, length(id) * 2 / 3)
id_row <- which(pbc2$id %in% id_sample)
pbc2_train <- pbc2[id_row, ]
pbc2_pred <- pbc2[-id_row, ]

timeData_train <- pbc2_train[, c("id", "time", "serBilir", "SGOT", "albumin", "alkaline")]
timeVarModel <- list(
  serBilir = list(fixed = serBilir ~ time, random = ~time),
  SGOT = list(fixed = SGOT ~ time + I(time^2), random = ~ time + I(time^2)),
  albumin = list(fixed = albumin ~ time, random = ~time),
  alkaline = list(fixed = alkaline ~ time, random = ~time)
)
fixedData_train <- unique(pbc2_train[, c("id", "age", "drug", "sex")])
Y <- list(type = "factor", Y = unique(pbc2_train[, c("id", "event")]))

res_dyn <- dynforest(
  timeData = timeData_train, fixedData = fixedData_train,
  timeVar = "time", idVar = "id", timeVarModel = timeVarModel,
  mtry = 7, nodesize = 2, Y = Y, seed = 1234
)
res_dyn_OOB <- compute_ooberror(dynforest_obj = res_dyn)
show("class_summary", summary(res_dyn_OOB))

timeData_pred <- pbc2_pred[, c("id", "time", "serBilir", "SGOT", "albumin", "alkaline")]
fixedData_pred <- unique(pbc2_pred[, c("id", "age", "drug", "sex")])
pred_dyn <- predict(
  object = res_dyn, timeData = timeData_pred, fixedData = fixedData_pred,
  idVar = "id", timeVar = "time", t0 = 4
)
show("class_pred", head(data.frame(pred = pred_dyn$pred_indiv, proba = pred_dyn$pred_indiv_proba)))

res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, seed = 123)
show("class_vimp", res_dyn_VIMP$Importance)
show("class_vimp_pct", round(unlist(res_dyn_VIMP$Importance) * 100 /
  mean(res_dyn_VIMP$tree_oob_err, na.rm = TRUE), 1))
save_fig(plot(res_dyn_VIMP, PCT = TRUE), "DynForestR_classi_VIMP.png", 7)

depth_dyn <- compute_vardepth(dynforest_obj = res_dyn_OOB)
show("class_depth", depth_dyn$min_depth)
p1 <- plot(depth_dyn, plot_level = "predictor")
p2 <- plot(depth_dyn, plot_level = "feature")
save_fig(plot_grid(p1, p2, labels = c("A", "B")), "DynForestR_classi_mindepth.png", 5)
cat("DONE\n")
