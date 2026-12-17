# Outputs and figure of vignettes/regression.Rmd
source(file.path("dev", "vignettes", "common.R"))

data(data_simu1)
data(data_simu2)
timeData_train <- data_simu1[, c("id", "time", paste0("marker", seq(6)))]
timeVarModel <- lapply(paste0("marker", seq(6)), FUN = function(x) {
  list(fixed = reformulate(termlabels = "time", response = x), random = ~time)
})
names(timeVarModel) <- paste0("marker", seq(6))
fixedData_train <- unique(data_simu1[, c("id", "cont_covar1", "cont_covar2", "bin_covar1", "bin_covar2")])
Y <- list(type = "numeric", Y = unique(data_simu1[, c("id", "Y_res")]))

res_dyn <- dynforest(
  timeData = timeData_train, fixedData = fixedData_train,
  timeVar = "time", idVar = "id", timeVarModel = timeVarModel,
  mtry = 10, Y = Y, seed = 1234
)
res_dyn_OOB <- compute_ooberror(dynforest_obj = res_dyn)
show("reg_summary", summary(res_dyn_OOB))

timeData_pred <- data_simu2[, c("id", "time", paste0("marker", seq(6)))]
fixedData_pred <- unique(data_simu2[, c("id", "cont_covar1", "cont_covar2", "bin_covar1", "bin_covar2")])
pred_dyn <- predict(
  object = res_dyn, timeData = timeData_pred, fixedData = fixedData_pred,
  idVar = "id", timeVar = "time"
)
show("reg_pred", head(print(pred_dyn)))

depth_dyn <- compute_vardepth(dynforest_obj = res_dyn)
show("reg_depth", depth_dyn$min_depth)
p1 <- plot(depth_dyn, plot_level = "predictor")
p2 <- plot(depth_dyn, plot_level = "feature")
save_fig(plot_grid(p1, p2, labels = c("A", "B")), "DynForestR_reg_mindepth.png", 7)
cat("DONE\n")
