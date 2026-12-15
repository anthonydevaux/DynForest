# A subject dropped down a tree it was used to grow must reach the leaf it was
# assigned to during training.

routing_divergences <- function(res) {
  inputs <- res$data[c("Longitudinal", "Numeric", "Factor")]
  out <- data.frame(type = character(), gap = numeric())

  for (t in seq_len(ncol(res$rf))) {
    tree <- res$rf[, t]
    keep <- !is.na(tree$leaves)
    ids <- tree$idY[keep]
    train_leaf <- tree$leaves[keep]
    pred <- DynForest:::predict_leaves(tree, inputs, ids, timeVar = res$timeVar)

    for (j in which(is.na(pred) | pred != train_leaf)) {
      path <- rev(train_leaf[j] %/% 2^(0:30))
      path <- path[path >= 1]
      for (k in seq_len(length(path) - 1)) {
        v <- tree$V_split[tree$V_split$id_node == path[k], ]
        went_left <- path[k + 1] == 2 * path[k]
        x <- switch(v$type,
          Longitudinal = DynForest:::node_random_effects(
            inputs$Longitudinal, v$var_split, ids[j],
            tree$model_param[[as.character(path[k])]][[1]], res$timeVar
          )[1, v$feature],
          Numeric = inputs$Numeric$X[match(ids[j], inputs$Numeric$id), v$var_split],
          Factor = NA_real_
        )
        reached <- pred[j] %/% 2^(0:30)
        if (!path[k + 1] %in% reached) {
          out <- rbind(out, data.frame(type = v$type, gap = x - v$threshold))
          break
        }
      }
    }
  }
  out
}

test_that("in-bag subjects are routed to their training leaf", {
  skip_on_cran()
  for (res in list(fixture_surv_cr(), fixture_surv_single(),
                   fixture_numeric(), fixture_factor())) {
    div <- routing_divergences(res)
    expect_equal(nrow(div), 0,
                 info = paste("diverging splits:",
                              paste(div$type, signif(div$gap, 3), collapse = ", ")))
  }
})

test_that("a value equal to the threshold goes to the left child", {
  tree <- list(
    leaves = c(2, 3),
    V_split = data.frame(type = c("Numeric", "Leaf", "Leaf"), id_node = 1:3,
                         var_split = c(1, NA, NA), feature = NA,
                         threshold = c(1 / 3, NA, NA)),
    hist_nodes = list()
  )
  numeric <- list(type = "Numeric", X = data.frame(x = c(1 / 3, 1 / 3 + 1e-12, 0)),
                  id = 1:3)
  expect_equal(DynForest:::pred.MMT(tree, Numeric = numeric), c(2, 3, 2))
})
