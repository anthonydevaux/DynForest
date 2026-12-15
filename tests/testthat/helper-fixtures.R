# Small, fast fixtures covering every outcome type and predictor type.
# Forests are built once per test run and cached.

.fixture_cache <- new.env(parent = emptyenv())

cached <- function(name, expr) {
  if (!exists(name, envir = .fixture_cache, inherits = FALSE)) {
    assign(name, force(expr), envir = .fixture_cache)
  }
  get(name, envir = .fixture_cache, inherits = FALSE)
}

load_pkg_data <- function(name) {
  env <- new.env()
  utils::data(list = name, package = "DynForest", envir = env)
  env[[name]]
}

sample_ids <- function(data, n, seed = 1234) {
  ids <- unique(data$id)
  set.seed(seed)
  sample(ids, n)
}

# pbc2: survival (competing and single event) ------------------------------

pbc2_prepared <- function() {
  pbc2 <- load_pkg_data("pbc2")
  pbc2$serBilir <- log(pbc2$serBilir)
  pbc2$SGOT <- log(pbc2$SGOT)
  pbc2$albumin <- log(pbc2$albumin)
  pbc2
}

pbc2_time_model <- list(
  serBilir = list(fixed = serBilir ~ time, random = ~ time),
  SGOT = list(fixed = SGOT ~ time + I(time^2), random = ~ time + I(time^2)),
  albumin = list(fixed = albumin ~ time, random = ~ time)
)

surv_inputs <- function(single_event = FALSE) {
  pbc2 <- pbc2_prepared()
  ids <- sample_ids(pbc2, 100)
  train <- pbc2[pbc2$id %in% ids[1:80], ]
  test <- pbc2[pbc2$id %in% ids[81:100], ]

  if (single_event) {
    train$event <- as.numeric(train$event != 0)
    test$event <- as.numeric(test$event != 0)
  }

  list(
    timeData = train[, c("id", "time", "serBilir", "SGOT", "albumin")],
    fixedData = unique(train[, c("id", "age", "drug", "sex")]),
    Y = list(type = "surv", Y = unique(train[, c("id", "years", "event")])),
    timeData_test = test[, c("id", "time", "serBilir", "SGOT", "albumin")],
    fixedData_test = unique(test[, c("id", "age", "drug", "sex")])
  )
}

fit_surv <- function(single_event = FALSE, ncores = 1,
                     nsplit_option = "quantile") {
  d <- surv_inputs(single_event)
  suppressWarnings(dynforest(
    timeData = d$timeData, fixedData = d$fixedData,
    timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
    Y = d$Y, ntree = 6, mtry = 3, nodesize = 3, minsplit = 3,
    cause = if (single_event) 1 else 2,
    nsplit_option = nsplit_option,
    ncores = ncores, seed = 1234, verbose = FALSE
  ))
}

fixture_surv_cr <- function() cached("surv_cr", fit_surv(single_event = FALSE))
fixture_surv_single <- function() {
  cached("surv_single", fit_surv(single_event = TRUE, nsplit_option = "sample"))
}

# data_simu1: numeric outcome ----------------------------------------------

simu_time_model <- lapply(paste0("marker", 1:3), function(x) {
  list(fixed = stats::reformulate("time", response = x), random = ~ time)
})
names(simu_time_model) <- paste0("marker", 1:3)

numeric_inputs <- function() {
  simu <- load_pkg_data("data_simu1")
  ids <- sample_ids(simu, 80)
  train <- simu[simu$id %in% ids[1:60], ]
  test <- simu[simu$id %in% ids[61:80], ]
  list(
    timeData = train[, c("id", "time", paste0("marker", 1:3))],
    fixedData = unique(train[, c("id", "cont_covar1", "bin_covar1")]),
    Y = list(type = "numeric", Y = unique(train[, c("id", "Y_res")])),
    timeData_test = test[, c("id", "time", paste0("marker", 1:3))],
    fixedData_test = unique(test[, c("id", "cont_covar1", "bin_covar1")])
  )
}

fixture_numeric <- function() {
  cached("numeric", {
    d <- numeric_inputs()
    suppressWarnings(dynforest(
      timeData = d$timeData, fixedData = d$fixedData,
      timeVar = "time", idVar = "id", timeVarModel = simu_time_model,
      Y = d$Y, ntree = 6, mtry = 3, nodesize = 3,
      ncores = 1, seed = 1234, verbose = FALSE
    ))
  })
}

# pbc2: factor outcome (death between 4 and 10 years) -----------------------

factor_inputs <- function() {
  pbc2 <- pbc2_prepared()
  pbc2 <- pbc2[pbc2$years > 4 & pbc2$time <= 4, ]
  pbc2$event <- ifelse(pbc2$event == 2, 1, 0)
  pbc2$event[pbc2$years > 10] <- 0
  ids <- sample_ids(pbc2, 100)
  train <- pbc2[pbc2$id %in% ids[1:80], ]
  test <- pbc2[pbc2$id %in% ids[81:100], ]
  list(
    timeData = train[, c("id", "time", "serBilir", "SGOT", "albumin")],
    fixedData = unique(train[, c("id", "age", "drug", "sex")]),
    Y = list(type = "factor", Y = unique(train[, c("id", "event")])),
    timeData_test = test[, c("id", "time", "serBilir", "SGOT", "albumin")],
    fixedData_test = unique(test[, c("id", "age", "drug", "sex")])
  )
}

fixture_factor <- function() {
  cached("factor", {
    d <- factor_inputs()
    suppressWarnings(dynforest(
      timeData = d$timeData, fixedData = d$fixedData,
      timeVar = "time", idVar = "id", timeVarModel = pbc2_time_model,
      Y = d$Y, ntree = 6, mtry = 3, nodesize = 3,
      ncores = 1, seed = 1234, verbose = FALSE
    ))
  })
}
