# Catálogo de modelos supervisados, adaptador xgbTree para xgboost >= 3.0 y CV agrupado determinista

normalize_model_names <- function(mod_list) {
  if (is.null(mod_list) || length(mod_list) == 0) return(mod_list)
  if (is.character(mod_list)) {
    mod_list[mod_list == "DNN_Profunda"]     <- "MLP"
    mod_list[mod_list == "DNN_Regularizada"] <- "MLP_Regularizado"
    mod_list[mod_list %in% c("DNN_Autoencoder", "Autoencoder", "SAE-DNN", "SAE_DNN")] <- "Stacked Autoencoder - DNN"
    return(mod_list)
  }
  nms <- names(mod_list)
  if (!is.null(nms)) {
    nms[nms == "DNN_Profunda"]     <- "MLP"
    nms[nms == "DNN_Regularizada"] <- "MLP_Regularizado"
    nms[nms %in% c("DNN_Autoencoder", "Autoencoder", "SAE-DNN", "SAE_DNN")] <- "Stacked Autoencoder - DNN"
    names(mod_list) <- nms
    mod_list <- mod_list[!duplicated(names(mod_list))]
  }
  mod_list
}

# Envoltorio de xgbTree para xgboost >= 3.0: encapsula el booster ALTREP en una lista
# para que caret pueda adjuntar xNames/obsLevels y usa iterationrange en base 1.
get_safe_xgb_method <- function() {
  xgb_mod <- caret::getModelInfo("xgbTree", regex = FALSE)[[1]]

  unwrap_booster <- function(model_fit) {
    if (is.list(model_fit) && !is.null(model_fit$booster)) model_fit$booster else model_fit
  }

  xgb_mod$fit <- function(x, y, wts, param, lev, last, classProbs, ...) {
    dots <- list(...)
    nthread_val <- if ("nthread" %in% names(dots)) as.integer(dots$nthread) else 1L
    dots$nthread <- NULL

    if (!inherits(x, "xgb.DMatrix")) {
      x <- as.matrix(x)
    }

    if (length(lev) == 2L) {
      y_num <- ifelse(y == lev[1], 1, 0)
      dtrain <- xgboost::xgb.DMatrix(data = x, label = y_num, missing = NA)
      if (!is.null(wts)) xgboost::setinfo(dtrain, "weight", wts)
      xgb_params <- list(
        eta = param$eta,
        max_depth = as.integer(param$max_depth),
        gamma = param$gamma,
        colsample_bytree = param$colsample_bytree,
        min_child_weight = param$min_child_weight,
        subsample = param$subsample,
        nthread = nthread_val,
        objective = "binary:logistic",
        eval_metric = "logloss"
      )
    } else {
      y_num <- as.numeric(y) - 1
      dtrain <- xgboost::xgb.DMatrix(data = x, label = y_num, missing = NA)
      if (!is.null(wts)) xgboost::setinfo(dtrain, "weight", wts)
      xgb_params <- list(
        eta = param$eta,
        max_depth = as.integer(param$max_depth),
        gamma = param$gamma,
        colsample_bytree = param$colsample_bytree,
        min_child_weight = param$min_child_weight,
        subsample = param$subsample,
        nthread = nthread_val,
        num_class = length(lev),
        objective = "multi:softprob"
      )
    }

    bst <- do.call(
      xgboost::xgb.train,
      c(list(params = xgb_params, data = dtrain, nrounds = as.integer(param$nrounds), verbose = 0), dots)
    )
    list(booster = bst)
  }

  xgb_mod$predict <- function(modelFit, newdata, submodels = NULL) {
    bst <- unwrap_booster(modelFit)
    if (!inherits(newdata, "xgb.DMatrix")) {
      newdata <- xgboost::xgb.DMatrix(as.matrix(newdata), missing = NA)
    }
    out <- as.numeric(stats::predict(bst, newdata))
    obs_lev <- modelFit$obsLevels

    if (length(obs_lev) == 2L) {
      res <- ifelse(out >= 0.5, obs_lev[1], obs_lev[2])
    } else {
      out_m <- matrix(out, ncol = length(obs_lev), byrow = TRUE)
      res <- obs_lev[apply(out_m, 1, which.max)]
    }

    if (!is.null(submodels) && nrow(submodels) > 0L) {
      tmp <- vector(mode = "list", length = nrow(submodels) + 1L)
      tmp[[1]] <- res
      for (j in seq_along(submodels$nrounds)) {
        n_it <- max(1L, as.integer(submodels$nrounds[j]))
        p_j <- tryCatch(
          as.numeric(stats::predict(bst, newdata, iterationrange = c(1L, n_it))),
          error = function(e) out
        )
        if (length(obs_lev) == 2L) {
          tmp[[j + 1L]] <- ifelse(p_j >= 0.5, obs_lev[1], obs_lev[2])
        } else {
          p_m <- matrix(p_j, ncol = length(obs_lev), byrow = TRUE)
          tmp[[j + 1L]] <- obs_lev[apply(p_m, 1, which.max)]
        }
      }
      res <- tmp
    }
    res
  }

  xgb_mod$prob <- function(modelFit, newdata, submodels = NULL) {
    bst <- unwrap_booster(modelFit)
    if (!inherits(newdata, "xgb.DMatrix")) {
      newdata <- xgboost::xgb.DMatrix(as.matrix(newdata), missing = NA)
    }
    out <- as.numeric(stats::predict(bst, newdata))
    obs_lev <- modelFit$obsLevels

    if (length(obs_lev) == 2L) {
      out_df <- as.data.frame(cbind(out, 1 - out), stringsAsFactors = FALSE)
      colnames(out_df) <- obs_lev
    } else {
      out_m <- matrix(out, ncol = length(obs_lev), byrow = TRUE)
      colnames(out_m) <- obs_lev
      out_df <- as.data.frame(out_m, stringsAsFactors = FALSE)
    }

    if (!is.null(submodels) && nrow(submodels) > 0L) {
      tmp <- vector(mode = "list", length = nrow(submodels) + 1L)
      tmp[[1]] <- out_df
      for (j in seq_along(submodels$nrounds)) {
        n_it <- max(1L, as.integer(submodels$nrounds[j]))
        p_j <- tryCatch(
          as.numeric(stats::predict(bst, newdata, iterationrange = c(1L, n_it))),
          error = function(e) out
        )
        if (length(obs_lev) == 2L) {
          df_j <- as.data.frame(cbind(p_j, 1 - p_j), stringsAsFactors = FALSE)
          colnames(df_j) <- obs_lev
        } else {
          p_m <- matrix(p_j, ncol = length(obs_lev), byrow = TRUE)
          colnames(p_m) <- obs_lev
          df_j <- as.data.frame(p_m, stringsAsFactors = FALSE)
        }
        tmp[[j + 1L]] <- df_j
      }
      out_df <- tmp
    }
    out_df
  }

  xgb_mod$varImp <- function(object, numTrees = NULL, ...) {
    bst <- unwrap_booster(object)
    x_names <- object$xNames
    imp <- tryCatch(
      xgboost::xgb.importance(feature_names = x_names, model = bst),
      error = function(e) NULL
    )
    if (is.null(imp) || nrow(imp) == 0L) {
      if (is.null(x_names)) return(data.frame(Overall = numeric(0)))
      out_imp <- data.frame(Overall = rep(0, length(x_names)), row.names = x_names)
      return(out_imp)
    }
    imp_df <- as.data.frame(imp)
    all_vars <- if (!is.null(x_names)) x_names else as.character(imp_df$Feature)
    scores <- stats::setNames(rep(0, length(all_vars)), all_vars)
    matched <- intersect(as.character(imp_df$Feature), all_vars)
    scores[matched] <- as.numeric(imp_df$Gain[match(matched, as.character(imp_df$Feature))]) * 100
    data.frame(Overall = as.numeric(scores), row.names = names(scores))
  }

  xgb_mod
}

# Asigna ortogrupos completos a cada pliegue de CV manteniendo balanceado el tamaño y la
# proporción de la clase positiva (evita fuga de hits de un mismo OG entre train y validación).
create_grouped_cv_folds <- function(groups, y, k = 5L, seed = 1234L) {
  stopifnot(length(groups) == length(y))
  k <- as.integer(k)
  n_obs <- length(y)
  grp_chr <- as.character(groups)
  grp_chr[is.na(grp_chr) | !nzchar(grp_chr)] <- paste0("__row_", which(is.na(grp_chr) | !nzchar(grp_chr)))

  y_fac <- as.factor(y)
  pos_lab <- levels(y_fac)[1]
  is_pos <- as.integer(y_fac == pos_lab)

  uniq_g <- unique(grp_chr)
  if (length(uniq_g) < k) {
    stop(sprintf(
      "No hay suficientes grupos (%d) para construir %d pliegues agrupados.",
      length(uniq_g), k
    ), call. = FALSE)
  }

  # Empaquetado goloso estratificado con desempate determinista encapsulado en withr::with_seed
  fold_assign <- withr::with_seed(as.integer(seed), {
    g_n   <- vapply(uniq_g, function(g) sum(grp_chr == g), integer(1))
    g_pos <- vapply(uniq_g, function(g) sum(is_pos[grp_chr == g]), integer(1))
    tie_r <- stats::runif(length(uniq_g))
    ord   <- order(-g_n, -g_pos, tie_r)

    target_n   <- n_obs / k
    target_pos <- sum(is_pos) / k
    fold_n     <- integer(k)
    fold_pos   <- integer(k)
    g_fold     <- integer(length(uniq_g))

    for (idx in ord) {
      cand_n   <- fold_n + g_n[idx]
      cand_pos <- fold_pos + g_pos[idx]
      cost <- ((cand_n - target_n) / max(1, target_n))^2 +
        2.0 * ((cand_pos - target_pos) / max(1, target_pos))^2
      # Priorizar pliegues aún vacíos o sin positivos cuando el grupo aporta positivos
      if (g_pos[idx] > 0L && any(fold_pos == 0L)) {
        cost[fold_pos > 0L] <- cost[fold_pos > 0L] + 100
      } else if (any(fold_n == 0L)) {
        cost[fold_n > 0L] <- cost[fold_n > 0L] + 100
      }
      best_f <- which.min(cost)[1]
      g_fold[idx] <- best_f
      fold_n[best_f]   <- fold_n[best_f] + g_n[idx]
      fold_pos[best_f] <- fold_pos[best_f] + g_pos[idx]
    }
    stats::setNames(g_fold, uniq_g)
  })

  row_fold <- unname(fold_assign[grp_chr])
  fold_names <- sprintf("Fold%d", seq_len(k))
  index_out <- stats::setNames(
    lapply(seq_len(k), function(f) which(row_fold == f)),
    fold_names
  )
  index_in <- stats::setNames(
    lapply(seq_len(k), function(f) which(row_fold != f)),
    fold_names
  )

  list(index = index_in, indexOut = index_out, fold_id = row_fold)
}

# Construye particiones (agrupadas por OG si se pasa 'groups') y semillas explícitas para
# caret::trainControl sin mutar el estado global del RNG.
build_deterministic_cv_control <- function(base_ctrl,
                                           x,
                                           y,
                                           method,
                                           tuneGrid = NULL,
                                           tuneLength = 3L,
                                           preProcess = NULL,
                                           seed = 1234L,
                                           groups = NULL) {
  x_df <- as.data.frame(x)
  models <- if (is.list(method)) method else caret::getModelInfo(method, regex = FALSE)[[1]]

  rng_bundle <- withr::with_seed(as.integer(seed), {
    rs_seed <- sample.int(.Machine$integer.max, 1L)
    ctrl <- base_ctrl
    if (is.null(ctrl$index)) {
      if (!is.null(groups) && length(groups) == length(y) && length(unique(groups)) >= ctrl$number) {
        gf <- create_grouped_cv_folds(groups = groups, y = y, k = ctrl$number, seed = rs_seed)
        ctrl$index    <- gf$index
        ctrl$indexOut <- gf$indexOut
      } else {
        make_rs_fn <- tryCatch(utils::getFromNamespace("make_resamples", "caret"), error = function(e) NULL)
        if (is.function(make_rs_fn)) {
          ctrl <- withr::with_seed(rs_seed, make_rs_fn(ctrl, outcome = y))
        } else {
          folds <- withr::with_seed(
            rs_seed,
            caret::createFolds(y, k = ctrl$number, list = TRUE, returnTrain = TRUE)
          )
          ctrl$index <- folds
          ctrl$indexOut <- lapply(folds, function(idx) setdiff(seq_along(y), idx))
        }
      }
    }

    grid_df <- tuneGrid
    if (is.null(grid_df)) {
      t_len <- if (!is.null(tuneLength)) as.integer(tuneLength) else if (ctrl$method == "none") 1L else 3L
      grid_df <- models$grid(x = x_df, y = y, len = t_len, search = ctrl$search)
    }
    grid_df <- as.data.frame(grid_df)
    colnames(grid_df) <- sub("^\\.", "", colnames(grid_df))
    grid_df <- grid_df[!duplicated(grid_df), , drop = FALSE]

    train_info <- if (is.function(models$loop) && nrow(grid_df) > 1L) {
      models$loop(grid_df)
    } else {
      list(loop = grid_df)
    }

    num_rs <- length(ctrl$index)
    if (ctrl$method %in% c("boot632", "optimism_boot", "boot_all")) {
      num_rs <- num_rs + 1L
    }
    n_loop <- max(1L, nrow(train_info$loop))

    raw_seeds <- sample.int(n = 1000000L, size = num_rs * n_loop + 1L)
    seeds_list <- lapply(
      seq(from = 1L, to = num_rs * n_loop, by = n_loop),
      function(idx) as.integer(raw_seeds[idx:(idx + n_loop - 1L)])
    )
    seeds_list[[num_rs + 1L]] <- as.integer(raw_seeds[num_rs * n_loop + 1L])
    ctrl$seeds <- seeds_list

    list(trControl = ctrl, tuneGrid = grid_df)
  })

  rng_bundle
}

# Especificaciones de los 18 clasificadores (o los 5 modelos base en modo rápido).
# Las rejillas de SVM_Radial, ElasticNet y CART se fijan explícitamente sin inspeccionar
# los datos antes de la partición CV para evitar fuga pre-pliegue de hiperparámetros.
get_model_specs <- function(n_obs = 184, extended = TRUE) {
  gbm_grid <- expand.grid(
    interaction.depth = c(1, 3, 5),
    n.trees = c(50, 100, 150),
    shrinkage = c(0.05, 0.1),
    n.minobsinnode = max(2, min(10, floor(n_obs / 15)))
  )
  svm_rad_grid <- expand.grid(
    sigma = c(0.05, 0.15, 0.25, 0.5, 1.0),
    C = c(0.25, 0.5, 1, 2)
  )
  enet_grid <- expand.grid(
    alpha = seq(0.1, 1.0, length.out = 5),
    lambda = 10^seq(-3, 0, length.out = 7)
  )
  cart_grid <- data.frame(cp = c(0.001, 0.01, 0.02, 0.05, 0.1))
  dnn_grid <- expand.grid(layer1 = c(10, 20), layer2 = c(5, 10), layer3 = c(0, 5))
  mlp_reg_grid <- expand.grid(
    layer1 = c(5, 10),
    layer2 = c(0, 5),
    layer3 = 0,
    decay = c(1e-4, 1e-3, 5e-3)
  )
  dnn_auto_grid <- expand.grid(
    layer1 = c(8, 12),
    layer2 = c(4, 6),
    layer3 = 0,
    hidden_dropout = c(0, 0.1),
    visible_dropout = 0
  )

  if (extended) {
    list(
      RandomForest     = list(method = "rf",               tuneLength = 3, file = "model_randomforest.rds",     no_scale = TRUE),
      GBM              = list(method = "gbm",              tuneGrid = gbm_grid, verbose = FALSE, file = "model_gbm.rds", no_scale = TRUE),
      XGBoost          = list(method = get_safe_xgb_method(), tuneLength = 3, nthread = 1, file = "model_xgboost.rds", no_scale = TRUE),
      SVM_Radial       = list(method = "svmRadial",        tuneGrid = svm_rad_grid, file = "model_svm_radial.rds"),
      SVM_Lineal       = list(method = "svmLinear",        tuneLength = 3, file = "model_svm_lineal.rds"),
      SVM_Polinomial   = list(method = "svmPoly",          tuneLength = 3, file = "model_svm_polinomial.rds"),
      Red_Neuronal     = list(method = "nnet",             tuneLength = 3, trace = FALSE, MaxNWts = 5000, file = "model_red_neuronal.rds"),
      Red_Neuronal_Bag = list(method = "avNNet",           tuneLength = 3, trace = FALSE, MaxNWts = 5000, file = "model_red_neuronal_bag.rds"),
      ElasticNet       = list(method = "glmnet",           tuneGrid = enet_grid, file = "model_elasticnet.rds"),
      KNN              = list(method = "knn",              tuneLength = 3, file = "model_knn.rds"),
      CART             = list(method = "rpart",            tuneGrid = cart_grid, file = "model_cart.rds",       no_scale = TRUE),
      NaiveBayes       = list(method = "nb",               tuneLength = 2, file = "model_naivebayes.rds"),
      LDA              = list(method = "lda",              file = "model_lda.rds"),
      MLP              = list(method = "mlpML",            tuneGrid = dnn_grid, file = "model_mlp.rds"),
      MLP_Regularizado = list(method = "mlpWeightDecayML", tuneGrid = mlp_reg_grid, maxit = 200L, file = "model_mlp_regularizado.rds"),
      QDA              = list(method = "qda",              file = "model_qda.rds"),
      Bagging_Arboles  = list(method = "treebag",          file = "model_bagging_arboles.rds",                  no_scale = TRUE),
      `Stacked Autoencoder - DNN` = list(
        method = "dnn", tuneGrid = dnn_auto_grid,
        numepochs = 80L, batchsize = 16L, learningrate = 0.5, momentum = 0.5,
        file = "model_stacked_autoencoder_dnn.rds"
      )
    )
  } else {
    list(
      ElasticNet     = list(method = "glmnet",  tuneGrid = enet_grid, file = "model_elasticnet.rds"),
      NaiveBayes     = list(method = "nb",      tuneLength = 2, file = "model_naivebayes.rds"),
      SVM_Polinomial = list(method = "svmPoly", tuneLength = 3, file = "model_svm_polinomial.rds"),
      Red_Neuronal   = list(method = "nnet",    tuneLength = 3, trace = FALSE, MaxNWts = 5000, file = "model_red_neuronal.rds"),
      LDA            = list(method = "lda",     file = "model_lda.rds")
    )
  }
}

.register_caret_engines <- function() {
  pkgs <- c(
    "rmarkdown", "knitr", "yaml", "DT", "plotly", "cowplot", "colorspace",
    "jsonlite", "htmltools", "glmnet", "klaR", "kernlab", "randomForest",
    "gbm", "xgboost", "RSNNS", "deepnet", "ipred", "e1071", "MASS", "nnet",
    "rpart", "rpart.plot", "NeuralNetTools", "caretEnsemble", "kernelshap",
    "shapviz", "withr"
  )
  invisible(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))
}
