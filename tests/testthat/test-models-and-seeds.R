test_that("CV agrupada por OG_ID, higiene de RNG, rejillas sin fuga, Youden OOF y Stacking simétrico funcionan sin inversión", {
  set.seed(1234)
  n_pos <- 48L
  n_neg <- 52L
  n_tot <- n_pos + n_neg
  og_ids <- rep(sprintf("OG%04d", seq_len(25L)), length.out = n_tot)

  df_synth <- data.frame(
    OG_Limpio = og_ids,
    Clase = factor(
      c(rep("Homologo_Valido", n_pos), rep("Hit_Espurio", n_neg)),
      levels = c("Homologo_Valido", "Hit_Espurio")
    ),
    pct_recovered = c(rnorm(n_pos, mean = 88, sd = 7), rnorm(n_neg, mean = 36, sd = 12)),
    pct_identity  = c(rnorm(n_pos, mean = 93, sd = 3), rnorm(n_neg, mean = 68, sd = 9)),
    score         = c(rnorm(n_pos, mean = 0.89, sd = 0.05), rnorm(n_neg, mean = 0.39, sd = 0.11)),
    wscore        = c(rnorm(n_pos, mean = 0.84, sd = 0.06), rnorm(n_neg, mean = 0.29, sd = 0.10)),
    stringsAsFactors = FALSE
  )
  pred_cols <- c("pct_recovered", "pct_identity", "score", "wscore")
  x_tr <- df_synth[, pred_cols, drop = FALSE]
  y_tr <- df_synth$Clase

  # 1. CV agrupada por OG_ID: cero solapamiento de ortogrupos entre train y validación
  gf <- create_grouped_cv_folds(groups = df_synth$OG_Limpio, y = y_tr, k = 4L, seed = 1234L)
  expect_equal(length(gf$index), 4L)
  expect_equal(length(gf$indexOut), 4L)
  for (f in seq_len(4L)) {
    og_tr <- unique(df_synth$OG_Limpio[gf$index[[f]]])
    og_va <- unique(df_synth$OG_Limpio[gf$indexOut[[f]]])
    expect_equal(length(intersect(og_tr, og_va)), 0L)
    expect_gt(sum(y_tr[gf$indexOut[[f]]] == "Homologo_Valido"), 0L)
    expect_gt(sum(y_tr[gf$indexOut[[f]]] == "Hit_Espurio"), 0L)
  }

  # 2. Higiene de RNG: build_deterministic_cv_control() no debe mutar .Random.seed global
  set.seed(999)
  seed_before <- .Random.seed
  ctrl_seq <- caret::trainControl(
    method = "cv", number = 4, index = gf$index, indexOut = gf$indexOut,
    classProbs = TRUE, summaryFunction = caret::twoClassSummary,
    allowParallel = FALSE, savePredictions = "final", sampling = "down"
  )
  xgb_method <- get_safe_xgb_method()
  det_seq <- build_deterministic_cv_control(
    ctrl_seq, x_tr, y_tr, xgb_method, tuneLength = 2L, seed = 1234L, groups = df_synth$OG_Limpio
  )
  expect_identical(seed_before, .Random.seed)

  # 3. Rejillas analíticas explícitas sin fuga pre-pliegue y calibradas para n pequeño (EST-2)
  specs_ext <- get_model_specs(n_obs = nrow(df_synth), extended = TRUE)
  expect_true(is.data.frame(specs_ext$SVM_Radial$tuneGrid) && all(c("sigma", "C") %in% colnames(specs_ext$SVM_Radial$tuneGrid)))
  expect_true(is.data.frame(specs_ext$ElasticNet$tuneGrid) && all(c("alpha", "lambda") %in% colnames(specs_ext$ElasticNet$tuneGrid)))
  expect_true(is.data.frame(specs_ext$CART$tuneGrid) && "cp" %in% colnames(specs_ext$CART$tuneGrid))
  expect_true(is.data.frame(specs_ext$MLP_Regularizado$tuneGrid) && max(specs_ext$MLP_Regularizado$tuneGrid$decay) <= 0.01)
  expect_gte(specs_ext$MLP_Regularizado$maxit, 100L)
  expect_gte(specs_ext[["Stacked Autoencoder - DNN"]]$numepochs, 50L)
  expect_lte(specs_ext[["Stacked Autoencoder - DNN"]]$batchsize, 32L)

  # 4. Colinealidad de Spearman y evaluación estrictamente OOF de Youden + Weighted_Heuristic
  sp_res <- compute_spearman_collinearity(df_synth, metric_cols = pred_cols)
  expect_equal(dim(sp_res$cor_matrix), c(4L, 4L))
  expect_equal(as.numeric(diag(sp_res$cor_matrix)), rep(1.0, 4L))
  expect_equal(nrow(sp_res$pairs), 6L)

  yh_oof <- evaluate_youden_and_heuristic_oof(
    df = df_synth, response_col = "Clase", metric_cols = pred_cols,
    index = gf$index, indexOut = gf$indexOut, positive_class = "Homologo_Valido"
  )
  expect_equal(nrow(yh_oof$youden_benchmark), 4L)
  expect_equal(nrow(yh_oof$heuristic_benchmark), 1L)
  expect_equal(nrow(yh_oof$oof_votes), nrow(df_synth))
  expect_gt(yh_oof$heuristic_benchmark$ROC_AUC[1], 0.80)

  # 5. Adaptador XGBoost compatible con xgboost >= 3.0 y reproducibilidad secuencial vs. paralelo
  fit_xgb_seq <- suppressWarnings(caret::train(
    x = x_tr, y = y_tr, method = xgb_method,
    trControl = det_seq$trControl, tuneGrid = det_seq$tuneGrid,
    nthread = 1L, metric = "ROC"
  ))

  probs_xgb_seq <- stats::predict(fit_xgb_seq, newdata = x_tr, type = "prob")[["Homologo_Valido"]]
  expect_true(all(probs_xgb_seq >= 0 & probs_xgb_seq <= 1))
  xgb_metrics <- compute_classification_metrics(
    pred = fit_xgb_seq$pred$pred,
    obs = fit_xgb_seq$pred$obs,
    score = fit_xgb_seq$pred$Homologo_Valido,
    positive_class = "Homologo_Valido",
    model_name = "XGBoost"
  )
  expect_gt(xgb_metrics$ROC_AUC, 0.75)

  imp_xgb <- caret::varImp(fit_xgb_seq)
  expect_s3_class(imp_xgb, "varImp.train")
  expect_equal(nrow(imp_xgb$importance), 4L)

  if (requireNamespace("doParallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(2L)
    on.exit({
      try(parallel::stopCluster(cl), silent = TRUE)
      foreach::registerDoSEQ()
    }, add = TRUE)
    doParallel::registerDoParallel(cl)

    ctrl_par <- caret::trainControl(
      method = "cv", number = 4, index = gf$index, indexOut = gf$indexOut,
      classProbs = TRUE, summaryFunction = caret::twoClassSummary,
      allowParallel = TRUE, savePredictions = "final", sampling = "down"
    )
    det_par <- build_deterministic_cv_control(
      ctrl_par, x_tr, y_tr, xgb_method, tuneLength = 2L, seed = 1234L, groups = df_synth$OG_Limpio
    )
    fit_xgb_par <- suppressWarnings(caret::train(
      x = x_tr, y = y_tr, method = xgb_method,
      trControl = det_par$trControl, tuneGrid = det_par$tuneGrid,
      nthread = 1L, metric = "ROC"
    ))
    probs_xgb_par <- stats::predict(fit_xgb_par, newdata = x_tr, type = "prob")[["Homologo_Valido"]]
    expect_equal(probs_xgb_seq, probs_xgb_par, tolerance = 1e-12)
  }

  # 6. Ensamble_Stacking simétrico (sampling = "down"): ROC_AUC > 0.85 en OOF y en predict_stacking_probs
  skip_if_not_installed("caretEnsemble")
  det_glmnet <- build_deterministic_cv_control(
    ctrl_seq, x_tr, y_tr, "glmnet", tuneGrid = specs_ext$ElasticNet$tuneGrid,
    preProcess = c("center", "scale"), seed = 1234L, groups = df_synth$OG_Limpio
  )
  det_lda <- build_deterministic_cv_control(
    ctrl_seq, x_tr, y_tr, "lda", preProcess = c("center", "scale"),
    seed = 1234L, groups = df_synth$OG_Limpio
  )

  m_glmnet <- suppressWarnings(caret::train(
    x = x_tr, y = y_tr, method = "glmnet",
    trControl = det_glmnet$trControl, tuneGrid = det_glmnet$tuneGrid,
    preProcess = c("center", "scale"), metric = "ROC"
  ))
  m_lda <- suppressWarnings(caret::train(
    x = x_tr, y = y_tr, method = "lda",
    trControl = det_lda$trControl, tuneGrid = det_lda$tuneGrid,
    preProcess = c("center", "scale"), metric = "ROC"
  ))

  lista_base <- list(ElasticNet = m_glmnet, LDA = m_lda)
  class(lista_base) <- c("caretList", "list")

  stack_ctrl <- caret::trainControl(
    method = "cv", number = 4,
    index = gf$index, indexOut = gf$indexOut,
    savePredictions = "final", classProbs = TRUE,
    summaryFunction = caret::twoClassSummary,
    sampling = "down"
  )
  det_stack <- build_deterministic_cv_control(
    stack_ctrl, data.frame(ElasticNet = rep(0.5, nrow(x_tr)), LDA = rep(0.5, nrow(x_tr))),
    y_tr, method = "glm", tuneLength = 1L, seed = 1234L, groups = df_synth$OG_Limpio
  )
  ens_stack <- suppressWarnings(caretEnsemble::caretStack(
    lista_base, method = "glm", metric = "ROC", trControl = det_stack$trControl
  ))

  oof_metrics <- compute_classification_metrics(
    pred = ens_stack$ens_model$pred$pred,
    obs = ens_stack$ens_model$pred$obs,
    score = ens_stack$ens_model$pred$Homologo_Valido,
    positive_class = "Homologo_Valido",
    model_name = "Ensamble_Stacking_OOF"
  )
  expect_gt(oof_metrics$ROC_AUC, 0.85)

  probs_new <- predict_stacking_probs(ens_stack, newdata = x_tr)
  preds_new <- factor(ifelse(probs_new >= 0.5, "Homologo_Valido", "Hit_Espurio"), levels = c("Homologo_Valido", "Hit_Espurio"))
  new_metrics <- compute_classification_metrics(
    pred = preds_new, obs = y_tr, score = probs_new,
    positive_class = "Homologo_Valido", model_name = "Ensamble_Stacking_New"
  )
  expect_gt(new_metrics$ROC_AUC, 0.85)
})

test_that("plot_model_varimp calcula importancias específicas por modelo y evaluate_species_transferability soporta 1 fila", {
  set.seed(1234)
  n_pos <- 40L
  n_neg <- 40L
  df_synth <- data.frame(
    Validacion_Espacial = c(rep("Homologo_Valido", n_pos), rep("Hit_Espurio", n_neg)),
    Clase = factor(
      c(rep("Homologo_Valido", n_pos), rep("Hit_Espurio", n_neg)),
      levels = c("Homologo_Valido", "Hit_Espurio")
    ),
    pct_recovered = c(rnorm(n_pos, 90, 5), rnorm(n_neg, 35, 10)),
    pct_identity  = c(rnorm(n_pos, 94, 2), rnorm(n_neg, 70, 8)),
    score         = c(rnorm(n_pos, 0.90, 0.04), rnorm(n_neg, 0.35, 0.10)),
    wscore        = c(rnorm(n_pos, 0.85, 0.05), rnorm(n_neg, 0.25, 0.09)),
    sample_name   = "S1",
    locus         = sprintf("OG%04d", seq_len(n_pos + n_neg)),
    stringsAsFactors = FALSE
  )
  pred_cols <- c("pct_recovered", "pct_identity", "score", "wscore")
  x_tr <- df_synth[, pred_cols, drop = FALSE]
  y_tr <- df_synth$Clase

  ctrl <- caret::trainControl(
    method = "cv", number = 3, classProbs = TRUE,
    summaryFunction = caret::twoClassSummary, allowParallel = FALSE,
    savePredictions = "final"
  )
  det_lda <- build_deterministic_cv_control(ctrl, x_tr, y_tr, "lda", preProcess = c("center", "scale"), seed = 1234L)
  det_nb  <- build_deterministic_cv_control(ctrl, x_tr, y_tr, "nb",  preProcess = c("center", "scale"), seed = 1234L)

  m_lda <- suppressWarnings(caret::train(x = x_tr, y = y_tr, method = "lda", trControl = det_lda$trControl, preProcess = c("center", "scale"), metric = "ROC"))
  m_nb  <- suppressWarnings(caret::train(x = x_tr, y = y_tr, method = "nb",  trControl = det_nb$trControl, tuneGrid = det_nb$tuneGrid, preProcess = c("center", "scale"), metric = "ROC"))

  p_lda <- plot_model_varimp(m_lda, df_data = df_synth, model_name = "LDA")
  p_nb  <- plot_model_varimp(m_nb,  df_data = df_synth, model_name = "NaiveBayes")
  p_num <- plot_model_varimp(c(pct_recovered = 3, pct_identity = 2, score = 1, wscore = 1), model_name = "Heuristic")

  expect_s3_class(p_lda, "ggplot")
  expect_s3_class(p_nb,  "ggplot")
  expect_equal(sum(p_lda$data$Importancia), 100, tolerance = 1e-6)
  expect_equal(sum(p_nb$data$Importancia),  100, tolerance = 1e-6)
  expect_equal(sum(p_num$data$Importancia), 100, tolerance = 1e-6)
  expect_true(all(p_num$data$Importancia > 0))
  v_lda <- p_lda$data$Importancia[match(pred_cols, as.character(p_lda$data$Variable))]
  v_nb  <- p_nb$data$Importancia[match(pred_cols, as.character(p_nb$data$Variable))]
  expect_false(isTRUE(all.equal(v_lda, v_nb, tolerance = 1e-3)))

  # Caso borde: evaluación de transferencia sobre un data frame de 1 sola fila
  y_eval <- evaluate_youden_predictors(df_synth, "Clase", pred_cols, positive_class = "Homologo_Valido")
  h_res  <- optimize_weighted_heuristic(y_eval$binary_votes, df_synth$Clase, pred_cols, positive_class = "Homologo_Valido")
  h_obj  <- list(weights = h_res$weights, global_threshold = h_res$global_threshold)
  res_1row <- evaluate_species_transferability(
    df_sp = df_synth[1, , drop = FALSE],
    models_list = list(LDA = m_lda),
    youden_thresholds = y_eval$thresholds,
    heuristic_model = h_obj,
    predictors = pred_cols
  )
  expect_equal(nrow(res_1row$df_clean), 1L)
  expect_true("Weighted_Heuristic" %in% res_1row$benchmark$Modelo)
  expect_true("LDA" %in% res_1row$benchmark$Modelo)
})
