# Métricas de clasificación binaria (TP/FP/FN/TN en matrices de confusión), Youden OOF,
# colinealidad de Spearman, consenso, concordancia CNV y transferencia filogenética.

.is_positive_class <- function(x, positive_class = "Homologo_Valido") {
  as.character(x) %in% c("Homologo_Valido", "Ortologo_Valido", "TRUE_POSITIVE", "TP", positive_class)
}

# Calcula las 16 métricas estándar de clasificación. Las clases biológicas son
# 'Homologo_Valido' (positiva) y 'Hit_Espurio' (negativa); TP/FP/FN/TN corresponden
# estrictamente a las cuatro celdas de la matriz de confusión.
compute_classification_metrics <- function(pred,
                                           obs,
                                           positive_class = "Homologo_Valido",
                                           model_name = "Modelo",
                                           score = NULL) {
  pred_clean <- factor(
    dplyr::if_else(.is_positive_class(pred, positive_class), "Homologo_Valido", "Hit_Espurio"),
    levels = c("Homologo_Valido", "Hit_Espurio")
  )
  obs_clean <- factor(
    dplyr::if_else(.is_positive_class(obs, positive_class), "Homologo_Valido", "Hit_Espurio"),
    levels = c("Homologo_Valido", "Hit_Espurio")
  )

  tp <- sum(pred_clean == "Homologo_Valido" & obs_clean == "Homologo_Valido", na.rm = TRUE)
  fp <- sum(pred_clean == "Homologo_Valido" & obs_clean == "Hit_Espurio", na.rm = TRUE)
  fn <- sum(pred_clean == "Hit_Espurio"     & obs_clean == "Homologo_Valido", na.rm = TRUE)
  tn <- sum(pred_clean == "Hit_Espurio"     & obs_clean == "Hit_Espurio", na.rm = TRUE)

  total <- tp + fp + fn + tn
  acc     <- if (total > 0) (tp + tn) / total else NA_real_
  sens    <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  spec    <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  prec    <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
  vpn     <- if ((tn + fn) > 0) tn / (tn + fn) else NA_real_
  fdr     <- if (!is.na(prec)) 1 - prec else NA_real_
  f1      <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) 2 * (prec * sens) / (prec + sens) else NA_real_
  bal_acc <- if (!is.na(sens) && !is.na(spec)) (sens + spec) / 2 else NA_real_

  num_mcc <- (as.numeric(tp) * as.numeric(tn)) - (as.numeric(fp) * as.numeric(fn))
  den_mcc <- sqrt(as.numeric(tp + fp) * as.numeric(tp + fn) * as.numeric(tn + fp) * as.numeric(tn + fn))
  mcc <- if (!is.na(den_mcc) && den_mcc > 0) num_mcc / den_mcc else NA_real_

  p_o <- acc
  p_e <- if (total > 0) (((as.numeric(tp + fp) * as.numeric(tp + fn)) + (as.numeric(fn + tn) * as.numeric(fp + tn))) / (as.numeric(total)^2)) else NA_real_
  kappa <- if (!is.na(p_e) && (1 - p_e) > 0) (p_o - p_e) / (1 - p_e) else NA_real_

  auc_val <- NA_real_
  if (!is.null(score) && length(score) == length(obs_clean)) {
    tryCatch({
      obs_roc <- factor(as.character(obs_clean), levels = c("Hit_Espurio", "Homologo_Valido"))
      roc_obj <- suppressMessages(
        pROC::roc(
          response = obs_roc,
          predictor = as.numeric(score),
          levels = c("Hit_Espurio", "Homologo_Valido"),
          direction = "<",
          quiet = TRUE
        )
      )
      auc_val <- as.numeric(roc_obj$auc)
    }, error = function(e) {})
  }

  data.frame(
    Modelo = model_name,
    Exactitud = acc,
    Exactitud_Balanceada = bal_acc,
    Sensibilidad = sens,
    Especificidad = spec,
    Precision = prec,
    VPN = vpn,
    FDR = fdr,
    F1_Score = f1,
    MCC = mcc,
    Kappa = kappa,
    ROC_AUC = auc_val,
    TP = as.integer(tp),
    FP = as.integer(fp),
    FN = as.integer(fn),
    TN = as.integer(tn),
    stringsAsFactors = FALSE
  )
}

calculate_youden_threshold <- function(response, predictor, positive_class = "Homologo_Valido") {
  stopifnot(length(response) == length(predictor))
  val_idx <- !is.na(response) & !is.na(predictor)
  resp_raw <- response[val_idx]
  resp <- factor(
    dplyr::if_else(.is_positive_class(resp_raw, positive_class), "Homologo_Valido", "Hit_Espurio"),
    levels = c("Hit_Espurio", "Homologo_Valido")
  )
  pred <- as.numeric(predictor[val_idx])

  roc_obj <- suppressMessages(
    pROC::roc(response = resp, predictor = pred, levels = c("Hit_Espurio", "Homologo_Valido"), direction = "<", quiet = TRUE)
  )
  best_coords <- pROC::coords(
    roc_obj, "best",
    ret = c("threshold", "specificity", "sensitivity"),
    best.method = "youden"
  )

  list(
    threshold = as.numeric(best_coords$threshold[1]),
    sensitivity = as.numeric(best_coords$sensitivity[1]),
    specificity = as.numeric(best_coords$specificity[1]),
    auc = as.numeric(roc_obj$auc),
    roc_object = roc_obj
  )
}

evaluate_youden_predictors <- function(df, response_col, metric_cols, positive_class = "Homologo_Valido") {
  stopifnot(is.data.frame(df))
  stopifnot(response_col %in% colnames(df))
  stopifnot(all(metric_cols %in% colnames(df)))

  thresh_list <- list()
  votes_df <- data.frame(matrix(ncol = 0, nrow = nrow(df)))
  bench_list <- list()
  roc_list <- list()

  for (m in metric_cols) {
    y_res <- calculate_youden_threshold(df[[response_col]], df[[m]], positive_class = positive_class)
    thresh_list[[m]] <- y_res$threshold
    roc_list[[m]] <- y_res$roc_object

    vote_m <- dplyr::if_else(df[[m]] >= y_res$threshold, "Homologo_Valido", "Hit_Espurio")
    votes_df[[m]] <- vote_m

    bench_list[[m]] <- compute_classification_metrics(
      pred = vote_m,
      obs = df[[response_col]],
      positive_class = positive_class,
      model_name = paste0("Youden_", m),
      score = df[[m]]
    )
  }

  list(
    thresholds = unlist(thresh_list),
    binary_votes = votes_df,
    benchmark = dplyr::bind_rows(bench_list),
    roc_objects = roc_list
  )
}

optimize_weighted_heuristic <- function(df_votes,
                                        response,
                                        metric_cols = colnames(df_votes),
                                        weight_range = 0:3,
                                        positive_class = "Homologo_Valido") {
  grid <- expand.grid(rep(list(weight_range), length(metric_cols)))
  colnames(grid) <- metric_cols
  grid <- grid[rowSums(grid) > 0, , drop = FALSE]

  resp_fac <- factor(
    dplyr::if_else(.is_positive_class(response, positive_class), "Homologo_Valido", "Hit_Espurio"),
    levels = c("Hit_Espurio", "Homologo_Valido")
  )

  vote_mat <- matrix(
    vapply(metric_cols, function(m) as.numeric(.is_positive_class(df_votes[[m]], positive_class)), numeric(nrow(df_votes))),
    nrow = nrow(df_votes),
    ncol = length(metric_cols)
  )

  best_auc <- -1
  best_weights <- NULL
  best_scores <- NULL

  for (i in seq_len(nrow(grid))) {
    w <- as.numeric(grid[i, ])
    scores <- as.vector(vote_mat %*% w)
    roc_i <- suppressMessages(
      pROC::roc(response = resp_fac, predictor = scores, levels = c("Hit_Espurio", "Homologo_Valido"), direction = "<", quiet = TRUE)
    )
    auc_i <- as.numeric(roc_i$auc)

    if (auc_i > best_auc) {
      best_auc <- auc_i
      best_weights <- w
      best_scores <- scores
    }
  }

  names(best_weights) <- metric_cols
  final_y <- calculate_youden_threshold(response, best_scores, positive_class = positive_class)
  final_pred <- dplyr::if_else(best_scores >= final_y$threshold, "Homologo_Valido", "Hit_Espurio")

  bench_row <- compute_classification_metrics(
    pred = final_pred,
    obs = response,
    positive_class = positive_class,
    model_name = "Weighted_Heuristic",
    score = best_scores
  )

  list(
    weights = best_weights,
    best_auc = best_auc,
    global_threshold = final_y$threshold,
    best_scores = best_scores,
    roc_object = final_y$roc_object,
    benchmark_row = bench_row
  )
}

predict_weighted_heuristic <- function(df_predictors, thresholds, weights, global_threshold) {
  stopifnot(all(names(thresholds) %in% colnames(df_predictors)))
  stopifnot(all(names(weights) %in% names(thresholds)))

  m_names <- names(weights)
  vote_mat <- matrix(0, nrow = nrow(df_predictors), ncol = length(m_names))

  for (j in seq_along(m_names)) {
    m <- m_names[j]
    vote_mat[, j] <- as.numeric(df_predictors[[m]] >= thresholds[m])
  }

  scores <- as.vector(vote_mat %*% weights)
  preds  <- dplyr::if_else(scores >= global_threshold, "Homologo_Valido", "Hit_Espurio")
  factor(preds, levels = c("Homologo_Valido", "Hit_Espurio"))
}

# Evalúa Youden univariado y Weighted_Heuristic estrictamente fuera de muestra (OOF)
# sobre las mismas particiones agrupadas de validación cruzada que los modelos ML.
evaluate_youden_and_heuristic_oof <- function(df,
                                              response_col,
                                              metric_cols,
                                              index,
                                              indexOut,
                                              positive_class = "Homologo_Valido",
                                              weight_range = 0:3) {
  stopifnot(is.data.frame(df), length(index) == length(indexOut))
  n_rows <- nrow(df)
  obs_fac <- factor(
    dplyr::if_else(.is_positive_class(df[[response_col]], positive_class), "Homologo_Valido", "Hit_Espurio"),
    levels = c("Homologo_Valido", "Hit_Espurio")
  )

  oof_preds_y <- stats::setNames(
    lapply(metric_cols, function(m) rep(NA_character_, n_rows)),
    metric_cols
  )
  oof_pred_h  <- rep(NA_character_, n_rows)
  oof_score_h <- rep(NA_real_, n_rows)
  fold_thrs   <- list()

  for (f in seq_along(index)) {
    tr_idx <- index[[f]]
    va_idx <- indexOut[[f]]
    df_tr  <- df[tr_idx, , drop = FALSE]
    df_va  <- df[va_idx, , drop = FALSE]

    y_f <- evaluate_youden_predictors(df_tr, response_col = response_col, metric_cols = metric_cols, positive_class = positive_class)
    h_f <- optimize_weighted_heuristic(y_f$binary_votes, df_tr[[response_col]], metric_cols = metric_cols, weight_range = weight_range, positive_class = positive_class)
    fold_thrs[[f]] <- y_f$thresholds

    for (m in metric_cols) {
      oof_preds_y[[m]][va_idx] <- ifelse(df_va[[m]] >= y_f$thresholds[[m]], "Homologo_Valido", "Hit_Espurio")
    }

    m_names <- names(h_f$weights)
    v_mat <- matrix(0, nrow = nrow(df_va), ncol = length(m_names))
    for (j in seq_along(m_names)) {
      v_mat[, j] <- as.numeric(df_va[[m_names[j]]] >= y_f$thresholds[[m_names[j]]])
    }
    sc_va <- as.vector(v_mat %*% h_f$weights)
    oof_score_h[va_idx] <- sc_va
    oof_pred_h[va_idx]  <- ifelse(sc_va >= h_f$global_threshold, "Homologo_Valido", "Hit_Espurio")
  }

  y_rows <- list()
  cm_y   <- list()
  for (m in metric_cols) {
    pr_m <- factor(oof_preds_y[[m]], levels = c("Homologo_Valido", "Hit_Espurio"))
    y_rows[[m]] <- compute_classification_metrics(
      pred = pr_m,
      obs = obs_fac,
      positive_class = "Homologo_Valido",
      model_name = paste0("Youden_", m),
      score = df[[m]]
    )
    cm_y[[m]] <- table(Prediccion = pr_m, Referencia = obs_fac)
  }

  pr_h <- factor(oof_pred_h, levels = c("Homologo_Valido", "Hit_Espurio"))
  h_row <- compute_classification_metrics(
    pred = pr_h,
    obs = obs_fac,
    positive_class = "Homologo_Valido",
    model_name = "Weighted_Heuristic",
    score = oof_score_h
  )
  cm_h <- table(Prediccion = pr_h, Referencia = obs_fac)

  oof_votes_df <- as.data.frame(oof_preds_y, stringsAsFactors = FALSE)
  colnames(oof_votes_df) <- paste0("Youden_", metric_cols)
  oof_votes_df$Weighted_Heuristic <- oof_pred_h

  list(
    youden_benchmark = dplyr::bind_rows(y_rows),
    heuristic_benchmark = h_row,
    cm_youden = cm_y,
    cm_heuristic = cm_h,
    oof_votes = oof_votes_df,
    oof_heuristic_scores = oof_score_h,
    fold_thresholds = do.call(rbind, fold_thrs)
  )
}

# Probabilidades calibradas de la clase positiva ('Homologo_Valido' o 'TP' heredado)
# alineando el nivel que caretEnsemble::makePredObsMatrix() entrega al meta-modelo GLM.
predict_stacking_probs <- function(ens_stack, newdata) {
  stopifnot(inherits(ens_stack, "caretStack"))
  base_mods  <- ens_stack$models
  pred_names <- names(base_mods)
  x_df       <- as.data.frame(newdata)

  ens_levs <- ens_stack$ens_model$levels
  if (is.null(ens_levs) || length(ens_levs) < 2L) {
    ens_levs <- c("Homologo_Valido", "Hit_Espurio")
  }
  pos_level <- ens_levs[1]
  neg_level <- ens_levs[2]

  td <- ens_stack$ens_model$trainingData
  td_preds <- if (!is.null(td)) setdiff(colnames(td), ".outcome") else character(0)
  col_keys <- if (length(td_preds) == length(pred_names) && all(make.names(pred_names) %in% td_preds)) {
    make.names(pred_names)
  } else {
    pred_names
  }

  input_level <- neg_level
  if (!is.null(td) && ".outcome" %in% colnames(td) && all(col_keys %in% colnames(td))) {
    m1 <- col_keys[1]
    mean_pos <- mean(td[[m1]][td$.outcome == pos_level], na.rm = TRUE)
    mean_neg <- mean(td[[m1]][td$.outcome == neg_level], na.rm = TRUE)
    if (!is.na(mean_pos) && !is.na(mean_neg)) {
      input_level <- if (mean_pos < mean_neg) neg_level else pos_level
    }
  } else if (length(base_mods) > 0 && length(base_mods[[1]]$levels) >= 2L) {
    input_level <- base_mods[[1]]$levels[2]
  }

  prob_base <- lapply(base_mods, function(bm) {
    pr <- stats::predict(bm, newdata = x_df, type = "prob")
    col_use <- if (input_level %in% colnames(pr)) input_level else colnames(pr)[ncol(pr)]
    as.numeric(pr[[col_use]])
  })
  df_prob_base <- as.data.frame(prob_base, stringsAsFactors = FALSE)
  colnames(df_prob_base) <- col_keys

  meta_probs <- stats::predict(ens_stack$ens_model, newdata = df_prob_base, type = "prob")
  col_pos <- if (pos_level %in% colnames(meta_probs)) pos_level else colnames(meta_probs)[1]
  as.numeric(meta_probs[[col_pos]])
}

consolidar_consenso <- function(df_predictions, model_cols, min_votes = 4) {
  stopifnot(is.data.frame(df_predictions))
  stopifnot(all(model_cols %in% colnames(df_predictions)))

  n_models <- length(model_cols)
  votos_mat <- matrix(
    vapply(model_cols, function(col) as.numeric(.is_positive_class(df_predictions[[col]])), numeric(nrow(df_predictions))),
    nrow = nrow(df_predictions),
    ncol = n_models
  )
  votos_totales <- rowSums(votos_mat, na.rm = TRUE)

  df_predictions$Votos_Homologo <- as.integer(votos_totales)
  df_predictions$Proporcion_Acuerdo <- round(votos_totales / max(1L, n_models), 3)
  df_predictions$Veredicto_Consenso <- dplyr::if_else(
    votos_totales >= min_votes,
    "Homologo_Valido",
    "Hit_Espurio"
  )

  df_predictions
}

compute_spearman_collinearity <- function(df,
                                          metric_cols = c("pct_recovered", "pct_identity", "score", "wscore")) {
  stopifnot(is.data.frame(df))
  cols <- intersect(metric_cols, colnames(df))
  stopifnot(length(cols) >= 2L)

  mat_num <- as.data.frame(lapply(df[, cols, drop = FALSE], function(v) as.numeric(as.character(v))))
  k <- length(cols)
  cor_mat <- diag(1.0, nrow = k, ncol = k)
  p_mat   <- matrix(0.0, nrow = k, ncol = k)
  dimnames(cor_mat) <- list(cols, cols)
  dimnames(p_mat)   <- list(cols, cols)

  pair_rows <- list()
  idx <- 0L
  for (i in seq_len(k - 1L)) {
    for (j in seq.int(i + 1L, k)) {
      v1 <- mat_num[[i]]
      v2 <- mat_num[[j]]
      ok <- !is.na(v1) & !is.na(v2)
      n_ok <- sum(ok)
      rho_ij <- NA_real_
      pval_ij <- NA_real_
      if (n_ok >= 3L && stats::sd(v1[ok]) > 0 && stats::sd(v2[ok]) > 0) {
        ct <- suppressWarnings(stats::cor.test(v1[ok], v2[ok], method = "spearman", exact = FALSE))
        rho_ij <- as.numeric(ct$estimate)
        pval_ij <- as.numeric(ct$p.value)
      }
      cor_mat[i, j] <- cor_mat[j, i] <- rho_ij
      p_mat[i, j]   <- p_mat[j, i]   <- pval_ij

      abs_r <- abs(rho_ij)
      nivel <- if (is.na(abs_r)) {
        "Sin varianza"
      } else if (abs_r >= 0.85) {
        "Alta (|rho| >= 0.85)"
      } else if (abs_r >= 0.60) {
        "Moderada (0.60 <= |rho| < 0.85)"
      } else {
        "Baja (|rho| < 0.60)"
      }

      idx <- idx + 1L
      pair_rows[[idx]] <- data.frame(
        Variable_1 = cols[i],
        Variable_2 = cols[j],
        N_Pares = as.integer(n_ok),
        Spearman_Rho = rho_ij,
        P_Valor = pval_ij,
        Colinealidad = nivel,
        stringsAsFactors = FALSE
      )
    }
  }

  pairs_df <- dplyr::bind_rows(pair_rows) %>%
    dplyr::arrange(dplyr::desc(abs(Spearman_Rho)))

  list(
    cor_matrix = cor_mat,
    p_matrix = p_mat,
    pairs = pairs_df
  )
}

compute_quadratic_weighted_kappa <- function(pred_copies, real_copies) {
  stopifnot(length(pred_copies) == length(real_copies))
  ok <- !is.na(pred_copies) & !is.na(real_copies)
  p_vec <- as.integer(round(as.numeric(pred_copies[ok])))
  r_vec <- as.integer(round(as.numeric(real_copies[ok])))
  n <- length(p_vec)
  if (n == 0L) return(NA_real_)

  min_k <- min(c(0L, p_vec, r_vec))
  max_k <- max(c(1L, p_vec, r_vec))
  states <- seq.int(min_k, max_k)
  m <- length(states)
  if (m <= 1L) return(NA_real_)

  p_fac <- factor(p_vec, levels = states)
  r_fac <- factor(r_vec, levels = states)
  obs_mat <- as.matrix(table(r_fac, p_fac)) / n

  r_marg <- rowSums(obs_mat)
  p_marg <- colSums(obs_mat)
  exp_mat <- outer(r_marg, p_marg)

  span <- as.numeric(max_k - min_k)
  w_mat <- outer(states, states, function(a, b) ((as.numeric(a) - as.numeric(b))^2) / (span^2))

  num <- sum(w_mat * obs_mat)
  den <- sum(w_mat * exp_mat)
  if (den <= 0) {
    return(if (num == 0) 1.0 else NA_real_)
  }
  1.0 - (num / den)
}

extract_reference_cnv <- function(df,
                                  sample_col = "Sample",
                                  locus_col = "Locus_Ortogrupo",
                                  class_col = "Validacion_Espacial") {
  stopifnot(is.data.frame(df))
  stopifnot(class_col %in% colnames(df))

  s_col <- if (sample_col %in% colnames(df)) {
    sample_col
  } else if ("sample_name" %in% colnames(df)) {
    "sample_name"
  } else {
    NULL
  }
  l_col <- if (locus_col %in% colnames(df)) {
    locus_col
  } else if ("locus" %in% colnames(df)) {
    "locus"
  } else if ("OG_Limpio" %in% colnames(df)) {
    "OG_Limpio"
  } else {
    stop("[ERROR] No se encontr\u00f3 columna de ortogrupo/locus en extract_reference_cnv().", call. = FALSE)
  }

  df_work <- df
  if ("marker_type" %in% colnames(df_work)) {
    df_work <- df_work %>% dplyr::filter(marker_type == "NUC")
  }
  df_work$.Sample_Tmp <- if (!is.null(s_col)) as.character(df_work[[s_col]]) else "Sample_1"
  df_work$.Locus_Tmp  <- as.character(df_work[[l_col]])

  df_work %>%
    dplyr::filter(!is.na(.Locus_Tmp) & nzchar(.Locus_Tmp)) %>%
    dplyr::group_by(Sample = .Sample_Tmp, Locus_Ortogrupo = .Locus_Tmp) %>%
    dplyr::summarise(
      CNV_Real = as.integer(sum(.is_positive_class(.data[[class_col]]), na.rm = TRUE)),
      .groups = "drop"
    )
}

evaluate_cnv_concordance <- function(df_consenso,
                                     cov_threshold = 50.0,
                                     sample_col = "Sample",
                                     locus_col = "Locus_Ortogrupo",
                                     verdict_col = "Veredicto_Consenso",
                                     true_cnv_df = NULL) {
  stopifnot(is.data.frame(df_consenso))

  df_work <- df_consenso
  if (!sample_col %in% colnames(df_work)) {
    df_work[[sample_col]] <- if ("sample_name" %in% colnames(df_work)) as.character(df_work$sample_name) else "Sample_1"
  }
  if (!locus_col %in% colnames(df_work)) {
    df_work[[locus_col]] <- if ("locus" %in% colnames(df_work)) as.character(df_work$locus) else as.character(df_work$OG_Limpio)
  }

  ref_df <- if (!is.null(true_cnv_df)) {
    stopifnot(all(c("Sample", "Locus_Ortogrupo", "CNV_Real") %in% colnames(true_cnv_df)))
    true_cnv_df %>%
      dplyr::transmute(
        Sample = as.character(Sample),
        Locus_Ortogrupo = as.character(Locus_Ortogrupo),
        CNV_Real = as.integer(CNV_Real)
      )
  } else if ("Validacion_Espacial" %in% colnames(df_work)) {
    extract_reference_cnv(df_work, sample_col = sample_col, locus_col = locus_col, class_col = "Validacion_Espacial")
  } else {
    stop("[ERROR] evaluate_cnv_concordance() requiere 'Validacion_Espacial' en df_consenso o 'true_cnv_df'.", call. = FALSE)
  }

  cnv_res <- extract_cnv_matrix(
    df = df_work,
    sample_col = sample_col,
    locus_col = locus_col,
    cov_threshold = cov_threshold,
    verdict_col = verdict_col
  )

  pred_counts <- if (nrow(cnv_res$functional_genes) > 0) {
    cnv_res$functional_genes %>%
      dplyr::group_by(
        Sample = as.character(.data[[sample_col]]),
        Locus_Ortogrupo = as.character(.data[[locus_col]])
      ) %>%
      dplyr::summarise(CNV_Estimado = as.integer(dplyr::n()), .groups = "drop")
  } else {
    data.frame(Sample = character(0), Locus_Ortogrupo = character(0), CNV_Estimado = integer(0), stringsAsFactors = FALSE)
  }

  universe <- dplyr::bind_rows(
    ref_df %>% dplyr::select(Sample, Locus_Ortogrupo),
    df_work %>% dplyr::transmute(Sample = as.character(.data[[sample_col]]), Locus_Ortogrupo = as.character(.data[[locus_col]]))
  ) %>%
    dplyr::filter(!is.na(Locus_Ortogrupo) & nzchar(Locus_Ortogrupo)) %>%
    dplyr::distinct()

  pairs_df <- universe %>%
    dplyr::left_join(ref_df, by = c("Sample", "Locus_Ortogrupo")) %>%
    dplyr::left_join(pred_counts, by = c("Sample", "Locus_Ortogrupo")) %>%
    dplyr::filter(!is.na(CNV_Real)) %>%
    dplyr::mutate(
      CNV_Estimado = tidyr::replace_na(as.integer(CNV_Estimado), 0L),
      Diferencia = as.integer(CNV_Estimado - CNV_Real),
      Concordante = (CNV_Estimado == CNV_Real)
    ) %>%
    dplyr::arrange(Sample, Locus_Ortogrupo)

  n_og <- nrow(pairs_df)
  if (n_og == 0L) {
    return(list(summary = data.frame(), pairs = pairs_df))
  }

  diff_vec <- as.numeric(pairs_df$CNV_Estimado - pairs_df$CNV_Real)
  rmse_val <- sqrt(mean(diff_vec^2))
  mae_val  <- mean(abs(diff_vec))
  bias_val <- mean(diff_vec)
  exact_rate <- mean(pairs_df$Concordante)

  rho_val <- NA_real_
  rho_p   <- NA_real_
  if (n_og >= 3L && stats::sd(pairs_df$CNV_Estimado) > 0 && stats::sd(pairs_df$CNV_Real) > 0) {
    ct <- suppressWarnings(stats::cor.test(pairs_df$CNV_Estimado, pairs_df$CNV_Real, method = "spearman", exact = FALSE))
    rho_val <- as.numeric(ct$estimate)
    rho_p   <- as.numeric(ct$p.value)
  }
  kw_val <- compute_quadratic_weighted_kappa(pairs_df$CNV_Estimado, pairs_df$CNV_Real)

  summary_df <- data.frame(
    Umbral_Cobertura = as.numeric(cov_threshold),
    N_Ortogrupos = as.integer(n_og),
    Copias_Reales = as.integer(sum(pairs_df$CNV_Real)),
    Copias_Estimadas = as.integer(sum(pairs_df$CNV_Estimado)),
    Concordancia_Exacta = exact_rate,
    Spearman_Rho = rho_val,
    Spearman_P_Valor = rho_p,
    Kappa_Cuadratico = kw_val,
    RMSE = rmse_val,
    MAE = mae_val,
    Sesgo_Medio = bias_val,
    stringsAsFactors = FALSE
  )

  list(summary = summary_df, pairs = pairs_df)
}

# Barrido del umbral --cov_threshold (30% a 95% por defecto) para calibrar tanto la zona
# de fragmentación (30%-80%) como el codo superior (>80%) donde el filtro comienza a
# descartar copias secundarias válidas. Con include_unfiltered = TRUE añade el contraste
# directo frente a secuencias sin filtro ML.
evaluate_cnv_threshold_sensitivity <- function(df_consenso,
                                               thresholds = seq(30, 95, by = 5),
                                               sample_col = "Sample",
                                               locus_col = "Locus_Ortogrupo",
                                               verdict_col = "Veredicto_Consenso",
                                               true_cnv_df = NULL,
                                               include_unfiltered = FALSE) {
  stopifnot(is.data.frame(df_consenso))
  df_work <- df_consenso
  if (!sample_col %in% colnames(df_work)) {
    df_work[[sample_col]] <- if ("sample_name" %in% colnames(df_work)) as.character(df_work$sample_name) else "Sample_1"
  }
  if (!locus_col %in% colnames(df_work)) {
    df_work[[locus_col]] <- if ("locus" %in% colnames(df_work)) as.character(df_work$locus) else as.character(df_work$OG_Limpio)
  }

  has_gt <- !is.null(true_cnv_df) || ("Validacion_Espacial" %in% colnames(df_work) &&
    length(unique(stats::na.omit(df_work$Validacion_Espacial))) >= 1L)

  eval_regime <- function(v_col, regime_label) {
    rows <- lapply(thresholds, function(thr) {
      cnv_r <- extract_cnv_matrix(
        df = df_work,
        sample_col = sample_col,
        locus_col = locus_col,
        cov_threshold = thr,
        verdict_col = v_col
      )
      ann <- cnv_r$cnv_annotated
      n_prin <- sum(ann$Clasificacion_Copia == "Copia_Principal", na.rm = TRUE)
      n_hom  <- sum(ann$Clasificacion_Copia == "Homologo_Confirmado", na.rm = TRUE)
      n_noc  <- sum(ann$Clasificacion_Copia == "No_Contado", na.rm = TRUE)

      sec_cov <- as.numeric(ann$pct_recovered[ann$Clasificacion_Copia != "Copia_Principal"])
      min_sec <- if (length(sec_cov) > 0L) min(sec_cov, na.rm = TRUE) else NA_real_

      n_multicopy <- if (nrow(cnv_r$functional_genes) > 0) {
        cnv_r$functional_genes %>%
          dplyr::count(.data[[sample_col]], .data[[locus_col]], name = "k") %>%
          dplyr::filter(k >= 2L) %>%
          nrow()
      } else {
        0L
      }

      base_row <- data.frame(
        Regimen = regime_label,
        Umbral_Cobertura = as.numeric(thr),
        Copias_Totales_Estimadas = as.integer(n_prin + n_hom),
        Copias_Principales = as.integer(n_prin),
        Homologos_Confirmados = as.integer(n_hom),
        Fragmentos_No_Contados = as.integer(n_noc),
        Pares_Multicopia = as.integer(n_multicopy),
        Min_Cob_Secundaria = min_sec,
        stringsAsFactors = FALSE
      )

      if (has_gt) {
        conc <- evaluate_cnv_concordance(
          df_consenso = df_work,
          cov_threshold = thr,
          sample_col = sample_col,
          locus_col = locus_col,
          verdict_col = v_col,
          true_cnv_df = true_cnv_df
        )$summary
        if (nrow(conc) > 0L) {
          base_row <- cbind(
            base_row,
            conc[, c("N_Ortogrupos", "Copias_Reales", "Concordancia_Exacta",
                     "Spearman_Rho", "Spearman_P_Valor", "Kappa_Cuadratico", "RMSE", "MAE", "Sesgo_Medio"), drop = FALSE]
          )
        }
      }
      base_row
    })
    dplyr::bind_rows(rows)
  }

  out <- eval_regime(verdict_col, "Consenso_7_Modelos")
  if (isTRUE(include_unfiltered) && !is.null(verdict_col) && nzchar(verdict_col) && verdict_col %in% colnames(df_work)) {
    out <- dplyr::bind_rows(out, eval_regime("", "Sin_Filtro_ML"))
  } else {
    out$Regimen <- NULL
  }
  out
}

evaluate_species_transferability <- function(df_sp,
                                             models_list,
                                             youden_thresholds = NULL,
                                             heuristic_model = NULL,
                                             predictors = c("pct_recovered", "pct_identity", "score", "wscore"),
                                             ml_voters = c("ElasticNet", "NaiveBayes", "SVM_Polinomial", "Red_Neuronal"),
                                             min_votes = 4L) {
  stopifnot(is.data.frame(df_sp))
  pred_cols <- intersect(predictors, colnames(df_sp))
  stopifnot(length(pred_cols) > 0L, "Validacion_Espacial" %in% colnames(df_sp))

  models_list <- normalize_model_names(models_list)

  df_clean <- df_sp %>%
    dplyr::filter(!is.na(Validacion_Espacial)) %>%
    dplyr::mutate(
      Sample = if ("sample_name" %in% colnames(.)) as.character(sample_name) else "Sample_1",
      Locus_Ortogrupo = if ("locus" %in% colnames(.)) {
        dplyr::coalesce(as.character(locus), if ("OG_Limpio" %in% colnames(.)) as.character(OG_Limpio) else NA_character_)
      } else if ("OG_Limpio" %in% colnames(.)) {
        as.character(OG_Limpio)
      } else {
        as.character(ref_name)
      },
      Clase_Real = factor(
        dplyr::if_else(.is_positive_class(Validacion_Espacial), "Homologo_Valido", "Hit_Espurio"),
        levels = c("Homologo_Valido", "Hit_Espurio")
      ),
      dplyr::across(dplyr::all_of(pred_cols), ~ as.numeric(as.character(.x)))
    ) %>%
    dplyr::filter(stats::complete.cases(dplyr::select(., dplyr::all_of(pred_cols)))) %>%
    as.data.frame()

  x_new <- df_clean[, pred_cols, drop = FALSE]
  y_obs <- df_clean$Clase_Real

  rows   <- list()
  cms    <- list()
  scores <- list()
  preds  <- list()

  if (!is.null(youden_thresholds)) {
    for (y_var in names(youden_thresholds)) {
      if (y_var %in% colnames(x_new)) {
        m_label <- paste0("Youden_", y_var)
        thr_val <- as.numeric(youden_thresholds[[y_var]])
        pred_y  <- factor(ifelse(x_new[[y_var]] >= thr_val, "Homologo_Valido", "Hit_Espurio"), levels = c("Homologo_Valido", "Hit_Espurio"))
        rows[[m_label]] <- compute_classification_metrics(
          pred = pred_y, obs = y_obs, score = x_new[[y_var]], positive_class = "Homologo_Valido", model_name = m_label
        )
        cms[[m_label]]    <- table(Prediccion = pred_y, Referencia = y_obs)
        scores[[m_label]] <- as.numeric(x_new[[y_var]])
        preds[[m_label]]  <- pred_y
      }
    }
  }

  if (!is.null(heuristic_model) && !is.null(youden_thresholds)) {
    m_names <- names(heuristic_model$weights)
    v_mat <- matrix(0, nrow = nrow(x_new), ncol = length(m_names))
    for (j in seq_along(m_names)) {
      v_mat[, j] <- as.numeric(x_new[[m_names[j]]] >= youden_thresholds[[m_names[j]]])
    }
    scores_h <- as.vector(v_mat %*% heuristic_model$weights)
    pred_h <- predict_weighted_heuristic(
      df_predictors = x_new,
      thresholds = youden_thresholds,
      weights = heuristic_model$weights,
      global_threshold = heuristic_model$global_threshold
    )
    rows[["Weighted_Heuristic"]] <- compute_classification_metrics(
      pred = pred_h, obs = y_obs, score = scores_h, positive_class = "Homologo_Valido", model_name = "Weighted_Heuristic"
    )
    cms[["Weighted_Heuristic"]]    <- table(Prediccion = pred_h, Referencia = y_obs)
    scores[["Weighted_Heuristic"]] <- scores_h
    preds[["Weighted_Heuristic"]]  <- pred_h
  }

  if (!is.null(models_list) && length(models_list) > 0) {
    for (m_name in names(models_list)) {
      mod_obj <- models_list[[m_name]]
      if (inherits(mod_obj, "caretStack")) {
        tryCatch({
          probs_s <- predict_stacking_probs(mod_obj, newdata = x_new)
          preds_s <- factor(ifelse(probs_s >= 0.5, "Homologo_Valido", "Hit_Espurio"), levels = c("Homologo_Valido", "Hit_Espurio"))
          rows[[m_name]] <- compute_classification_metrics(
            pred = preds_s, obs = y_obs, score = probs_s, positive_class = "Homologo_Valido", model_name = m_name
          )
          cms[[m_name]]    <- table(Prediccion = preds_s, Referencia = y_obs)
          scores[[m_name]] <- probs_s
          preds[[m_name]]  <- preds_s
        }, error = function(e) {})
      } else {
        tryCatch({
          pred_c <- stats::predict(mod_obj, newdata = x_new)
          pred_c <- factor(ifelse(.is_positive_class(pred_c), "Homologo_Valido", "Hit_Espurio"), levels = c("Homologo_Valido", "Hit_Espurio"))
          prob_c <- tryCatch({
            pr_mat <- stats::predict(mod_obj, newdata = x_new, type = "prob")
            col_p <- intersect(c("Homologo_Valido", "TP", "TRUE_POSITIVE"), colnames(pr_mat))[1]
            if (!is.na(col_p)) as.numeric(pr_mat[[col_p]]) else as.numeric(pr_mat[[1]])
          }, error = function(e) NULL)
          rows[[m_name]] <- compute_classification_metrics(
            pred = pred_c, obs = y_obs, score = prob_c, positive_class = "Homologo_Valido", model_name = m_name
          )
          cms[[m_name]]    <- table(Prediccion = pred_c, Referencia = y_obs)
          scores[[m_name]] <- prob_c
          preds[[m_name]]  <- pred_c
        }, error = function(e) {})
      }
    }
  }

  voter_candidates <- c(ml_voters, "Youden_pct_recovered", "Youden_pct_identity", "Weighted_Heuristic")
  avail_voters <- intersect(voter_candidates, names(preds))
  df_consensus <- df_clean

  if (length(avail_voters) >= 5L) {
    for (vn in avail_voters) {
      df_consensus[[paste0("Voto_", vn)]] <- as.character(preds[[vn]])
    }
    vote_cols <- paste0("Voto_", avail_voters)
    eff_min_votes <- min(as.integer(min_votes), length(vote_cols))
    df_consensus <- consolidar_consenso(df_consensus, model_cols = vote_cols, min_votes = eff_min_votes)
    pred_cons <- factor(
      ifelse(df_consensus$Veredicto_Consenso == "Homologo_Valido", "Homologo_Valido", "Hit_Espurio"),
      levels = c("Homologo_Valido", "Hit_Espurio")
    )
    rows[["Consenso_7_Modelos"]] <- compute_classification_metrics(
      pred = pred_cons,
      obs = y_obs,
      score = df_consensus$Votos_Homologo / length(avail_voters),
      positive_class = "Homologo_Valido",
      model_name = "Consenso_7_Modelos"
    )
    cms[["Consenso_7_Modelos"]]    <- table(Prediccion = pred_cons, Referencia = y_obs)
    scores[["Consenso_7_Modelos"]] <- as.numeric(df_consensus$Votos_Homologo)
    preds[["Consenso_7_Modelos"]]  <- pred_cons
  }

  df_bench <- dplyr::bind_rows(rows) %>%
    dplyr::filter(!is.na(Modelo) & nzchar(as.character(Modelo))) %>%
    dplyr::distinct(Modelo, .keep_all = TRUE) %>%
    dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score))

  cms <- cms[intersect(df_bench$Modelo, names(cms))]

  list(
    df_clean = df_clean,
    df_consensus = df_consensus,
    benchmark = df_bench,
    cms = cms,
    scores = scores,
    preds = preds
  )
}
