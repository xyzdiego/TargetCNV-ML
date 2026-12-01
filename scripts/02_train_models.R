#!/usr/bin/env Rscript

# Entrenamiento supervisado con validación cruzada agrupada por ortogrupo (OG_ID),
# evaluación estrictamente fuera de muestra (OOF) de Youden, heurístico, 18 clasificadores,
# Stacking GLM simétrico y Consenso de 7 Modelos, más explicabilidad KernelSHAP.

t_start <- Sys.time()

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(caret)
  library(pROC)
})

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
project_root <- if (length(file_arg) > 0) {
  sd <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
  if (basename(sd) == "scripts") dirname(sd) else sd
} else {
  getwd()
}
source(file.path(project_root, "R", "model_specs.R"))
source(file.path(project_root, "R", "model_evaluation.R"))
source(file.path(project_root, "R", "data_processing.R"))
source(file.path(project_root, "R", "plotting.R"))
source(file.path(project_root, "R", "report_helpers.R"))

option_list <- list(
  make_option(
    c("-d", "--data"),
    type = "character",
    default = file.path(project_root, "data", "data_prepared.rds"),
    help = "Ruta al archivo de datos preparados (.rds o .tsv) [Obligatorio]",
    metavar = "FILE"
  ),
  make_option(
    c("-m", "--out_models"),
    type = "character",
    default = file.path(project_root, "models"),
    help = "Directorio de destino para los modelos serializados (.rds) [Por defecto: models/]",
    metavar = "DIR"
  ),
  make_option(
    c("-k", "--cv_folds"),
    type = "integer",
    default = 5L,
    help = "Número de pliegues (folds) para validación cruzada agrupada por OG_ID [Por defecto: 5]",
    metavar = "INT"
  ),
  make_option(
    c("-s", "--sampling"),
    type = "character",
    default = "down",
    help = "Remuestreo interno por pliegue para el escenario balanceado: 'down', 'up' o 'none' [Por defecto: down]",
    metavar = "STR"
  ),
  make_option(
    c("--seed"),
    type = "integer",
    default = 1234L,
    help = "Semilla maestra para particiones agrupadas y semillas de caret [Por defecto: 1234]",
    metavar = "INT"
  ),
  make_option(
    c("-c", "--cores"),
    type = "integer",
    default = max(1L, parallel::detectCores() - 1L),
    help = "Número de hilos para entrenamiento paralelo [Por defecto: cores - 1]",
    metavar = "INT"
  ),
  make_option(
    c("--include_hit"),
    action = "store_true",
    default = FALSE,
    help = "Incluir el índice ordinal 'hit' de CAPTUS como predictor continuo adicional"
  ),
  make_option(
    c("--extended_tournament"),
    action = "store_true",
    default = TRUE,
    help = "Ejecutar la comparación completa de 18 clasificadores supervisados [Por defecto: TRUE]"
  ),
  make_option(
    c("--fast_tournament"),
    action = "store_false",
    dest = "extended_tournament",
    help = "Entrenar únicamente los 5 clasificadores base rápidos (ElasticNet, NaiveBayes, SVM_Polinomial, Red_Neuronal, LDA)"
  ),
  make_option(
    c("--train_stacking"),
    action = "store_true",
    default = TRUE,
    help = "Entrenar meta-modelo GLM Stacking (caretEnsemble) sobre los dos mejores clasificadores base [Por defecto: TRUE]"
  ),
  make_option(
    c("--no_stacking"),
    action = "store_false",
    dest = "train_stacking",
    help = "Omitir el entrenamiento del meta-modelo GLM Stacking"
  ),
  make_option(
    c("--clean_models"),
    action = "store_true",
    default = FALSE,
    help = "Eliminar archivos .rds/.tsv previos en --out_models antes de guardar la corrida actual [Por defecto: FALSE]"
  ),
  make_option(
    c("--render_report"),
    action = "store_true",
    default = TRUE,
    help = "Compilar el reporte HTML de entrenamiento (training_report.qmd) en modo de solo lectura [Por defecto: TRUE]"
  ),
  make_option(
    c("--no_render_report"),
    action = "store_false",
    dest = "render_report",
    help = "Omitir la compilación del reporte HTML"
  ),
  make_option(
    c("-r", "--report_file"),
    type = "character",
    default = file.path(project_root, "reports", "reporte_entrenamiento.html"),
    help = "Ruta del reporte HTML de salida [Por defecto: reports/reporte_entrenamiento.html]",
    metavar = "FILE"
  ),
  make_option(
    c("--sources"),
    type = "character",
    default = "",
    help = "Ruta opcional al archivo TSV con citas de fuentes genómicas y de homología",
    metavar = "FILE"
  )
)

opt_parser <- OptionParser(
  usage = "Uso: %prog [opciones]",
  option_list = option_list,
  description = "Evalúa colinealidad de Spearman, ejecuta validación cruzada agrupada por ortogrupo (OG_ID), compara todos los métodos estrictamente fuera de muestra (OOF) y compila el reporte HTML."
)

opt <- parse_args(opt_parser)

if (is.null(opt$data) || !file.exists(opt$data)) {
  tsv_fallback <- sub("\\.rds$", ".tsv", opt$data)
  if (file.exists(tsv_fallback)) {
    opt$data <- tsv_fallback
  } else {
    print_help(opt_parser)
    stop(sprintf("[ERROR] No se encontró el archivo de datos preparados: %s", opt$data), call. = FALSE)
  }
}

if (!dir.exists(opt$out_models)) {
  dir.create(opt$out_models, recursive = TRUE, showWarnings = FALSE)
}

if (!opt$sampling %in% c("down", "up", "none")) {
  stop(sprintf("[ERROR] --sampling debe ser 'down', 'up' o 'none' (recibido: '%s').", opt$sampling), call. = FALSE)
}
if (is.na(opt$cv_folds) || opt$cv_folds < 2L) {
  stop("[ERROR] --cv_folds debe ser un entero >= 2.", call. = FALSE)
}
if (is.na(opt$cores) || opt$cores < 1L) {
  stop("[ERROR] --cores debe ser un entero >= 1.", call. = FALSE)
}

cat("[02_train_models] Entrenamiento supervisado con CV agrupada por OG_ID\n")
cat(sprintf("  datos: %s | salida: %s\n", opt$data, opt$out_models))
cat(sprintf("  cv_folds: %d | sampling: %s | seed: %d | cores: %d\n",
            opt$cv_folds, opt$sampling, opt$seed, opt$cores))
cat(sprintf("  esquema: %s | stacking: %s | reporte: %s\n",
            if (opt$extended_tournament) "completo (18 ML)" else "rápido (5 ML)",
            if (opt$train_stacking) "sí" else "no",
            if (opt$render_report) opt$report_file else "omitido"))

# 1. Carga de datos preparados conservando metadatos de ortogrupo alineados fila a fila
cat("[1/8] Cargando datos preparados...\n")
if (grepl("\\.rds$", opt$data, ignore.case = TRUE)) {
  datos_raw <- readRDS(opt$data)
} else {
  datos_raw <- utils::read.delim(opt$data, stringsAsFactors = FALSE)
}

metricas_base <- c("pct_recovered", "pct_identity", "score", "wscore")
predictores <- if (opt$include_hit && "hit" %in% colnames(datos_raw)) c(metricas_base, "hit") else metricas_base

columnas_faltantes <- setdiff(c("Validacion_Espacial", predictores), colnames(datos_raw))
if (length(columnas_faltantes) > 0) {
  stop(sprintf(
    "[ERROR] El archivo de datos no contiene las columnas requeridas: %s.\nGenere el archivo con scripts/01_prepare_data.R",
    paste(columnas_faltantes, collapse = ", ")
  ), call. = FALSE)
}

df_base <- datos_raw %>%
  dplyr::filter(!is.na(Validacion_Espacial)) %>%
  dplyr::mutate(
    Clase = factor(
      dplyr::if_else(
        Validacion_Espacial %in% c("Homologo_Valido", "Ortologo_Valido", "TRUE_POSITIVE", "TP"),
        "Homologo_Valido",
        "Hit_Espurio"
      ),
      levels = c("Homologo_Valido", "Hit_Espurio")
    ),
    Validacion_Espacial = as.character(Clase),
    Sample = if ("sample_name" %in% colnames(.)) as.character(sample_name) else "Sample_1",
    Locus_Ortogrupo = if ("locus" %in% colnames(.)) {
      dplyr::coalesce(as.character(locus), if ("OG_Limpio" %in% colnames(.)) as.character(OG_Limpio) else NA_character_)
    } else if ("OG_Limpio" %in% colnames(.)) {
      as.character(OG_Limpio)
    } else if ("ref_name" %in% colnames(.)) {
      as.character(ref_name)
    } else {
      paste0("OG_", seq_len(dplyr::n()))
    },
    OG_Grupo = if ("OG_Limpio" %in% colnames(.)) {
      dplyr::coalesce(as.character(OG_Limpio), Locus_Ortogrupo)
    } else {
      Locus_Ortogrupo
    },
    dplyr::across(dplyr::all_of(predictores), ~ as.numeric(as.character(.x)))
  )

keep_ok <- stats::complete.cases(df_base[, c("Clase", predictores), drop = FALSE])
df_base <- as.data.frame(df_base[keep_ok, , drop = FALSE])
df_ml   <- df_base[, c("Clase", predictores), drop = FALSE]
og_groups <- as.character(df_base$OG_Grupo)

cat(sprintf(
  "   -> Secuencias válidas: %d (Homologo_Valido = %d, Hit_Espurio = %d) en %d ortogrupos únicos\n",
  nrow(df_ml),
  sum(df_ml$Clase == "Homologo_Valido"),
  sum(df_ml$Clase == "Hit_Espurio"),
  length(unique(og_groups))
))

if (min(table(df_ml$Clase)) < opt$cv_folds) {
  stop(sprintf(
    "[ERROR] La clase minoritaria tiene %d muestras (< %d folds). Se requieren suficientes registros de ambas clases.\n",
    min(table(df_ml$Clase)), opt$cv_folds
  ), call. = FALSE)
}

# Partición compartida de validación cruzada agrupada por OG_ID (sin fugas inter-pliegue)
cv_grouping_mode <- "grouped_OG_ID"
if (length(unique(og_groups)) >= opt$cv_folds) {
  shared_folds <- create_grouped_cv_folds(
    groups = og_groups,
    y = df_ml$Clase,
    k = opt$cv_folds,
    seed = opt$seed
  )
  max_og_overlap <- max(vapply(seq_along(shared_folds$index), function(f) {
    length(intersect(og_groups[shared_folds$index[[f]]], og_groups[shared_folds$indexOut[[f]]]))
  }, integer(1)))
  cat(sprintf(
    "   -> Partición CV agrupada por OG_ID (%d folds): solapamiento máximo de OGs entre train y validación = %d\n",
    opt$cv_folds, max_og_overlap
  ))
} else {
  cv_grouping_mode <- "stratified_row_fallback"
  shared_folds <- withr::with_seed(as.integer(opt$seed), {
    idx_in <- caret::createFolds(df_ml$Clase, k = opt$cv_folds, list = TRUE, returnTrain = TRUE)
    list(index = idx_in, indexOut = lapply(idx_in, function(ii) setdiff(seq_len(nrow(df_ml)), ii)))
  })
  cat(sprintf("   -> [AVISO] Menos de %d OGs únicos; usando partición estratificada por fila.\n", opt$cv_folds))
}

# 2. Colinealidad de Spearman entre predictores continuos
cat("[2/8] Evaluando colinealidad de Spearman entre predictores...\n")
spearman_res <- compute_spearman_collinearity(df_ml, metric_cols = predictores)
print(
  spearman_res$pairs %>%
    dplyr::mutate(
      Spearman_Rho = round(Spearman_Rho, 4),
      P_Valor = signif(P_Valor, 3)
    ),
  row.names = FALSE
)

# 3. Umbrales univariados de Youden y heurístico ponderado:
#    - Evaluación comparativa estrictamente fuera de muestra (OOF) sobre shared_folds
#    - Ajuste final sobre toda la muestra donante únicamente para artefactos de inferencia
cat("[3/8] Evaluando Youden univariado y heurístico ponderado estrictamente fuera de muestra (OOF)...\n")
yh_oof <- evaluate_youden_and_heuristic_oof(
  df = df_ml,
  response_col = "Clase",
  metric_cols = metricas_base,
  index = shared_folds$index,
  indexOut = shared_folds$indexOut,
  positive_class = "Homologo_Valido"
)

cat("[4/8] Ajustando umbrales de producción (Youden y heurístico) sobre la especie donante...\n")
youden_eval <- evaluate_youden_predictors(
  df = df_ml,
  response_col = "Clase",
  metric_cols = metricas_base,
  positive_class = "Homologo_Valido"
)
cat("   -> Umbrales operativos de Youden:\n")
print(round(youden_eval$thresholds, 2))

heuristic_res <- optimize_weighted_heuristic(
  df_votes = youden_eval$binary_votes,
  response = df_ml$Clase,
  metric_cols = metricas_base,
  positive_class = "Homologo_Valido"
)
heuristic_obj <- list(
  weights = heuristic_res$weights,
  global_threshold = heuristic_res$global_threshold,
  thresholds = youden_eval$thresholds,
  best_auc = yh_oof$heuristic_benchmark$ROC_AUC[1],
  insample_auc = heuristic_res$best_auc
)
cat("   -> Pesos heurísticos optimizados:\n")
print(heuristic_res$weights)
cat(sprintf(
  "   -> Umbral global: %.2f | OOF ROC-AUC: %.4f (in-sample producción: %.4f)\n",
  heuristic_res$global_threshold, yh_oof$heuristic_benchmark$ROC_AUC[1], heuristic_res$best_auc
))

# Clúster paralelo PSOCK (las semillas explícitas garantizan reproducibilidad)
cl <- NULL
if (opt$cores > 1L) {
  suppressPackageStartupMessages(library(doParallel))
  cl <- parallel::makeCluster(opt$cores)
  doParallel::registerDoParallel(cl)
}

model_specs <- get_model_specs(n_obs = nrow(df_ml), extended = opt$extended_tournament)
x_train <- as.data.frame(df_ml[, predictores, drop = FALSE])
y_train <- df_ml$Clase

extract_oof_predictions <- function(mod_fit, n_obs) {
  pred_cv <- mod_fit$pred
  if (is.null(pred_cv) || nrow(pred_cv) == 0L || !"rowIndex" %in% colnames(pred_cv)) {
    return(NULL)
  }
  pred_ord <- pred_cv[order(pred_cv$rowIndex), , drop = FALSE]
  if (any(duplicated(pred_ord$rowIndex))) {
    # En CV sin repeticiones cada rowIndex es único; por seguridad promediamos si hubiera repeticiones
    pos_col <- intersect(c("Homologo_Valido", "TP"), colnames(pred_ord))[1]
    agg <- pred_ord %>%
      dplyr::group_by(rowIndex) %>%
      dplyr::summarise(
        prob_pos = mean(as.numeric(.data[[pos_col]]), na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::arrange(rowIndex)
    out_vec <- rep(NA_character_, n_obs)
    out_vec[agg$rowIndex] <- ifelse(agg$prob_pos >= 0.5, "Homologo_Valido", "Hit_Espurio")
    return(out_vec)
  }
  out_vec <- rep(NA_character_, n_obs)
  out_vec[pred_ord$rowIndex] <- as.character(pred_ord$pred)
  out_vec
}

build_oof_consensus_result <- function(mods_list, ml_voter_names, oof_yh_votes, df_meta, min_votes = 4L) {
  df_c <- df_meta
  vote_cols <- character()

  for (vn in ml_voter_names) {
    if (vn %in% names(mods_list)) {
      oof_v <- extract_oof_predictions(mods_list[[vn]], n_obs = nrow(df_meta))
      if (!is.null(oof_v) && !any(is.na(oof_v))) {
        col_v <- paste0("Voto_", vn)
        df_c[[col_v]] <- oof_v
        vote_cols <- c(vote_cols, col_v)
      }
    }
  }

  for (yn in c("Youden_pct_recovered", "Youden_pct_identity", "Weighted_Heuristic")) {
    if (yn %in% colnames(oof_yh_votes)) {
      col_v <- paste0("Voto_", yn)
      df_c[[col_v]] <- as.character(oof_yh_votes[[yn]])
      vote_cols <- c(vote_cols, col_v)
    }
  }

  if (length(vote_cols) < 5L) {
    return(NULL)
  }

  eff_min <- min(as.integer(min_votes), length(vote_cols))
  df_c <- consolidar_consenso(df_c, model_cols = vote_cols, min_votes = eff_min)
  pred_cons <- factor(df_c$Veredicto_Consenso, levels = c("Homologo_Valido", "Hit_Espurio"))
  obs_cons  <- factor(df_c$Clase, levels = c("Homologo_Valido", "Hit_Espurio"))

  row_c <- compute_classification_metrics(
    pred = pred_cons,
    obs = obs_cons,
    score = df_c$Votos_Homologo / length(vote_cols),
    positive_class = "Homologo_Valido",
    model_name = "Consenso_7_Modelos"
  )
  cm_c <- table(Prediccion = pred_cons, Referencia = obs_cons)

  list(df_consensus = df_c, benchmark_row = row_c, cm = cm_c, vote_cols = vote_cols)
}

fit_model_spec <- function(spec, x_df, y_vec, ctrl_obj, grp_vec, seed_val) {
  pre_proc <- if (is.null(spec$no_scale) || !spec$no_scale) c("center", "scale") else NULL
  det_ctrl <- build_deterministic_cv_control(
    base_ctrl = ctrl_obj,
    x = x_df,
    y = y_vec,
    method = spec$method,
    tuneGrid = spec$tuneGrid,
    tuneLength = spec$tuneLength,
    preProcess = pre_proc,
    seed = seed_val,
    groups = grp_vec
  )

  args_train <- list(
    x = x_df,
    y = y_vec,
    method = spec$method,
    trControl = det_ctrl$trControl,
    tuneGrid = det_ctrl$tuneGrid,
    metric = "ROC"
  )
  if (!is.null(pre_proc))          args_train$preProcess   <- pre_proc
  if (!is.null(spec$trace))        args_train$trace        <- spec$trace
  if (!is.null(spec$MaxNWts))      args_train$MaxNWts      <- spec$MaxNWts
  if (!is.null(spec$verbose))      args_train$verbose      <- spec$verbose
  if (!is.null(spec$nthread))      args_train$nthread      <- spec$nthread
  if (!is.null(spec$maxit))        args_train$maxit        <- spec$maxit
  if (!is.null(spec$numepochs))    args_train$numepochs    <- spec$numepochs
  if (!is.null(spec$batchsize))    args_train$batchsize    <- spec$batchsize
  if (!is.null(spec$learningrate)) args_train$learningrate <- spec$learningrate
  if (!is.null(spec$momentum))     args_train$momentum     <- spec$momentum

  err_msg <- NULL
  mod_fit <- NULL
  invisible(utils::capture.output({
    mod_fit <- tryCatch({
      withr::with_seed(as.integer(seed_val), {
        suppressWarnings(suppressMessages(do.call(caret::train, args_train)))
      })
    }, error = function(e) {
      err_msg <<- e$message
      NULL
    })
  }, type = "output"))

  list(model = mod_fit, error = err_msg)
}

train_tournament <- function(control_obj, scenario_label) {
  mods <- list()
  rows <- list()
  cms  <- list()

  for (mod_name in names(model_specs)) {
    spec <- model_specs[[mod_name]]
    cat(sprintf("   [%s] Entrenando: %-25s ... ", scenario_label, mod_name))

    fit_res <- fit_model_spec(
      spec = spec,
      x_df = x_train,
      y_vec = y_train,
      ctrl_obj = control_obj,
      grp_vec = og_groups,
      seed_val = opt$seed
    )
    mod_fit <- fit_res$model

    if (is.null(mod_fit) && !is.null(fit_res$error)) {
      cat(sprintf("[OMITIDO: %s]\n", fit_res$error))
    }

    if (!is.null(mod_fit)) {
      mods[[mod_name]] <- mod_fit
      pred_cv <- mod_fit$pred
      if (!is.null(pred_cv) && nrow(pred_cv) > 0) {
        score_pos <- if ("Homologo_Valido" %in% colnames(pred_cv)) pred_cv$Homologo_Valido else NULL
        rows[[mod_name]] <- compute_classification_metrics(
          pred = pred_cv$pred,
          obs = pred_cv$obs,
          score = score_pos,
          positive_class = "Homologo_Valido",
          model_name = mod_name
        )
        cms[[mod_name]] <- table(
          Prediccion = factor(pred_cv$pred, levels = c("Homologo_Valido", "Hit_Espurio")),
          Referencia = factor(pred_cv$obs,  levels = c("Homologo_Valido", "Hit_Espurio"))
        )
      }
      cat("OK\n")
    }
  }

  # Meta-modelo GLM Stacking con selección de top-2 en CV anidada agrupada por OG_ID
  # (el pliegue externo de validación nunca interviene en la selección del par ni en el meta-ajuste)
  if (opt$train_stacking && length(mods) >= 2L && requireNamespace("caretEnsemble", quietly = TRUE)) {
    cat(sprintf("   [%s] Entrenando: %-25s ... ", scenario_label, "Ensamble_Stacking"))
    tryCatch({
      cand_names   <- names(mods)
      nested_probs <- rep(NA_real_, nrow(x_train))
      nested_pairs <- character(length(shared_folds$index))

      for (f in seq_along(shared_folds$index)) {
        tr_idx  <- shared_folds$index[[f]]
        va_idx  <- shared_folds$indexOut[[f]]
        x_tr_f  <- x_train[tr_idx, , drop = FALSE]
        y_tr_f  <- y_train[tr_idx]
        og_tr_f <- og_groups[tr_idx]
        x_va_f  <- x_train[va_idx, , drop = FALSE]

        min_cls_f <- min(table(y_tr_f))
        k_inner   <- max(2L, min(max(3L, opt$cv_folds - 1L), as.integer(min_cls_f)))
        seed_f    <- as.integer(opt$seed) + as.integer(f) * 100L

        if (length(unique(og_tr_f)) >= k_inner) {
          inner_folds <- create_grouped_cv_folds(groups = og_tr_f, y = y_tr_f, k = k_inner, seed = seed_f)
        } else {
          inner_folds <- withr::with_seed(seed_f, {
            idx_in <- caret::createFolds(y_tr_f, k = k_inner, list = TRUE, returnTrain = TRUE)
            list(index = idx_in, indexOut = lapply(idx_in, function(ii) setdiff(seq_along(y_tr_f), ii)))
          })
        }

        inner_ctrl <- caret::trainControl(
          method = "cv",
          number = k_inner,
          index = inner_folds$index,
          indexOut = inner_folds$indexOut,
          classProbs = TRUE,
          summaryFunction = caret::twoClassSummary,
          allowParallel = (opt$cores > 1L),
          savePredictions = "final",
          sampling = control_obj$sampling
        )

        inner_mods <- list()
        inner_rows <- list()
        for (cn in cand_names) {
          fr_in <- fit_model_spec(
            spec = model_specs[[cn]],
            x_df = x_tr_f,
            y_vec = y_tr_f,
            ctrl_obj = inner_ctrl,
            grp_vec = og_tr_f,
            seed_val = seed_f
          )
          if (!is.null(fr_in$model) && !is.null(fr_in$model$pred) && nrow(fr_in$model$pred) > 0L) {
            p_in <- fr_in$model$pred
            sc_in <- if ("Homologo_Valido" %in% colnames(p_in)) p_in$Homologo_Valido else NULL
            if (!is.null(sc_in) && all(is.finite(sc_in)) && stats::sd(sc_in) > 1e-6) {
              inner_mods[[cn]] <- fr_in$model
              inner_rows[[cn]] <- compute_classification_metrics(
                pred = p_in$pred,
                obs = p_in$obs,
                score = sc_in,
                positive_class = "Homologo_Valido",
                model_name = cn
              )
            }
          }
        }

        if (length(inner_mods) >= 2L) {
          inner_rank <- dplyr::bind_rows(inner_rows) %>%
            dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score))
          top2_f <- utils::head(inner_rank$Modelo, 2L)
          nested_pairs[f] <- paste(top2_f, collapse = " + ")

          lista_top_f <- inner_mods[top2_f]
          names(lista_top_f) <- make.names(top2_f)
          class(lista_top_f) <- c("caretList", "list")

          stack_ctrl_f <- caret::trainControl(
            method = "cv",
            number = k_inner,
            index = inner_folds$index,
            indexOut = inner_folds$indexOut,
            savePredictions = "final",
            classProbs = TRUE,
            allowParallel = FALSE,
            summaryFunction = caret::twoClassSummary,
            sampling = control_obj$sampling
          )
          dummy_f <- as.data.frame(matrix(0.5, nrow = nrow(x_tr_f), ncol = length(top2_f)))
          colnames(dummy_f) <- names(lista_top_f)
          det_st_f <- build_deterministic_cv_control(
            base_ctrl = stack_ctrl_f,
            x = dummy_f,
            y = y_tr_f,
            method = "glm",
            tuneLength = 1L,
            seed = seed_f,
            groups = og_tr_f
          )
          ens_f <- withr::with_seed(seed_f, {
            suppressWarnings(suppressMessages(
              caretEnsemble::caretStack(
                lista_top_f,
                method = "glm",
                metric = "ROC",
                trControl = det_st_f$trControl
              )
            ))
          })
          nested_probs[va_idx] <- predict_stacking_probs(ens_f, newdata = x_va_f)
        }
      }

      # Ajuste de producción sobre todos los pliegues externos para inferencia/transferencia
      valid_outer <- vapply(names(mods), function(mn) {
        pm <- mods[[mn]]$pred
        !is.null(pm) && "Homologo_Valido" %in% colnames(pm) &&
          all(is.finite(pm$Homologo_Valido)) && stats::sd(pm$Homologo_Valido) > 1e-6
      }, logical(1))
      bench_tmp  <- dplyr::bind_rows(rows[names(mods)[valid_outer]]) %>%
        dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score))
      top2_names <- utils::head(bench_tmp$Modelo, 2L)
      lista_top  <- mods[top2_names]
      names(lista_top) <- make.names(top2_names)
      class(lista_top) <- c("caretList", "list")

      stack_base_ctrl <- caret::trainControl(
        method = "cv",
        number = opt$cv_folds,
        index = shared_folds$index,
        indexOut = shared_folds$indexOut,
        savePredictions = "final",
        classProbs = TRUE,
        allowParallel = FALSE,
        summaryFunction = caret::twoClassSummary,
        sampling = control_obj$sampling
      )
      dummy_meta_x <- as.data.frame(matrix(0.5, nrow = nrow(x_train), ncol = length(top2_names)))
      colnames(dummy_meta_x) <- names(lista_top)
      det_stack <- build_deterministic_cv_control(
        base_ctrl = stack_base_ctrl,
        x = dummy_meta_x,
        y = y_train,
        method = "glm",
        tuneLength = 1L,
        seed = opt$seed,
        groups = og_groups
      )

      ens_stack <- withr::with_seed(as.integer(opt$seed), {
        suppressWarnings(suppressMessages(
          caretEnsemble::caretStack(
            lista_top,
            method = "glm",
            metric = "ROC",
            trControl = det_stack$trControl
          )
        ))
      })
      attr(ens_stack, "nested_cv_pairs")  <- nested_pairs
      attr(ens_stack, "nested_oof_probs") <- nested_probs
      mods[["Ensamble_Stacking"]] <- ens_stack

      if (all(is.finite(nested_probs))) {
        nested_cls <- factor(
          ifelse(nested_probs >= 0.5, "Homologo_Valido", "Hit_Espurio"),
          levels = c("Homologo_Valido", "Hit_Espurio")
        )
        rows[["Ensamble_Stacking"]] <- compute_classification_metrics(
          pred = nested_cls,
          obs = y_train,
          score = nested_probs,
          positive_class = "Homologo_Valido",
          model_name = "Ensamble_Stacking"
        )
        cms[["Ensamble_Stacking"]] <- table(Prediccion = nested_cls, Referencia = y_train)
        oof_auc <- rows[["Ensamble_Stacking"]]$ROC_AUC[1]
        cat(sprintf(
          "OK (prod: %s | Nested-CV OOF ROC-AUC: %.3f)\n",
          paste(top2_names, collapse = " + "), oof_auc
        ))
        cat(sprintf("      -> Pares seleccionados por pliegue externo: %s\n", paste(nested_pairs, collapse = " | ")))
      } else {
        stop("La evaluación anidada de caretStack produjo probabilidades no finitas.")
      }
    }, error = function(e) {
      cat(sprintf("[OMITIDO: %s]\n", e$message))
    })
  }

  list(models = mods, benchmark = dplyr::bind_rows(rows), cms = cms)
}

# 5A. Escenario Desbalanceado (distribución natural de clases sobre shared_folds)
cat("[5/8] Entrenando clasificadores supervisados (Escenario Desbalanceado)...\n")
fit_control_unbal <- caret::trainControl(
  method = "cv",
  number = opt$cv_folds,
  index = shared_folds$index,
  indexOut = shared_folds$indexOut,
  classProbs = TRUE,
  summaryFunction = caret::twoClassSummary,
  allowParallel = (opt$cores > 1L),
  savePredictions = "final",
  sampling = NULL
)
res_unbal <- train_tournament(fit_control_unbal, "Desbalanceado")

# 5B. Escenario Balanceado (remuestreo dentro de cada pliegue sobre los mismos shared_folds)
cat("[6/8] Entrenando clasificadores supervisados (Escenario Balanceado)...\n")
if (opt$sampling == "none") {
  warning("[02_train_models.R] Se especificó --sampling none: el escenario balanceado se entrenará sin remuestreo.", call. = FALSE)
}
fit_control_bal <- caret::trainControl(
  method = "cv",
  number = opt$cv_folds,
  index = shared_folds$index,
  indexOut = shared_folds$indexOut,
  classProbs = TRUE,
  summaryFunction = caret::twoClassSummary,
  allowParallel = (opt$cores > 1L),
  savePredictions = "final",
  sampling = if (opt$sampling != "none") opt$sampling else NULL
)
res_bal <- train_tournament(fit_control_bal, "Balanceado")

if (opt$cores > 1L && !is.null(cl)) {
  try(parallel::stopCluster(cl), silent = TRUE)
  foreach::registerDoSEQ()
}

# Selección de votantes ML y evaluación OOF del Consenso de 7 Modelos en la especie donante
pref_ml <- intersect(c("ElasticNet", "NaiveBayes", "SVM_Polinomial", "Red_Neuronal"), names(res_bal$models))
if (length(pref_ml) < 4L && nrow(res_bal$benchmark) > 0) {
  ranked_ml <- res_bal$benchmark %>%
    dplyr::filter(Modelo != "Ensamble_Stacking") %>%
    dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score)) %>%
    dplyr::pull(Modelo)
  pref_ml <- unique(c(pref_ml, ranked_ml))[seq_len(min(4L, length(unique(c(pref_ml, ranked_ml)))))]
}

oof_cons_bal   <- build_oof_consensus_result(res_bal$models,   pref_ml, yh_oof$oof_votes, df_base, min_votes = 4L)
oof_cons_unbal <- build_oof_consensus_result(res_unbal$models, pref_ml, yh_oof$oof_votes, df_base, min_votes = 4L)

if (!is.null(oof_cons_bal)) {
  res_bal$benchmark <- dplyr::bind_rows(res_bal$benchmark, oof_cons_bal$benchmark_row)
  res_bal$cms[["Consenso_7_Modelos"]] <- oof_cons_bal$cm
}
if (!is.null(oof_cons_unbal)) {
  res_unbal$benchmark <- dplyr::bind_rows(res_unbal$benchmark, oof_cons_unbal$benchmark_row)
  res_unbal$cms[["Consenso_7_Modelos"]] <- oof_cons_unbal$cm
}

# Consolidar tablas de benchmark completas (100% OOF bajo el mismo esquema CV agrupado por OG_ID)
df_benchmark_bal   <- dplyr::bind_rows(yh_oof$heuristic_benchmark, res_bal$benchmark, yh_oof$youden_benchmark)
df_benchmark_unbal <- dplyr::bind_rows(yh_oof$heuristic_benchmark, res_unbal$benchmark, yh_oof$youden_benchmark)
df_benchmark_all   <- dplyr::bind_rows(
  dplyr::mutate(df_benchmark_bal,   Escenario = "Balanceado",    .before = 1),
  dplyr::mutate(df_benchmark_unbal, Escenario = "Desbalanceado", .before = 1)
)

# Limpieza explícita si se solicita --clean_models; sin fusión silenciosa de modelos antiguos
if (isTRUE(opt$clean_models)) {
  cat(sprintf("   [--clean_models] Eliminando archivos .rds y .tsv previos en %s...\n", opt$out_models))
  old_files <- list.files(opt$out_models, pattern = "\\.(rds|tsv)$", full.names = TRUE)
  if (length(old_files) > 0) unlink(old_files)
}

# Serializar colinealidad, umbrales de producción y consenso OOF del donante
saveRDS(spearman_res, file = file.path(opt$out_models, "spearman_collinearity.rds"))
utils::write.table(
  spearman_res$pairs,
  file = file.path(opt$out_models, "spearman_collinearity.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

saveRDS(youden_eval$thresholds, file = file.path(opt$out_models, "youden_thresholds.rds"))
saveRDS(heuristic_obj,          file = file.path(opt$out_models, "heuristic_model.rds"))
if (!is.null(oof_cons_bal)) {
  saveRDS(oof_cons_bal$df_consensus, file = file.path(opt$out_models, "donor_oof_consensus.rds"))
}

# Serializar contenedores de modelos (siempre sincronizados con esta corrida)
saveRDS(res_bal$models,   file = file.path(opt$out_models, "models_balanced.rds"))
saveRDS(res_bal$models,   file = file.path(opt$out_models, "all_trained_models.rds"))
saveRDS(res_unbal$models, file = file.path(opt$out_models, "models_unbalanced.rds"))

expected_model_files <- character()
for (mod_name in names(res_bal$models)) {
  safe_fn <- gsub("[^a-z0-9_]", "_", tolower(mod_name))
  safe_fn <- gsub("_+", "_", gsub("^_|_$", "", safe_fn))
  mod_file <- sprintf("model_%s.rds", safe_fn)
  expected_model_files <- c(expected_model_files, mod_file)
  saveRDS(res_bal$models[[mod_name]], file = file.path(opt$out_models, mod_file))
}
stale_model_files <- setdiff(
  list.files(opt$out_models, pattern = "^model_.*\\.rds$", full.names = FALSE),
  expected_model_files
)
if (length(stale_model_files) > 0L) {
  unlink(file.path(opt$out_models, stale_model_files))
  cat(sprintf(
    "   -> Depurados %d archivos model_*.rds residuales de corridas previas.\n",
    length(stale_model_files)
  ))
}

# Serializar tablas de benchmark OOF
saveRDS(df_benchmark_bal, file = file.path(opt$out_models, "benchmark_models_balanced.rds"))
saveRDS(df_benchmark_bal, file = file.path(opt$out_models, "benchmark_models.rds"))
utils::write.table(df_benchmark_bal, file = file.path(opt$out_models, "benchmark_models.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(df_benchmark_bal, file = file.path(opt$out_models, "benchmark_models_balanced.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

saveRDS(df_benchmark_unbal, file = file.path(opt$out_models, "benchmark_models_unbalanced.rds"))
utils::write.table(df_benchmark_unbal, file = file.path(opt$out_models, "benchmark_models_unbalanced.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
saveRDS(df_benchmark_all, file = file.path(opt$out_models, "benchmark_models_all.rds"))
utils::write.table(df_benchmark_all, file = file.path(opt$out_models, "benchmark_models_all.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Serializar tabla de Youden (métricas OOF + umbral operativo ajustado en toda la donante)
df_youden_bench <- yh_oof$youden_benchmark
df_youden_bench$Umbral <- sapply(metricas_base, function(v) round(youden_eval$thresholds[[v]], 3))
df_youden_bench$Indice_Youden_J <- df_youden_bench$Sensibilidad + df_youden_bench$Especificidad - 1
saveRDS(df_youden_bench, file = file.path(opt$out_models, "youden_benchmark.rds"))
utils::write.table(df_youden_bench, file = file.path(opt$out_models, "youden_benchmark.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Consolidar matrices de confusión (todas OOF)
confusion_matrices <- list(
  youden     = yh_oof$cm_youden,
  heuristic  = yh_oof$cm_heuristic,
  balanced   = res_bal$cms,
  unbalanced = res_unbal$cms,
  ml         = res_bal$cms
)
saveRDS(confusion_matrices, file = file.path(opt$out_models, "confusion_matrices.rds"))

consensus_spec <- list(
  predictors      = predictores,
  metricas_base   = metricas_base,
  ml_voters       = pref_ml,
  youden_voters   = c("pct_recovered", "pct_identity"),
  n_voters        = length(pref_ml) + 2L + 1L,
  seed            = opt$seed,
  sampling        = opt$sampling,
  cv_folds        = opt$cv_folds,
  cv_grouping     = cv_grouping_mode,
  positive_class  = "Homologo_Valido",
  negative_class  = "Hit_Espurio"
)
saveRDS(consensus_spec, file = file.path(opt$out_models, "consensus_spec.rds"))

# 7. Explicabilidad con KernelSHAP
cat("[7/8] Calculando descomposiciones aditivas SHAP (KernelSHAP)...\n")
if ("ElasticNet" %in% names(res_bal$models) || "ElasticNet" %in% names(res_unbal$models)) {
  suppressPackageStartupMessages({
    library(kernelshap)
    library(shapviz)
  })
  bg_idx <- withr::with_seed(as.integer(opt$seed), sample(seq_len(nrow(x_train)), min(30L, nrow(x_train))))

  if ("ElasticNet" %in% names(res_bal$models)) {
    shap_calc_bal <- tryCatch({
      withr::with_seed(as.integer(opt$seed), {
        kernelshap::kernelshap(
          object = res_bal$models[["ElasticNet"]],
          X = x_train,
          bg_X = x_train[bg_idx, , drop = FALSE],
          pred_fun = function(m, d) stats::predict(m, newdata = d, type = "prob")[, "Homologo_Valido"]
        )
      })
    }, error = function(e) NULL)
    if (!is.null(shap_calc_bal)) {
      shap_obj_bal <- shapviz::shapviz(shap_calc_bal)
      saveRDS(shap_obj_bal, file = file.path(opt$out_models, "shap_values.rds"))
      saveRDS(shap_obj_bal, file = file.path(opt$out_models, "shap_values_balanced.rds"))
      cat("   -> Artefacto SHAP (Balanceado) serializado.\n")
    }
  }

  if ("ElasticNet" %in% names(res_unbal$models)) {
    shap_calc_unbal <- tryCatch({
      withr::with_seed(as.integer(opt$seed), {
        kernelshap::kernelshap(
          object = res_unbal$models[["ElasticNet"]],
          X = x_train,
          bg_X = x_train[bg_idx, , drop = FALSE],
          pred_fun = function(m, d) stats::predict(m, newdata = d, type = "prob")[, "Homologo_Valido"]
        )
      })
    }, error = function(e) NULL)
    if (!is.null(shap_calc_unbal)) {
      shap_obj_unbal <- shapviz::shapviz(shap_calc_unbal)
      saveRDS(shap_obj_unbal, file = file.path(opt$out_models, "shap_values_unbalanced.rds"))
      cat("   -> Artefacto SHAP (Desbalanceado) serializado.\n")
    }
  }
}

# 8. Compilación de reporte Quarto en modo de solo lectura
cat("[8/8] Compilando reporte HTML de entrenamiento con Quarto...\n")
qmd_file <- file.path(project_root, "training_report.qmd")
if (!opt$render_report) {
  cat("   -> Compilación omitida (--no_render_report).\n")
} else if (!file.exists(qmd_file)) {
  cat(sprintf("   -> [AVISO] Compilación omitida: no existe la plantilla %s\n", qmd_file))
} else if (!nzchar(Sys.which("quarto"))) {
  cat("   -> [AVISO] Compilación omitida: 'quarto' no está disponible en el PATH.\n")
} else {
  out_html <- normalizePath(opt$report_file, mustWork = FALSE)
  dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)

  render_qmd <- qmd_file
  tmp_render_dir <- NULL
  if (file.access(dirname(qmd_file), 2) != 0) {
    tmp_render_dir <- tempfile("targetcnv_qmd_")
    dir.create(tmp_render_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(qmd_file, file.path(tmp_render_dir, basename(qmd_file)), overwrite = TRUE)
    assets_src <- file.path(project_root, "assets")
    if (dir.exists(assets_src)) {
      file.copy(assets_src, tmp_render_dir, recursive = TRUE)
    }
    render_qmd <- file.path(tmp_render_dir, basename(qmd_file))
  }
  rendered_in_root <- file.path(dirname(render_qmd), basename(out_html))

  src_arg <- if (!is.null(opt$sources) && nzchar(trimws(opt$sources))) {
    sprintf(" -P sources_file:%s", shQuote(normalizePath(opt$sources, mustWork = FALSE)))
  } else {
    ""
  }
  cmd_quarto <- sprintf(
    "quarto render %s --output %s -P project_root:%s -P data_path:%s -P data_file:%s -P models_dir:%s%s",
    shQuote(render_qmd),
    shQuote(basename(out_html)),
    shQuote(project_root),
    shQuote(normalizePath(opt$data, mustWork = FALSE)),
    shQuote(normalizePath(opt$data, mustWork = FALSE)),
    shQuote(normalizePath(opt$out_models, mustWork = FALSE)),
    src_arg
  )
  cat(sprintf("   -> Ejecutando Quarto: %s\n", cmd_quarto))
  res_q <- system(cmd_quarto)
  if (res_q == 0) {
    if (file.exists(rendered_in_root) && normalizePath(rendered_in_root, mustWork = FALSE) != out_html) {
      file.copy(rendered_in_root, out_html, overwrite = TRUE)
      unlink(rendered_in_root)
    }
    cat(sprintf("   -> [OK] Reporte HTML generado: %s\n", out_html))
  } else {
    cat(sprintf("   -> [AVISO] Falló el renderizado con Quarto (código de retorno: %d).\n", res_q))
  }
  if (!is.null(tmp_render_dir) && dir.exists(tmp_render_dir)) {
    unlink(tmp_render_dir, recursive = TRUE)
  }
}

elapsed_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

options(width = 200)
cat(sprintf("\nBenchmark OOF final - escenario balanceado (%d métodos):\n", nrow(df_benchmark_bal)))
print(df_benchmark_bal %>% dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score)), digits = 3)
cat(sprintf("\nBenchmark OOF final - escenario desbalanceado (%d métodos):\n", nrow(df_benchmark_unbal)))
print(df_benchmark_unbal %>% dplyr::arrange(dplyr::desc(ROC_AUC), dplyr::desc(F1_Score)), digits = 3)
cat(sprintf("\nArtefactos guardados en %s (%.2f s)\n", opt$out_models, elapsed_sec))
