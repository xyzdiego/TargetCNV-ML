test_that("flujo MWE CLI (01 -> 02 -> 03 -> 04) se ejecuta de extremo a extremo con CV agrupada, Stacking anidado y depuración EST-4", {
  proj_root <- Sys.getenv("TARGETCNV_PROJECT_ROOT", unset = normalizePath("../.."))
  mock_dir  <- file.path(proj_root, "data", "test_data")
  skip_if_not(file.exists(file.path(mock_dir, "mock_captus_extract.tsv")), "Datos mock del MWE no disponibles")

  tmp_base <- file.path(tempdir(), paste0("targetcnv_mwe_", Sys.getpid()))
  prep_dir <- file.path(tmp_base, "prepared")
  mod_dir  <- file.path(tmp_base, "models")
  res_dir  <- file.path(tmp_base, "results")
  tr_dir   <- file.path(tmp_base, "transfer")
  on.exit(unlink(tmp_base, recursive = TRUE, force = TRUE), add = TRUE)

  # Paso 01: preparación espacial
  rc1 <- system2(
    "Rscript",
    args = c(
      file.path(proj_root, "scripts", "01_prepare_data.R"),
      "--gff_ref", file.path(mock_dir, "mock_reference.gff3"),
      "--captus_gff", file.path(mock_dir, "mock_captus.gff"),
      "--captus_stats", file.path(mock_dir, "mock_captus_extract.tsv"),
      "--dict_ref", file.path(mock_dir, "mock_dictionary.tsv"),
      "--allow_multi_sample",
      "--out_dir", prep_dir
    ),
    stdout = FALSE, stderr = FALSE
  )
  expect_equal(rc1, 0L)
  expect_true(file.exists(file.path(prep_dir, "data_prepared.rds")))

  df_prep <- readRDS(file.path(prep_dir, "data_prepared.rds"))
  expect_false(any(grepl("^delta_", colnames(df_prep))))
  expect_setequal(unique(df_prep$Validacion_Espacial), c("Homologo_Valido", "Hit_Espurio"))

  # Sembrar un archivo model_*.rds obsoleto para verificar depuración automática con --clean_models FALSE (EST-4)
  dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)
  stale_path <- file.path(mod_dir, "model_legacy_stale.rds")
  saveRDS(list(stale = TRUE), file = stale_path)
  expect_true(file.exists(stale_path))

  # Paso 02: entrenamiento rápido determinista con CV agrupada por OG_ID, Stacking anidado y consenso OOF
  rc2 <- system2(
    "Rscript",
    args = c(
      file.path(proj_root, "scripts", "02_train_models.R"),
      "--data", file.path(prep_dir, "data_prepared.rds"),
      "--out_models", mod_dir,
      "--cv_folds", "3",
      "--sampling", "down",
      "--seed", "42",
      "--cores", "1",
      "--fast_tournament",
      "--no_render_report"
    ),
    stdout = FALSE, stderr = FALSE
  )
  expect_equal(rc2, 0L)
  expect_false(file.exists(stale_path))
  expect_true(file.exists(file.path(mod_dir, "consensus_spec.rds")))
  expect_true(file.exists(file.path(mod_dir, "spearman_collinearity.tsv")))
  expect_true(file.exists(file.path(mod_dir, "youden_thresholds.rds")))
  expect_true(file.exists(file.path(mod_dir, "heuristic_model.rds")))
  expect_true(file.exists(file.path(mod_dir, "donor_oof_consensus.rds")))

  mods_bal <- readRDS(file.path(mod_dir, "models_balanced.rds"))
  disk_mod_files <- list.files(mod_dir, pattern = "^model_.*\\.rds$")
  expect_equal(length(disk_mod_files), length(mods_bal))

  bench_bal <- readRDS(file.path(mod_dir, "benchmark_models_balanced.rds"))
  expect_true("Consenso_7_Modelos" %in% bench_bal$Modelo)
  if ("Ensamble_Stacking" %in% bench_bal$Modelo) {
    auc_st <- bench_bal$ROC_AUC[bench_bal$Modelo == "Ensamble_Stacking"][1]
    expect_gt(auc_st, 0.5)
    nested_pairs <- attr(mods_bal[["Ensamble_Stacking"]], "nested_cv_pairs")
    expect_equal(length(nested_pairs), 3L)
    expect_true(all(nzchar(nested_pairs)))
  }

  # Paso 03: inferencia de CNV, sensibilidad 30%-95% y concordancia sobre datos etiquetados
  rc3 <- system2(
    "Rscript",
    args = c(
      file.path(proj_root, "scripts", "03_cnv_inference.R"),
      "--input", file.path(prep_dir, "data_prepared.rds"),
      "--models_dir", mod_dir,
      "--out_dir", res_dir,
      "--cov_threshold", "50.0",
      "--min_votes", "4",
      "--top_loci", "10",
      "--no_render_report"
    ),
    stdout = FALSE, stderr = FALSE
  )
  expect_equal(rc3, 0L)
  expect_true(file.exists(file.path(res_dir, "cnv_matrix.tsv")))
  expect_true(file.exists(file.path(res_dir, "cnv_threshold_sensitivity.tsv")))
  expect_true(file.exists(file.path(res_dir, "cnv_concordance_summary.tsv")))

  verdicts_df <- utils::read.delim(file.path(res_dir, "consensus_verdicts.tsv"), stringsAsFactors = FALSE)
  expect_true("Votos_Homologo" %in% colnames(verdicts_df))
  expect_true(all(verdicts_df$Veredicto_Consenso %in% c("Homologo_Valido", "Hit_Espurio")))

  sens_df <- utils::read.delim(file.path(res_dir, "cnv_threshold_sensitivity.tsv"), stringsAsFactors = FALSE)
  expect_true(all(c(30, 50, 80, 95) %in% sens_df$Umbral_Cobertura))
  expect_setequal(unique(sens_df$Regimen), c("Consenso_7_Modelos", "Sin_Filtro_ML"))

  conc_df <- utils::read.delim(file.path(res_dir, "cnv_concordance_summary.tsv"), stringsAsFactors = FALSE)
  expect_equal(nrow(conc_df), 1L)
  expect_true(is.finite(conc_df$Spearman_Rho[1]) && conc_df$Spearman_Rho[1] > 0)
  expect_true(is.finite(conc_df$Kappa_Cuadratico[1]))
  expect_true(is.finite(conc_df$RMSE[1]) && conc_df$RMSE[1] >= 0)
  expect_true(conc_df$Concordancia_Exacta[1] >= 0 && conc_df$Concordancia_Exacta[1] <= 1)

  # Paso 04: corrida CLI integrada de 04_evaluate_transferability.R sobre dos receptoras simuladas
  samples_u <- sort(unique(df_prep$sample_name))
  cit_df <- df_prep[df_prep$sample_name %in% samples_u[seq_len(min(2L, length(samples_u)))], , drop = FALSE]
  ste_df <- df_prep[df_prep$sample_name %in% tail(samples_u, min(2L, length(samples_u))), , drop = FALSE]
  attr(cit_df, "genome_scale") <- "chromosome"
  attr(ste_df, "genome_scale") <- "contig"
  cit_rds <- file.path(prep_dir, "mock_cit.rds")
  ste_rds <- file.path(prep_dir, "mock_ste.rds")
  saveRDS(cit_df, cit_rds)
  saveRDS(ste_df, ste_rds)

  rc4 <- system2(
    "Rscript",
    args = c(
      file.path(proj_root, "scripts", "04_evaluate_transferability.R"),
      "--models_dir", mod_dir,
      "--donor_data", file.path(prep_dir, "data_prepared.rds"),
      "--cit_data", cit_rds,
      "--ste_data", ste_rds,
      "--cov_threshold", "50.0",
      "--min_votes", "4",
      "--out_dir", tr_dir,
      "--no_render_report"
    ),
    stdout = FALSE, stderr = FALSE
  )
  expect_equal(rc4, 0L)
  expect_true(file.exists(file.path(tr_dir, "transferability_results.rds")))
  expect_true(file.exists(file.path(tr_dir, "transferability_all_species.tsv")))
  expect_true(file.exists(file.path(tr_dir, "transferability_scitrullifolium.tsv")))
  expect_true(file.exists(file.path(tr_dir, "transferability_s_stella.tsv")))
  expect_true(file.exists(file.path(tr_dir, "transferability_cnv_concordance.tsv")))
  expect_true(file.exists(file.path(tr_dir, "transferability_threshold_sensitivity.tsv")))
  expect_true(file.exists(file.path(tr_dir, "plot_transfer_threshold_sensitivity.png")))

  tr_conc <- utils::read.delim(file.path(tr_dir, "transferability_cnv_concordance.tsv"), stringsAsFactors = FALSE)
  expect_equal(nrow(tr_conc), 3L)
  expect_true("S. torvum (Donante CV-OOF)" %in% tr_conc$Especie)

  tr_cit <- utils::read.delim(file.path(tr_dir, "transferability_scitrullifolium.tsv"), stringsAsFactors = FALSE)
  tr_ste <- utils::read.delim(file.path(tr_dir, "transferability_s_stella.tsv"), stringsAsFactors = FALSE)
  if ("Ensamble_Stacking" %in% tr_cit$Modelo) {
    expect_gt(tr_cit$ROC_AUC[tr_cit$Modelo == "Ensamble_Stacking"][1], 0.5)
  }
  if ("Ensamble_Stacking" %in% tr_ste$Modelo) {
    expect_gt(tr_ste$ROC_AUC[tr_ste$Modelo == "Ensamble_Stacking"][1], 0.5)
  }

  tr_sens <- utils::read.delim(file.path(tr_dir, "transferability_threshold_sensitivity.tsv"), stringsAsFactors = FALSE)
  expect_true(all(c(30, 50, 80, 95) %in% tr_sens$Umbral_Cobertura))
  expect_setequal(unique(tr_sens$Regimen), c("Consenso_7_Modelos", "Sin_Filtro_ML"))
})
