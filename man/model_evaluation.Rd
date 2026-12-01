\name{model_evaluation}
\alias{model_evaluation}
\alias{compute_classification_metrics}
\alias{calculate_youden_threshold}
\alias{evaluate_youden_predictors}
\alias{optimize_weighted_heuristic}
\alias{predict_weighted_heuristic}
\alias{evaluate_youden_and_heuristic_oof}
\alias{predict_stacking_probs}
\alias{consolidar_consenso}
\alias{compute_spearman_collinearity}
\alias{compute_quadratic_weighted_kappa}
\alias{extract_reference_cnv}
\alias{evaluate_cnv_concordance}
\alias{evaluate_cnv_threshold_sensitivity}
\alias{evaluate_species_transferability}
\title{Classification metrics, OOF Youden/heuristic evaluation, consensus, and CNV concordance}
\description{
Computes confusion-matrix metrics (\code{TP}, \code{FP}, \code{FN}, \code{TN}
and 12 derived scores) on biological labels (\code{Homologo_Valido} vs.
\code{Hit_Espurio}), out-of-fold Youden and weighted heuristic benchmarks,
aligned \code{caretStack} probabilities, Spearman collinearity, multi-model
consensus voting, orthogroup copy-number concordance, coverage threshold
sensitivity curves, and cross-species transferability.
}
\usage{
compute_classification_metrics(
  pred,
  obs,
  positive_class = "Homologo_Valido",
  model_name = "Modelo",
  score = NULL
)

calculate_youden_threshold(
  response,
  predictor,
  positive_class = "Homologo_Valido"
)

evaluate_youden_predictors(
  df,
  response_col,
  metric_cols,
  positive_class = "Homologo_Valido"
)

optimize_weighted_heuristic(
  df_votes,
  response,
  metric_cols = colnames(df_votes),
  weight_range = 0:3,
  positive_class = "Homologo_Valido"
)

predict_weighted_heuristic(df_predictors, thresholds, weights, global_threshold)

evaluate_youden_and_heuristic_oof(
  df,
  response_col,
  metric_cols,
  index,
  indexOut,
  positive_class = "Homologo_Valido",
  weight_range = 0:3
)

predict_stacking_probs(ens_stack, newdata)

consolidar_consenso(df_predictions, model_cols, min_votes = 4)

compute_spearman_collinearity(
  df,
  metric_cols = c("pct_recovered", "pct_identity", "score", "wscore")
)

compute_quadratic_weighted_kappa(pred_copies, real_copies)

extract_reference_cnv(
  df,
  sample_col = "Sample",
  locus_col = "Locus_Ortogrupo",
  class_col = "Validacion_Espacial"
)

evaluate_cnv_concordance(
  df_consenso,
  cov_threshold = 50,
  sample_col = "Sample",
  locus_col = "Locus_Ortogrupo",
  verdict_col = "Veredicto_Consenso",
  true_cnv_df = NULL
)

evaluate_cnv_threshold_sensitivity(
  df_consenso,
  thresholds = seq(30, 95, by = 5),
  sample_col = "Sample",
  locus_col = "Locus_Ortogrupo",
  verdict_col = "Veredicto_Consenso",
  true_cnv_df = NULL,
  include_unfiltered = FALSE
)

evaluate_species_transferability(
  df_sp,
  models_list,
  youden_thresholds = NULL,
  heuristic_model = NULL,
  predictors = c("pct_recovered", "pct_identity", "score", "wscore"),
  ml_voters = c("ElasticNet", "NaiveBayes", "SVM_Polinomial", "Red_Neuronal"),
  min_votes = 4L
)
}
\arguments{
\item{pred}{Predicted class vector.}
\item{obs}{Observed class vector.}
\item{positive_class}{Positive biological class label (\code{"Homologo_Valido"}).}
\item{model_name}{Display name for the model.}
\item{score}{Optional numeric score or positive-class probability vector for ROC-AUC.}
\item{response}{Observed binary response vector.}
\item{predictor}{Numeric predictor vector.}
\item{df}{Input data frame.}
\item{response_col}{Binary response column name.}
\item{metric_cols}{Character vector of continuous metric column names.}
\item{df_votes}{Data frame of binary votes per metric.}
\item{weight_range}{Integer grid of candidate weights.}
\item{df_predictors}{Data frame of continuous predictors.}
\item{thresholds}{Named Youden thresholds vector, or numeric coverage thresholds vector.}
\item{weights}{Named vector of heuristic weights.}
\item{global_threshold}{Numeric cutoff on the weighted sum.}
\item{index}{List of training fold row indices.}
\item{indexOut}{List of validation fold row indices.}
\item{ens_stack}{Fitted \code{caretStack} object.}
\item{newdata}{Data frame of predictors.}
\item{df_predictions}{Data frame with voter prediction columns.}
\item{model_cols}{Voter column names.}
\item{min_votes}{Minimum positive votes required for \code{"Homologo_Valido"}.}
\item{pred_copies}{Estimated orthogroup copy counts.}
\item{real_copies}{Reference orthogroup copy counts.}
\item{sample_col}{Sample column name.}
\item{locus_col}{Orthogroup/locus column name.}
\item{class_col}{Ground-truth label column name.}
\item{df_consenso}{Data frame with consensus verdicts and \code{pct_recovered}.}
\item{cov_threshold}{Coverage threshold percentage for secondary copies.}
\item{verdict_col}{Consensus verdict column name.}
\item{true_cnv_df}{Optional external data frame with \code{Sample}, \code{Locus_Ortogrupo}, and \code{CNV_Real}.}
\item{include_unfiltered}{Logical; if \code{TRUE}, also computes unfiltered pre-consensus sensitivity.}
\item{df_sp}{Prepared species data frame.}
\item{models_list}{Named list of trained supervised models.}
\item{youden_thresholds}{Named vector of Youden thresholds.}
\item{heuristic_model}{List with \code{weights} and \code{global_threshold}.}
\item{predictors}{Active predictor names.}
\item{ml_voters}{Supervised classifiers included in the 7-model consensus.}
}
\value{
Summary tables, numeric scalars, factors, or structured evaluation lists.
}
