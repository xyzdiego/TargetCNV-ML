\name{model_specs}
\alias{model_specs}
\alias{get_safe_xgb_method}
\alias{get_model_specs}
\alias{create_grouped_cv_folds}
\alias{build_deterministic_cv_control}
\alias{normalize_model_names}
\title{Classifier specifications, grouped CV folds, and deterministic seeds}
\description{
Defines the 18 supervised classification engines (with data-independent grids
to avoid pre-fold leakage), builds the \code{xgboost >= 3.0} adapter for
\code{caret}, constructs orthogroup-grouped stratified CV partitions, and
attaches explicit per-resample seeds without mutating global RNG state.
}
\usage{
get_safe_xgb_method()

get_model_specs(n_obs = 184, extended = TRUE)

create_grouped_cv_folds(groups, y, k = 5L, seed = 1234L)

build_deterministic_cv_control(
  base_ctrl,
  x,
  y,
  method,
  tuneGrid = NULL,
  tuneLength = 3L,
  preProcess = NULL,
  seed = 1234L,
  groups = NULL
)

normalize_model_names(mod_list)
}
\arguments{
\item{n_obs}{Integer number of training observations.}
\item{extended}{Logical; \code{TRUE} for all 18 classifiers, \code{FALSE} for the 5-model subset.}
\item{groups}{Vector of group identifiers (e.g., \code{OG_ID}) kept intact within each CV fold.}
\item{y}{Binary factor response (\code{c("Homologo_Valido", "Hit_Espurio")}).}
\item{k}{Integer number of cross-validation folds.}
\item{seed}{Integer master seed encapsulated via \code{withr::with_seed()}.}
\item{base_ctrl}{Base \code{caret::trainControl} object.}
\item{x}{Data frame of numeric training predictors.}
\item{method}{Character model name or custom \code{caret} method list.}
\item{tuneGrid}{Optional tuning grid data frame.}
\item{tuneLength}{Integer grid resolution when \code{tuneGrid} is \code{NULL}.}
\item{preProcess}{Optional preprocessing specification.}
\item{mod_list}{Named list or character vector of model names.}
}
\value{
Model lists, grouped CV fold indices (\code{index}, \code{indexOut}, \code{fold_id}),
or deterministic \code{trControl}/\code{tuneGrid} bundles.
}
