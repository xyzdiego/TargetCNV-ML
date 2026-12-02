# TargetCNV-ML

[Versión en Español](README_ES.md) | [Execution Guide](EXECUTION_GUIDE.md) | [Guía de Ejecución](GUIA_EJECUCION.md)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23463987.svg)](https://doi.org/10.5281/zenodo.23463987)
[![R](https://img.shields.io/badge/R-4.6.2%20%7C%20Bioc%203.23-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

`TargetCNV-ML` (R package `TargetCNVML`) estimates gene Copy Number Variations (CNV) from *de novo* target-capture (*Hyb-Seq*) assemblies produced by CAPTUS. Rather than counting raw assembled contigs (which conflates off-target capture and split contigs with real gene duplications), it combines reference-guided spatial labeling, orthogroup-grouped supervised classification, and coverage-threshold filtering.

Console output, exported `.tsv` headers, and compiled Quarto HTML reports (`reports/reportes_html.zip`) are written in Spanish to stay consistent with the accompanying Master's thesis.

## Pipeline Overview

```mermaid
flowchart LR
    in_gff["GFF3 + CAPTUS"] --> s1["01_prepare_data.R"]
    s1 --> prep["data_prepared.rds"]
    prep --> s2["02_train_models.R"]
    s2 --> mod["models/ (.rds, .tsv)"]
    mod --> r1["training_report.qmd"]
    mod --> s3["03_cnv_inference.R"]
    cohort["CAPTUS population stats"] --> s3
    s3 --> cnv["results/cnv_matrix.tsv"]
    cnv --> r2["report_template.qmd"]
    mod --> s4["04_evaluate_transferability.R"]
    prep --> s4
    s4 --> tr["results/transferability_*.tsv"]
    tr --> r3["transferability_report.qmd"]
```

- **`scripts/01_prepare_data.R`** intersects CAPTUS nuclear contigs (`protein_match:NUC`) against reference `gene` models by chromosome and strand (`GenomicRanges`), or parses the `Target` attribute on contig-scale assemblies using a full `1:N` `OG_ID <-> HOG_ID` probe-supported orthology bridge (no arbitrary tie-breaking across sister clades). After intra-locus deduplication (`resolve_redundancies()`), each sequence receives a biological class (`Homologo_Valido` or `Hit_Espurio`).
- **`scripts/02_train_models.R`** evaluates Spearman collinearity across `pct_recovered`, `pct_identity`, `score`, and `wscore`, builds orthogroup-grouped CV folds (`OG_ID`, zero group leakage across folds) with deterministic `withr::with_seed()` streams and leak-free analytical tuning grids (`SVM_Radial`, `ElasticNet`, `CART`, plus small-$n$-calibrated `MLP_Regularizado` and `Stacked Autoencoder - DNN`), and benchmarks 25 methods strictly out-of-fold (4 univariate Youden cutoffs, `Weighted_Heuristic`, 18 ML classifiers, nested-CV symmetric `Ensamble_Stacking`, and `Consenso_7_Modelos`), plus KernelSHAP attributions.
- **`scripts/03_cnv_inference.R`** applies majority voting ($\ge 4/7$ votes) to classify new cohorts into `Homologo_Valido` vs. `Hit_Espurio`, counts primary copies (`Copia_Principal`) plus secondary hits above `--cov_threshold` (`Homologo_Confirmado`, default `50.0%`), and runs a `30%`–`95%` sensitivity sweep.
- **`scripts/04_evaluate_transferability.R`** evaluates the frozen *Solanum torvum* models on recipient species at chromosome scale (*S. citrullifolium*) and contig scale (*S. stellatiglandulosum*), contrasting out-of-fold donor and external recipient orthogroup CNV concordance and dual-regime (`Consenso_7_Modelos` vs. `Sin_Filtro_ML`) coverage calibration.

All three `.qmd` report templates are strictly read-only: they render from saved `.rds`/`.tsv` artifacts without refitting models.

## Setup

Tested on Linux, macOS, and WSL2. Lockfile parity expects **R 4.6.2 / Bioconductor 3.23** (compatible with **R $\ge 4.5$ / Bioconductor $\ge 3.22$** because of `Seqinfo`), **Quarto CLI** ($\ge 1.4$), and standard C/Fortran toolchains (`gcc`, `g++`, `gfortran`, `cmake`, `make`).

```bash
git clone https://github.com/xyzdiego/TargetCNV-ML.git
cd TargetCNV-ML
chmod +x targetcnv.sh run_test_pipeline.sh scripts/*.R

./targetcnv.sh restore   # runs renv::restore(prompt = FALSE) against renv.lock
./targetcnv.sh doctor
```

Avoid `renv::hydrate()` or `renv::snapshot()` during installation so `renv.lock` stays intact. Alternative environments are provided via **Pixi** (`pixi install && pixi run setup-cran && pixi run doctor`), **Apptainer** (`apptainer build targetcnv-ml.sif Apptainer.def`), or standard R package installation (`R CMD INSTALL .`).

## Quick Start

```bash
# Run unit tests and isolated synthetic MWE
Rscript tests/testthat.R
./targetcnv.sh test

# Download pre-trained S. torvum models from Zenodo and run inference + transferability
./targetcnv.sh zenodo
./targetcnv.sh infer -i data/CAPTUS_Muestras/captus-extract_stats.tsv --auto-zenodo
./targetcnv.sh transfer --sources data/reference/sources_citations.tsv
```

See [EXECUTION_GUIDE.md](EXECUTION_GUIDE.md) for the complete CLI flag reference, full subcommand list (`prepare`, `train`, `infer`, `transfer`, `report`, `reproduce-storvum`, `run-all`), destructive-flag warnings (`--clean_models`, `--sync-root`), and empirical benchmark tables.

## Reference Data & Citation

- **Chromosome-scale genomes (*S. torvum*, *S. citrullifolium*):** Solanum Pan-Genomics (https://solpangenomics.com/dist/pages/downloads/index.php), SGN (https://solgenomics.net/ftp/genomes/Solanum_pangenomics/), NCBI BioProject `PRJNA1073673`; annotations from Benoit, M. *et al.* (2025), *Nature*, 640(8057): 135-145, [doi:10.1038/s41586-025-08619-6](https://doi.org/10.1038/s41586-025-08619-6).
- **Contig-scale genome (*S. stellatiglandulosum*):** NCBI BioProject `PRJNA1070281`, Universidad Nacional de Colombia; `HOG_ID` annotations from Pérez-Mesa, P. A. & Roda, F. (2025), *Current Opinion in Plant Biology*, 85: 102727, [doi:10.1016/j.pbi.2025.102727](https://doi.org/10.1016/j.pbi.2025.102727), and Pérez-Mesa, P. A. *et al.* (2026), *Plant Molecular Biology*, 116: 67, [doi:10.1007/s11103-026-01718-6](https://doi.org/10.1007/s11103-026-01718-6).

```bibtex
@software{targetcnv_ml_2026,
  author    = {Benítez Duarte, Diego Andrés},
  title     = {{TargetCNV-ML: Machine Learning and Spatial Inference for Copy Number Variations in Target Capture}},
  year      = 2026,
  publisher = {Zenodo},
  version   = {v1.1.0},
  doi       = {10.5281/zenodo.23463987}
}

@mastersthesis{benitez_duarte_thesis_2026,
  author  = {Benítez Duarte, Diego Andrés},
  title   = {{Desarrollo de un flujo de trabajo bioinformático para la Detección de Variación en el Número de Copias (CNV) de genes a partir de secuencias genómicas de lectura corta}},
  school  = {Universidad Nacional de Colombia},
  year    = 2026,
  address = {Colombia}
}
```

Code is licensed under the MIT License ([LICENSE](LICENSE)); pre-trained Zenodo models and derived tables are distributed under CC BY 4.0.
