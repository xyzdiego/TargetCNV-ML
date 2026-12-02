# TargetCNV-ML

[English Version](README.md) | [Guía de Ejecución (ES)](GUIA_EJECUCION.md) | [Execution Guide (EN)](EXECUTION_GUIDE.md)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23463987.svg)](https://doi.org/10.5281/zenodo.23463987)
[![R](https://img.shields.io/badge/R-4.6.2%20%7C%20Bioc%203.23-blue.svg)](https://www.r-project.org/)
[![Licencia: MIT](https://img.shields.io/badge/Licencia-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

TargetCNV-ML es un paquete de R (`TargetCNVML`) acompañado de una interfaz de línea de comandos para estimar variaciones en el número de copias génicas (CNV) sobre ensamblajes de captura dirigida (*Target Capture* / *Hyb-Seq*) generados con CAPTUS. El proyecto se desarrolló en el marco de la Maestría en Bioinformática de la Universidad Nacional de Colombia, trabajando sobre familias multigénicas del metabolismo especializado en *Solanum*.

Tanto las salidas de consola y encabezados `.tsv` como los reportes HTML compilados con Quarto en `reports/` (`reporte_entrenamiento.html`, `reporte_inferencia.html` y `reporte_transferencia.html`, empaquetados en `reports/reportes_html.zip`) están redactados en español.

## Problema Biológico y Diseño del Flujo

Cuando se intenta contar copias génicas directamente desde los contigs que ensambla CAPTUS/MEGAHIT en familias multigénicas de plantas aparecen dos fuentes recurrentes de error:

1. **Hibridación cruzada y captura fuera de blanco:** las sondas diseñadas sobre exones conservados capturan el gen objetivo junto con secuencias divergentes, intrónicas o intergénicas; contar todo sin discriminación eleva la tasa de falsos descubrimientos (FDR).
2. **Fragmentación técnica en ensamblajes de lectura corta:** un mismo gen puede quedar partido en dos o más contigs parciales. Si cada contig se suma como copia independiente, la fragmentación se confunde con duplicación génica real.

Para separar señal biológica de artefactos técnicos, el flujo se divide en cuatro módulos ejecutables dentro de `scripts/`:

- **`01_prepare_data.R` (etiquetado espacial y deduplicación):** cruza por cromosoma y hebra (`GenomicRanges`) los contigs nucleares de CAPTUS (`protein_match:NUC`) contra el GFF3 de genes de referencia. Cuando el genoma receptor solo existe a escala de contigs (como *S. stellatiglandulosum*), lee el locus objetivo desde el atributo `Target` de Scipio/CAPTUS y reconcilia ortogrupos pangenómicos (`OG_ID`) con subclados jerárquicos (`HOG_ID`) mediante un puente completo **1:N** respaldado por el conteo de sondas (`n_probes`), sin descartar subclados hermanos por empates arbitrarios. Tras la deduplicación intra-locus (`resolve_redundancies()`), cada secuencia queda etiquetada biológicamente como **`Homologo_Valido`** o **`Hit_Espurio`** (las siglas `TP`/`FP`/`FN`/`TN` se reservan exclusivamente para los cuadrantes de las matrices de confusión).
- **`02_train_models.R` (colinealidad y evaluación OOF agrupada por `OG_ID`):** calcula la colinealidad de Spearman ($\rho$) entre `pct_recovered`, `pct_identity`, `score` y `wscore`, construye pliegues de validación cruzada **agrupados por ortogrupo (`OG_ID`)** para evitar que hits de un mismo ortogrupo se repartan entre entrenamiento y validación, fija rejillas analíticas independientes de los datos (`SVM_Radial`, `ElasticNet`, `CART`, además de `MLP_Regularizado` y `Stacked Autoencoder - DNN` calibrados para muestra pequeña), y compara **25 métodos estrictamente fuera de muestra (OOF)**: 4 cortes univariados de Youden, `Weighted_Heuristic`, 18 clasificadores supervisados, `Ensamble_Stacking` con selección top-2 en CV anidada y remuestreo simétrico, y `Consenso_7_Modelos`. Las semillas de partición y remuestreo se encapsulan con `withr::with_seed()`, y las atribuciones marginales se calculan con KernelSHAP.
- **`03_cnv_inference.R` (consenso e inferencia de copias):** clasifica nuevas cohortes por votación mayoritaria ($\ge 4/7$ votos) combinando 4 clasificadores supervisados (`ElasticNet`, `NaiveBayes`, `SVM_Polinomial`, `Red_Neuronal`, o los definidos en `consensus_spec.rds`), 2 cortes de Youden (`pct_recovered`, `pct_identity`) y `Weighted_Heuristic`. Sobre los `Homologo_Valido` ordenados por `pct_recovered` descendente en cada muestra y ortogrupo, la primera secuencia se marca como `Copia_Principal`, los hits adicionales con cobertura `>= --cov_threshold` (`50.0%` por defecto) suman como `Homologo_Confirmado` y los menores quedan como `No_Contado`. Exporta además el barrido empírico de cobertura entre `30%` y `95%`.
- **`04_evaluate_transferability.R` (transferencia filogenética y concordancia CNV):** aplica sin reentrenamiento los modelos entrenados en *Solanum torvum* sobre *S. citrullifolium* (escala cromosómica) y *S. stellatiglandulosum* (escala de contigs), contrasta la concordancia de copias por ortogrupo ($\rho$ de Spearman, $\kappa_w$ cuadrático ponderado, RMSE y concordancia exacta) usando predicciones OOF en la especie donante y externas en las receptoras, y grafica el barrido `30%`–`95%` bajo ambos regímenes (`Consenso_7_Modelos` vs. `Sin_Filtro_ML`).

```mermaid
flowchart LR
    A["Anotación GFF3 + CAPTUS"] --> B["01_prepare_data.R"]
    B --> C["data_prepared.rds"]
    C --> D["02_train_models.R"]
    D --> E["models/*.rds, *.tsv"]
    E --> I["training_report.qmd"]
    E --> F["03_cnv_inference.R"]
    G["Muestras silvestres CAPTUS"] --> F
    F --> H["results/cnv_matrix.tsv"]
    H --> K["report_template.qmd"]
    E --> M["04_evaluate_transferability.R"]
    C --> M
    M --> N["results/transferability_*.rds, *.tsv"]
    N --> O["transferability_report.qmd"]
```

Las tres plantillas Quarto (`training_report.qmd`, `report_template.qmd` y `transferability_report.qmd`) funcionan en modo de **solo lectura**: consumen exclusivamente artefactos `.rds` y `.tsv` ya calculados y no entrenan clasificadores ni sobrescriben `models/` o `results/`.

## Organización del Repositorio

```text
TargetCNV-ML/
├── DESCRIPTION / NAMESPACE / man/   # Paquete R TargetCNVML (62 funciones exportadas y ayuda Rd)
├── renv.lock                        # Versiones fijadas en R 4.6.2 / Bioconductor 3.23
├── pixi.toml                        # Manifiesto conda-forge / bioconda (+ tarea setup-cran)
├── Apptainer.def                    # Receta autocontenida de Apptainer (R 4.6.2 + Quarto 1.10.20)
├── targetcnv.sh                     # Script envoltorio en Bash para todo el flujo
├── run_test_pipeline.sh             # Ejecutor aislado del Ejemplo Mínimo Funcional (MWE)
├── assets/                          # Estilos report.css y lógica waterfall.js (SHAP interactivo)
├── *.qmd                            # Plantillas Quarto de solo lectura
├── R/                               # Módulos del paquete (model_specs, data_processing,
│                                    # model_evaluation, plotting, report_helpers, globals)
├── scripts/                         # Scripts CLI (01_prepare_data.R .. 04_evaluate_transferability.R)
├── tests/                           # Batería de pruebas unitarias e integrales (testthat)
├── data/                            # Genomas/diccionarios de referencia, muestras y MWE test_data/
├── models/                          # Modelos serializados (.rds), benchmarks OOF (.tsv) y SHAP
├── results/                         # Matrices CNV, calibración 30%-95% y transferencia
└── reports/                         # Reportes HTML compilados (archivados en reportes_html.zip)
```

## Instalación y Entornos

El flujo corre en Linux (probado en Ubuntu 22.04/24.04, Debian y Arch/CachyOS), macOS o Windows sobre WSL2. Para coincidencia exacta con `renv.lock` se espera **R 4.6.2** y **Bioconductor 3.23** (compatible con **R $\ge 4.5$ / Bioconductor $\ge 3.22$** por el paquete `Seqinfo`), **Quarto CLI** ($\ge 1.4$; `1.10.20` en el contenedor) y herramientas estándar de compilación (`bash`, `curl` o `wget`, `unzip`, `md5sum`, `gcc`, `g++`, `gfortran`, `cmake`, `make`).

El paquete `TargetCNVML` pasa `R CMD check --no-manual` sin errores, advertencias ni notas, y sus funciones pueden cargarse con `pkgload::load_all(".")` o `R CMD INSTALL .` además de invocarse desde `scripts/`.

```bash
git clone https://github.com/xyzdiego/TargetCNV-ML.git
cd TargetCNV-ML
chmod +x targetcnv.sh run_test_pipeline.sh scripts/*.R

./targetcnv.sh restore
./targetcnv.sh doctor
```

**Recomendación sobre `renv`:** instale siempre con `./targetcnv.sh restore` (o `setup`), que ejecuta `renv::restore(prompt = FALSE)` contra `renv.lock`. Evite `renv::hydrate()` o `renv::snapshot()` al instalar para no incorporar librerías del sistema ni sobreescribir el bloqueo.

Alternativas aisladas:
- **Pixi:** `pixi install && pixi run setup-cran && pixi run doctor`
- **Apptainer:** `apptainer build targetcnv-ml.sif Apptainer.def && apptainer run targetcnv-ml.sif doctor`

## Pruebas y Uso Básico

```bash
# Pruebas unitarias (cruce GFF cromosómico, ruta contig 1:N, CV agrupada, RNG, Stacking, MWE)
Rscript tests/testthat.R

# Corrida sintética MWE aislada en data/test_data/
./targetcnv.sh test

# Descarga de modelos preentrenados en S. torvum (Zenodo) + inferencia + transferencia
./targetcnv.sh zenodo
./targetcnv.sh infer -i data/CAPTUS_Muestras/captus-extract_stats.tsv --auto-zenodo
./targetcnv.sh transfer --sources data/reference/sources_citations.tsv
```

| Subcomando | Ejemplo | Función |
| :--- | :--- | :--- |
| `restore` / `setup` | `./targetcnv.sh restore` | Restaura la librería local desde `renv.lock`. |
| `doctor` | `./targetcnv.sh doctor` | Comprueba R, Quarto, utilidades CLI y paquetes requeridos. |
| `test` | `./targetcnv.sh test [--no-report]` | Corre el MWE en `data/test_data/` sin tocar `models/` ni `results/`. |
| `zenodo` | `./targetcnv.sh zenodo [--out-dir .]` | Descarga `TargetCNV_Models.zip`, verifica MD5 y valida artefactos. |
| `prepare` | `./targetcnv.sh prepare [opciones]` | Ejecuta `scripts/01_prepare_data.R`. |
| `train` | `./targetcnv.sh train [opciones]` | Ejecuta `scripts/02_train_models.R`. |
| `infer` | `./targetcnv.sh infer -i stats.tsv --auto-zenodo` | Ejecuta `scripts/03_cnv_inference.R`. |
| `transfer` | `./targetcnv.sh transfer [--sources ...]` | Ejecuta `scripts/04_evaluate_transferability.R` y su reporte HTML. |
| `report` | `./targetcnv.sh report [--models-dir models]` | Recompila `reports/reporte_entrenamiento.html` en solo lectura. |
| `reproduce-storvum` | `./targetcnv.sh reproduce-storvum --cores 4` | Reproduce los pasos `01` -> `02` -> `03` en *S. torvum*. |
| `run-all` | `./targetcnv.sh run-all -g ref.gff3 -c cap.gff -s stats.tsv -d dict.xlsx -i pop.tsv` | Corre `01` -> `02` -> `03` sobre una especie nueva con reportes separados. |

**Opciones que eliminan o sobrescriben archivos previos:**
- `--clean_models` (en `02_train_models.R`): borra todos los `.rds` y `.tsv` previos en `--out_models` antes de escribir la corrida actual. No está activa por defecto ni dentro de `reproduce-storvum`; incluso en `FALSE`, `models_balanced.rds` y los archivos individuales `model_*.rds` se depuran para reflejar únicamente los clasificadores de la corrida vigente.
- `--sync-root` (en `./targetcnv.sh test`): copia las salidas sintéticas del MWE sobre `models/` y `results/` en la raíz. No la emplee si en `models/` conserva modelos reales o de Zenodo.

La referencia detallada de banderas, tablas empíricas en *Solanum* y publicación en Zenodo se encuentra en [GUIA_EJECUCION.md](GUIA_EJECUCION.md).

## Fuentes Genómicas y Citación

- **Genomas a escala cromosómica (*Solanum torvum* y *Solanum citrullifolium*):** Solanum Pan-Genomics (https://solpangenomics.com/dist/pages/downloads/index.php), Solanaceae Genomics Network (https://solgenomics.net/ftp/genomes/Solanum_pangenomics/) y NCBI BioProject `PRJNA1073673` (https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1073673). Anotaciones de genes y ortogrupos (`OG_ID`) tomadas de Benoit, M. *et al.* (2025), *Nature*, 640(8057): 135-145, [doi:10.1038/s41586-025-08619-6](https://doi.org/10.1038/s41586-025-08619-6).
- **Genoma a escala de contigs (*Solanum stellatiglandulosum*):** NCBI BioProject `PRJNA1070281` (https://www.ncbi.nlm.nih.gov/bioproject/?term=txid3132602%5BOrganism:noexp%5D), Grupo de Genómica Evolutiva del Metabolismo Especializado, Universidad Nacional de Colombia. Anotaciones de genes y `HOG_ID` en Pérez-Mesa, P. A. & Roda, F. (2025), *Current Opinion in Plant Biology*, 85: 102727, [doi:10.1016/j.pbi.2025.102727](https://doi.org/10.1016/j.pbi.2025.102727); y Pérez-Mesa, P. A., Pardo, R. A., Alseekh, S. *et al.* (2026), *Plant Molecular Biology*, 116: 67, [doi:10.1007/s11103-026-01718-6](https://doi.org/10.1007/s11103-026-01718-6).

```bibtex
@software{targetcnv_ml_2026,
  author       = {Benítez Duarte, Diego Andrés},
  title        = {{TargetCNV-ML: Machine Learning and Spatial Inference for Copy Number Variations in Target Capture}},
  month        = jul,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.1.0},
  doi          = {10.5281/zenodo.23463987},
  url          = {https://doi.org/10.5281/zenodo.23463987}
}

@mastersthesis{benitez_duarte_thesis_2026,
  author       = {Benítez Duarte, Diego Andrés},
  title        = {{Desarrollo de un flujo de trabajo bioinformático para la Detección de Variación en el Número de Copias (CNV) de genes a partir de secuencias genómicas de lectura corta}},
  school       = {Universidad Nacional de Colombia},
  year         = 2026,
  address      = {Colombia},
  note         = {Tesis de Maestría en Bioinformática}
}
```

## Licencia

El código fuente se distribuye bajo la Licencia MIT ([LICENSE](LICENSE)). Los modelos entrenados y conjuntos derivados en Zenodo se publican bajo licencia Creative Commons Atribución 4.0 Internacional (CC BY 4.0).
