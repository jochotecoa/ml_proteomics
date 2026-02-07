# ML Proteomics

Machine Learning models and pipelines to predict proteomics values from mRNA expression data.

**Official Codebase for the Paper:**  
> Ochoteco-Asensio, J., et al. (2022). **"Predicting missing proteomics values from mRNA expression data using machine learning"**. *Computational and Structural Biotechnology Journal*.  
> **DOI:** [10.1016/j.csbj.2022.04.017](https://doi.org/10.1016/j.csbj.2022.04.017)

## Project Overview
This repository contains the research and implementation of the machine learning strategies described in the paper. The study demonstrates how transcriptomics data can be used to accurately predict missing protein abundance levels using Recursive Feature Elimination (RFE) and various regression models.

## Directory Structure
- **`scripts/`**: Core logic and analysis scripts.
    - **`modelling/`**: Model training and evaluation logic.
    - **`recursive_feature_elimination/`**: RFE pipelines.
    - **`data_cleaning/`**: Pre-processing and normalization.
    - **`go_terms_analysis/`**: Functional enrichment analysis of prioritized features.
    - **`utils/`**: Shared utility functions (`functions_JOA.R`).
- **`data/`**: Input datasets (RDS format).
- **`output/`**: Generated results, including plots and model metrics.

## Key Features
- **RFE Pipeline**: Integrated Recursive Feature Elimination using `caret`.
- **Parallel Processing**: Support for multi-core execution via `doParallel`.
- **Comprehensive Visualization**: Automated plotting of model performance and feature importance.

## Usage
Most scripts are designed to be run from the project root using the `ml_proteomics.Rproj` file.

---
*Developed by Juan Ochoteco Asensio*