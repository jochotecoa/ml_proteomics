# ML Proteomics

Machine Learning models and pipelines to predict proteomics values from mRNA expression data.

## Project Overview
This repository contains the research and implementation of various machine learning strategies (including Recursive Feature Elimination - RFE) to bridge the gap between transcriptomics and proteomics.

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