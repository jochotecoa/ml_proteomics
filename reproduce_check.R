# ML Proteomics Reproducibility Check

message("Verifying ML Proteomics environment...")

required_packages <- c("caret", "doParallel", "dplyr", "mlbench")
missing_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"]) ]

if(length(missing_packages) > 0) {
  message("Warning: The following R packages are missing:")
  print(missing_packages)
} else {
  message("All base dependencies are available.")
}

core_script <- "scripts/recursive_feature_elimination.R"
if(file.exists(core_script)) {
  message("SUCCESS: Core RFE script found.")
} else {
  message("ERROR: Core RFE script NOT found at ", core_script)
}

data_file <- "data/training_data.rds"
if(file.exists(data_file)) {
  message("SUCCESS: Training data found.")
} else {
  message("NOTE: Training data (data/training_data.rds) is missing. You may need to run data cleaning scripts first.")
}

message("\nCheck complete.")

