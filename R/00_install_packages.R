# ==============================================================================
# 00_install_packages.R
# Installs all required R packages for the ICU Hemodynamics Biostatistics Pipeline
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "car",
  "effectsize",
  "lme4",
  "lmerTest",
  "emmeans",
  "rmcorr",
  "pROC",
  "logistf",
  "ggplot2",
  "patchwork",
  "scales"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  message("Installing missing packages: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
} else {
  message("All required packages are already installed.")
}
