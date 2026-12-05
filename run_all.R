# ==============================================================================
# run_all.R
# One-click reproducible execution of the entire ICU biostatistics pipeline.
# ==============================================================================

message("Step 1/3: Generating synthetic ICU cohort dataset...")
source(file.path("R", "00_generate_synthetic_data.R"))

message("Step 2/3: Running statistical analysis (Tables 1-10 + sensitivity analyses)...")
source(file.path("R", "01_statistical_analysis.R"))

message("Step 3/3: Generating publication-ready 300-dpi figures (Figures 2-7)...")
source(file.path("R", "02_generate_figures.R"))

message("Pipeline finished successfully!")
