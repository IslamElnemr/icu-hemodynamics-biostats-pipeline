# ==============================================================================
# 00_load_data.R
# Shared data loader and formatting helpers (DRY principle across scripts).
# ==============================================================================

load_icu_cohort <- function(data_path = file.path("data", "synthetic_icu_cohort.csv")) {
  if (!file.exists(data_path)) {
    stop("Dataset not found at: ", data_path,
         ". Run R/00_generate_synthetic_data.R first.")
  }

  raw <- read.csv(data_path, stringsAsFactors = FALSE)

  raw %>%
    dplyr::mutate(
      female     = as.integer(trimws(sex) == "F"),
      ivc_ge2    = as.integer(ivc_t1 >= 2.0),
      aki        = as.integer(trimws(aki) == "Yes"),
      kdigo      = ifelse(is.na(kdigo), 0L, as.integer(kdigo)),
      rrt        = as.integer(trimws(rrt) == "Yes"),
      dead_d7    = as.integer(trimws(dead_d7) == "Dead"),
      dead_d28   = as.integer(trimws(dead_d28) == "Dead"),
      intol      = as.integer(pvpi_t3 >= 50 | pvpi_t4 >= 50),
      group      = factor(intol, levels = c(0, 1), labels = c("Tolerant", "Intolerant")),
      vexus_cong = as.integer(vexus_t3 >= 2 | vexus_t4 >= 2),
      d_vti_plr  = (vti_t2 - vti_t1) / vti_t1 * 100,
      d_pvpi_plr = pvpi_t2 - pvpi_t1,
      per_prot   = (d_vti_plr >= 12) & (lactate > 2)
    )
}

fmt_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

fmt_p_label <- function(p) {
  ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}
