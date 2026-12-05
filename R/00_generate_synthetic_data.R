# ==============================================================================
# 00_generate_synthetic_data.R
# Generates a physiologically coherent, 100% synthetic ICU septic shock dataset
# (n = 60) for reproducible demonstration of the biostatistical pipeline.
# NO real patient data or confidential client records are used.
# ==============================================================================

set.seed(2026)

n <- 60
out_dir <- "data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Latent predisposition to fluid intolerance / venous congestion
latent_cong <- rnorm(n, mean = 0, sd = 1)
is_intol_latent <- rbinom(n, 1, plogis(-0.4 + 1.3 * latent_cong))

# Baseline demographics & severity
id       <- sprintf("SYN-%03d", seq_len(n))
age      <- round(pmin(85, pmax(22, rnorm(n, mean = 59 + 4 * is_intol_latent, sd = 12))), 0)
sex      <- sample(c("M", "F"), n, replace = TRUE, prob = c(0.56, 0.44))
bmi      <- round(pmin(42, pmax(18, rnorm(n, mean = 27.5 + 1.5 * is_intol_latent, sd = 4.2))), 1)
apache   <- round(pmin(38, pmax(10, rnorm(n, mean = 20 + 4.5 * is_intol_latent, sd = 4.8))), 0)
sofa_adm <- round(pmin(16, pmax(4,  rnorm(n, mean = 8.5 + 1.8 * is_intol_latent, sd = 2.2))), 0)
lactate  <- round(pmax(1.2, rgamma(n, shape = 4.5, scale = 0.7 + 0.15 * is_intol_latent)), 1)
creat    <- round(pmax(0.6, rlnorm(n, meanlog = 0.25 + 0.25 * is_intol_latent, sdlog = 0.35)), 2)
bun      <- round(pmax(10, creat * 18 + rnorm(n, 10, 6)), 1)
hb       <- round(pmin(15.5, pmax(7.2, rnorm(n, 10.6 - 0.4 * is_intol_latent, 1.5))), 1)
na_val   <- round(rnorm(n, 138, 4.5), 0)
k_val    <- round(pmin(6.2, pmax(2.9, rnorm(n, 4.2 + 0.2 * is_intol_latent, 0.5))), 1)
ph_val   <- round(pmin(7.50, pmax(7.12, rnorm(n, 7.33 - 0.03 * is_intol_latent, 0.06))), 2)
pao2     <- round(pmax(58, rnorm(n, 92 - 6 * is_intol_latent, 18)), 0)
paco2    <- round(pmax(24, rnorm(n, 36 + 2 * is_intol_latent, 6)), 0)

# Baseline hemodynamics (T1)
map_t1   <- round(pmax(50, rnorm(n, 61 - 1.5 * is_intol_latent, 5.5)), 0)
hr_t1    <- round(pmax(68, rnorm(n, 108 + 5 * is_intol_latent, 14)), 0)
cvp_t1   <- round(pmax(2,  rnorm(n, 8.5 + 2.5 * is_intol_latent, 2.5)), 0)
vti_t1   <- round(pmax(10, rnorm(n, 14.2 - 0.6 * is_intol_latent, 2.1)), 1)
tapse_t1 <- round(pmax(16, rnorm(n, 20.5 - 0.8 * is_intol_latent, 2.0)), 1)
ivc_t1   <- round(pmin(2.8, pmax(1.1, rnorm(n, 1.75 + 0.35 * is_intol_latent, 0.28))), 2)

# PVPI trajectory (T1 -> T2 PLR -> T3 2 min -> T4 20 min)
pvpi_t1 <- round(pmin(58, pmax(12, rnorm(n, 26 + 13 * is_intol_latent, 6.5))), 1)
pvpi_t2 <- round(pmin(66, pmax(14, pvpi_t1 + rnorm(n, 4 + 5 * is_intol_latent, 3.0))), 1)
pvpi_t3 <- round(pmin(82, pmax(16, pvpi_t1 + rnorm(n, 8 + 18 * is_intol_latent, 5.5))), 1)
pvpi_t4 <- round(pmin(84, pmax(15, pvpi_t3 + rnorm(n, -2 + 3 * is_intol_latent, 3.5))), 1)

# LVOT-VTI & MAP trajectories (T2-T4)
d_vti_pct <- rnorm(n, 16.5 - 2.0 * is_intol_latent, 4.8)
vti_t2 <- round(vti_t1 * (1 + d_vti_pct / 100), 1)
vti_t3 <- round(vti_t1 * (1 + (d_vti_pct + rnorm(n, 2.0, 2.5)) / 100), 1)
vti_t4 <- round(vti_t3 - rnorm(n, 0.8 + 0.6 * is_intol_latent, 0.9), 1)

map_t2 <- round(map_t1 + rnorm(n, 5.5, 3.0), 0)
map_t3 <- round(map_t1 + rnorm(n, 9.0 - 1.5 * is_intol_latent, 4.0), 0)
map_t4 <- round(map_t3 - rnorm(n, 1.5 + 1.0 * is_intol_latent, 2.5), 0)

# VExUS grades (0-3) correlated with PVPI
pvpi_to_vexus <- function(p, baseline = FALSE) {
  if (baseline) {
    ifelse(p >= 34, 1L, 0L)
  } else {
    cut(
      p + rnorm(length(p), 0, 5.5),
      breaks = c(-Inf, 28, 44, 58, Inf),
      labels = 0:3
    ) |> as.character() |> as.integer()
  }
}

vexus_t1 <- pvpi_to_vexus(pvpi_t1, baseline = TRUE)
vexus_t3 <- pvpi_to_vexus(pvpi_t3, baseline = FALSE)
vexus_t4 <- pvpi_to_vexus(pvpi_t4, baseline = FALSE)

# Derived intolerance flag matching analysis definition
intol_obs <- as.integer(pvpi_t3 >= 50 | pvpi_t4 >= 50)

# Clinical outcomes driven by intolerance + APACHE II
p_aki <- plogis(-2.8 + 1.8 * intol_obs + 0.08 * apache)
aki_bin <- rbinom(n, 1, p_aki)
kdigo <- ifelse(aki_bin == 0, NA_integer_, sample(1:3, n, replace = TRUE, prob = c(0.45, 0.30, 0.25)))
aki_day <- ifelse(aki_bin == 0, NA_real_, sample(1:6, n, replace = TRUE))

p_rrt <- ifelse(aki_bin == 1, plogis(-1.8 + 1.3 * intol_obs + 0.06 * apache), 0.0)
rrt_bin <- rbinom(n, 1, p_rrt)

p_d7  <- plogis(-3.2 + 1.0 * intol_obs + 0.07 * apache)
d7_bin <- rbinom(n, 1, p_d7)
p_d28 <- ifelse(d7_bin == 1, 1.0, plogis(-2.2 + 1.1 * intol_obs + 0.06 * apache))
d28_bin <- rbinom(n, 1, p_d28)

mv_days <- round(pmax(1, rgamma(n, shape = 3, scale = 1.6 + 0.9 * intol_obs)), 1)
vfd_28  <- ifelse(d28_bin == 1, 0, round(pmax(0, 28 - mv_days), 1))
vaso_fd <- ifelse(d28_bin == 1, 0, round(pmax(0, 28 - pmax(1, rnorm(n, 4 + 3 * intol_obs, 2.2))), 1))
icu_los <- round(pmax(2, mv_days + rnorm(n, 3.2 + 1.8 * intol_obs, 2.0)), 1)
sofa_d7 <- ifelse(d7_bin == 1, NA_real_, round(pmax(1, sofa_adm - rnorm(n, 3.0 - 1.8 * intol_obs, 2.0)), 0))
fb_72h  <- round(rnorm(n, 1850 + 1650 * intol_obs, 950), 0)

synthetic_df <- data.frame(
  id        = id,
  age       = age,
  sex       = sex,
  bmi       = bmi,
  apache    = apache,
  sofa_adm  = sofa_adm,
  sofa_d7   = sofa_d7,
  lactate   = lactate,
  creat     = creat,
  bun       = bun,
  hb        = hb,
  na        = na_val,
  k         = k_val,
  ph        = ph_val,
  pao2      = pao2,
  paco2     = paco2,
  map_t1    = map_t1,
  hr_t1     = hr_t1,
  cvp_t1    = cvp_t1,
  vti_t1    = vti_t1,
  tapse_t1  = tapse_t1,
  ivc_t1    = ivc_t1,
  pvpi_t1   = pvpi_t1,
  vexus_t1  = vexus_t1,
  map_t2    = map_t2,
  vti_t2    = vti_t2,
  pvpi_t2   = pvpi_t2,
  map_t3    = map_t3,
  vti_t3    = vti_t3,
  pvpi_t3   = pvpi_t3,
  vexus_t3  = vexus_t3,
  map_t4    = map_t4,
  vti_t4    = vti_t4,
  pvpi_t4   = pvpi_t4,
  vexus_t4  = vexus_t4,
  aki       = ifelse(aki_bin == 1, "Yes", "No"),
  kdigo     = kdigo,
  aki_day   = aki_day,
  rrt       = ifelse(rrt_bin == 1, "Yes", "No"),
  mv_days   = mv_days,
  vfd_28    = vfd_28,
  vaso_fd   = vaso_fd,
  icu_los   = icu_los,
  fb_72h    = fb_72h,
  dead_d7   = ifelse(d7_bin == 1, "Dead", "Alive"),
  dead_d28  = ifelse(d28_bin == 1, "Dead", "Alive"),
  stringsAsFactors = FALSE
)

out_path <- file.path(out_dir, "synthetic_icu_cohort.csv")
write.csv(synthetic_df, out_path, row.names = FALSE)
cat(sprintf("Synthetic ICU cohort (n = %d; Tolerant = %d, Intolerant = %d) saved to: %s\n",
            n, sum(intol_obs == 0), sum(intol_obs == 1), out_path))
