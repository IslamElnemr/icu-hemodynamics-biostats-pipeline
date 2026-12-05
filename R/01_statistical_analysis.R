# ==============================================================================
# 01_statistical_analysis.R
# Reproducible ICU Hemodynamics & Venous Congestion Biostatistics Pipeline
# Generates Tables 1-10 and APACHE-II-adjusted sensitivity analyses.
# Demonstrates: Mixed-Effects Models (lme4/emmeans), Repeated-Measures
# Correlation (rmcorr), ROC/DeLong Tests (pROC), Firth Penalized Logistic
# Regression (logistf), Newcombe-Wilson RD CIs, and Hodges-Lehmann estimates.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(car)
  library(effectsize)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(rmcorr)
  library(pROC)
  library(logistf)
})

source(file.path("R", "00_load_data.R"))

tables_dir <- file.path("output", "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

df <- load_icu_cohort()

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------
compare_continuous <- function(data, var, label, digits = 1, r_digits = 2) {
  x_all <- na.omit(data[[var]])
  x0    <- na.omit(data[[var]][data$intol == 0])
  x1    <- na.omit(data[[var]][data$intol == 1])

  # Note: Automated Shapiro-Wilk screening is paired with visual Q-Q inspection
  # in applied clinical workflows.
  sw0 <- shapiro.test(x0)$p.value
  sw1 <- shapiro.test(x1)$p.value
  is_norm <- (sw0 >= 0.05) && (sw1 >= 0.05)

  f_num <- paste0("%.", digits, "f")

  if (is_norm) {
    lev_p  <- car::leveneTest(data[[var]] ~ data$group)$`Pr(>F)`[1]
    eq_var <- lev_p >= 0.05
    tt     <- t.test(x1, x0, var.equal = eq_var)
    cd     <- effectsize::cohens_d(x1, x0, pooled_sd = eq_var, ci = 0.95)
    df_str <- if (eq_var) sprintf("%d", round(tt$parameter)) else sprintf("%.2f", tt$parameter)

    tibble(
      Characteristic = label,
      Overall        = sprintf(paste0(f_num, " \u00b1 ", f_num), mean(x_all), sd(x_all)),
      Tolerant       = sprintf(paste0(f_num, " \u00b1 ", f_num), mean(x0), sd(x0)),
      Intolerant     = sprintf(paste0(f_num, " \u00b1 ", f_num), mean(x1), sd(x1)),
      Test_Statistic = sprintf("t(%s) = %.2f", df_str, tt$statistic),
      p_value        = fmt_p(tt$p.value),
      Effect_Size    = sprintf(
        "MD %s (%s to %s); d = %.2f (%.2f to %.2f)",
        sprintf(f_num, mean(x1) - mean(x0)),
        sprintf(f_num, tt$conf.int[1]),
        sprintf(f_num, tt$conf.int[2]),
        cd$Cohens_d, cd$CI_low, cd$CI_high
      )
    )
  } else {
    wt   <- suppressWarnings(wilcox.test(x0, x1, exact = FALSE, conf.int = TRUE))
    n0   <- length(x0)
    n1   <- length(x1)
    U0   <- unname(wt$statistic)
    r    <- 1 - 2 * U0 / (n0 * n1)
    se_z <- sqrt((n0 + n1 + 1) / (3 * n0 * n1))
    r_ci <- if (abs(r) >= 1) c(r, r) else tanh(atanh(r) + c(-1, 1) * qnorm(0.975) * se_z)
    f_r  <- paste0("%.", r_digits, "f")

    tibble(
      Characteristic = label,
      Overall = sprintf(
        paste0(f_num, " (", f_num, "\u2013", f_num, ")"),
        median(x_all), quantile(x_all, 0.25), quantile(x_all, 0.75)
      ),
      Tolerant = sprintf(
        paste0(f_num, " (", f_num, "\u2013", f_num, ")"),
        median(x0), quantile(x0, 0.25), quantile(x0, 0.75)
      ),
      Intolerant = sprintf(
        paste0(f_num, " (", f_num, "\u2013", f_num, ")"),
        median(x1), quantile(x1, 0.25), quantile(x1, 0.75)
      ),
      Test_Statistic = sprintf("U = %.1f", U0),
      p_value        = fmt_p(wt$p.value),
      Effect_Size    = sprintf(
        paste0("HL %s (%s to %s); r = ", f_r, " (", f_r, " to ", f_r, ")"),
        sprintf(f_num, -wt$estimate),
        sprintf(f_num, -wt$conf.int[2]),
        sprintf(f_num, -wt$conf.int[1]),
        r, r_ci[1], r_ci[2]
      )
    )
  }
}

compare_binary <- function(data, var, label, effect = c("OR", "RD")) {
  effect <- match.arg(effect)
  x0 <- data[[var]][data$intol == 0]
  x1 <- data[[var]][data$intol == 1]
  e0 <- sum(x0, na.rm = TRUE); n0 <- sum(!is.na(x0))
  e1 <- sum(x1, na.rm = TRUE); n1 <- sum(!is.na(x1))
  ea <- e0 + e1; na_tot <- n0 + n1

  tab     <- matrix(c(e1, n1 - e1, e0, n0 - e0), nrow = 2, byrow = TRUE)
  chi     <- suppressWarnings(chisq.test(tab, correct = FALSE))
  use_chi <- all(chi$expected >= 5)
  ft      <- fisher.test(tab)

  stat_str <- if (use_chi) sprintf("chi2(1) = %.2f", chi$statistic) else "Fisher's exact"
  p_val    <- if (use_chi) chi$p.value else ft$p.value

  if (effect == "OR") {
    eff_str <- sprintf("OR %.2f (%.2f to %.2f)", ft$estimate, ft$conf.int[1], ft$conf.int[2])
  } else {
    z <- qnorm(0.975)
    wilson <- function(e, n) {
      p    <- e / n
      d    <- 1 + z^2 / n
      c_pt <- (p + z^2 / (2 * n)) / d
      half <- z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n) / d
      c(p, c_pt - half, c_pt + half)
    }
    w1 <- wilson(e1, n1)
    w0 <- wilson(e0, n0)
    rd <- w1[1] - w0[1]
    lo <- rd - sqrt((w1[1] - w1[2])^2 + (w0[3] - w0[1])^2)
    hi <- rd + sqrt((w1[3] - w1[1])^2 + (w0[1] - w0[2])^2)
    eff_str <- sprintf("RD %.1f pp (%.1f to %.1f)", 100 * rd, 100 * lo, 100 * hi)
  }

  tibble(
    Characteristic = label,
    Overall        = sprintf("%d (%.1f%%)", ea, 100 * ea / na_tot),
    Tolerant       = sprintf("%d (%.1f%%)", e0, 100 * e0 / n0),
    Intolerant     = sprintf("%d (%.1f%%)", e1, 100 * e1 / n1),
    Test_Statistic = stat_str,
    p_value        = fmt_p(p_val),
    Effect_Size    = eff_str
  )
}

wilcox_paired_nz <- function(later, earlier) {
  d  <- later - earlier
  nz <- d[!is.na(d) & d != 0]
  if (length(nz) == 0) {
    return(c(pseudomedian = 0, V = 0, p_raw = 1))
  }
  wt <- suppressWarnings(wilcox.test(nz, conf.int = TRUE))
  c(
    pseudomedian = unname(wt$estimate),
    V            = unname(wt$statistic),
    p_raw        = wt$p.value
  )
}

boot_spearman <- function(x, y, B = 2000, seed = 42) {
  set.seed(seed)
  keep <- complete.cases(x, y)
  x <- x[keep]; y <- y[keep]
  n  <- length(x)
  r0 <- suppressWarnings(cor.test(x, y, method = "spearman"))
  kt <- suppressWarnings(cor.test(x, y, method = "kendall"))
  bs <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  })
  ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  tibble(
    rho    = unname(r0$estimate),
    ci_lo  = unname(ci[1]),
    ci_hi  = unname(ci[2]),
    S      = unname(r0$statistic),
    p      = r0$p.value,
    tau_b  = unname(kt$estimate),
    p_tau  = kt$p.value
  )
}

cohen_kappa_2x2 <- function(a, b) {
  tab   <- table(factor(a, levels = c(0, 1)), factor(b, levels = c(0, 1)))
  n     <- sum(tab)
  po    <- sum(diag(tab)) / n
  pe    <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  k     <- (po - pe) / (1 - pe)
  p_i   <- rowSums(tab) / n
  p_j   <- colSums(tab) / n
  p_ij  <- tab / n
  a_sum <- sum(diag(p_ij) * (1 - (p_i + p_j) * (1 - k))^2)
  b_sum <- (1 - k)^2 * (p_ij[1, 2] * (p_i[2] + p_j[1])^2 + p_ij[2, 1] * (p_i[1] + p_j[2])^2)
  c_sum <- (k - pe * (1 - k))^2
  se    <- sqrt(max(0, (a_sum + b_sum - c_sum) / n)) / (1 - pe)
  ci    <- pmin(1, pmax(-1, k + c(-1, 1) * qnorm(0.975) * se))
  disc  <- tab[1, 2] + tab[2, 1]
  mc_p  <- if (disc == 0) 1.0 else binom.test(tab[1, 2], disc)$p.value
  list(table = tab, agreement = 100 * po, kappa = k, ci = ci, mcnemar_p = mc_p)
}

# ------------------------------------------------------------------------------
# Table 1: Baseline demographics, severity scores, and laboratory characteristics
# ------------------------------------------------------------------------------
table1 <- bind_rows(
  compare_continuous(df, "age",      "Age, years",            digits = 1),
  compare_binary(df,     "female",   "Female sex, n (%)",     effect = "OR"),
  compare_continuous(df, "bmi",      "BMI, kg/m2",            digits = 1),
  compare_continuous(df, "apache",   "APACHE II score",       digits = 1),
  compare_continuous(df, "sofa_adm", "SOFA score, admission", digits = 1),
  compare_continuous(df, "lactate",  "Lactate, mmol/L",       digits = 1),
  compare_continuous(df, "creat",    "Creatinine, mg/dL",     digits = 2),
  compare_continuous(df, "bun",      "BUN, mg/dL",            digits = 1),
  compare_continuous(df, "hb",       "Hemoglobin, g/dL",      digits = 1),
  compare_continuous(df, "na",       "Sodium, mEq/L",         digits = 1),
  compare_continuous(df, "k",        "Potassium, mEq/L",      digits = 1),
  compare_continuous(df, "ph",       "Arterial pH",           digits = 2),
  compare_continuous(df, "pao2",     "PaO2, mmHg",            digits = 1),
  compare_continuous(df, "paco2",    "PaCO2, mmHg",           digits = 1)
)
write.csv(table1, file.path(tables_dir, "Table1_baseline_demographics.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 2: Baseline (T1) and post-PLR (T2) hemodynamic and congestion variables
# ------------------------------------------------------------------------------
table2 <- bind_rows(
  compare_continuous(df, "map_t1",     "MAP, mmHg",                         digits = 1),
  compare_continuous(df, "hr_t1",      "Heart rate, bpm",                   digits = 1),
  compare_continuous(df, "cvp_t1",     "CVP, mmHg",                         digits = 1),
  compare_continuous(df, "vti_t1",     "LVOT-VTI, cm",                      digits = 1),
  compare_continuous(df, "tapse_t1",   "TAPSE, mm",                         digits = 1),
  compare_continuous(df, "ivc_t1",     "IVC maximal diameter, cm",          digits = 1),
  compare_continuous(df, "pvpi_t1",    "PVPI, %",                           digits = 1),
  compare_binary(df,     "vexus_t1",   "VExUS grade 1 at T1 (IVC >= 2 cm)", effect = "OR"),
  compare_continuous(df, "vti_t2",     "LVOT-VTI after PLR (T2), cm",       digits = 1),
  compare_continuous(df, "d_vti_plr",  "Delta LVOT-VTI with PLR, %",        digits = 1),
  compare_continuous(df, "pvpi_t2",    "PVPI after PLR (T2), %",            digits = 1),
  compare_continuous(df, "d_pvpi_plr", "Delta PVPI with PLR (T2 - T1), pp", digits = 1)
)
write.csv(table2, file.path(tables_dir, "Table2_baseline_hemodynamics.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 3 & Table 3B: Repeated-measures Friedman and Holm-adjusted Wilcoxon tests
# ------------------------------------------------------------------------------
run_friedman_row <- function(data, cols, label) {
  mat <- as.matrix(data[, cols])
  ft  <- friedman.test(mat)
  W   <- unname(ft$statistic) / (nrow(mat) * (ncol(mat) - 1))
  med_iqr <- sapply(cols, function(cl) {
    v <- na.omit(data[[cl]])
    sprintf("%.1f (%.1f\u2013%.1f)", median(v), quantile(v, 0.25), quantile(v, 0.75))
  })
  tibble(
    Variable   = label,
    T1         = med_iqr[1],
    T2         = if (length(cols) == 4) med_iqr[2] else "NM",
    T3         = if (length(cols) == 4) med_iqr[3] else med_iqr[2],
    T4         = if (length(cols) == 4) med_iqr[4] else med_iqr[3],
    Friedman   = sprintf("%.2f (%d)", ft$statistic, ft$parameter),
    p_value    = fmt_p(ft$p.value),
    Kendalls_W = sprintf("%.2f", W)
  )
}

table3 <- bind_rows(
  run_friedman_row(df, c("pvpi_t1", "pvpi_t2", "pvpi_t3", "pvpi_t4"), "PVPI, %"),
  run_friedman_row(df, c("vti_t1",  "vti_t2",  "vti_t3",  "vti_t4"),  "LVOT-VTI, cm"),
  run_friedman_row(df, c("map_t1",  "map_t2",  "map_t3",  "map_t4"),  "MAP, mmHg"),
  run_friedman_row(df, c("vexus_t1", "vexus_t3", "vexus_t4"),         "VExUS grade"),
  tibble(
    Variable   = "VExUS grade >= 2, n (%)",
    T1         = sprintf("%d (%.1f%%)", sum(df$vexus_t1 >= 2), 100 * mean(df$vexus_t1 >= 2)),
    T2         = "NM",
    T3         = sprintf("%d (%.1f%%)", sum(df$vexus_t3 >= 2), 100 * mean(df$vexus_t3 >= 2)),
    T4         = sprintf("%d (%.1f%%)", sum(df$vexus_t4 >= 2), 100 * mean(df$vexus_t4 >= 2)),
    Friedman   = "",
    p_value    = "",
    Kendalls_W = ""
  )
)
write.csv(table3, file.path(tables_dir, "Table3_timepoints_friedman.csv"), row.names = FALSE)

run_posthoc_block <- function(data, cols, tps, label) {
  combs <- combn(seq_along(cols), 2)
  rows  <- lapply(seq_len(ncol(combs)), function(i) {
    e_idx <- combs[1, i]
    l_idx <- combs[2, i]
    res   <- wilcox_paired_nz(data[[cols[l_idx]]], data[[cols[e_idx]]])
    tibble(
      Variable     = label,
      Comparison   = paste(tps[l_idx], "vs", tps[e_idx]),
      Pseudomedian = round(res["pseudomedian"], 2),
      Wilcoxon_V   = round(res["V"], 1),
      p_raw        = res["p_raw"]
    )
  })
  bind_rows(rows) %>%
    mutate(Holm_p = fmt_p(p.adjust(p_raw, method = "holm"))) %>%
    select(-p_raw)
}

table3b <- bind_rows(
  run_posthoc_block(df, c("pvpi_t1", "pvpi_t2", "pvpi_t3", "pvpi_t4"), c("T1", "T2", "T3", "T4"), "PVPI, %"),
  run_posthoc_block(df, c("vti_t1",  "vti_t2",  "vti_t3",  "vti_t4"),  c("T1", "T2", "T3", "T4"), "LVOT-VTI, cm"),
  run_posthoc_block(df, c("map_t1",  "map_t2",  "map_t3",  "map_t4"),  c("T1", "T2", "T3", "T4"), "MAP, mmHg"),
  run_posthoc_block(df, c("vexus_t1", "vexus_t3", "vexus_t4"),         c("T1", "T3", "T4"),       "VExUS grade")
)
write.csv(table3b, file.path(tables_dir, "Table3B_posthoc_wilcoxon.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 4: Descriptive linear mixed model of PVPI trajectories
# ------------------------------------------------------------------------------
pvpi_long <- df %>%
  select(id, group, pvpi_t1, pvpi_t2, pvpi_t3, pvpi_t4) %>%
  pivot_longer(
    cols      = starts_with("pvpi_"),
    names_to  = "time",
    values_to = "pvpi"
  ) %>%
  mutate(
    time = factor(time, levels = c("pvpi_t1", "pvpi_t2", "pvpi_t3", "pvpi_t4"),
                  labels = c("T1", "T2", "T3", "T4")),
    id   = factor(id)
  )

lmm_pvpi <- lmerTest::lmer(pvpi ~ time * group + (1 | id), data = pvpi_long, REML = TRUE)
lmm_aov  <- anova(lmm_pvpi, type = 3, ddf = "Satterthwaite")
sw_resid <- shapiro.test(residuals(lmm_pvpi))

emm_grp_by_time <- emmeans::emmeans(lmm_pvpi, ~ group | time)
con_between     <- summary(
  pairs(emm_grp_by_time, reverse = TRUE, adjust = "bonferroni"),
  infer = c(TRUE, TRUE)
)
emm_time_by_grp <- emmeans::emmeans(lmm_pvpi, ~ time | group)
con_within      <- summary(
  emmeans::contrast(emm_time_by_grp, method = "trt.vs.ctrl", ref = 1, adjust = "bonferroni"),
  infer = c(TRUE, TRUE)
)

write.csv(as.data.frame(lmm_aov),     file.path(tables_dir, "Table4_LMM_anova.csv"), row.names = TRUE)
write.csv(as.data.frame(con_between), file.path(tables_dir, "Table4_LMM_between_group.csv"), row.names = FALSE)
write.csv(as.data.frame(con_within),  file.path(tables_dir, "Table4_LMM_within_group.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 5 & Table 6: PVPI vs VExUS correlation and agreement (Dynamic N!)
# ------------------------------------------------------------------------------
sp_t1 <- boot_spearman(df$pvpi_t1, df$vexus_t1)
sp_t3 <- boot_spearman(df$pvpi_t3, df$vexus_t3)
sp_t4 <- boot_spearman(df$pvpi_t4, df$vexus_t4)
sp_d  <- boot_spearman(df$pvpi_t3 - df$pvpi_t1, df$vexus_t3 - df$vexus_t1)

rm_long <- df %>%
  select(id, pvpi_t1, pvpi_t3, pvpi_t4, vexus_t1, vexus_t3, vexus_t4) %>%
  pivot_longer(
    cols          = -id,
    names_to      = c(".value", "tp"),
    names_pattern = "(pvpi|vexus)_(t[134])"
  ) %>%
  mutate(id = factor(id))

rmc          <- rmcorr::rmcorr(participant = id, measure1 = vexus, measure2 = pvpi, dataset = rm_long)
rmc_lm       <- lm(pvpi ~ id + vexus, data = rm_long)
rmc_slope    <- coef(rmc_lm)["vexus"]
rmc_slope_ci <- confint(rmc_lm)["vexus", ]

n_tot <- nrow(df)
table5 <- tibble(
  Analysis     = c(
    "PVPI vs VExUS grade at T1",
    "PVPI vs VExUS grade at T3",
    "PVPI vs VExUS grade at T4",
    "Delta PVPI vs Delta VExUS (T1 -> T3)",
    "Repeated-measures correlation (T1, T3, T4)"
  ),
  Observations = c(
    as.character(n_tot),
    as.character(n_tot),
    as.character(n_tot),
    as.character(n_tot),
    sprintf("%d (%d patients)", nrow(rm_long), n_tot)
  ),
  Coefficient  = c(
    sprintf("rho = %.3f (%.3f to %.3f)", sp_t1$rho, sp_t1$ci_lo, sp_t1$ci_hi),
    sprintf("rho = %.3f (%.3f to %.3f)", sp_t3$rho, sp_t3$ci_lo, sp_t3$ci_hi),
    sprintf("rho = %.3f (%.3f to %.3f)", sp_t4$rho, sp_t4$ci_lo, sp_t4$ci_hi),
    sprintf("rho = %.3f (%.3f to %.3f)", sp_d$rho,  sp_d$ci_lo,  sp_d$ci_hi),
    sprintf("r_rm = %.3f (%.3f to %.3f)", rmc$r, rmc$CI[1], rmc$CI[2])
  ),
  Statistic = c(
    sprintf("S = %.1f", sp_t1$S),
    sprintf("S = %.1f", sp_t3$S),
    sprintf("S = %.1f", sp_t4$S),
    sprintf("S = %.1f", sp_d$S),
    sprintf("df = %d", rmc$df)
  ),
  p_value = fmt_p(c(sp_t1$p, sp_t3$p, sp_t4$p, sp_d$p, rmc$p)),
  Kendall_tau_b = c(
    sprintf("%.3f (%s)", sp_t1$tau_b, fmt_p(sp_t1$p_tau)),
    sprintf("%.3f (%s)", sp_t3$tau_b, fmt_p(sp_t3$p_tau)),
    sprintf("%.3f (%s)", sp_t4$tau_b, fmt_p(sp_t4$p_tau)),
    "\u2014",
    "\u2014"
  )
)
write.csv(table5, file.path(tables_dir, "Table5_correlations.csv"), row.names = FALSE)

# Table 6 cross-classification and Cohen's kappa
make_t6_block <- function(pvpi, vexus, tp_label) {
  cat_p <- cut(pvpi, breaks = c(-Inf, 29.9999, 49.9999, Inf), labels = c("<30%", "30-49%", ">=50%"))
  tab   <- table(PVPI = cat_p, VExUS = factor(vexus, levels = 0:3))
  as_tibble(as.data.frame.matrix(tab), rownames = "PVPI_category") %>%
    mutate(Timepoint = tp_label, Total = rowSums(across(where(is.numeric)))) %>%
    select(Timepoint, PVPI_category, `0`, `1`, `2`, `3`, Total)
}
table6 <- bind_rows(
  make_t6_block(df$pvpi_t1, df$vexus_t1, "T1"),
  make_t6_block(df$pvpi_t3, df$vexus_t3, "T3"),
  make_t6_block(df$pvpi_t4, df$vexus_t4, "T4")
)
write.csv(table6, file.path(tables_dir, "Table6_cross_classification.csv"), row.names = FALSE)

kappa_t3 <- cohen_kappa_2x2(as.integer(df$pvpi_t3 >= 50), as.integer(df$vexus_t3 >= 2))
kappa_t4 <- cohen_kappa_2x2(as.integer(df$pvpi_t4 >= 50), as.integer(df$vexus_t4 >= 2))

# ------------------------------------------------------------------------------
# Table 7: ROC analysis of pre-fluid-challenge predictors (Consistent Cutoff!)
# ------------------------------------------------------------------------------
roc_summary <- function(response, predictor, pred_label, ref_label) {
  rc <- pROC::roc(response, predictor, direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(rc, method = "delong"))
  wt <- suppressWarnings(wilcox.test(predictor[response == 1], predictor[response == 0]))
  ci_includes_half <- (ci[1] <= 0.5) && (ci[3] >= 0.5)

  if (ci_includes_half) {
    tibble(
      Predictor = pred_label, Reference = ref_label,
      AUC_95CI  = sprintf("%.3f (%.3f to %.3f)", ci[2], ci[1], ci[3]),
      p_value   = fmt_p(wt$p.value),
      Cutoff = "\u2014", Sensitivity = "\u2014", Specificity = "\u2014", PPV = "\u2014", NPV = "\u2014"
    )
  } else {
    best     <- pROC::coords(rc, "best", best.method = "youden", ret = "threshold", transpose = FALSE)[1, 1]
    pred_pos <- as.integer(predictor >= best)
    tp <- sum(pred_pos == 1 & response == 1)
    fp <- sum(pred_pos == 1 & response == 0)
    tn <- sum(pred_pos == 0 & response == 0)
    fn <- sum(pred_pos == 0 & response == 1)

    fmt_exact <- function(x, n) {
      bt <- binom.test(x, n)
      sprintf("%.1f (%.1f\u2013%.1f)", 100 * x / n, 100 * bt$conf.int[1], 100 * bt$conf.int[2])
    }

    tibble(
      Predictor   = pred_label, Reference = ref_label,
      AUC_95CI    = sprintf("%.3f (%.3f to %.3f)", ci[2], ci[1], ci[3]),
      p_value     = fmt_p(wt$p.value),
      Cutoff      = sprintf(">= %.2f", best),
      Sensitivity = fmt_exact(tp, tp + fn),
      Specificity = fmt_exact(tn, tn + fp),
      PPV         = fmt_exact(tp, tp + fp),
      NPV         = fmt_exact(tn, tn + fn)
    )
  }
}

table7 <- bind_rows(
  roc_summary(df$intol,      df$pvpi_t1,    "PVPI at T1",                "PVPI >= 50% at T3/T4 (primary)"),
  roc_summary(df$intol,      df$vexus_t1,   "VExUS grade at T1",         "PVPI >= 50% at T3/T4 (primary)"),
  roc_summary(df$intol,      df$pvpi_t2,    "PVPI after PLR (T2)",       "PVPI >= 50% at T3/T4 (primary)"),
  roc_summary(df$intol,      df$d_pvpi_plr, "Delta PVPI with PLR",       "PVPI >= 50% at T3/T4 (primary)"),
  roc_summary(df$vexus_cong, df$pvpi_t1,    "PVPI at T1",                "VExUS >= 2 at T3/T4 (sensitivity)"),
  roc_summary(df$vexus_cong, df$vexus_t1,   "VExUS grade at T1",         "VExUS >= 2 at T3/T4 (sensitivity)")
)
write.csv(table7, file.path(tables_dir, "Table7_ROC_analysis.csv"), row.names = FALSE)

rc_pvpi_t1  <- pROC::roc(df$intol,      df$pvpi_t1,  direction = "<", quiet = TRUE)
rc_pvpi_t2  <- pROC::roc(df$intol,      df$pvpi_t2,  direction = "<", quiet = TRUE)
rc_vexus_t1 <- pROC::roc(df$intol,      df$vexus_t1, direction = "<", quiet = TRUE)
rc_s_pvpi   <- pROC::roc(df$vexus_cong, df$pvpi_t1,  direction = "<", quiet = TRUE)
rc_s_vexus  <- pROC::roc(df$vexus_cong, df$vexus_t1, direction = "<", quiet = TRUE)

delong_primary <- pROC::roc.test(rc_pvpi_t1, rc_vexus_t1, method = "delong", paired = TRUE)
delong_t1_t2   <- pROC::roc.test(rc_pvpi_t1, rc_pvpi_t2,  method = "delong", paired = TRUE)
delong_sens    <- pROC::roc.test(rc_s_pvpi,  rc_s_vexus,  method = "delong", paired = TRUE)

# ------------------------------------------------------------------------------
# Table 8: Clinical outcomes (unadjusted) and post-challenge fluid balance
# ------------------------------------------------------------------------------
kdigo_tab <- table(df$kdigo, df$group)
kdigo_ffh <- fisher.test(kdigo_tab)

table8 <- bind_rows(
  compare_binary(df,     "aki",      "AKI within 7 days (KDIGO), n (%)",         effect = "RD"),
  compare_binary(df,     "rrt",      "Renal replacement therapy, n (%)",         effect = "RD"),
  compare_binary(df,     "dead_d7",  "7-day all-cause mortality, n (%)",         effect = "RD"),
  compare_binary(df,     "dead_d28", "28-day all-cause mortality, n (%)",        effect = "RD"),
  compare_continuous(df, "mv_days",  "Duration of mechanical ventilation, days", digits = 1, r_digits = 3),
  compare_continuous(df, "vaso_fd",  "Vasopressor-free days to day 28",          digits = 1, r_digits = 3),
  compare_continuous(df, "vfd_28",   "Ventilator-free days to day 28 (VFD-28)",  digits = 1, r_digits = 3),
  compare_continuous(df, "icu_los",  "ICU length of stay, days",                 digits = 1),
  compare_continuous(df, "sofa_d7",  "SOFA score, day 7",                        digits = 1),
  compare_continuous(df, "fb_72h",   "Cumulative fluid balance at 72 h, mL",     digits = 0)
)
write.csv(table8, file.path(tables_dir, "Table8_clinical_outcomes.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 9: Firth-penalized logistic regression for AKI (Profile Penalized Likelihood CIs)
# ------------------------------------------------------------------------------
extract_firth <- function(mod, model_label) {
  idx <- seq_along(coef(mod))[-1]
  tibble(
    Model    = model_label,
    Variable = names(coef(mod))[idx],
    OR       = round(exp(coef(mod)[idx]), 2),
    CI_low   = round(exp(mod$ci.lower[idx]), 2),
    CI_high  = round(exp(mod$ci.upper[idx]), 2),
    p_PPL    = fmt_p(mod$prob[idx])
  )
}

m_aki_unadj <- logistf::logistf(aki ~ intol, data = df, pl = TRUE)
m_aki_ap    <- logistf::logistf(aki ~ intol + apache, data = df, pl = TRUE)
m_aki_cr    <- logistf::logistf(aki ~ intol + creat, data = df, pl = TRUE)
m_aki_both  <- logistf::logistf(aki ~ intol + apache + creat, data = df, pl = TRUE)

table9 <- bind_rows(
  extract_firth(m_aki_unadj, "Unadjusted"),
  extract_firth(m_aki_ap,    "Adjusted for APACHE II"),
  extract_firth(m_aki_cr,    "Adjusted for baseline creatinine"),
  extract_firth(m_aki_both,  "Adjusted for APACHE II + baseline creatinine")
)
write.csv(table9, file.path(tables_dir, "Table9_firth_AKI_PPL.csv"), row.names = FALSE)

vif_apache <- car::vif(glm(aki ~ intol + apache, data = df, family = binomial()))
bt_mod     <- logistf::logistf(aki ~ intol + apache + I(apache * log(apache)), data = df, pl = TRUE)

# ------------------------------------------------------------------------------
# Exploratory APACHE-II-adjusted sensitivity analyses for secondary outcomes
# ------------------------------------------------------------------------------
m_rrt_ap <- logistf::logistf(rrt ~ intol + apache, data = df, pl = TRUE)
rrt_adj  <- extract_firth(m_rrt_ap, "RRT adjusted for APACHE II")

cont_outcomes <- c("mv_days", "icu_los", "vfd_28", "vaso_fd", "sofa_d7", "fb_72h")
adj_secondary <- bind_rows(lapply(cont_outcomes, function(v) {
  sub   <- df[!is.na(df[[v]]), ]
  f_ols <- lm(reformulate(c("intol", "apache"), response = v), data = sub)
  f_rk  <- lm(rank(sub[[v]]) ~ sub$intol + rank(sub$apache))
  tibble(
    Outcome       = v,
    Spearman_APII = round(suppressWarnings(cor(sub$apache, sub[[v]], method = "spearman")), 3),
    OLS_beta      = round(coef(f_ols)["intol"], 2),
    OLS_CI_low    = round(confint(f_ols)["intol", 1], 2),
    OLS_CI_high   = round(confint(f_ols)["intol", 2], 2),
    OLS_p         = fmt_p(summary(f_ols)$coefficients["intol", 4]),
    Rank_ANCOVA_p = fmt_p(summary(f_rk)$coefficients["sub$intol", 4])
  )
}))
write.csv(adj_secondary, file.path(tables_dir, "Sensitivity_adjusted_secondary_outcomes.csv"), row.names = FALSE)
write.csv(rrt_adj,       file.path(tables_dir, "Sensitivity_adjusted_RRT.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Table 10: Per-protocol sensitivity analysis
# ------------------------------------------------------------------------------
df_pp <- df %>% filter(per_prot)

rc_pp_pvpi  <- pROC::roc(df_pp$intol, df_pp$pvpi_t1,  direction = "<", quiet = TRUE)
rc_pp_vexus <- pROC::roc(df_pp$intol, df_pp$vexus_t1, direction = "<", quiet = TRUE)
dl_pp       <- pROC::roc.test(rc_pp_pvpi, rc_pp_vexus, method = "delong", paired = TRUE)
sp_pp_t3    <- boot_spearman(df_pp$pvpi_t3, df_pp$vexus_t3)
sp_pp_t4    <- boot_spearman(df_pp$pvpi_t4, df_pp$vexus_t4)

fmt_ci3 <- function(x) sprintf("%.3f (%.3f to %.3f)", x[2], x[1], x[3])
bin_pp  <- function(var) {
  t_e <- sum(df_pp[[var]][df_pp$intol == 0]); t_n <- sum(df_pp$intol == 0)
  i_e <- sum(df_pp[[var]][df_pp$intol == 1]); i_n <- sum(df_pp$intol == 1)
  tab <- matrix(c(i_e, i_n - i_e, t_e, t_n - t_e), nrow = 2, byrow = TRUE)
  p   <- fisher.test(tab)$p.value
  sprintf("%d (%.1f%%) vs %d (%.1f%%); p = %s", t_e, 100 * t_e / t_n, i_e, 100 * i_e / i_n, fmt_p(p))
}
bin_full <- function(var) {
  t_e <- sum(df[[var]][df$intol == 0]); t_n <- sum(df$intol == 0)
  i_e <- sum(df[[var]][df$intol == 1]); i_n <- sum(df$intol == 1)
  tab <- matrix(c(i_e, i_n - i_e, t_e, t_n - t_e), nrow = 2, byrow = TRUE)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  p   <- if (all(chi$expected >= 5)) chi$p.value else fisher.test(tab)$p.value
  sprintf("%d (%.1f%%) vs %d (%.1f%%); p = %s", t_e, 100 * t_e / t_n, i_e, 100 * i_e / i_n, fmt_p(p))
}

table10 <- tibble(
  Analysis = c(
    "Patients analysed (tolerant / intolerant)",
    "AUC, PVPI at T1 (95% CI)",
    "AUC, VExUS grade at T1 (95% CI)",
    "DeLong test, PVPI T1 vs VExUS T1, p",
    "Spearman rho, PVPI vs VExUS at T3 (95% CI)",
    "Spearman rho, PVPI vs VExUS at T4 (95% CI)",
    "AKI within 7 days (KDIGO): tolerant vs intolerant",
    "Renal replacement therapy: tolerant vs intolerant",
    "28-day all-cause mortality: tolerant vs intolerant"
  ),
  Full_cohort = c(
    sprintf("%d (%d / %d)", nrow(df), sum(df$intol == 0), sum(df$intol == 1)),
    fmt_ci3(as.numeric(pROC::ci.auc(rc_pvpi_t1, method = "delong"))),
    fmt_ci3(as.numeric(pROC::ci.auc(rc_vexus_t1, method = "delong"))),
    fmt_p(delong_primary$p.value),
    sprintf("%.3f (%.3f to %.3f)", sp_t3$rho, sp_t3$ci_lo, sp_t3$ci_hi),
    sprintf("%.3f (%.3f to %.3f)", sp_t4$rho, sp_t4$ci_lo, sp_t4$ci_hi),
    bin_full("aki"),
    bin_full("rrt"),
    bin_full("dead_d28")
  ),
  Per_protocol = c(
    sprintf("%d (%d / %d)", nrow(df_pp), sum(df_pp$intol == 0), sum(df_pp$intol == 1)),
    fmt_ci3(as.numeric(pROC::ci.auc(rc_pp_pvpi, method = "delong"))),
    fmt_ci3(as.numeric(pROC::ci.auc(rc_pp_vexus, method = "delong"))),
    fmt_p(dl_pp$p.value),
    sprintf("%.3f (%.3f to %.3f)", sp_pp_t3$rho, sp_pp_t3$ci_lo, sp_pp_t3$ci_hi),
    sprintf("%.3f (%.3f to %.3f)", sp_pp_t4$rho, sp_pp_t4$ci_lo, sp_pp_t4$ci_hi),
    bin_pp("aki"),
    bin_pp("rrt"),
    bin_pp("dead_d28")
  )
)
write.csv(table10, file.path(tables_dir, "Table10_per_protocol_sensitivity.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Console summary of key diagnostics
# ------------------------------------------------------------------------------
cat("Analysis complete. Tables saved to:", normalizePath(tables_dir), "\n")
cat(sprintf("LMM residual Shapiro-Wilk: W = %.3f, p = %.3f\n", sw_resid$statistic, sw_resid$p.value))
cat(sprintf("rmcorr slope: %.2f (95%% CI %.2f to %.2f) percentage points per VExUS grade\n",
            rmc_slope, rmc_slope_ci[1], rmc_slope_ci[2]))
cat(sprintf("Agreement T3: %.1f%%, kappa = %.3f (%.3f to %.3f), exact McNemar p = %.3f\n",
            kappa_t3$agreement, kappa_t3$kappa, kappa_t3$ci[1], kappa_t3$ci[2], kappa_t3$mcnemar_p))
cat(sprintf("Agreement T4: %.1f%%, kappa = %.3f (%.3f to %.3f), exact McNemar p = %.3f\n",
            kappa_t4$agreement, kappa_t4$kappa, kappa_t4$ci[1], kappa_t4$ci[2], kappa_t4$mcnemar_p))
cat(sprintf("DeLong primary: Z = %.2f, p = %s | T1 vs T2: Z = %.2f, p = %s | Sens: Z = %.2f, p = %s\n",
            delong_primary$statistic, fmt_p(delong_primary$p.value),
            delong_t1_t2$statistic,   fmt_p(delong_t1_t2$p.value),
            delong_sens$statistic,    fmt_p(delong_sens$p.value)))
cat(sprintf("KDIGO Fisher-Freeman-Halton p = %s\n", fmt_p(kdigo_ffh$p.value)))
cat(sprintf("APACHE II VIF = %.2f; Box-Tidwell p = %.3f\n", vif_apache[1], bt_mod$prob["I(apache * log(apache))"]))
