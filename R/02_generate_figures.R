# ==============================================================================
# 02_generate_figures.R
# Reproduces publication-ready Figures 2-7 at 300 dpi from synthetic cohort.
#   Figure 2: Trajectories of PVPI, LVOT-VTI, and MAP (T1-T4)
#   Figure 3: Distribution of VExUS grades at T1, T3, and T4 by group
#   Figure 4: PVPI according to VExUS grade at T3 and T4
#   Figure 5: ROC curves of pre-fluid PVPI and VExUS grade
#   Figure 6: Binary clinical outcomes with 95% Wilson CIs
#   Figure 7: Continuous clinical outcomes and 72-h fluid balance
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(pROC)
  library(scales)
})

source(file.path("R", "00_load_data.R"))

fig_dir <- file.path("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

df <- load_icu_cohort()

grp_cols   <- c("Tolerant" = "#0072B2", "Intolerant" = "#D55E00")
grp_shapes <- c("Tolerant" = 16,        "Intolerant" = 17)
base_theme <- theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 12)
  )

# ------------------------------------------------------------------------------
# Figure 2: Trajectories of PVPI, LVOT-VTI, and MAP (T1-T4)
# ------------------------------------------------------------------------------
make_traj_panel <- function(data, prefix, ylab, add_ref50 = FALSE) {
  cols <- paste0(prefix, "_t", 1:4)
  long <- data %>%
    select(id, group, all_of(cols)) %>%
    pivot_longer(cols = all_of(cols), names_to = "tp", values_to = "val") %>%
    mutate(
      tp = factor(tp, levels = cols,
                  labels = c("T1\nBaseline", "T2\nPLR", "T3\n2 min", "T4\n20 min"))
    )

  summ <- long %>%
    group_by(group, tp) %>%
    summarise(
      n_obs = sum(!is.na(val)),
      mean  = mean(val, na.rm = TRUE),
      se    = sd(val, na.rm = TRUE) / sqrt(n_obs),
      ci    = qt(0.975, df = pmax(1, n_obs - 1)) * se,
      .groups = "drop"
    )

  p <- ggplot() +
    geom_line(
      data = long,
      aes(x = tp, y = val, group = id, color = group),
      alpha = 0.22, linewidth = 0.45
    ) +
    geom_line(
      data = summ,
      aes(x = tp, y = mean, group = group, color = group),
      linewidth = 1.25, position = position_dodge(width = 0.14)
    ) +
    geom_errorbar(
      data = summ,
      aes(x = tp, ymin = mean - ci, ymax = mean + ci, color = group),
      width = 0.0, linewidth = 0.9, position = position_dodge(width = 0.14)
    ) +
    geom_point(
      data = summ,
      aes(x = tp, y = mean, color = group, shape = group),
      size = 2.8, position = position_dodge(width = 0.14)
    ) +
    scale_color_manual(values = grp_cols, name = NULL) +
    scale_shape_manual(values = grp_shapes, name = NULL) +
    labs(x = NULL, y = ylab) +
    base_theme

  if (add_ref50) {
    p <- p + geom_hline(yintercept = 50, linetype = "dashed", color = "grey45")
  }
  p
}

p2a <- make_traj_panel(df, "pvpi", "PVPI (%)", add_ref50 = TRUE)
p2b <- make_traj_panel(df, "vti",  "LVOT-VTI (cm)")
p2c <- make_traj_panel(df, "map",  "MAP (mmHg)")

fig2 <- (p2a | p2b | p2c) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "top", plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(fig_dir, "Figure2_trajectories.png"), fig2, width = 12.5, height = 4.6, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 3: Distribution of VExUS grades at T1, T3, and T4 by group
# ------------------------------------------------------------------------------
vexus_long <- df %>%
  select(group, vexus_t1, vexus_t3, vexus_t4) %>%
  pivot_longer(cols = starts_with("vexus_"), names_to = "tp", values_to = "grade") %>%
  count(group, tp, grade, name = "n") %>%
  complete(group, tp, grade = 0:3, fill = list(n = 0L)) %>%
  mutate(
    tp = factor(
      tp,
      levels = c("vexus_t1", "vexus_t3", "vexus_t4"),
      labels = c("T1\nBaseline", "T3\n2 min", "T4\n20 min")
    ),
    grade = factor(grade, levels = 0:3, labels = paste("Grade", 0:3))
  ) %>%
  group_by(group, tp) %>%
  mutate(
    pct      = 100 * n / sum(n),
    text_col = ifelse(grade %in% c("Grade 2", "Grade 3"), "white", "black")
  ) %>%
  ungroup()

vexus_palette <- c(
  "Grade 0" = "#E6CF5C",
  "Grade 1" = "#999484",
  "Grade 2" = "#555B6E",
  "Grade 3" = "#0A2342"
)

fig3 <- ggplot(vexus_long, aes(x = tp, y = pct, fill = grade)) +
  geom_col(
    width = 0.68,
    color = "white",
    linewidth = 0.7,
    position = position_stack(reverse = FALSE)
  ) +
  geom_text(
    data = filter(vexus_long, n > 0),
    aes(label = n, group = grade, color = text_col),
    position = position_stack(vjust = 0.5, reverse = FALSE),
    size = 4.0,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = vexus_palette, name = NULL) +
  scale_color_identity() +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.03))) +
  facet_wrap(~ group, nrow = 1) +
  labs(x = NULL, y = "Patients (%)") +
  base_theme +
  theme(
    legend.position  = "top",
    legend.key.size  = unit(0.6, "cm"),
    axis.line.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    panel.spacing    = unit(1.2, "lines")
  )

ggsave(file.path(fig_dir, "Figure3_VExUS_distribution.png"), fig3, width = 9.5, height = 5.4, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 4: PVPI according to VExUS grade at T3 and T4 (Dynamic p-value!)
# ------------------------------------------------------------------------------
boot_rho_label <- function(x, y, B = 2000, seed = 42) {
  set.seed(seed)
  keep <- complete.cases(x, y)
  x <- x[keep]; y <- y[keep]
  r0 <- suppressWarnings(cor.test(x, y, method = "spearman"))
  bs <- replicate(B, {
    idx <- sample.int(length(x), length(x), replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = "spearman"))
  })
  ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  sprintf("Spearman \u03c1 = %.2f\n95%% CI %.2f to %.2f\n%s",
          r0$estimate, ci[1], ci[2], fmt_p_label(r0$p.value))
}

pvpi_vex_long <- bind_rows(
  df %>% transmute(group, panel = "T3 (2 min post-infusion)",  pvpi = pvpi_t3, vexus = factor(vexus_t3, levels = 0:3)),
  df %>% transmute(group, panel = "T4 (20 min post-infusion)", pvpi = pvpi_t4, vexus = factor(vexus_t4, levels = 0:3))
) %>%
  mutate(panel = factor(panel, levels = c("T3 (2 min post-infusion)", "T4 (20 min post-infusion)")))

annot_df <- tibble(
  panel = factor(c("T3 (2 min post-infusion)", "T4 (20 min post-infusion)"),
                 levels = c("T3 (2 min post-infusion)", "T4 (20 min post-infusion)")),
  label = c(boot_rho_label(df$pvpi_t3, df$vexus_t3), boot_rho_label(df$pvpi_t4, df$vexus_t4)),
  x     = 0.65,
  y     = 86
)

set.seed(123)
fig4 <- ggplot(pvpi_vex_long, aes(x = vexus, y = pvpi)) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey45") +
  geom_boxplot(width = 0.55, fill = "grey92", color = "grey30", outlier.shape = NA) +
  geom_jitter(aes(color = group, shape = group), width = 0.14, height = 0, size = 2.3) +
  geom_text(data = annot_df, aes(x = x, y = y, label = label),
            hjust = 0, vjust = 1, size = 3.8, inherit.aes = FALSE) +
  scale_color_manual(values = grp_cols, name = NULL) +
  scale_shape_manual(values = grp_shapes, name = NULL) +
  scale_y_continuous(limits = c(0, 90), breaks = seq(0, 80, 20)) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "VExUS grade", y = "PVPI (%)") +
  base_theme +
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Figure4_PVPI_by_VExUS.png"), fig4, width = 10.5, height = 5.4, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 5: ROC curves of pre-fluid PVPI and VExUS grade
# ------------------------------------------------------------------------------
roc_to_df <- function(rc, label) {
  ci  <- as.numeric(pROC::ci.auc(rc, method = "delong"))
  lbl <- sprintf("%s: AUC %.2f (%.2f\u2013%.2f)", label, ci[2], ci[1], ci[3])
  tibble(
    fpr   = 1 - rc$specificities,
    tpr   = rc$sensitivities,
    curve = lbl
  ) %>%
    arrange(fpr, tpr)
}

rc_t1  <- pROC::roc(df$intol, df$pvpi_t1,  direction = "<", quiet = TRUE)
rc_t2  <- pROC::roc(df$intol, df$pvpi_t2,  direction = "<", quiet = TRUE)
rc_vex <- pROC::roc(df$intol, df$vexus_t1, direction = "<", quiet = TRUE)

roc_df <- bind_rows(
  roc_to_df(rc_t1,  "PVPI T1"),
  roc_to_df(rc_t2,  "PVPI T2 (post-PLR)"),
  roc_to_df(rc_vex, "VExUS T1")
)
curve_levels <- unique(roc_df$curve)
roc_df$curve <- factor(roc_df$curve, levels = curve_levels)

roc_cols  <- setNames(c("#0072B2", "#56B4E9", "#D55E00"), curve_levels)
roc_ltype <- setNames(c("solid", "dashed", "solid"),      curve_levels)

fig5 <- ggplot(roc_df, aes(x = fpr, y = tpr, color = curve, linetype = curve)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey55") +
  geom_path(linewidth = 1.1) +
  scale_color_manual(values = roc_cols, name = NULL) +
  scale_linetype_manual(values = roc_ltype, name = NULL) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "1 \u2212 Specificity", y = "Sensitivity") +
  base_theme +
  theme(
    legend.position   = c(0.64, 0.17),
    legend.background = element_rect(fill = scales::alpha("white", 0.85), color = NA),
    legend.key.width  = unit(1.0, "cm")
  )

ggsave(file.path(fig_dir, "Figure5_ROC_curves.png"), fig5, width = 6.2, height = 6.0, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 6: Binary clinical outcomes (percentages with 95% Wilson CIs)
# ------------------------------------------------------------------------------
bin_vars <- c(
  "aki"      = "AKI within 7\ndays (KDIGO)",
  "rrt"      = "Renal\nreplacement\ntherapy",
  "dead_d7"  = "7-day\nall-cause\nmortality",
  "dead_d28" = "28-day\nall-cause\nmortality"
)

wilson_pct <- function(e, n, conf = 0.95) {
  z    <- qnorm(1 - (1 - conf) / 2)
  p    <- e / n
  d    <- 1 + z^2 / n
  c_pt <- (p + z^2 / (2 * n)) / d
  half <- z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n) / d
  c(p, c_pt - half, c_pt + half) * 100
}

bin_df <- bind_rows(lapply(names(bin_vars), function(v) {
  df %>%
    group_by(group) %>%
    summarise(
      ev = sum(.data[[v]], na.rm = TRUE),
      n  = sum(!is.na(.data[[v]])),
      .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(
      ci   = list(wilson_pct(ev, n)),
      pct  = ci[1],
      lo   = ci[2],
      hi   = ci[3],
      lbl  = sprintf("%d/%d", ev, n),
      out  = bin_vars[[v]]
    ) %>%
    ungroup() %>%
    select(-ci)
})) %>%
  mutate(out = factor(out, levels = unname(bin_vars)))

fig6 <- ggplot(bin_df, aes(x = out, y = pct, fill = group)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    position = position_dodge(width = 0.78),
    width = 0.22, linewidth = 0.65
  ) +
  geom_text(
    aes(y = hi + 3.2, label = lbl),
    position = position_dodge(width = 0.78),
    size = 3.5
  ) +
  scale_fill_manual(values = grp_cols, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 90, 30),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Patients (%), 95% Wilson CI") +
  base_theme +
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Figure6_binary_outcomes.png"), fig6, width = 9.0, height = 5.4, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 7: Continuous clinical outcomes and 72-h fluid balance
# ------------------------------------------------------------------------------
make_cont_panel <- function(data, var, title) {
  sub <- data %>% filter(!is.na(.data[[var]]))
  set.seed(123)
  ggplot(sub, aes(x = group, y = .data[[var]])) +
    geom_boxplot(width = 0.55, fill = "white", color = "grey30", outlier.shape = NA) +
    geom_jitter(aes(color = group, shape = group), width = 0.14, height = 0, size = 2.1) +
    scale_color_manual(values = grp_cols, guide = "none") +
    scale_shape_manual(values = grp_shapes, guide = "none") +
    labs(x = NULL, y = NULL, title = title) +
    base_theme +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11.5))
}

fig7 <- (
  make_cont_panel(df, "mv_days", "MV duration (days)") |
  make_cont_panel(df, "vaso_fd", "Vasopressor-free days (28 d)") |
  make_cont_panel(df, "icu_los", "ICU length of stay (days)") |
  make_cont_panel(df, "fb_72h",  "Fluid balance 72 h (mL)")
)

ggsave(file.path(fig_dir, "Figure7_continuous_outcomes.png"), fig7, width = 12.2, height = 4.6, dpi = 300)

cat("Figures 2-7 saved to:", normalizePath(fig_dir), "\n")
