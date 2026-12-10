# ==============================================================================
# 07c_plot_fig7_and_visual_abstract.R
# Generates Blood Advances Main Figure 7 (BeatAML 2.0 Clinical Therapy, Older
# Adults, Allo-SCT, ELN 2022/2024 Multivariable & Confounder-Adjusted Drug Map)
# and the required ASH Blood Advances Visual Abstract (16:9, PDF + 300-dpi PNG).
# ==============================================================================

source("scripts/config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(survival)
})

theme_pub <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1.4, color = "#111827", hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1.0, color = "#4B5563", hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size, color = "#1F2937"),
      axis.text        = element_text(size = base_size - 1.0, color = "#374151"),
      axis.line        = element_line(linewidth = 0.45, color = "#374151"),
      axis.ticks       = element_line(linewidth = 0.4, color = "#374151"),
      legend.title     = element_text(face = "bold", size = base_size - 0.5),
      legend.text      = element_text(size = base_size - 1.0),
      legend.key.size  = unit(0.38, "cm"),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 0.5, color = "#111827"),
      plot.margin      = margin(6, 10, 6, 8)
    )
}

save_pub_fig <- function(plot_obj, stem, width, height) {
  pdf_fp <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  png_fp <- file.path(FIG_DIR, paste0(stem, ".png"))
  ggsave(pdf_fp, plot = plot_obj, width = width, height = height, device = cairo_pdf)
  ggsave(png_fp, plot = plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, width, height))
}

# ==============================================================================
# FIGURE 7: BEATAML 2.0 CLINICAL THERAPY, ELN 2022/2024 & THERAPEUTIC BENCHMARK
# ==============================================================================
cat("=== Building Blood Advances Main Figure 7 ===\n")
f7_obj  <- readRDS(file.path(DATA_PROC_DIR, "fig7_blood_advances_clinical.rds"))
sub_df  <- as.data.table(f7_obj$sub_df)
mv_df   <- as.data.table(f7_obj$mv_clin_df)
b2_dt   <- as.data.table(f7_obj$b2_clin_dt)
conf_df <- fread(file.path(TAB_DIR, "figS5_beataml2_drug_confounder_adjusted.csv"))

# Panel 7A: Therapy & Clinical Subgroup C-Index Comparison (scDeconf-AML vs LSC17)
keep_strata <- c(
  "HMA_plus_Venetoclax", "LowerInt_HMA_NoInt", "No_Allo_SCT", "NPM1_Wildtype",
  "Older_Adults_ge60", "All_Unique_BeatAML2", "Intensive_Chemo_NoVen",
  "ELN2022_Adverse", "Allo_SCT_Treated"
)
a_dt <- sub_df[stratum %in% keep_strata & model %in% c("scDeconf-AML", "LSC17")]
n_lookup <- a_dt[model == "scDeconf-AML", setNames(n_patients, stratum)]
a_dt[, strat_lbl := sprintf("%s (n=%d)", stratum_label, n_lookup[stratum])]

# Order by scDeconf-AML minus LSC17 delta C descending
ord_a <- a_dt[model == "scDeconf-AML"][order(deltaC_vs_LSC17)]$strat_lbl
a_dt[, strat_fac := factor(strat_lbl, levels = ord_a)]

a_wide <- dcast(a_dt, strat_fac + stratum ~ model, value.var = "c_index")
a_meta <- a_dt[model == "scDeconf-AML", .(strat_fac, deltaC_vs_LSC17, deltaC_LSC17_p, cox_p)]
a_wide <- merge(a_wide, a_meta, by = "strat_fac")
a_wide[, diff_lbl := fifelse(deltaC_LSC17_p < 0.01, sprintf("ΔC=%+.3f**", deltaC_vs_LSC17),
                     fifelse(deltaC_LSC17_p < 0.10, sprintf("ΔC=%+.3f (p=%.2f)", deltaC_vs_LSC17, deltaC_LSC17_p),
                             sprintf("ΔC=%+.3f", deltaC_vs_LSC17)))]
a_wide[, lbl_col := ifelse(deltaC_vs_LSC17 > 0, "#B91C1C", "#475569")]
a_wide[, x_lbl := pmax(`scDeconf-AML`, LSC17) + 0.008]

p7a <- ggplot() +
  geom_vline(xintercept = 0.50, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_segment(data = a_wide, aes(x = LSC17, xend = `scDeconf-AML`, y = strat_fac, yend = strat_fac),
               color = ifelse(a_wide$deltaC_vs_LSC17 > 0, "#FCA5A5", "#CBD5E1"), linewidth = 1.6) +
  geom_point(data = a_dt, aes(x = c_index, y = strat_fac, fill = model, shape = model),
             size = 3.2, color = "#111827", stroke = 0.45) +
  geom_text(data = a_wide, aes(x = x_lbl, y = strat_fac, label = diff_lbl),
            color = a_wide$lbl_col, hjust = 0, size = 2.65, fontface = "bold") +
  scale_fill_manual(values = c("scDeconf-AML" = "#B91C1C", "LSC17" = "#2563EB"), name = "Signature") +
  scale_shape_manual(values = c("scDeconf-AML" = 21, "LSC17" = 22), name = "Signature") +
  scale_x_continuous(limits = c(0.47, 0.72), breaks = seq(0.50, 0.70, 0.05)) +
  labs(title = "A. Clinical & Therapy Subgroup Discrimination (BeatAML 2.0)",
       subtitle = "Paired 2,000-rep bootstrap ΔC vs LSC17 (**p = 0.004 in Lower-Intensity HMA)",
       x = "Harrell's C-Index", y = NULL) +
  theme_pub(9.0) +
  theme(legend.position = "top")

# Panel 7B: Full Clinical Multivariable Cox (ELN 2022, ELN 2024, Allo-SCT, TxIntensity)
mv_pick <- rbind(
  mv_df[model_spec == "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt" & added_marker %in% c("scDeconf_z", "LSC17_z")],
  mv_df[model_spec == "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt + LSC17" & added_marker == "scDeconf_z"],
  mv_df[model_spec == "Prospective_W3_4: Age + ELN2022 + AlloSCT + TxInt" & added_marker %in% c("scDeconf_z", "LSC17_z")],
  mv_df[model_spec == "Prospective_W3_4: Age + ELN2022 + AlloSCT + TxInt + LSC17" & added_marker == "scDeconf_z"],
  mv_df[model_spec == "Older_ge60: Age + ELN2022 + AlloSCT + TxInt" & added_marker %in% c("scDeconf_z", "LSC17_z")],
  mv_df[model_spec == "Older_ge60: Age + ELN2024_LowerInt" & added_marker == "scDeconf_z"],
  mv_df[model_spec == "LowerInt_HMA: Age + ELN2024_LowerInt" & added_marker %in% c("scDeconf_z", "LSC17_z")]
)
mv_pick[, row_lbl := c(
  "BeatAML 2.0 Full + Age/ELN22/SCT/Tx [scDeconf]",
  "BeatAML 2.0 Full + Age/ELN22/SCT/Tx [LSC17]",
  "BeatAML 2.0 Full + Age/ELN22/SCT/Tx/LSC17 [scDeconf]",
  "Prospective W3-4 + Age/ELN22/SCT/Tx [scDeconf]",
  "Prospective W3-4 + Age/ELN22/SCT/Tx [LSC17]",
  "Prospective W3-4 + Age/ELN22/SCT/Tx/LSC17 [scDeconf]",
  "Older >=60 + Age/ELN22/SCT/Tx [scDeconf]",
  "Older >=60 + Age/ELN22/SCT/Tx [LSC17]",
  "Older >=60 + Age/ELN24 Lower-Int [scDeconf]",
  "Lower-Int HMA + Age/ELN24 Lower-Int [scDeconf]",
  "Lower-Int HMA + Age/ELN24 Lower-Int [LSC17]"
)]
mv_pick[, row_fac := factor(row_lbl, levels = rev(row_lbl))]
mv_pick[, is_sc := added_marker == "scDeconf_z"]
mv_pick[, stat_txt := sprintf("HR=%.2f (LRT p=%.3g | C:%.3f->%.3f)", adj_hr, lrt_p, base_c_index, full_c_index)]

p7b <- ggplot(mv_pick, aes(x = adj_hr, y = row_fac, color = is_sc)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_errorbar(aes(xmin = ci95_lo, xmax = ci95_hi), orientation = "y", width = 0.25, linewidth = 0.65) +
  geom_point(size = 2.8) +
  geom_text(aes(x = ci95_hi + 0.03, label = stat_txt), hjust = 0, size = 2.45, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "#B91C1C", "FALSE" = "#64748B"),
                     labels = c("FALSE" = "LSC17 Comparator", "TRUE" = "scDeconf-AML (Independent)"), name = NULL) +
  scale_x_continuous(limits = c(0.60, 3.05), breaks = c(0.75, 1.0, 1.25, 1.5, 1.75)) +
  labs(title = "B. Multivariable Independence Beyond ELN 2022, ELN 2024 & Therapy",
       subtitle = "Adjusting for Age, ELN 2022/2024, Allo-SCT & treatment intensity (full n=437; W3-4 n=152)",
       x = "Adjusted Hazard Ratio per 1-SD (95% CI)", y = NULL) +
  theme_pub(8.8) +
  theme(legend.position = "top", axis.text.y = element_text(size = 7.7))

# Panel 7C: Kaplan-Meier Curves WITH Number-at-Risk Tables (C1: No Allo-SCT; C2: HMA + Venetoclax)
mk_km_panel <- function(dt_in, title_txt, sub_txt, xlim_max = 48, by_m = 12) {
  df <- copy(dt_in)[is.finite(os_days) & os_days > 0 & !is.na(os_evt) & is.finite(scDeconf_z)]
  df[, months := os_days / 30.4375]
  df[, grp := factor(ifelse(scDeconf_z >= median(scDeconf_z, na.rm = TRUE), "High", "Low"), levels = c("Low", "High"))]
  sf <- survfit(Surv(months, os_evt) ~ grp, data = df)
  lr <- survdiff(Surv(months, os_evt) ~ grp, data = df)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)
  hr_m <- summary(coxph(Surv(months, os_evt) ~ grp, data = df))$coefficients[1, "exp(coef)"]
  p_ct <- summary(coxph(Surv(months, os_evt) ~ scDeconf_z, data = df))$coefficients[1, "Pr(>|z|)"]

  s_df <- data.frame(
    time = sf$time, surv = sf$surv, lower = sf$lower, upper = sf$upper,
    group = ifelse(grepl("High", rep(names(sf$strata), sf$strata)), "High scDeconf-AML", "Low scDeconf-AML"),
    stringsAsFactors = FALSE
  )
  s_df <- rbind(data.frame(time = 0, surv = 1, lower = 1, upper = 1,
                           group = c("Low scDeconf-AML", "High scDeconf-AML")), s_df)
  s_df$group <- factor(s_df$group, levels = c("Low scDeconf-AML", "High scDeconf-AML"))

  t_br <- seq(0, xlim_max, by = by_m)
  sr   <- summary(sf, times = t_br, extend = TRUE)
  r_df <- data.frame(
    time = sr$time, n_risk = sr$n.risk,
    group = factor(ifelse(grepl("High", as.character(sr$strata)), "High", "Low"), levels = c("High", "Low"))
  )

  p_top <- ggplot(s_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
    geom_step(linewidth = 0.9) +
    scale_color_manual(values = c("Low scDeconf-AML" = "#2471A3", "High scDeconf-AML" = "#B91C1C"), name = NULL) +
    scale_fill_manual(values = c("Low scDeconf-AML" = "#2471A3", "High scDeconf-AML" = "#B91C1C"), name = NULL) +
    scale_x_continuous(breaks = t_br) +
    scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
    coord_cartesian(xlim = c(0, xlim_max)) +
    annotate("text", x = xlim_max * 0.03, y = 0.14, hjust = 0, size = 2.6, fontface = "bold", color = "#111827",
             label = sprintf("Median HR = %.2f (KM p = %.3g)\nCont. Cox p = %.3g", hr_m, p_lr, p_ct)) +
    labs(title = title_txt, subtitle = sub_txt, x = NULL, y = "Overall Survival") +
    theme_pub(8.6) +
    theme(legend.position = c(0.68, 0.85), legend.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(5, 8, 1, 8))

  p_rk <- ggplot(r_df, aes(x = time, y = group, label = n_risk, color = group)) +
    geom_text(size = 2.55, fontface = "bold") +
    scale_color_manual(values = c("Low" = "#2471A3", "High" = "#B91C1C"), guide = "none") +
    scale_x_continuous(breaks = t_br) +
    coord_cartesian(xlim = c(0, xlim_max), clip = "off") +
    labs(x = "Months  [No. at Risk]", y = NULL) +
    theme_classic(base_size = 8.0) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_text(face = "bold", size = 7.5, color = "#374151"),
          axis.title.x = element_text(face = "bold", size = 7.8, color = "#374151", margin = margin(t = 1)),
          plot.margin = margin(0, 8, 4, 8))

  wrap_elements(p_top / p_rk + plot_layout(heights = c(1.0, 0.28)))
}

p7c1 <- mk_km_panel(b2_dt[has_bmt == FALSE],
                    "C1. Non-Transplanted AML (n = 415)",
                    "High risk in non-SCT vs attenuated in Allo-SCT (HR=1.06)",
                    xlim_max = 48, by_m = 12)
p7c2 <- mk_km_panel(b2_dt[has_hma == TRUE & has_ven == TRUE],
                    "C2. HMA + Venetoclax AML (n = 23)",
                    "Exploratory modern regimen (C = 0.632 vs LSC17 0.524)",
                    xlim_max = 24, by_m = 6)

# Panel 7D: Confounder-Adjusted Ex-Vivo Drug Sensitivity in Deduplicated BeatAML 2.0 (n = 479)
keep_dr <- c("Selumetinib (AZD6244)", "Trametinib (GSK1120212)", "CI-1040 (PD184352)",
             "Linifanib (ABT-869)", "Bortezomib (Velcade)", "Panobinostat", "Venetoclax")
d_sub <- conf_df[inhibitor %in% keep_dr]
d_sub[, dr_short := sub(" \\(.*\\)$", "", inhibitor)]
d_sub[, dr_lbl := sprintf("%s (n=%d)", dr_short, n_complete)]
d_sub <- d_sub[order(beta_adj_both)]
d_sub[, dr_fac := factor(dr_lbl, levels = rev(dr_lbl))]

d_long <- melt(d_sub, id.vars = c("dr_fac", "p_adj_both", "pct_explained_by_mono_ras"),
               measure.vars = c("beta_unadj", "beta_adj_both"),
               variable.name = "Spec", value.name = "Beta")
d_long[, Spec := factor(Spec, levels = c("beta_unadj", "beta_adj_both"),
                        labels = c("Unadjusted", "Adjusted (Mono-like + WES RAS)"))]
d_sub[, p_tag := fifelse(p_adj_both < 0.001, sprintf("adj p=%.1e (%.0f%% indep.)", p_adj_both, 100 - pct_explained_by_mono_ras),
                 fifelse(p_adj_both < 0.05,  sprintf("adj p=%.3f (%.0f%% indep.)", p_adj_both, 100 - pct_explained_by_mono_ras),
                         sprintf("adj p=%.2f (%.0f%% Mono/RAS)", p_adj_both, pct_explained_by_mono_ras)))]
d_sub[, x_tag := ifelse(beta_adj_both < 0, pmin(beta_unadj, beta_adj_both) - 0.015, pmax(beta_unadj, beta_adj_both) + 0.015)]
d_sub[, h_tag := ifelse(beta_adj_both < 0, 1, 0)]

p7d <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_segment(data = d_sub, aes(x = beta_unadj, xend = beta_adj_both, y = dr_fac, yend = dr_fac),
               color = "#94A3B8", linewidth = 1.2) +
  geom_point(data = d_long, aes(x = Beta, y = dr_fac, fill = Spec, shape = Spec),
             size = 3.1, color = "#111827", stroke = 0.45) +
  geom_text(data = d_sub, aes(x = ifelse(beta_adj_both < 0, 0.02, -0.02),
                              y = dr_fac, label = p_tag, hjust = ifelse(beta_adj_both < 0, 0, 1)),
            size = 2.45, fontface = "bold",
            color = ifelse(d_sub$p_adj_both < 0.05, "#15803D", "#64748B")) +
  scale_fill_manual(values = c("Unadjusted" = "#CBD5E1", "Adjusted (Mono-like + WES RAS)" = "#15803D"), name = NULL) +
  scale_shape_manual(values = c("Unadjusted" = 21, "Adjusted (Mono-like + WES RAS)" = 23), name = NULL) +
  scale_x_continuous(limits = c(-0.38, 0.42)) +
  labs(title = "D. Confounder-Adjusted Drug Sensitivity (n = 479)",
       subtitle = "MEK1/2 persists independently; Venetoclax/Panobinostat = Mono/RAS",
       x = "Standardized Drug AUC Beta (<0 = Sensitive, >0 = Resistant)", y = NULL) +
  theme_pub(8.8) +
  theme(legend.position = "top")

fig7 <- (p7a | p7b) / ((p7c1 | p7c2) | p7d) +
  plot_layout(heights = c(1.05, 1.0))
save_pub_fig(fig7, "Fig7_beataml2_clinical_translation", width = 16.2, height = 11.4)

# ==============================================================================
# BLOOD ADVANCES VISUAL ABSTRACT (16:9, Publication Vector PDF + 300-dpi PNG)
# ==============================================================================
cat("\n=== Building Blood Advances Visual Abstract ===\n")

va_boxes <- data.frame(
  xmin = c(0.25, 4.15, 8.05),
  xmax = c(3.90, 7.80, 11.75),
  ymin = c(0.65, 0.65, 0.65),
  ymax = c(5.30, 5.30, 5.30),
  fill = c("#F8FAFC", "#F8FAFC", "#FEF2F2"),
  col  = c("#1E3A5F", "#1D4ED8", "#991B1B"),
  stringsAsFactors = FALSE
)

va_hdrs <- data.frame(
  xmin = c(0.25, 4.15, 8.05),
  xmax = c(3.90, 7.80, 11.75),
  ymin = c(4.78, 4.78, 4.78),
  ymax = c(5.30, 5.30, 5.30),
  fill = c("#1E3A5F", "#1D4ED8", "#991B1B"),
  lbl  = c("1. Single-Cell Network Deconstruction",
           "2. Batch-Free Primitive LSC Discovery",
           "3. Clinical & Therapeutic Translation"),
  stringsAsFactors = FALSE
)

va_plot <- ggplot() +
  # Outer clean canvas (12 x 6.75 coordinate grid)
  coord_fixed(xlim = c(0, 12), ylim = c(0, 6.75), expand = FALSE) +
  # Top ASH Crimson/Navy Title Banner
  annotate("rect", xmin = 0, xmax = 12, ymin = 5.55, ymax = 6.75, fill = "#111827") +
  annotate("rect", xmin = 0, xmax = 12, ymin = 5.50, ymax = 5.55, fill = "#B91C1C") +
  annotate("text", x = 6.0, y = 6.32,
           label = "Single-Cell Deconstruction of Bulk AML Co-Expression Networks",
           color = "white", size = 6.0, fontface = "bold") +
  annotate("text", x = 6.0, y = 5.83,
           label = "14 AML scRNA-seq Cohorts (1.10M Cells; 201 Genotyped Samples)  |  6 Bulk Cohorts (n = 1,316)  |  BeatAML 2.0 (n = 591; Ex-Vivo Drug n = 479)",
           color = "#E5E7EB", size = 3.25) +

  # Three structured cards
  geom_rect(data = va_boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill), color = I(col)),
            linewidth = 0.85) +
  geom_rect(data = va_hdrs, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill))) +
  geom_text(data = va_hdrs, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = lbl),
            color = "white", size = 3.6, fontface = "bold") +

  # Flow arrows between columns
  annotate("segment", x = 3.92, xend = 4.13, y = 3.0, yend = 3.0,
           arrow = arrow(length = unit(0.22, "cm"), type = "closed"), linewidth = 1.1, color = "#334155") +
  annotate("segment", x = 7.82, xend = 8.03, y = 3.0, yend = 3.0,
           arrow = arrow(length = unit(0.22, "cm"), type = "closed"), linewidth = 1.1, color = "#334155") +

  # COLUMN 1 CONTENT
  annotate("rect", xmin = 0.42, xmax = 3.73, ymin = 3.68, ymax = 4.62, fill = "#FEF2F2", color = "#DC2626", linewidth = 0.45) +
  annotate("text", x = 0.52, y = 4.44, hjust = 0, label = "Class 1: Cell-Intrinsic Genetic (n = 3)", color = "#991B1B", size = 3.1, fontface = "bold") +
  annotate("text", x = 0.52, y = 4.02, hjust = 0, lineheight = 1.15, size = 2.65, color = "#1F2937",
           label = "• NPM1 → lightyellow (HOXA/B; +1.43 SD, LSC Z=14.5)\n• RUNX1↑ / NPM1↓ → saddlebrown (MHC-II; clonal p<0.04)\n• Complex Karyo → darkmagenta (ISG/IFN; LSC Z=16.4)") +

  annotate("rect", xmin = 0.42, xmax = 3.73, ymin = 2.66, ymax = 3.55, fill = "#EFF6FF", color = "#2563EB", linewidth = 0.45) +
  annotate("text", x = 0.52, y = 3.37, hjust = 0, label = "Class 2: Differentiation / Cell-Cycle (n = 18)", color = "#1E40AF", size = 3.1, fontface = "bold") +
  annotate("text", x = 0.52, y = 2.98, hjust = 0, lineheight = 1.15, size = 2.65, color = "#1F2937",
           label = "• green (Mono), blue (GMP), lightcyan (Eryth), black (Mitosis)\n• 58–74% LMM attenuation; collapses in pure LSCs (ΔZ ≤ 50)\n• Matched HSPC TP53 evolution: mitosis↑ (p=6.6e-4), MHC-II↓") +

  annotate("rect", xmin = 0.42, xmax = 3.73, ymin = 1.72, ymax = 2.53, fill = "#ECFDF5", color = "#059669", linewidth = 0.45) +
  annotate("text", x = 0.52, y = 2.35, hjust = 0, label = "Class 3: Microenv-Confounded (n = 4)", color = "#065F46", size = 3.1, fontface = "bold") +
  annotate("text", x = 0.52, y = 1.98, hjust = 0, lineheight = 1.15, size = 2.65, color = "#1F2937",
           label = "• pink (T/NK), grey60 (Plasma), darkgreen (Stromal)\n• Collapses 5–25x in clones; TP53 → grey60 drops 68.5%") +

  annotate("rect", xmin = 0.42, xmax = 3.73, ymin = 0.82, ymax = 1.59, fill = "#F1F5F9", color = "#64748B", linewidth = 0.45) +
  annotate("text", x = 0.52, y = 1.41, hjust = 0, label = "Class 4: Cis-Locus / Tech Artifacts (n = 11)", color = "#334155", size = 3.1, fontface = "bold") +
  annotate("text", x = 0.52, y = 1.06, hjust = 0, lineheight = 1.15, size = 2.65, color = "#1F2937",
           label = "• Zsummary < 2 (red, magenta, royalblue, yellowgreen 5q31)\n• Adverse karyotype remodeling is ≥92% genome-wide in trans") +

  # COLUMN 2 CONTENT
  annotate("rect", xmin = 4.32, xmax = 7.63, ymin = 3.46, ymax = 4.62, fill = "#FFFFFF", color = "#2563EB", linewidth = 0.45) +
  annotate("text", x = 4.42, y = 4.43, hjust = 0, label = "Batch-Free De Novo LSC WGCNA (R²_cohort = 0.00)", color = "#1E3A8A", size = 3.05, fontface = "bold") +
  annotate("text", x = 4.42, y = 3.92, hjust = 0, lineheight = 1.18, size = 2.68, color = "#1F2937",
           label = "• 6,237 within-cohort centered HSC MPP + LMPP metacells\n• 15 LSC modules (14/15 missed by bulk, Jaccard < 0.15)\n• Trans NPM1-LSC blind spots: LSC_red/pink (NF-κB/Hypoxia)\n• Trans Adverse-AML LSC_magenta (TP53/Complex/del7q/5q↑)") +

  annotate("rect", xmin = 4.32, xmax = 7.63, ymin = 2.08, ymax = 3.33, fill = "#FFFBEB", color = "#D97706", linewidth = 0.55) +
  annotate("text", x = 4.42, y = 3.14, hjust = 0, label = "Cis-Dosage Discovery: del(7q) LSC_salmon", color = "#92400E", size = 3.1, fontface = "bold") +
  annotate("text", x = 4.42, y = 2.58, hjust = 0, lineheight = 1.18, size = 2.68, color = "#1F2937",
           label = "• Naive ORA mimics OXPHOS collapse (FDR = 1.3e-3)\n• Chromosomal audit: 83.6% (46/55) genes reside on chr7\n• All 8/8 OXPHOS genes sit on chr7 or co-deleted chr5q31\n• Excluding chr7/5q abolishes OXPHOS enrichment (0 terms)") +

  annotate("rect", xmin = 4.32, xmax = 7.63, ymin = 0.82, ymax = 1.95, fill = "#FFFFFF", color = "#475569", linewidth = 0.45) +
  annotate("text", x = 4.42, y = 1.77, hjust = 0, label = "501 AML-Expressed Master TFs & PROGENy", color = "#1F2937", size = 3.1, fontface = "bold") +
  annotate("text", x = 4.42, y = 1.28, hjust = 0, lineheight = 1.18, size = 2.65, color = "#1F2937",
           label = "• NPM1/HOX → TET1, SETBP1, DOT1L, HDAC1; VEGF/NF-κB\n• RUNX1/MHC-II → IRF1, STAT1, SPI1, RFX5; JAK-STAT\n• TP53/Mitosis → TFDP1, E2F1–4, FOXM1; p53 r = −0.77") +

  # COLUMN 3 CONTENT
  annotate("rect", xmin = 8.22, xmax = 11.58, ymin = 3.55, ymax = 4.62, fill = "#FFFFFF", color = "#B91C1C", linewidth = 0.5) +
  annotate("text", x = 8.32, y = 4.43, hjust = 0, label = "Locked 11-Gene scDeconf-AML (TCGA-Only Train)", color = "#991B1B", size = 3.05, fontface = "bold") +
  annotate("text", x = 8.32, y = 3.98, hjust = 0, lineheight = 1.18, size = 2.65, color = "#1F2937",
           label = "• Removes dropout (LOC105371592) & microenv (NFKB2)\n• Matched ablation beats Rejected (p=0.0005) & Orig6 (p=0.0095)\n• BeatAML-1.0-free GEO (n=776): C = 0.597, HR = 1.39") +

  annotate("rect", xmin = 8.22, xmax = 11.58, ymin = 2.15, ymax = 3.42, fill = "#FFFFFF", color = "#B91C1C", linewidth = 0.5) +
  annotate("text", x = 8.32, y = 3.23, hjust = 0, label = "BeatAML 2.0 Clinical & Therapy Utility (n = 591)", color = "#991B1B", size = 3.05, fontface = "bold") +
  annotate("text", x = 8.32, y = 2.66, hjust = 0, lineheight = 1.18, size = 2.65, color = "#1F2937",
           label = "• Lower-Int HMA (n=106): C = 0.601 vs LSC17 0.522 (p=0.004)\n• Older ≥60 + ELN24 Lower-Int: HR = 1.19 (LRT p=0.013)\n• Age + ELN22 + Allo-SCT + TxInt: C = 0.777 (LRT p=0.0018)\n• Prospective W3–4 (n=152): C = 0.786 (+LSC17: C = 0.791)") +

  annotate("rect", xmin = 8.22, xmax = 11.58, ymin = 0.82, ymax = 2.02, fill = "#ECFDF5", color = "#15803D", linewidth = 0.55) +
  annotate("text", x = 8.32, y = 1.84, hjust = 0, label = "Independent MEK1/2 Therapeutic Vulnerability", color = "#166534", size = 3.05, fontface = "bold") +
  annotate("text", x = 8.32, y = 1.32, hjust = 0, lineheight = 1.18, size = 2.65, color = "#1F2937",
           label = "• Deduplicated BeatAML 2.0 (n = 479), adj. Mono-like + RAS:\n• Selumetinib (p=1.3e-4) & Trametinib (p=9.2e-5) 58-63% indep.\n• Venetoclax resist. (83%) & Panobinostat (98%) = Mono/RAS") +

  # Bottom conclusion footer bar
  annotate("rect", xmin = 0, xmax = 12, ymin = 0, ymax = 0.48, fill = "#F1F5F9") +
  annotate("text", x = 6.0, y = 0.24,
           label = "Take-Home: Single-cell network auditing separates intrinsic AML genetics from hierarchy/microenvironment confounding, revealing cis-mimics, lower-intensity survival risk & MEK1/2 vulnerability.",
           color = "#111827", size = 2.85, fontface = "bold") +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

save_pub_fig(va_plot, "Visual_Abstract_Blood_Advances", width = 12.0, height = 6.75)
cat("\nDONE: 07c_plot_fig7_and_visual_abstract.R completed cleanly.\n")
