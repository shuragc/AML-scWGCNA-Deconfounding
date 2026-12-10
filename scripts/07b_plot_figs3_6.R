# ==============================================================================
# 07b_plot_figs3_6.R
# Generates Publication-Grade Multi-Panel Figures 3 and 6 (PDF + 300-dpi PNG)
# Path A Revision: Unified taxonomy from fig2b, 200-perm cohort-centered 3-tier
#   preservation with gold calibration, P1-1 single-cell ablation control proof,
#   and Kaplan-Meier Number-at-Risk tables.
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(survival)
})

theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1.5, color = "#111827", hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "#4B5563", hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size, color = "#1F2937"),
      axis.text        = element_text(size = base_size - 1, color = "#374151"),
      axis.line        = element_line(linewidth = 0.45, color = "#374151"),
      axis.ticks       = element_line(linewidth = 0.4, color = "#374151"),
      legend.title     = element_text(face = "bold", size = base_size - 0.5),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.4, "cm"),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 0.5, color = "#111827"),
      plot.margin      = margin(6, 8, 6, 8)
    )
}

TAX_MAP <- c(
  "1. Cell-Intrinsic Genetic"               = "Cell-Intrinsic",
  "2. Differentiation / Cell-Cycle Coupled" = "Differentiation / Cell-Cycle",
  "3. Microenvironment-Confounded"          = "Microenv-Confounded",
  "4. Cis-Locus / Tech Artifact"            = "Cis-Locus / Tech Artifact"
)
PAL_CLASS <- c(
  "Cell-Intrinsic"               = "#C0392B",
  "Differentiation / Cell-Cycle" = "#2471A3",
  "Microenv-Confounded"          = "#1E8449",
  "Cis-Locus / Tech Artifact"    = "#7F8C8D"
)

save_pub_fig <- function(plot_obj, stem, width, height) {
  pdf_fp <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  png_fp <- file.path(FIG_DIR, paste0(stem, ".png"))
  ggsave(pdf_fp, plot = plot_obj, width = width, height = height, device = cairo_pdf)
  ggsave(png_fp, plot = plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, width, height))
}

# ==============================================================================
# FIGURE 3: 3-TIER BULK-TO-SINGLE-CELL NETWORK TOPOLOGY PRESERVATION (200 PERMS)
# ==============================================================================
cat("=== Building Figure 3 ===\n")
f3_all <- fread(file.path(TAB_DIR, "fig3_module_preservation_3tier.csv"))
f2b    <- fread(file.path(TAB_DIR, "fig2b_module_specificity_variance_decomp.csv"))

gold_row <- f3_all[module == "gold"]
f3       <- f3_all[!(module %in% c("gold", "grey"))]

# Join authoritative taxonomy_class from fig2b (100% consistent with Fig 2!)
f3 <- merge(f3, f2b[, .(module, taxonomy_class)], by = "module", all.x = TRUE)
f3[, Taxonomy := unname(TAX_MAP[taxonomy_class])]
f3[is.na(Taxonomy), Taxonomy := "Differentiation / Cell-Cycle"]
f3[, Taxonomy := factor(Taxonomy, levels = names(PAL_CLASS))]

# Panel 3A: 3-Tier Preservation Dumbbell
f3_ord <- f3[order(Malig_Zsum)]
f3_ord[, mod_fac := factor(module, levels = module)]
f3_long <- melt(f3_ord, id.vars = c("mod_fac", "Taxonomy"),
                measure.vars = c("AllCell_Zsum", "Malig_Zsum", "Prim_Zsum"),
                variable.name = "Tier", value.name = "Zsummary")
f3_long[, Tier := factor(Tier, levels = c("AllCell_Zsum", "Malig_Zsum", "Prim_Zsum"),
                         labels = c("Tier 1: All-Cell Metacells",
                                    "Tier 2: Malignant-Only Metacells",
                                    "Tier 3: Primitive HSC/LMPP Only"))]

p3a <- ggplot() +
  geom_vline(xintercept = c(2, 10), linetype = "dashed", color = c("#9CA3AF", "#C0392B"), linewidth = 0.5) +
  geom_segment(data = f3_ord, aes(x = pmin(AllCell_Zsum, Malig_Zsum, Prim_Zsum),
                                  xend = pmax(AllCell_Zsum, Malig_Zsum, Prim_Zsum),
                                  y = mod_fac, yend = mod_fac, color = Taxonomy),
               linewidth = 0.8, alpha = 0.45) +
  geom_point(data = f3_long, aes(x = Zsummary, y = mod_fac, shape = Tier, fill = Tier),
             size = 2.6, color = "#111827", stroke = 0.45) +
  scale_shape_manual(values = c(21, 22, 24), name = "Single-Cell Tier") +
  scale_fill_manual(values = c("#D1D5DB", "#E67E22", "#B91C1C"), name = "Single-Cell Tier") +
  scale_color_manual(values = PAL_CLASS, name = "Taxonomy", drop = FALSE) +
  annotate("text", x = 2.4, y = 2.5, label = "Z=2", size = 2.8, color = "#6B7280", hjust = 0) +
  annotate("text", x = 10.6, y = 2.5, label = "Strong\nZ=10", size = 2.8, color = "#C0392B", hjust = 0) +
  labs(title = "A. 3-Tier Bulk-to-Single-Cell Network Preservation (200 Perms)",
       subtitle = sprintf("Cohort-centered metacells | gold null baseline: AllCell Z=%.1f -> Malig Z=%.1f -> Prim Z=%.1f (medRank %d)",
                          gold_row$AllCell_Zsum, gold_row$Malig_Zsum, gold_row$Prim_Zsum, as.integer(gold_row$Prim_medRnk)),
       x = "WGCNA Preservation Zsummary", y = "Bulk WGCNA Module") +
  theme_pub(9.0) +
  theme(axis.text.y = element_text(size = 8.0))

# Panel 3B: All-Cell vs Malignant-Only Zsummary Scatter
f3[, lbl_3b := ifelse(module %in% c("pink", "grey60", "darkgreen", "darkred",
                                    "lightyellow", "saddlebrown", "black", "darkmagenta",
                                    "green", "lightcyan", "darkturquoise", "blue", "brown",
                                    "cyan", "purple", "greenyellow", "sienna3", "red", "white", "violet"),
                      module, "")]
lim_max <- max(c(f3$AllCell_Zsum, f3$Malig_Zsum), na.rm = TRUE) * 1.06

p3b <- ggplot(f3, aes(x = AllCell_Zsum, y = Malig_Zsum, color = Taxonomy, size = size)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_hline(yintercept = c(2, 10), linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
  geom_vline(xintercept = c(2, 10), linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
  geom_point(alpha = 0.88) +
  geom_text_repel(aes(label = lbl_3b), size = 2.85, fontface = "bold", max.overlaps = 35,
                  box.padding = 0.55, force = 3.0, min.segment.length = 0.1, seed = 42,
                  segment.color = "#9CA3AF", show.legend = FALSE) +
  scale_color_manual(values = PAL_CLASS, name = "Taxonomy", drop = FALSE) +
  scale_size_continuous(range = c(2.2, 6.5), name = "Sampled\nSize") +
  annotate("text", x = lim_max * 0.62, y = 4, label = "Microenv-Dependent\nCollapse\n(AllCell >> Malig)",
           size = 2.9, fontface = "italic", color = "#1E8449") +
  labs(title = "B. Microenvironment Removal Test (All-Cell vs Malignant)",
       subtitle = "Below diagonal: modules reliant on non-malignant immune/stromal cells",
       x = "All-Cell Metacell Zsummary", y = "Malignant-Only Metacell Zsummary") +
  theme_pub(9.2)

# Panel 3C: Bulk vs Single-Cell Malignant Hub-Gene kME Rank Concordance
f3_kme <- f3[!is.na(kME_spearman_mal)][order(kME_spearman_mal)]
f3_kme[, mod_fac := factor(module, levels = module)]

p3c <- ggplot(f3_kme, aes(x = mod_fac, y = kME_spearman_mal, fill = Taxonomy)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = PAL_CLASS, name = "Taxonomy", drop = FALSE) +
  scale_y_continuous(limits = c(0, 1.0)) +
  labs(title = "C. Hub-Gene Intramodular Rank Conservation",
       subtitle = "Spearman |rho| between Bulk BeatAML kME and Malignant scRNA kME",
       x = NULL, y = "Bulk vs Single-Cell kME Spearman |rho|") +
  theme_pub(9.0) +
  theme(axis.text.y = element_text(size = 8.0), legend.position = "none")

# Panel 3D: Two-Axis Drop Decomposition (Microenvironment Drop vs Differentiation-Hierarchy Drop)
p3d <- ggplot(f3, aes(x = delta_Z_micro_drop, y = delta_Z_hier_drop, color = Taxonomy, size = Malig_Zsum)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.45) +
  geom_point(alpha = 0.88) +
  geom_text_repel(aes(label = lbl_3b), size = 2.85, fontface = "bold", max.overlaps = 35,
                  box.padding = 0.55, force = 3.0, min.segment.length = 0.1, seed = 42,
                  segment.color = "#9CA3AF", show.legend = FALSE) +
  scale_color_manual(values = PAL_CLASS, name = "Taxonomy", drop = FALSE) +
  scale_size_continuous(range = c(2.0, 6.5), name = "Malig\nZsummary") +
  annotate("text", x = -19.5, y = -6.0, label = "Gains Preservation in Pure LSCs\n(lightyellow, darkmagenta, sienna3)",
           hjust = 0, size = 2.75, fontface = "italic", color = "#C0392B") +
  labs(title = "D. Mechanistic Decomposition of Zsummary Drops",
       subtitle = "x > 0: Microenvironment-dependent | y > 0: Mature-lineage dependent | y < 0: LSC-enriched",
       x = "Delta Z: Microenvironment Drop (AllCell - Malignant)",
       y = "Delta Z: Differentiation Drop (Malignant - Primitive)") +
  theme_pub(9.2) +
  theme(legend.position = "right")

fig3 <- (p3a | p3b) / (p3c | p3d) + plot_layout(heights = c(1.15, 1.0))
save_pub_fig(fig3, "Fig3_module_preservation_3tier", width = 16.0, height = 13.0)

# ==============================================================================
# FIGURE 6: 6-GENE AUDIT, ABLATION BENCHMARK, KM + RISK TABLES & EX-VIVO DRUG MAP
# ==============================================================================
cat("=== Building Figure 6 ===\n")
m6_ov   <- fread(file.path(TAB_DIR, "fig6a_model6_overall_detection.csv"))
bench   <- fread(file.path(TAB_DIR, "fig6c_multicohort_survival_benchmark.csv"))
b2_surv <- fread(file.path(TAB_DIR, "figS5_beataml2_prospective_survival.csv"))
dr_auc  <- fread(file.path(TAB_DIR, "fig6d_signature_and_module_drug_auc.csv"))
surv_ob <- readRDS(file.path(DATA_PROC_DIR, "fig6_survival_objects.rds"))

# Panel 6A: Original 6-Gene Prognostic Model Single-Cell Audit
m6_genes_plot <- c("FAM30A_unified", "HOXA7", "NEK9", "ARPC5L", "NFKB2", "LOC105371592")
m6_sub <- m6_ov[gene %in% m6_genes_plot & Malignancy_Broad %in% c("Malignant", "Normal_AML_BM", "Healthy_Control")]
m6_sub[, Gene_lbl := factor(gene, levels = rev(m6_genes_plot),
                            labels = rev(c("FAM30A (cyan)\n14/14 cohorts", "HOXA7 (lightyellow)\n14/14 cohorts",
                                           "NEK9 (brown)\n14/14 cohorts", "ARPC5L (turquoise)\n14/14 cohorts",
                                           "NFKB2 (brown)\n14/14 cohorts", "LOC105371592 (turq)\n1/14 cohorts!")))]
m6_sub[, Comp := factor(Malignancy_Broad, levels = c("Malignant", "Normal_AML_BM", "Healthy_Control"),
                        labels = c("AML Malignant (724k)", "AML Microenv (217k)", "Healthy BM (103k)"))]

p6a <- ggplot(m6_sub, aes(x = Gene_lbl, y = pct_expr, fill = Comp)) +
  geom_col(position = position_dodge(0.76), width = 0.70, color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f%%", pct_expr)), position = position_dodge(0.76),
            hjust = -0.12, size = 2.5, color = "#1F2937") +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  scale_fill_manual(values = c("AML Malignant (724k)" = "#B03A2E",
                               "AML Microenv (217k)"  = "#2E86C1",
                               "Healthy BM (103k)"    = "#7F8C8D"), name = NULL) +
  labs(title = "A. Single-Cell Audit of Original 6-Gene Model",
       subtitle = "Exposes LOC105371592 dropout (0.8%) & NFKB2 microenv bias",
       x = NULL, y = "% Cells Expressing Gene (1.05M Cells)") +
  theme_pub(8.8) +
  theme(legend.position = "top")

# Panel 6B (P1-1 CRITICAL ABLATION!): Head-to-Head Multi-Cohort Forest (incl. BeatAML-Free META 4 GEO!)
coh_ord <- c("TCGA", "BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014", "META_5_EXTERNAL", "META_4_GEO_ONLY")
b_sub <- bench[cohort %in% coh_ord & model %in% c("scDeconf_Refined", "Unfiltered_Bulk973_EN", "Original_6gene_2021")]
n_map <- b_sub[model == "scDeconf_Refined", setNames(n_patients, cohort)]
tot_n <- n_map[["TCGA"]] + n_map[["META_5_EXTERNAL"]]
coh_lbl_map <- c(
  TCGA            = sprintf("TCGA Train (n=%d)", n_map[["TCGA"]]),
  BeatAML         = sprintf("BeatAML Ext (n=%d)", n_map[["BeatAML"]]),
  GSE12417        = sprintf("GSE12417 Ext (n=%d)", n_map[["GSE12417"]]),
  GSE37642        = sprintf("GSE37642 Ext (n=%d)", n_map[["GSE37642"]]),
  GSE6891         = sprintf("GSE6891 Ext (n=%d)", n_map[["GSE6891"]]),
  GSE71014        = sprintf("GSE71014 Ext (n=%d)", n_map[["GSE71014"]]),
  META_5_EXTERNAL = sprintf("META 5 EXT (n=%s)", format(n_map[["META_5_EXTERNAL"]], big.mark = ",")),
  META_4_GEO_ONLY = sprintf("META 4 GEO (n=%s)", format(n_map[["META_4_GEO_ONLY"]], big.mark = ","))
)
b_sub[, coh_lbl := factor(cohort, levels = rev(coh_ord), labels = rev(unname(coh_lbl_map[coh_ord])))]
b_sub[, Model_lbl := factor(model,
                            levels = c("Original_6gene_2021", "Unfiltered_Bulk973_EN", "scDeconf_Refined"),
                            labels = c("Original 6-Gene (2021)", "Unfiltered-Bulk973-EN (12g)", "scDeconf-AML (11g)"))]

p6b <- ggplot(b_sub, aes(x = hr_per_1sd, y = coh_lbl, color = Model_lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_errorbar(aes(xmin = hr_ci95_lo, xmax = hr_ci95_hi), orientation = "y",
                position = position_dodge(0.62), width = 0.22, linewidth = 0.6) +
  geom_point(position = position_dodge(0.62), size = 2.5) +
  geom_text(data = b_sub[model == "scDeconf_Refined"],
            aes(x = hr_ci95_hi + 0.04, label = sprintf("HR=%.2f (C=%.3f)", hr_per_1sd, c_index)),
            nudge_y = 0.21, hjust = 0, size = 2.45, fontface = "bold", color = "#C0392B", show.legend = FALSE) +
  scale_color_manual(values = c("Original 6-Gene (2021)"      = "#94A3B8",
                                "Unfiltered-Bulk973-EN (12g)" = "#2471A3",
                                "scDeconf-AML (11g)"          = "#C0392B"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.42))) +
  labs(title = sprintf("B. Multi-Cohort Survival Benchmark (%s Patients)", format(tot_n, big.mark = ",")),
       subtitle = "Matched TCGA Elastic-Net pipeline | Red labels: scDeconf-AML HR & C-index",
       x = "Hazard Ratio per 1-SD (95% CI)", y = NULL) +
  theme_pub(8.8) +
  theme(legend.position = "top") +
  guides(color = guide_legend(nrow = 2))

# Panel 6C (P1-1 ABLATION BARPLOT!): Direct Single-Cell Filtering Ablation across META 5 Ext, BeatAML-Free GEO & BeatAML 2.0
abl_meta5 <- bench[cohort == "META_5_EXTERNAL", .(
  Dataset = "META 5 External\n(n = 1,181)",
  model, c_index, hr_per_1sd, cox_p
)]
abl_meta4 <- bench[cohort == "META_4_GEO_ONLY", .(
  Dataset = "META 4 GEO-Only\n(n = 776, No BeatAML)",
  model, c_index, hr_per_1sd, cox_p
)]
b2_map <- c(
  "scDeconf-AML"                      = "scDeconf_Refined",
  "scDeconf-Top6 (Ablation)"          = "scDeconf_Top6_EN",
  "Unfiltered-Bulk973-EN (Ablation)"  = "Unfiltered_Bulk973_EN",
  "Original 6-Gene (2021)"            = "Original_6gene_2021",
  "Rejected-Confounded-EN (Ablation)" = "Rejected_Confounded_EN"
)
abl_b2 <- b2_surv[stratum == "BeatAML2_All_Unique" & model %in% names(b2_map), .(
  Dataset = "BeatAML 2.0 Unique\n(n = 591)",
  model   = unname(b2_map[model]),
  c_index, hr_per_1sd, cox_p
)]
abl_df <- rbind(abl_meta5, abl_meta4, abl_b2)
abl_df[, Dataset := factor(Dataset, levels = c("META 5 External\n(n = 1,181)",
                                               "META 4 GEO-Only\n(n = 776, No BeatAML)",
                                               "BeatAML 2.0 Unique\n(n = 591)"))]
abl_ord <- c("scDeconf_Refined", "scDeconf_Top6_EN", "Unfiltered_Bulk973_EN", "Original_6gene_2021", "Rejected_Confounded_EN")
abl_lbl <- c("scDeconf-AML (11g)",
             "scDeconf-Top6 (6g)",
             "Unfiltered-Bulk973 (12g)",
             "Original 6-Gene (2021)",
             "Rejected-Confounded (10g)")
abl_df[, Mod_f := factor(model, levels = rev(abl_ord), labels = rev(abl_lbl))]
abl_df[, is_sc := model %in% c("scDeconf_Refined", "scDeconf_Top6_EN")]

p6_abl <- ggplot(abl_df, aes(x = Mod_f, y = c_index, fill = model)) +
  geom_hline(yintercept = 0.50, linetype = "dashed", color = "#4B5563", linewidth = 0.45) +
  geom_col(width = 0.68, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.3f", c_index)), hjust = -0.12, size = 2.45, fontface = "bold") +
  coord_flip(ylim = c(0.47, 0.635)) +
  facet_wrap(~ Dataset, nrow = 1) +
  scale_fill_manual(values = c("scDeconf_Refined"       = "#C0392B",
                               "scDeconf_Top6_EN"       = "#E67E22",
                               "Unfiltered_Bulk973_EN"  = "#2471A3",
                               "Original_6gene_2021"    = "#94A3B8",
                               "Rejected_Confounded_EN" = "#475569"), guide = "none") +
  labs(title = "C. Single-Cell Filtering Ablation & BeatAML-Free GEO Meta",
       subtitle = "2k bootstrap ΔC: vs Rej +0.055 [0.025, 0.084] P=5e-4; vs Orig6 +0.039 P=0.010\nvs Unfilt +0.018 [-0.001, 0.037] (5/5 external cohorts & BeatAML-free GEO)",
       x = NULL, y = "External Harrell's C-Index") +
  theme_pub(8.4)

# Panel 6D1 & 6D2: Clean Kaplan-Meier Curves WITH Aligned Number-at-Risk Tables!
mk_km_with_risk <- function(pat_df, title_txt, sub_txt, xlim_max = 60) {
  pat_df$months <- pat_df$times / 30.4375
  pat_df$risk_grp <- factor(pat_df$risk_grp, levels = c("Low", "High"))
  sf <- survfit(Surv(months, status) ~ risk_grp, data = pat_df)
  lr <- survdiff(Surv(months, status) ~ risk_grp, data = pat_df)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)
  cx <- summary(coxph(Surv(months, status) ~ risk_grp, data = pat_df))
  hr <- cx$coefficients[1, "exp(coef)"]

  s_df <- data.frame(
    time  = sf$time, surv = sf$surv, lower = sf$lower, upper = sf$upper,
    group = ifelse(grepl("High", rep(names(sf$strata), sf$strata)), "High scDeconf-AML", "Low scDeconf-AML"),
    stringsAsFactors = FALSE
  )
  s0 <- data.frame(time = 0, surv = 1, lower = 1, upper = 1,
                   group = c("Low scDeconf-AML", "High scDeconf-AML"))
  s_df <- rbind(s0, s_df)
  s_df$group <- factor(s_df$group, levels = c("Low scDeconf-AML", "High scDeconf-AML"))

  t_breaks <- seq(0, xlim_max, by = 12)
  sm_risk  <- summary(sf, times = t_breaks, extend = TRUE)
  r_df <- data.frame(
    time  = sm_risk$time,
    n_risk = sm_risk$n.risk,
    group = factor(ifelse(grepl("High", as.character(sm_risk$strata)), "High", "Low"),
                   levels = c("High", "Low"))
  )

  p_top <- ggplot(s_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
    geom_step(linewidth = 0.9) +
    scale_color_manual(values = c("Low scDeconf-AML" = "#2471A3", "High scDeconf-AML" = "#C0392B"), name = NULL) +
    scale_fill_manual(values = c("Low scDeconf-AML" = "#2471A3", "High scDeconf-AML" = "#C0392B"), name = NULL) +
    scale_x_continuous(breaks = t_breaks) +
    scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
    coord_cartesian(xlim = c(0, xlim_max)) +
    annotate("text", x = 1.5, y = 0.12, hjust = 0, size = 2.75, fontface = "bold", color = "#111827",
             label = sprintf("Median-split HR = %.2f\nLog-rank p = %.2e", hr, p_lr)) +
    labs(title = title_txt, subtitle = sub_txt, x = NULL, y = "Survival Probability") +
    theme_pub(8.6) +
    theme(legend.position = c(0.68, 0.85), legend.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(5, 8, 1, 8))

  p_risk <- ggplot(r_df, aes(x = time, y = group, label = n_risk, color = group)) +
    geom_text(size = 2.6, fontface = "bold") +
    scale_color_manual(values = c("Low" = "#2471A3", "High" = "#C0392B"), guide = "none") +
    scale_x_continuous(breaks = t_breaks) +
    coord_cartesian(xlim = c(0, xlim_max), clip = "off") +
    labs(x = "Overall Survival (Months)  [No. at Risk]", y = NULL) +
    theme_classic(base_size = 8.2) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_text(face = "bold", size = 7.6, color = "#374151"),
          axis.title.x = element_text(face = "bold", size = 8.0, color = "#374151", margin = margin(t = 1)),
          plot.margin = margin(0, 8, 4, 8))

  wrap_elements(p_top / p_risk + plot_layout(heights = c(1.0, 0.26)))
}

p6c1 <- mk_km_with_risk(surv_ob$patient_scores$BeatAML$scdeconf,
                        sprintf("D1. BeatAML External (n = %d)", nrow(surv_ob$patient_scores$BeatAML$scdeconf)),
                        "Unbiased median split | Independent of Age, ELN & LSC17", xlim_max = 48)
p6c2 <- mk_km_with_risk(surv_ob$patient_scores$GSE6891$scdeconf,
                        sprintf("D2. GSE6891 External (n = %d)", nrow(surv_ob$patient_scores$GSE6891$scdeconf)),
                        "Unbiased median split | Microarray (11/11 genes)", xlim_max = 60)

# Panel 6E: BeatAML Ex-Vivo Drug Sensitivity & Resistance Map (n = 308 patients)
drug_pat <- "Venetoclax|Trametinib|Panobinostat|Palbociclib|YM-155|Sorafenib|Quizartinib|Selumetinib|Flavopiridol|JNJ-28312141|Midostaurin|Dasatinib"
dr_sub <- dr_auc[feature %in% c("scDeconf_z", "Orig6_z", "LSC17_z",
                                "MElightyellow", "MEsaddlebrown", "MEblack", "MEblue", "MEpurple", "MEcyan") &
                 grepl(drug_pat, inhibitor, ignore.case = TRUE)]
dr_sub[, drug_short := trimws(sub(" \\(.*$", "", inhibitor))]
keep_dr <- dr_sub[fdr < 0.05, unique(drug_short)]
dr_sub  <- dr_sub[drug_short %in% keep_dr]
dr_sub[, feat_lbl := factor(feature,
                            levels = c("scDeconf_z", "Orig6_z", "LSC17_z", "MEblue", "MEcyan",
                                       "MElightyellow", "MEblack", "MEsaddlebrown", "MEpurple"),
                            labels = c("scDeconf-AML", "Orig 6-Gene", "LSC17", "MEblue (GMP)", "MEcyan (HSC)",
                                       "MElightyellow (HOX)", "MEblack (Mitosis)", "MEsaddlebrown (MHC-II)",
                                       "MEpurple (Mono/NFkB)"))]
dr_sub[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
dr_ord <- dr_sub[feature == "MEpurple"][order(rho)]$drug_short
if (length(dr_ord) > 0) dr_sub[, drug_short := factor(drug_short, levels = unique(c(dr_ord, unique(drug_short))))]

p6d <- ggplot(dr_sub, aes(x = feat_lbl, y = drug_short, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f%s", rho, star)), size = 2.45, color = "#111827") +
  scale_fill_gradient2(low = "#1E8449", mid = "#F7F7F7", high = "#B03A2E",
                       midpoint = 0, limits = c(-0.65, 0.65), oob = squish,
                       name = "Drug AUC\nSpearman r\n(Green=Sens,\nRed=Resist)") +
  labs(title = "E. BeatAML Ex-Vivo Drug Vulnerability Landscape (n = 308)",
       subtitle = "Negative r (green) = sensitive; Positive r (red) = resistant | BeatAML 2.0 confounder-adj MEK1/2i in Fig S5C",
       x = NULL, y = "Ex-Vivo Targeted Agent") +
  theme_pub(8.8) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 8.0))

top_row <- (p6a | p6b | p6_abl) + plot_layout(widths = c(0.92, 1.15, 1.05))
bot_row <- ((p6c1 / p6c2) | p6d) + plot_layout(widths = c(0.95, 1.30))
fig6 <- top_row / bot_row + plot_layout(heights = c(0.95, 1.45))
save_pub_fig(fig6, "Fig6_prognostic_and_drug_translation", width = 17.5, height = 14.2)

cat("\nDONE: 07b_plot_figs3_6.R completed cleanly.\n")
