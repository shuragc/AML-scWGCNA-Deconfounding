# ==============================================================================
# 09_plot_supplementary_figs.R
# Generates 5 Publication-Grade Supplementary Figures (Fig S1 - Fig S5, PDF + PNG)
# Path A Revision: Untruncated TP53_hub352_composite, strict intra-patient paired
#   Wang_2024, batch-free 15 LSC modules + MSigDB 2025.1, MRD regeneration audit,
#   KM Number-at-Risk tables, BeatAML 2.0 ablation/LRT, and deduplicated
#   Monocyte-like + RAS_mut confounder-adjusted drug sensitivity.
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

SUPP_FIG_DIR <- file.path(FIG_DIR, "supplementary")
dir.create(SUPP_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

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

theme_pub <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1.4, color = "#111827", hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "#4B5563", hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size, color = "#1F2937"),
      axis.text        = element_text(size = base_size - 1, color = "#374151"),
      axis.line        = element_line(linewidth = 0.45, color = "#374151"),
      axis.ticks       = element_line(linewidth = 0.4, color = "#374151"),
      legend.title     = element_text(face = "bold", size = base_size - 0.5),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.38, "cm"),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 0.5, color = "#111827"),
      plot.margin      = margin(6, 8, 6, 8)
    )
}

save_supp_fig <- function(plot_obj, stem, width, height) {
  ggsave(file.path(SUPP_FIG_DIR, paste0(stem, ".pdf")), plot = plot_obj, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(SUPP_FIG_DIR, paste0(stem, ".png")), plot = plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, width, height))
}

# ==============================================================================
# FIG S1: ADULT-ONLY & LEAVE-ONE-COHORT-OUT (LOCO) ROBUSTNESS + BULK ELN2022
# ==============================================================================
cat("=== Building Fig S1 ===\n")
ad_df   <- fread(file.path(TAB_DIR, "figS1_adult_only_deconfounding.csv"))
mpal_df <- fread(file.path(TAB_DIR, "figS1_exclude_mpal_sensitivity.csv"))
loco_df <- fread(file.path(TAB_DIR, "figS1_loco_sensitivity.csv"))
eln22   <- fread(file.path(TAB_DIR, "bulk_benchmark_ME_vs_ELN2022.csv"))

# Panel S1A: Adult-Only 3-Model Dumbbell (with untruncated TP53_hub352_composite!)
ad_sub <- ad_df[!(trait == "AML_MR_ELN2022") & !(trait == "TP53" & module %in% c("black", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down"))]
ad_sub[, pair_lbl := paste0(gsub("_", "-", trait), " -> ", gsub("SPEC_", "", module))]
ad_sub[, pair_lbl := gsub("Complex-Karyotype", "Complex Karyo", pair_lbl)]
ad_sub[, pair_lbl := gsub("del17-17p", "del(17p)", pair_lbl)]
ad_sub[, pair_lbl := gsub("del5-5q", "del(5q)", pair_lbl)]
ad_sub[, pair_lbl := gsub("TP53_hub352_composite", "TP53_hub352_comp", pair_lbl)]
ad_sub <- ad_sub[order(lmm_beta)]
ad_sub[, pair_lbl := factor(pair_lbl, levels = unique(pair_lbl))]
ad_long <- melt(ad_sub, id.vars = c("pair_lbl", "lmm_p"),
                measure.vars = c("bulk_beta", "malig_beta", "lmm_beta"),
                variable.name = "Model", value.name = "Beta")
ad_long[, Model := factor(Model, levels = c("bulk_beta", "malig_beta", "lmm_beta"),
                          labels = c("1. Simulated Bulk", "2. Purified Malignant", "3. Cell-State LMM"))]

ps1a <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_segment(data = ad_sub, aes(x = bulk_beta, xend = lmm_beta, y = pair_lbl, yend = pair_lbl),
               color = "#94A3B8", linewidth = 0.8) +
  geom_point(data = ad_long, aes(x = Beta, y = pair_lbl, shape = Model, fill = Model),
             size = 2.8, color = "#111827", stroke = 0.45) +
  scale_shape_manual(values = c(21, 22, 24), name = "Model") +
  scale_fill_manual(values = c("#D1D5DB", "#F59E0B", "#B91C1C"), name = "Model") +
  labs(title = "A. Adult-Only AML Deconfounding",
       subtitle = "Excl. pediatric cohorts (132 unique adult pts; unified SD)",
       x = "Standardized Effect (Beta SD)", y = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "top")

# Panel S1B: Exclude-MPAL (n=170) & Pure-AML (n=165) Sensitivity vs Full Dx (n=178)
mp_sub <- mpal_df[!(trait == "AML_MR_ELN2022") & !(trait == "TP53" & module %in% c("black", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down"))]
mp_sub[, pair_lbl := paste0(gsub("_", "-", trait), " -> ", gsub("SPEC_", "", module))]
mp_sub[, pair_lbl := gsub("Complex-Karyotype", "Complex Karyo", pair_lbl)]
mp_sub[, pair_lbl := gsub("del17-17p", "del(17p)", pair_lbl)]
mp_sub[, pair_lbl := gsub("del5-5q", "del(5q)", pair_lbl)]
mp_sub[, pair_lbl := gsub("TP53_hub352_composite", "TP53_hub352_comp", pair_lbl)]
ord_mp <- mp_sub[subset == "Full_Diagnosis_n178"][order(lmm_beta)]$pair_lbl
mp_sub[, pair_lbl := factor(pair_lbl, levels = unique(ord_mp))]
mp_sub[, Sub_lbl := factor(subset,
                           levels = c("Full_Diagnosis_n178", "Exclude_MPAL_n170", "Pure_AML_Only_n165"),
                           labels = c("Full Dx (n=178)", "Excl. 8 MPAL (n=170)", "Pure AML (n=165)"))]

ps1_mp <- ggplot(mp_sub, aes(x = lmm_beta, y = pair_lbl, color = Sub_lbl, shape = Sub_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.45), size = 2.5, alpha = 0.92) +
  scale_color_manual(values = c("Full Dx (n=178)" = "#64748B", "Excl. 8 MPAL (n=170)" = "#DC2626", "Pure AML (n=165)" = "#2563EB"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(title = "B. Exclude-MPAL & Pure-AML Sensitivity",
       subtitle = "Cell-state LMM betas invariant after excluding 8 MPAL (n=170) & AEL/AMKL (n=165)",
       x = "Deconfounded LMM Beta (SD)", y = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "top")

# Panel S1C: Leave-One-Cohort-Out (LOCO) LMM Stability
loco_sub <- copy(loco_df)
loco_sub[, pair_lbl := paste0(gsub("_", "-", trait), " -> ", gsub("SPEC_", "", module))]
loco_sub[, pair_lbl := gsub("Complex-Karyotype", "Complex Karyo", pair_lbl)]
loco_sub[, pair_lbl := gsub("del17-17p", "del(17p)", pair_lbl)]
loco_sub[, pair_lbl := gsub("TP53_hub352_composite", "TP53_hub352_comp", pair_lbl)]
loco_sub[, sig_flag := ifelse(lmm_p < 0.05, "p < 0.05", "p >= 0.05")]

ps1b <- ggplot(loco_sub, aes(x = reorder(pair_lbl, lmm_beta, median), y = lmm_beta)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_boxplot(width = 0.55, fill = "#F1F5F9", color = "#334155", outlier.shape = NA) +
  geom_jitter(aes(color = sig_flag), width = 0.16, size = 2.0, alpha = 0.85) +
  coord_flip() +
  scale_color_manual(values = c("p < 0.05" = "#C0392B", "p >= 0.05" = "#94A3B8"), name = "LOCO LMM") +
  labs(title = "C. Leave-One-Cohort-Out (LOCO) Stability",
       subtitle = "All 13 diagnosis cohorts dropped one at a time",
       x = NULL, y = "Deconfounded LMM Beta (SD)") +
  theme_pub(8.6) +
  theme(legend.position = "top")

# Panel S1D: Bulk BeatAML ELN2022 Upgrade
eln_cols <- intersect(c("ELN2022_Adverse", "ELN2022_Favorable", "AML_MR_ELN2022", "NPM1", "RUNX1", "TP53", "FLT3_ITD", "KMT2A", "CBFB_MYH11", "RUNX1_RUNX1T1"), unique(eln22$trait))
if (length(eln_cols) < 3) eln_cols <- head(unique(eln22$trait), 10)
key_m_s1 <- c("MElightyellow", "MEsaddlebrown", "MEdarkmagenta", "MEblack", "MElightcyan",
              "MEcyan", "MEblue", "MEgreen", "MEpurple", "MEpink", "MEgrey60", "MEdarkgreen")
e_sub <- eln22[feature %in% key_m_s1 & trait %in% eln_cols]
if (nrow(e_sub) > 0 && "spearman_r" %in% colnames(e_sub)) {
  e_sub[, mod_short := sub("^ME", "", feature)]
  e_sub[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
  ps1c <- ggplot(e_sub, aes(x = trait, y = factor(mod_short, levels = rev(sub("^ME", "", key_m_s1))), fill = spearman_r)) +
    geom_tile(color = "white", linewidth = 0.25) +
    geom_text(aes(label = sprintf("%.2f%s", spearman_r, star)), size = 2.5, color = "#111827") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-0.7, 0.7), oob = squish, name = "Spearman r") +
    labs(title = "D. Bulk BeatAML Module Eigengenes vs ELN2022 Benchmark (n = 421)",
         x = NULL, y = "Bulk WGCNA Module") +
    theme_pub(8.8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  figS1 <- (ps1a | ps1_mp | ps1b) / ps1c + plot_layout(heights = c(1.08, 1.0))
  save_supp_fig(figS1, "FigS1_adult_loco_and_eln2022", width = 16.8, height = 11.8)
} else {
  figS1 <- (ps1a | ps1_mp | ps1b)
  save_supp_fig(figS1, "FigS1_adult_loco_and_eln2022", width = 16.8, height = 6.2)
}

# ==============================================================================
# FIG S2: MARKER GENE RESOLUTION, STRICT PAIRED WANG_2024 & CIS LOCI
# ==============================================================================
cat("=== Building Fig S2 ===\n")
mk_cs    <- fread(file.path(TAB_DIR, "fig6a_model6_and_markers_pancohort_cellstate.csv"))
wang_pr  <- fread(file.path(TAB_DIR, "fig4c_Wang2024_intrapatient_paired_aneuploid.csv"))
chr_mod  <- fread(file.path(TAB_DIR, "fig4c_module_chromosomal_cis_vs_trans.csv"))

# Panel S2A: Hallmark Marker Genes across Cell States
mk_genes <- c("HOXA9", "HOXA7", "MEIS1", "FAM30A_unified", "CD74", "CIITA", "HLA-DRA", "CDK1", "BIRC5")
cs_keep  <- c("HSC MPP", "LMPP", "Early GMP", "Late GMP", "Pro-Monocyte", "Monocyte", "cDC",
              "Early Erythroid", "Late Erythroid", "Cycling Progenitor", "Naive T", "CD8 Memory T", "NK", "B", "Plasma Cell")
mk_sub <- mk_cs[gene %in% mk_genes & CellType_Broad %in% cs_keep &
                ((Malignancy_Broad == "Malignant" & !(CellType_Broad %in% c("Naive T", "CD8 Memory T", "NK", "B", "Plasma Cell"))) |
                 (Malignancy_Broad == "Normal_AML_BM" & CellType_Broad %in% c("Naive T", "CD8 Memory T", "NK", "B", "Plasma Cell")))]
mk_sub[, gene_lbl := factor(gene, levels = rev(mk_genes),
                            labels = rev(c("HOXA9 (lightyellow)", "HOXA7 (lightyellow)", "MEIS1 (HOX cofactor)",
                                           "FAM30A (cyan)", "CD74 (saddlebrown)", "CIITA (saddlebrown)",
                                           "HLA-DRA (saddlebrown)", "CDK1 (black)", "BIRC5 (black)")))]
mk_sub[, CellType_Broad := factor(CellType_Broad, levels = cs_keep)]

ps2a <- ggplot(mk_sub, aes(x = CellType_Broad, y = gene_lbl, size = pct_expr, color = mean_lognorm)) +
  geom_vline(xintercept = 10.5, linetype = "dashed", color = "#374151", linewidth = 0.55) +
  geom_point() +
  scale_size_continuous(range = c(1.0, 6.8), name = "% Expressing") +
  scale_color_gradientn(colors = c("#E0F2FE", "#38BDF8", "#0284C7", "#B91C1C"), name = "Mean\nLogNorm") +
  labs(title = "A. Pan-Cohort Single-Cell Expression of Key Module Marker Genes (1.05M Cells)",
       subtitle = "Left of line: Malignant AML states | Right: Non-malignant lymphoid microenvironment",
       x = NULL, y = NULL) +
  theme_pub(9.0) +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 8.4))

# Panel S2B (P1-3): STRICT INTRA-PATIENT PAIRED Wang_2024 (n = 17 paired patients!)
w_sub <- wang_pr[signature %in% c("SIG_saddlebrown", "SIG_black", "SIG_darkmagenta",
                                  "SIG_lightyellow", "SIG_lightcyan", "SIG_pink", "SIG_grey60", "SPEC_TP53_hub352_up")]
w_sub[, log2FC := log2(pmax(fold_change, 0.05))]
w_sub[, mod_lbl := factor(signature,
                          levels = c("SIG_saddlebrown", "SIG_black", "SIG_darkmagenta", "SIG_lightyellow",
                                     "SPEC_TP53_hub352_up", "SIG_lightcyan", "SIG_grey60", "SIG_pink"),
                          labels = c("saddlebrown (MHC-II)", "black (Mitosis)", "darkmagenta (ISG)",
                                     "lightyellow (HOX)", "TP53_hub352_up", "lightcyan (Eryth)",
                                     "grey60 (Plasma)", "pink (T-Cell)"))]
w_sub[, sig_cat := fifelse(fdr < 0.05, "FDR < 0.05", fifelse(wilcox_p < 0.05, "Nominal p < 0.05", "NS (p >= 0.05)"))]
w_sub[, p_txt := sprintf("%.2fx (p=%.3f)", fold_change, wilcox_p)]

ps2b <- ggplot(w_sub, aes(x = reorder(mod_lbl, log2FC), y = log2FC, fill = sig_cat)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.66, color = "#1F2937", linewidth = 0.3) +
  geom_text(aes(label = p_txt, hjust = ifelse(log2FC >= 0, -0.08, 1.08)), size = 2.6, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("FDR < 0.05" = "#C0392B", "Nominal p < 0.05" = "#E67E22", "NS (p >= 0.05)" = "#94A3B8"), name = "Paired Wilcoxon") +
  scale_y_continuous(limits = c(-1.65, 1.05)) +
  labs(title = "B. Wang 2024 Intra-Patient Paired Aneuploid vs Diploid (n = 17)",
       subtitle = "Strict same-patient pairing eliminates inter-patient confounding (pink/grey60 drop; ISG/black NS)",
       x = NULL, y = "log2(Mean Aneuploid / Diploid UCell)") +
  theme_pub(8.8) +
  theme(legend.position = "top")

# Panel S2C (P2 fix): Chromosomal Arm Concentration (harmonize chrYq arm vs whole chrY label!)
chr_top <- chr_mod[order(-top_arm_pct)][1:14]
chr_top[, lbl := ifelse(module_color == "sienna3",
                        sprintf("sienna3 (%s: 48%% | chrY: 72%%)", top_arm),
                        sprintf("%s (%s)", module_color, top_arm))]
chr_top[, lbl := factor(lbl, levels = rev(lbl))]

ps2c <- ggplot(chr_top, aes(x = lbl, y = top_arm_pct, fill = cis_locus_enriched)) +
  geom_hline(yintercept = 30, linetype = "dashed", color = "#C0392B", linewidth = 0.45) +
  geom_col(width = 0.70, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f%%", top_arm_pct)), hjust = -0.12, size = 2.75) +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(0, 118)) +
  scale_fill_manual(values = c("TRUE" = "#D97706", "FALSE" = "#64748B"),
                    labels = c("Genome-Wide Trans (<30%)", "Cis-Locus Enriched (>=30%)"), name = NULL) +
  labs(title = "C. Single-Arm Chromosomal Localization of Bulk Modules",
       subtitle = "Only yellowgreen (5q31), white (6p22), sienna3 (Yq arm 48%/chrY 72%) & saddlebrown (6p21) >=30%",
       x = NULL, y = "% Module Genes on Single Chromosome Arm") +
  theme_pub(8.8) +
  theme(legend.position = "top")

figS2 <- ps2a / (ps2b | ps2c) + plot_layout(heights = c(1.05, 1.0))
save_supp_fig(figS2, "FigS2_markers_aneuploidy_cis_loci", width = 15.6, height = 11.4)

# ==============================================================================
# FIG S3: BATCH-FREE 15 DE NOVO LSC MODULES MSigDB ENRICHMENT & TRAIT HEATMAP
# ==============================================================================
cat("=== Building Fig S3 ===\n")
lsc_ora  <- fread(file.path(TAB_DIR, "figS3_denovo_LSC_msigdb_enrichment.csv"))
lsc_tr   <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_trait_assoc.csv"))
lsc_sum  <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_summary.csv"))
sal_cis  <- fread(file.path(TAB_DIR, "fig5a_LSC_salmon_chr7_cis_audit.csv"))

# Panel S3A: MSigDB 2025.1 Hallmark & Reactome Enrichment across Key Batch-Free LSC Modules
foc_lsc <- c("pink", "red", "cyan", "turquoise", "magenta", "midnightblue", "salmon", "black", "green", "yellow")
ora_top <- lsc_ora[module %in% foc_lsc & fdr < 0.05,
                   .SD[order(p_val)][1:min(2L, .N)], by = module]
ora_top[, pw_clean := gsub("_", " ", sub("^(HALLMARK|REACTOME)_", "", pathway))]
ora_top[, pw_clean := ifelse(nchar(pw_clean) > 40, paste0(substr(pw_clean, 1, 37), "..."), pw_clean)]
ora_top[, mod_lbl := ifelse(module == "salmon", "LSC_salmon [chr7 cis]", paste0("LSC_", module))]
ora_top[, neglog10p := -log10(pmax(p_val, 1e-45))]
ora_top[, y_id := paste0(mod_lbl, ": ", pw_clean)]
ora_top[, mod_ord := factor(module, levels = rev(foc_lsc))]
ora_top <- ora_top[order(mod_ord, neglog10p)]
ora_top[, y_id := factor(y_id, levels = unique(y_id))]

ps3a <- ggplot(ora_top, aes(x = neglog10p, y = y_id, size = overlap, color = fold_enrichment)) +
  geom_segment(aes(x = 0, xend = neglog10p, y = y_id, yend = y_id), color = "#CBD5E1", linewidth = 0.5) +
  geom_point() +
  scale_color_gradient(low = "#3B82F6", high = "#B91C1C", name = "Fold\nEnrich.") +
  scale_size_continuous(range = c(2.5, 6.2), name = "Overlap\nGenes") +
  labs(title = "A. MSigDB 2025.1 Enrichment of Batch-Free De Novo LSC Modules",
       subtitle = "LSC_salmon OXPHOS/Mito terms stem from 83.6% chr7 + 3.6% chr5q cis-dosage (0 OXPHOS terms after removal)",
       x = "-log10(Hypergeometric P-value, all FDR < 0.05)", y = NULL) +
  theme_pub(8.6)

# Panel S3B: Full 15-Module Batch-Free LSC x 11 AML Drivers Heatmap (Standardized SD Betas!)
lsc_tr[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", fifelse(p_val < 0.01, ".", ""))))]
lsc_tr[, trait_clean := gsub("_", "-", trait)]
lsc_tr[, trait_clean := gsub("AML-MR-ELN2022", "AML-MR", trait_clean)]
lsc_tr[, trait_clean := gsub("Complex-Karyotype", "Complex", trait_clean)]
lsc_tr[, trait_clean := gsub("del5-5q", "del(5q)", trait_clean)]
lsc_tr[, trait_clean := gsub("del7-7q", "del(7q)", trait_clean)]
lsc_tr[, mod_lbl := ifelse(lsc_module == "salmon", "LSC_salmon [chr7 cis]", paste0("LSC_", lsc_module))]
mod_ord_s3 <- lsc_tr[trait == "NPM1"][order(beta)]$mod_lbl
lsc_tr[, mod_lbl := factor(mod_lbl, levels = unique(c(mod_ord_s3, unique(mod_lbl))))]

ps3b <- ggplot(lsc_tr, aes(x = trait_clean, y = mod_lbl, fill = beta)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = star), size = 3.1, color = "#111827", vjust = 0.78) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-1.5, 1.5), oob = squish, name = "Cohort-Adj.\nME Beta (SD)") +
  labs(title = "B. Full 15-Module Batch-Free LSC Landscape (R²_cohort = 0.00)",
       subtitle = "*FDR<0.05, **<0.01, ***<0.001 (. nominal p<0.01) across 6,237 HSC/LMPP metacells",
       x = NULL, y = "De Novo LSC Module") +
  theme_pub(8.8) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# Panel S3C1: Single-Chromosome Concentration across all 15 De Novo LSC Modules
chr_lsc <- copy(lsc_sum)[order(-top_chr_pct)]
chr_lsc[, mod_chr_lbl := sprintf("LSC_%s (%s)", lsc_module, top_chr)]
chr_lsc[, mod_chr_lbl := factor(mod_chr_lbl, levels = rev(mod_chr_lbl))]
chr_lsc[, cis_grp := ifelse(is_cis_chr_module, "Cis-Chromosomal (>=50%)", "Genome-Wide Trans (<=19%)")]

ps3c1 <- ggplot(chr_lsc, aes(x = mod_chr_lbl, y = top_chr_pct, fill = cis_grp)) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "#0D9488", linewidth = 0.55) +
  geom_col(width = 0.72, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.1f%%", top_chr_pct)), hjust = -0.12, size = 2.6, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(0, 108)) +
  scale_fill_manual(values = c("Genome-Wide Trans (<=19%)" = "#94A3B8", "Cis-Chromosomal (>=50%)" = "#0D9488"), name = NULL) +
  labs(title = "C1. Single-Chromosome Concentration of All 15 LSC Modules",
       subtitle = "Only LSC_salmon is cis-localized (46/55 = 83.6% chr7: 28 chr7q + 18 chr7p)",
       x = NULL, y = "% Module Genes on Top Chromosome") +
  theme_pub(8.6) +
  theme(legend.position = "top")

# Panel S3C2: LSC_salmon del(7q) Cis-Dosage vs Residual Trans Audit (PC1 beta)
sal_pc1 <- sal_cis[metric == "PC1"]
sal_lbl_map <- c(
  Only_chr7q_28      = "Only chr7q (28g)\n[Cis arm]",
  Only_all_chr7_46   = "Only all chr7 (46g)\n[Cis chr7q+7p]",
  Full_55_genes      = "Full LSC_salmon (55g)\n[8/8 OXPHOS on 7/5q]",
  Only_chr7p_18      = "Only chr7p (18g)\n[Monosomy 7]",
  Excl_chr7q_27      = "Excl. chr7q (27g)\n[Retains chr7p+5q]",
  Excl_all_chr7_9    = "Excl. all chr7 (9g)\n[2 chr5q OXPHOS]",
  Excl_chr7_and_5q_7 = "Excl. chr7 & 5q (7g)\n[0 OXPHOS terms]"
)
sal_pc1[, sub_lbl := factor(subset, levels = rev(names(sal_lbl_map)), labels = rev(unname(sal_lbl_map)))]
sal_pc1[, grp := ifelse(grepl("^Excl", subset), "Chr7-Removed (Trans)", "Cis-Chr7 / Full")]
sal_pc1[, b_txt := sprintf("β=%.2f (p=%.1e)", beta_del7q, p_del7q)]

ps3c2 <- ggplot(sal_pc1, aes(x = sub_lbl, y = beta_del7q, fill = grp)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = b_txt), hjust = 1.06, size = 2.55, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(-2.35, 0.12)) +
  scale_fill_manual(values = c("Chr7-Removed (Trans)" = "#2471A3", "Cis-Chr7 / Full" = "#0D9488"), name = NULL) +
  labs(title = "C2. LSC_salmon del(7q) Cis-Dosage vs Residual Trans Audit",
       subtitle = "OXPHOS vanishes after removing 46 chr7 + 2 chr5q genes; 7 trans genes keep weak metabolic drop",
       x = NULL, y = "Cohort-Adjusted del(7q) PC1 Beta (SD)") +
  theme_pub(8.6) +
  theme(legend.position = "top")

figS3 <- ((ps3a | ps3b) + plot_layout(widths = c(1.22, 1.0))) / ((ps3c1 | ps3c2) + plot_layout(widths = c(1.0, 1.08))) +
  plot_layout(heights = c(1.18, 0.95))
save_supp_fig(figS3, "FigS3_denovo_LSC_enrichment_and_traits", width = 16.4, height = 13.0)

# ==============================================================================
# FIG S4: 11 scDeconf-AML GENES 24-STATE PROFILE & LONGITUDINAL MRD AUDIT
# ==============================================================================
cat("=== Building Fig S4 ===\n")
cg11    <- fread(file.path(TAB_DIR, "figS4_scdeconf11_cellstate_profile.csv"))
sc11    <- fread(file.path(TAB_DIR, "fig6c_scdeconf_signature_genes.csv"))
long_d  <- fread(file.path(TAB_DIR, "fig6b_longitudinal_Dx_MRD_Relapse.csv"))
long_st <- fread(file.path(TAB_DIR, "fig6b_longitudinal_paired_stats.csv"))

# Panel S4A: 11 scDeconf-AML genes vs Orig6-dropped genes across 24 Clean Cell States
cg_order <- c(
  "Malig: HSC MPP", "Malig: LMPP", "Malig: Early GMP", "Malig: Late GMP",
  "Malig: Pro-Monocyte", "Malig: Monocyte", "Malig: cDC", "Malig: pDC",
  "Malig: MEP", "Malig: Early Erythroid", "Malig: Late Erythroid",
  "Malig: Megakaryocyte Precursor", "Malig: EoBasoMast Precursor",
  "Malig: Cycling Progenitor", "Malig: Early Lymphoid", "Malig: Pro-B", "Malig: Pre-B",
  "Microenv: Naive T", "Microenv: CD4 Memory T", "Microenv: CD8 Memory T",
  "Microenv: NK", "Microenv: B", "Microenv: Plasma Cell", "Microenv: Stromal"
)
cg_order <- intersect(cg_order, unique(cg11$Clean_CellGroup))
g_ord <- c(sc11$symbol_current, "ARPC5L", "NEK9", "NFKB2", "LOC105371592")
g_ord <- intersect(g_ord, unique(cg11$gene))
cg11_s <- cg11[gene %in% g_ord & Clean_CellGroup %in% cg_order]
cg11_s[, gene_f := factor(gene, levels = rev(g_ord))]
cg11_s[, cg_f   := factor(Clean_CellGroup, levels = cg_order)]

ps4a <- ggplot(cg11_s, aes(x = cg_f, y = gene_f, fill = mean_log2cpm)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_vline(xintercept = sum(grepl("^Malig:", cg_order)) + 0.5, color = "#111827", linewidth = 0.75) +
  geom_hline(yintercept = length(setdiff(g_ord, sc11$symbol_current)) + 0.5, color = "#C0392B", linetype = "dashed", linewidth = 0.6) +
  scale_fill_gradientn(colors = c("#F8FAFC", "#BAE6FD", "#0284C7", "#1E3A8A", "#991B1B"), name = "Mean\nlog2(CPM+1)") +
  scale_x_discrete(labels = function(x) sub("^(Malig|Microenv): ", "", x)) +
  labs(title = "A. Single-Cell Verification of All 11 scDeconf-AML Genes Across 24 BoneMarrowMap States",
       subtitle = "Above red dashed line: 11 scDeconf-AML genes (all malignant-expressed); Below: dropped Orig6 genes",
       x = NULL, y = NULL) +
  theme_pub(8.8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.8))

# Panel S4B1 (P0-4): Honest Paired Diagnosis -> Relapse Kinetics (n = 13 paired patients)
long_br <- if ("Filter_Mode" %in% colnames(long_d)) long_d[Filter_Mode == "Broad_Malignant"] else copy(long_d)
long_br[, Stage := fifelse(grepl("Diag", Timepoint, ignore.case = TRUE), "Diagnosis",
                   fifelse(grepl("Relap|Refract", Timepoint, ignore.case = TRUE), "Relapse", "Other"))]
lp_rel <- long_br[Stage %in% c("Diagnosis", "Relapse") & n_cells >= 20,
                  .(SIG_black = weighted.mean(SIG_black, n_cells, na.rm = TRUE),
                    SIG_lightyellow = weighted.mean(SIG_lightyellow, n_cells, na.rm = TRUE),
                    SIG_cyan = weighted.mean(SIG_cyan, n_cells, na.rm = TRUE)),
                  by = .(PatientID, Stage)]
keep_rel <- lp_rel[, .N, by = PatientID][N == 2]$PatientID
lp_rel_m <- melt(lp_rel[PatientID %in% keep_rel], id.vars = c("PatientID", "Stage"),
                 variable.name = "Module", value.name = "UCell")
lp_rel_m[, Stage := factor(Stage, levels = c("Diagnosis", "Relapse"))]
lp_rel_m[, Mod_lbl := factor(Module,
                             levels = c("SIG_black", "SIG_lightyellow", "SIG_cyan"),
                             labels = c("black (Mitosis)\n1.96x (nom p=0.033)",
                                        "lightyellow (HOX)\n0.99x (p=0.95)",
                                        "cyan (HSC)\n1.18x (p=0.17)"))]

ps4b1 <- ggplot(lp_rel_m, aes(x = Stage, y = UCell, fill = Stage)) +
  geom_line(aes(group = PatientID), color = "#94A3B8", alpha = 0.55, linewidth = 0.45) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.85, color = "#1F2937") +
  geom_point(size = 1.5, alpha = 0.75, color = "#1F2937") +
  facet_wrap(~ Mod_lbl, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Diagnosis" = "#60A5FA", "Relapse" = "#EF4444"), guide = "none") +
  labs(title = "B1. Paired Diagnosis -> Relapse (n = 13)",
       subtitle = "Mitotic black doubles nominally at relapse (FDR=0.48); HOX/HSC stable",
       x = NULL, y = "Mean Malignant UCell") +
  theme_pub(8.6)

# Panel S4B2 (P0-4): Exploratory Matched-Patient MRD Audit (Broad n=31 vs Broad Same-7 vs Strict Same-7)
mrd_cmp <- long_st[comparison == "MRD_PostTx_vs_Diagnosis" &
                   signature %in% c("SIG_lightyellow", "SIG_purple", "SIG_black", "SIG_pink", "SIG_lightcyan")]
mrd_cmp[, log2FC := log2(pmax(fold_change, 0.05))]
mrd_cmp[, Mode_lbl := factor(filter_mode,
                             levels = c("Broad_Malignant", "Broad_Malignant_Matched7", "Strict_Genotyped_Malignant"),
                             labels = c("Broad All (n=31)",
                                        "Broad Matched Same-7 (n=7)",
                                        "Strict Clonal-Genotyped Same-7 (n=7)"))]
mrd_cmp[, Mod_lbl := factor(signature,
                            levels = c("SIG_lightyellow", "SIG_purple", "SIG_black", "SIG_pink", "SIG_lightcyan"),
                            labels = c("lightyellow\n(HOX)", "purple\n(Monocytic)", "black\n(Mitosis)",
                                       "pink\n(T-Cell)", "lightcyan\n(Erythroid)"))]
mrd_cmp[, sig_txt := fifelse(fdr < 0.05, sprintf("%.2fx*", fold_change),
                     fifelse(wilcox_p < 0.05, sprintf("%.2fx†", fold_change), sprintf("%.2fx", fold_change)))]

ps4b2 <- ggplot(mrd_cmp, aes(x = Mod_lbl, y = log2FC, fill = Mode_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#374151", linewidth = 0.5) +
  geom_col(position = position_dodge(0.76), width = 0.70, color = "#1F2937", linewidth = 0.3) +
  geom_text(aes(label = sig_txt, vjust = ifelse(log2FC >= 0, -0.35, 1.25)),
            position = position_dodge(0.76), size = 2.25, fontface = "bold") +
  scale_fill_manual(values = c("#F59E0B", "#EA580C", "#1D4ED8"), name = NULL) +
  scale_y_continuous(limits = c(-2.45, 3.25)) +
  labs(title = "B2. Exploratory Matched-Patient MRD Audit (MRD vs Diagnosis)",
       subtitle = "Same-7 pairing: lightyellow attenuates (0.43x->0.84x), while pink/lightcyan keep large ratios (n=7 low power; *FDR<0.05, †p<0.05)",
       x = NULL, y = "log2(MRD / Diagnosis UCell)") +
  theme_pub(8.4) +
  theme(legend.position = "top")

figS4 <- ps4a / ((ps4b1 | ps4b2) + plot_layout(widths = c(0.88, 1.22))) + plot_layout(heights = c(1.12, 1.0))
save_supp_fig(figS4, "FigS4_scdeconf11_and_longitudinal", width = 16.0, height = 11.4)

# ==============================================================================
# FIG S5: EXTERNAL KM + RISK TABLES, BEATAML 2.0 ABLATION/LRT & DRUG CONFOUNDERS
# ==============================================================================
cat("=== Building Fig S5 ===\n")
surv_ob <- readRDS(file.path(DATA_PROC_DIR, "fig6_survival_objects.rds"))
b2_mv   <- fread(file.path(TAB_DIR, "figS5_beataml2_multivariable_cox.csv"))
b2_lrt  <- fread(file.path(TAB_DIR, "figS5_beataml2_ph_and_lrt_diagnostics.csv"))
b2_conf <- fread(file.path(TAB_DIR, "figS5_beataml2_drug_confounder_adjusted.csv"))

mk_km_risk_s5 <- function(df, title_txt, sub_txt, xlim_max = 60) {
  df$months <- df$times / 30.4375
  df$risk_grp <- factor(df$risk_grp, levels = c("Low", "High"))
  sf <- survfit(Surv(months, status) ~ risk_grp, data = df)
  lr <- survdiff(Surv(months, status) ~ risk_grp, data = df)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)
  hr <- summary(coxph(Surv(months, status) ~ risk_grp, data = df))$coefficients[1, "exp(coef)"]
  s_df <- data.frame(time = sf$time, surv = sf$surv, lower = sf$lower, upper = sf$upper,
                     group = ifelse(grepl("High", rep(names(sf$strata), sf$strata)), "High", "Low"))
  s_df <- rbind(data.frame(time = 0, surv = 1, lower = 1, upper = 1, group = c("Low", "High")), s_df)
  s_df$group <- factor(s_df$group, levels = c("Low", "High"))

  t_breaks <- seq(0, xlim_max, by = 15)
  sm_r <- summary(sf, times = t_breaks, extend = TRUE)
  r_df <- data.frame(
    time   = sm_r$time,
    n_risk = sm_r$n.risk,
    group  = factor(ifelse(grepl("High", as.character(sm_r$strata)), "High", "Low"), levels = c("High", "Low"))
  )

  p_top <- ggplot(s_df, aes(x = time, y = surv, color = group, fill = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
    geom_step(linewidth = 0.88) +
    scale_color_manual(values = c("Low" = "#2471A3", "High" = "#C0392B"), name = "scDeconf") +
    scale_fill_manual(values = c("Low" = "#2471A3", "High" = "#C0392B"), name = "scDeconf") +
    scale_x_continuous(breaks = t_breaks) +
    scale_y_continuous(limits = c(0, 1.02), labels = percent_format(accuracy = 1)) +
    coord_cartesian(xlim = c(0, xlim_max)) +
    annotate("text", x = 1.5, y = 0.12, hjust = 0, size = 2.6, fontface = "bold",
             label = sprintf("HR = %.2f\np = %.2e", hr, p_lr)) +
    labs(title = title_txt, subtitle = sub_txt, x = NULL, y = "Survival Probability") +
    theme_pub(8.4) +
    theme(legend.position = c(0.74, 0.84), legend.background = element_rect(fill = "white", color = NA),
          plot.margin = margin(5, 6, 1, 6))

  p_risk <- ggplot(r_df, aes(x = time, y = group, label = n_risk, color = group)) +
    geom_text(size = 2.4, fontface = "bold") +
    scale_color_manual(values = c("Low" = "#2471A3", "High" = "#C0392B"), guide = "none") +
    scale_x_continuous(breaks = t_breaks) +
    coord_cartesian(xlim = c(0, xlim_max), clip = "off") +
    labs(x = "OS (Months) [No. at Risk]", y = NULL) +
    theme_classic(base_size = 7.8) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_text(face = "bold", size = 7.2, color = "#374151"),
          axis.title.x = element_text(face = "bold", size = 7.6, color = "#374151", margin = margin(t = 1)),
          plot.margin = margin(0, 6, 4, 6))

  wrap_elements(p_top / p_risk + plot_layout(heights = c(1.0, 0.28)))
}

pk1 <- mk_km_risk_s5(surv_ob$patient_scores$TCGA$scdeconf,     "A1. TCGA Train (n=135)",   "Locked 11-gene Elastic-Net", xlim_max = 60)
pk2 <- mk_km_risk_s5(surv_ob$patient_scores$GSE37642$scdeconf, "A2. GSE37642 Ext (n=136)", "Unbiased median split",      xlim_max = 60)
pk3 <- mk_km_risk_s5(surv_ob$patient_scores$GSE71014$scdeconf, "A3. GSE71014 Ext (n=104)", "Unbiased median split",      xlim_max = 60)
pk4 <- mk_km_risk_s5(surv_ob$patient_scores$GSE12417$scdeconf, "A4. GSE12417 Ext (n=79)",  "CN-AML median split",        xlim_max = 60)

# Panel S5B: BeatAML 2.0 Multivariable Cox (Incl. Unfiltered-Bulk973-EN Ablation & Prospective Waves 3+4!)
mv_p <- b2_mv[term %in% c("scDeconf_z", "UnfiltEN_z", "Orig6_z", "LSC17_z")]
mv_p[, lbl := paste0(model_spec, "\n[", term, "]")]
mv_p[, is_sc := term == "scDeconf_z"]
mv_p[, lbl := factor(lbl, levels = rev(lbl))]

ps5b <- ggplot(mv_p, aes(x = hr, y = lbl, color = is_sc)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_errorbar(aes(xmin = ci95_lo, xmax = ci95_hi), orientation = "y", width = 0.25, linewidth = 0.72) +
  geom_point(size = 2.9) +
  geom_text(aes(x = ci95_hi + 0.04, label = sprintf("HR=%.2f (p=%.3f, n=%d)", hr, p_val, n)),
            hjust = 0, size = 2.55, show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "#C0392B", "FALSE" = "#64748B"),
                     labels = c("Comparator (UnfiltEN / Orig6 / LSC17)", "scDeconf-AML (Independent)"), name = NULL) +
  scale_x_continuous(limits = c(0.68, 2.48)) +
  labs(title = "B. BeatAML 2.0 Multivariable Cox, LRT & Paired Bootstrap ΔC",
       subtitle = "Adds LRT P=0.020 (n=437) & W3-4 ΔC=+0.0212 (LRT P=0.011) | Boot ΔC vs Rej +0.070 (P=0.0035), Orig6 +0.050 (P=0.043)",
       x = "Adjusted Hazard Ratio per 1-SD (95% CI)", y = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "top")

# Panel S5C (P1-4): Deduplicated BeatAML 2.0 Drug Confounder Decomposition (Unadjusted vs +Mono & +RAS!)
sel_drugs <- c("Selumetinib (AZD6244)", "Trametinib (GSK1120212)", "Linifanib (ABT-869)",
               "Bortezomib (Velcade)", "Motesanib (AMG-706)", "CI-1040 (PD184352)",
               "17-AAG (Tanespimycin)", "Cediranib (AZD2171)", "Venetoclax", "Panobinostat")
cf_sub <- b2_conf[inhibitor %in% sel_drugs]
cf_sub[, drug_clean := trimws(sub(" \\(.*$", "", inhibitor))]
cf_sub[, drug_class := fifelse(inhibitor %in% c("Selumetinib (AZD6244)", "Trametinib (GSK1120212)", "CI-1040 (PD184352)"),
                               "MEK1/2i (Persists)",
                       fifelse(inhibitor %in% c("Venetoclax", "Panobinostat"),
                               "Confounded (Mono+RAS)",
                               "Other Drug (Persists)"))]
cf_ord <- c("Selumetinib", "Trametinib", "CI-1040", "Linifanib", "Bortezomib",
            "Motesanib", "17-AAG", "Cediranib", "Panobinostat", "Venetoclax")
cf_sub[, drug_clean := factor(drug_clean, levels = rev(cf_ord))]
cf_long <- melt(cf_sub, id.vars = c("drug_clean", "drug_class", "n_complete", "p_adj_both", "pct_explained_by_mono_ras"),
                measure.vars = c("beta_unadj", "beta_adj_both"),
                variable.name = "Model", value.name = "Beta")
cf_long[, Model := factor(Model, levels = c("beta_unadj", "beta_adj_both"),
                          labels = c("Unadjusted (Deduplicated)", "Adjusted (+Mono & +RAS)"))]
cf_sub[, lbl_adj := sprintf("adj p=%.1e (%.0f%% expl.)", p_adj_both, pmax(pct_explained_by_mono_ras, 0))]

ps5c <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_segment(data = cf_sub, aes(x = beta_unadj, xend = beta_adj_both, y = drug_clean, yend = drug_clean, color = drug_class),
               linewidth = 0.9, alpha = 0.6) +
  geom_point(data = cf_long, aes(x = Beta, y = drug_clean, shape = Model, fill = Model),
             size = 3.0, color = "#111827", stroke = 0.45) +
  geom_text(data = cf_sub, aes(x = ifelse(beta_unadj < 0, pmax(beta_adj_both, 0) + 0.025, beta_unadj + 0.025),
                               y = drug_clean, label = lbl_adj),
            hjust = 0, size = 2.4, color = "#1F2937") +
  scale_shape_manual(values = c(21, 24), name = "Model") +
  scale_fill_manual(values = c("#CBD5E1", "#1E8449"), name = "Model") +
  scale_color_manual(values = c("MEK1/2i (Persists)"    = "#1E8449",
                                "Other Drug (Persists)" = "#2471A3",
                                "Confounded (Mono+RAS)" = "#C0392B"), name = "Result") +
  scale_x_continuous(limits = c(-0.38, 0.44)) +
  labs(title = "C. Deduplicated BeatAML 2.0 Drug AUC Adjusted for Mono-like + RAS",
       subtitle = "MEK1/2i, Linifanib & Bortezomib persist (p=1.7e-5 to 5.6e-3); Venetoclax (83%) & Panobinostat (98%) explained",
       x = "Standardized Drug AUC Beta per 1-SD scDeconf-AML (<0 Sensitive, >0 Resistant)", y = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0.05, "cm")) +
  guides(shape = guide_legend(nrow = 1), fill = guide_legend(nrow = 1), color = guide_legend(nrow = 1))

figS5 <- (pk1 | pk2 | pk3 | pk4) / (ps5b | ps5c) + plot_layout(heights = c(1.0, 1.25))
save_supp_fig(figS5, "FigS5_external_KMs_and_beataml2_prospective", width = 17.0, height = 12.6)

cat("\nDONE: 09_plot_supplementary_figs.R completed cleanly.\n")
