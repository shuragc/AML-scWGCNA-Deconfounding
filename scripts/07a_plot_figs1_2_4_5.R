# ==============================================================================
# 07a_plot_figs1_2_4_5.R
# Generates Publication-Grade Multi-Panel Figures 1, 2, 4, and 5 (PDF + 300-dpi PNG)
# Path A Revision: Unified taxonomy, Adjusted R2, untruncated TP53_hub352_composite,
#   matched Primitive HSPC TP53 trajectory, batch-free 15 de novo LSC modules,
#   and AML-expressed-only CollecTRI TFs.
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
  library(RColorBrewer)
})

# Cohesive publication theme & semantic palettes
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

# Authoritative 4-class taxonomy palette (synchronized from fig2b taxonomy_class across Fig 2 & Fig 3)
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

PAL_COMP <- c(
  "AML_Malignant" = "#B03A2E",
  "AML_Microenv"  = "#2E86C1",
  "Healthy_BM"    = "#7F8C8D"
)

save_pub_fig <- function(plot_obj, stem, width, height) {
  pdf_fp <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  png_fp <- file.path(FIG_DIR, paste0(stem, ".png"))
  ggsave(pdf_fp, plot = plot_obj, width = width, height = height, device = cairo_pdf)
  ggsave(png_fp, plot = plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, width, height))
}

# ==============================================================================
# FIGURE 1: 14-COHORT SINGLE-CELL AML LANDSCAPE & ELN2022 BENCHMARK
# ==============================================================================
cat("=== Building Figure 1 ===\n")
s7_cov   <- fread(file.path(TAB_DIR, "zeng_S7_study_coverage.csv"))
s7_pow   <- fread(file.path(TAB_DIR, "zeng_S7_mutation_karyotype_power.csv"))
log_str  <- fread(file.path(LOG_DIR, "stream_process_summary.csv"))
f2a_cs   <- fread(file.path(TAB_DIR, "fig2a_module_by_compartment_cellstate_ucell.csv"))
bk_13    <- fread(file.path(TAB_DIR, "bulk_benchmark_ME_vs_13DiffStates_matrix.csv"))
pat_geno <- fread(file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"))

# Panel 1A: 14 Local Cohorts (Adult vs Pediatric AML Patients + Total Cells)
coh14 <- pat_geno[in_local_14rds == TRUE, .(
  n_in_local_rds = .N,
  adult_n        = sum(AgeGroup == "Adult", na.rm = TRUE),
  ped_n          = sum(AgeGroup == "Pediatric", na.rm = TRUE)
), by = Study]
coh14 <- merge(coh14, log_str[, .(cohort_id, n_cells_total = n_cells, n_malig = n_mal_broad)],
               by.x = "Study", by.y = "cohort_id", all.x = TRUE)
coh14 <- coh14[order(n_in_local_rds)]
coh14[, Study_lbl := factor(Study, levels = Study)]
coh14_long <- melt(coh14, id.vars = c("Study_lbl", "n_in_local_rds", "n_cells_total"),
                   measure.vars = c("adult_n", "ped_n"), variable.name = "AgeGrp", value.name = "n_pat")
coh14_long[, AgeGrp := factor(ifelse(AgeGrp == "adult_n", "Adult AML", "Pediatric AML"),
                              levels = c("Pediatric AML", "Adult AML"))]

n_adult_tot <- sum(coh14$adult_n)
n_ped_tot   <- sum(coh14$ped_n)

p1a <- ggplot(coh14_long, aes(x = Study_lbl, y = n_pat, fill = AgeGrp)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  geom_text(data = coh14, aes(x = Study_lbl, y = n_in_local_rds + 1.0,
                              label = sprintf("%d pts | %sk cells", n_in_local_rds, round(n_cells_total / 1000, 1))),
            inherit.aes = FALSE, hjust = 0, size = 2.8, color = "#374151") +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.42))) +
  scale_fill_manual(values = c("Adult AML" = "#2C3E50", "Pediatric AML" = "#5DADE2"),
                    breaks = c("Adult AML", "Pediatric AML"), name = NULL) +
  labs(title = "A. Streamed 14-Cohort AML scRNA-seq Atlas",
       subtitle = sprintf("%d genotyped AML patients (%d adult, %d pediatric; Lasry 20+22) | 1.10M total cells",
                          sum(coh14$n_in_local_rds), n_adult_tot, n_ped_tot),
       x = NULL, y = "Number of AML Patients") +
  theme_pub(9.5) +
  theme(legend.position = c(0.78, 0.16), legend.background = element_rect(fill = "white", color = NA))

# Panel 1B: Mutation & Cytogenetic Power (14 Cohorts vs Full 21-Cohort Atlas)
key_feats <- c("NPM1", "AML_MR_ELN2022", "TP53", "TET2", "DNMT3A", "del7_7q", "FLT3_ITD",
               "Chromatin_mut", "del5_5q", "IDH2", "KMT2A_r", "trisomy_8", "Complex_Karyotype",
               "RUNX1", "Spliceosome_mut", "del17_17p", "ASXL1", "RUNX1_RUNX1T1", "CBFB_MYH11", "GATA2_MECOM")
pow_sub <- s7_pow[feature %in% key_feats]
pow_sub[, pct_cov := round(100 * local14_pos / pmax(all318_pos, 1))]
pow_sub[, feat_clean := gsub("_", "-", feature)]
pow_sub[, feat_clean := gsub("AML-MR-ELN2022", "AML-MR (ELN22)", feat_clean)]
pow_sub[, feat_clean := gsub("Complex-Karyotype", "Complex Karyo.", feat_clean)]
pow_sub[, feat_clean := gsub("del5-5q", "del(5q)", feat_clean)]
pow_sub[, feat_clean := gsub("del7-7q", "del(7q)", feat_clean)]
pow_sub[, feat_clean := gsub("del17-17p", "del(17p)", feat_clean)]
pow_sub[, feat_clean := gsub("trisomy-8", "Trisomy 8", feat_clean)]
pow_sub[, feat_clean := gsub("Chromatin-mut", "Chromatin mut", feat_clean)]
pow_sub[, feat_clean := gsub("Spliceosome-mut", "Spliceosome mut", feat_clean)]
pow_sub <- pow_sub[order(local14_pos)]
pow_sub[, feat_clean := factor(feat_clean, levels = feat_clean)]

p1b <- ggplot(pow_sub) +
  geom_col(aes(x = feat_clean, y = all318_pos), fill = "#E5E7EB", width = 0.72) +
  geom_col(aes(x = feat_clean, y = local14_pos, fill = pct_cov), width = 0.72) +
  geom_text(aes(x = feat_clean, y = all318_pos + 1.2,
                label = sprintf("%d/%d (%d%%)", local14_pos, all318_pos, pct_cov)),
            hjust = 0, size = 2.6, color = "#1F2937") +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30))) +
  scale_fill_gradient(low = "#AED6F1", high = "#1B4F72", name = "% Atlas\nCovered", limits = c(20, 100)) +
  labs(title = "B. ELN2017 / ELN2022 Genetic & Cytogenetic Power",
       subtitle = "Dark bars: 14-cohort positives; grey: full 318-patient Zeng atlas",
       x = NULL, y = "Positive AML Patients (n)") +
  theme_pub(9.5) +
  theme(legend.position = c(0.84, 0.25))

# Panel 1C: BoneMarrowMap Cell-State Distribution
cs_tot <- f2a_cs[, .(total_cells = sum(n_cells)), by = CellType_Broad][order(total_cells)]
f2a_plot <- copy(f2a_cs)
f2a_plot[, CellType_Broad := factor(CellType_Broad, levels = cs_tot$CellType_Broad)]
f2a_plot[, Compartment := factor(Compartment, levels = c("AML_Malignant", "AML_Microenv", "Healthy_BM"))]

p1c <- ggplot(f2a_plot, aes(x = CellType_Broad, y = n_cells / 1000, fill = Compartment)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = PAL_COMP, name = "Compartment",
                    labels = c("AML Malignant (724k)", "AML Microenv (217k)", "Healthy BM (103k)")) +
  labs(title = "C. BoneMarrowMap Cellular Hierarchy (1.05M QC-Pass Cells)",
       subtitle = "Separation of malignant HSPC/myeloid states & non-malignant lymphoid/stromal cells",
       x = NULL, y = "Cells (Thousands)") +
  theme_pub(9.5) +
  theme(legend.position = c(0.72, 0.22), legend.background = element_rect(fill = "white", color = NA))

# Panel 1D: Bulk BeatAML 13-State Bridge Heatmap
key_bk_mods <- c("MEcyan", "MEblue", "MEbrown", "MElightyellow", "MEblack", "MElightcyan",
                 "MEdarkturquoise", "MEgreen", "MEpurple", "MEsaddlebrown", "MEdarkmagenta",
                 "MEpink", "MEgrey60", "MEdarkgreen")
bk_m_col <- colnames(bk_13)[1]
bk_sub <- bk_13[get(bk_m_col) %in% key_bk_mods]
bk_long <- melt(bk_sub, id.vars = bk_m_col, variable.name = "DiffState", value.name = "r")
setnames(bk_long, bk_m_col, "ME")
bk_long[, Mod := sub("^ME", "", ME)]
bk_long[, Mod := factor(Mod, levels = rev(sub("^ME", "", key_bk_mods)))]
bk_long[, DiffState := sub("^scAML_", "", as.character(DiffState))]

p1d <- ggplot(bk_long, aes(x = DiffState, y = Mod, fill = r)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.85, 0.85), oob = squish, name = "Spearman r") +
  labs(title = "D. Bulk BeatAML Modules vs BoneMarrowMap States (n = 421)",
       subtitle = "Deconvolved differentiation-state correlations bridge Guo et al. (2021) to single-cell atlas",
       x = NULL, y = "Bulk WGCNA Module") +
  theme_pub(9.0) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8),
        legend.position = "right")

fig1 <- (p1a | p1b) / (p1c | p1d) + plot_layout(heights = c(1.05, 1.0))
save_pub_fig(fig1, "Fig1_cohort_landscape", width = 15.0, height = 11.0)

# ==============================================================================
# FIGURE 2: 36-MODULE CELL-STATE ATTRIBUTION & 3-MODEL DECONFOUNDING
# ==============================================================================
cat("=== Building Figure 2 ===\n")
f2a_clean <- fread(file.path(TAB_DIR, "fig2a_module_by_clean_cellgroup_ucell.csv"))
f2b       <- fread(file.path(TAB_DIR, "fig2b_module_specificity_variance_decomp.csv"))
f2c       <- fread(file.path(TAB_DIR, "fig2c_deconfounded_3model_results.csv"))

# Read authoritative taxonomy_class directly from fig2b (single source of truth!)
f2b[, Taxonomy := unname(TAX_MAP[taxonomy_class])]
f2b[is.na(Taxonomy), Taxonomy := "Differentiation / Cell-Cycle"]
f2b[, Taxonomy := factor(Taxonomy, levels = names(PAL_CLASS))]

bio_annot <- c(
  lightyellow                = "lightyellow (HOXA/B; NPM1)",
  saddlebrown                = "saddlebrown (MHC-II/CD74; RUNX1)",
  darkmagenta                = "darkmagenta (ISG/IFN; Complex)",
  black                      = "black (Mitosis/E2F; TP53)",
  SPEC_TP53_hub352_composite = "TP53_hub352_comp (Mit/Ery-Ribo)",
  cyan                       = "cyan (HSC/FAM30A)",
  blue                       = "blue (Early GMP/Progenitor)",
  brown                      = "brown (Cycling/Metabolism)",
  green                      = "green (Monocyte)",
  purple                     = "purple (Monocytic/NFkB)",
  lightcyan                  = "lightcyan (Late Erythroid)",
  darkturquoise              = "darkturquoise (Megakaryocyte)",
  lightgreen                 = "lightgreen (Neutrophil Granule)",
  tan                        = "tan (Eryth/Ribosome Bio)",
  salmon                     = "salmon (Mitochondria)",
  greenyellow                = "greenyellow (Ribosome)",
  pink                       = "pink (T/NK Lymphocyte)",
  grey60                     = "grey60 (Plasma Cell Ig)",
  darkgreen                  = "darkgreen (BM Stromal)",
  darkred                    = "darkred (NK/Cytotoxic)",
  white                      = "white (Histone 6p22 Cis)",
  violet                     = "violet (CT45A / 0% CT45A2)",
  sienna3                    = "sienna3 (chrY Sex-Linked)",
  yellowgreen                = "yellowgreen (chr5q31 PCDH)",
  steelblue                  = "steelblue (snoRNA/snRNA)",
  red                        = "red (Pseudogene/lncRNA)",
  royalblue                  = "royalblue (lncRNA/Batch)",
  darkgrey                   = "darkgrey (Pseudogene)",
  paleturquoise              = "paleturquoise (Pseudogene)"
)

cg_order <- c(
  "Malig: HSC MPP", "Malig: LMPP", "Malig: Early GMP", "Malig: Late GMP",
  "Malig: Pro-Monocyte", "Malig: Monocyte", "Malig: cDC", "Malig: pDC",
  "Malig: MEP", "Malig: Early Erythroid", "Malig: Late Erythroid",
  "Malig: Megakaryocyte Precursor", "Malig: EoBasoMast Precursor",
  "Malig: Cycling Progenitor", "Malig: Early Lymphoid", "Malig: Pro-B", "Malig: Pre-B",
  "Microenv: Naive T", "Microenv: CD4 Memory T", "Microenv: CD8 Memory T",
  "Microenv: NK", "Microenv: B", "Microenv: Plasma Cell", "Microenv: Stromal"
)
cg_order <- intersect(cg_order, f2a_clean$Clean_CellGroup)

mod_order_2a <- c(
  # 1. Cell-Intrinsic Genetic
  "lightyellow", "saddlebrown", "darkmagenta",
  # 2. Differentiation / Cell-Cycle Coupled (unified: black & TP53_hub352_composite here!)
  "black", "SPEC_TP53_hub352_composite",
  "cyan", "blue", "brown", "tan", "salmon", "greenyellow", "lightgreen",
  "green", "purple", "lightcyan", "darkturquoise", "darkorange", "orange",
  "midnightblue", "skyblue", "turquoise", "yellow",
  # 3. Microenvironment-Confounded
  "pink", "darkred", "grey60", "darkgreen",
  # 4. Cis-Locus / Tech Artifact (unified: white & violet here!)
  "white", "violet", "sienna3", "yellowgreen", "steelblue", "red", "magenta",
  "royalblue", "darkgrey", "paleturquoise", "darkolivegreen"
)
sig_map_2a <- ifelse(grepl("^SPEC_", mod_order_2a), mod_order_2a, paste0("SIG_", mod_order_2a))
valid_idx  <- sig_map_2a %in% colnames(f2a_clean)
mod_order_2a <- mod_order_2a[valid_idx]
sig_map_2a   <- sig_map_2a[valid_idx]

hm_mat <- as.matrix(f2a_clean[match(cg_order, Clean_CellGroup), ..sig_map_2a])
rownames(hm_mat) <- cg_order
colnames(hm_mat) <- mod_order_2a
hm_z <- t(scale(hm_mat))
hm_z[!is.finite(hm_z)] <- 0
hm_z[hm_z > 2.5]  <- 2.5
hm_z[hm_z < -2.5] <- -2.5

hm_df <- as.data.table(as.table(hm_z))
setnames(hm_df, c("Module", "CellGroup", "Z"))
hm_df[, Module_lbl := ifelse(Module %in% names(bio_annot), bio_annot[Module], Module)]
lvl_lbls <- rev(ifelse(mod_order_2a %in% names(bio_annot), bio_annot[mod_order_2a], mod_order_2a))
hm_df[, Module_lbl := factor(Module_lbl, levels = lvl_lbls)]
hm_df[, CellGroup := factor(CellGroup, levels = cg_order)]

tax_strip <- data.table(Module = mod_order_2a)
tax_strip <- merge(tax_strip, f2b[, .(module, Taxonomy)], by.x = "Module", by.y = "module", all.x = TRUE)
tax_strip[is.na(Taxonomy), Taxonomy := "Differentiation / Cell-Cycle"]
tax_strip[, Module_lbl := factor(ifelse(Module %in% names(bio_annot), bio_annot[Module], Module), levels = lvl_lbls)]

p2a_main <- ggplot(hm_df, aes(x = CellGroup, y = Module_lbl, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.15) +
  geom_vline(xintercept = sum(grepl("^Malig:", cg_order)) + 0.5, color = "#111827", linewidth = 0.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-2.5, 2.5), name = "UCell\nZ-score") +
  scale_x_discrete(labels = function(x) sub("^(Malig|Microenv): ", "", x)) +
  labs(title = "A. Single-Cell Attribution of All 36 Bulk AML WGCNA Modules Across 24 BoneMarrowMap States",
       subtitle = "Left of black line: Malignant AML states (17) | Right: Non-malignant microenvironment (7) | Unified 4-class taxonomy",
       x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.8),
        axis.text.y = element_text(size = 7.6),
        legend.position = "right")

p2a_strip <- ggplot(tax_strip, aes(x = "Class", y = Module_lbl, fill = Taxonomy)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_manual(values = PAL_CLASS, name = "Deconfounded\nTaxonomy") +
  theme_void(base_size = 8.5) +
  theme(legend.position = "right",
        legend.title = element_text(face = "bold", size = 8.5),
        legend.text = element_text(size = 8))

p2a <- (p2a_main | p2a_strip) + plot_layout(widths = c(1, 0.032), guides = "collect")

# Panel 2B: Malignant Variance Decomposition (Adjusted R2!)
f2b_sc <- f2b[!is.na(r2_cellstate_mal) & !is.na(r2_patient_mal) & !grepl("^SPEC_", module)]
f2b_sc[, label_show := ifelse(module %in% c("lightyellow", "darkmagenta", "saddlebrown", "black",
                                            "green", "blue", "purple", "cyan", "lightcyan", "darkturquoise",
                                            "pink", "grey60", "darkgreen", "sienna3", "yellowgreen",
                                            "violet", "white", "brown", "turquoise"),
                              module, "")]

p2b <- ggplot(f2b_sc, aes(x = r2_cellstate_mal, y = r2_patient_mal, color = Taxonomy, size = pmin(n_genes_total, 2000))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.5) +
  geom_point(alpha = 0.86) +
  geom_text_repel(aes(label = label_show), size = 2.85, fontface = "bold", max.overlaps = 40,
                  box.padding = 0.48, point.padding = 0.25, force = 3.2, min.segment.length = 0.1,
                  segment.color = "#9CA3AF", segment.size = 0.3, seed = 42, show.legend = FALSE) +
  scale_color_manual(values = PAL_CLASS, name = "Taxonomy") +
  scale_size_continuous(range = c(2.2, 7.2), name = "Module Genes", breaks = c(50, 300, 1000)) +
  scale_x_continuous(limits = c(-0.02, 0.84)) +
  scale_y_continuous(limits = c(-0.02, 0.84)) +
  annotate("text", x = 0.24, y = 0.79, label = "Patient-Intrinsic\n(Genetics / Clonal)", hjust = 0, size = 3.0, fontface = "italic", color = "#C0392B") +
  annotate("text", x = 0.54, y = 0.24, label = "Differentiation / Cell-Cycle\n(Lineage State)", hjust = 0, size = 3.0, fontface = "italic", color = "#2471A3") +
  labs(title = "B. Malignant Variance Decomposition (Adjusted R²)",
       subtitle = "Degrees-of-freedom-corrected Adjusted R² inside malignant pseudobulks",
       x = "Variance Explained by Cell State (Adjusted R²)", y = "Variance Explained by Patient (Adjusted R²)") +
  theme_pub(9.5) +
  theme(legend.position = "right")

# Panel 2C: 3-Model Deconfounding Dumbbell (Unified Model 1 SD + untruncated TP53_hub352_composite!)
pairs_2c <- data.table(
  trait  = c("NPM1", "NPM1", "Complex_Karyotype", "RUNX1",
             "del17_17p", "TP53", "NPM1",
             "RUNX1_RUNX1T1", "del5_5q", "TP53", "Complex_Karyotype", "FLT3_ITD"),
  module = c("lightyellow", "saddlebrown", "darkmagenta", "saddlebrown",
             "SPEC_TP53_hub352_composite", "SPEC_TP53_hub352_composite", "cyan",
             "blue", "lightcyan", "grey60", "darkgreen", "green"),
  pair_lbl = c(
    "NPM1 -> lightyellow (HOX) *",
    "NPM1 -> saddlebrown (MHC-II) *",
    "Complex -> darkmagenta (ISG) *",
    "RUNX1 -> saddlebrown (MHC-II) †",
    "del(17p) -> TP53_hub352_comp †",
    "TP53 -> TP53_hub352_comp †",
    "NPM1 -> cyan (HSC/FAM30A) *",
    "t(8;21) -> blue (GMP)",
    "del(5q) -> lightcyan (Eryth)",
    "TP53 -> grey60 (Plasma)",
    "Complex -> darkgreen (Stromal)",
    "FLT3-ITD -> green (Mono)"
  ),
  group_class = c(
    "Cell-Intrinsic", "Cell-Intrinsic", "Cell-Intrinsic", "Cell-Intrinsic",
    "Differentiation / Cell-Cycle", "Differentiation / Cell-Cycle", "Differentiation / Cell-Cycle",
    "Differentiation / Cell-Cycle", "Differentiation / Cell-Cycle",
    "Microenv-Confounded", "Microenv-Confounded", "Differentiation / Cell-Cycle"
  )
)
f2c_sub <- merge(pairs_2c, f2c, by = c("trait", "module"), all.x = TRUE)
f2c_sub <- f2c_sub[!is.na(bulk_beta_sd)]
f2c_sub[, pair_lbl := factor(pair_lbl, levels = rev(pairs_2c$pair_lbl))]
f2c_sub[, group_class := factor(group_class, levels = names(PAL_CLASS))]
f2c_long <- melt(f2c_sub, id.vars = c("pair_lbl", "group_class", "bulk_p", "malig_p", "lmm_p", "lmm_fdr"),
                 measure.vars = c("bulk_beta_sd", "malig_beta_sd", "lmm_beta_sd"),
                 variable.name = "Model", value.name = "Beta")
f2c_long[, Model := factor(Model, levels = c("bulk_beta_sd", "malig_beta_sd", "lmm_beta_sd"),
                           labels = c("1. Simulated Bulk", "2. Purified Malignant", "3. Cell-State LMM"))]

p2c <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_segment(data = f2c_sub, aes(x = bulk_beta_sd, xend = lmm_beta_sd, y = pair_lbl, yend = pair_lbl, color = group_class),
               linewidth = 0.9, alpha = 0.58) +
  geom_point(data = f2c_long, aes(x = Beta, y = pair_lbl, shape = Model, fill = Model),
             size = 3.2, color = "#111827", stroke = 0.5) +
  scale_shape_manual(values = c(21, 22, 24), name = "Statistical Model") +
  scale_fill_manual(values = c("#D1D5DB", "#F59E0B", "#B91C1C"), name = "Statistical Model") +
  scale_color_manual(values = PAL_CLASS, name = "Taxonomy", drop = FALSE) +
  labs(title = "C. 3-Model Genetic Deconfounding Trajectory",
       subtitle = "Unified Model 1 SD scale | *LMM FDR<0.05; †LMM nominal p<0.05 (0% zero-inflation composite)",
       x = "Standardized Genetic Effect Size (Beta SD)", y = NULL) +
  theme_pub(9.5) +
  theme(legend.position = "right")

fig2 <- p2a / (p2b | p2c) + plot_layout(heights = c(1.38, 1.0))
save_pub_fig(fig2, "Fig2_cellstate_deconfounding", width = 16.2, height = 13.8)

# ==============================================================================
# FIGURE 4: INTRA-PATIENT CLONAL PROOF, TP53 EVOLUTION & CIS vs TRANS ANEUPLOIDY
# ==============================================================================
cat("=== Building Figure 4 ===\n")
f4a_smp <- fread(file.path(TAB_DIR, "fig4a_strict_clonal_by_sample.csv"))
f4b_mat <- fread(file.path(TAB_DIR, "fig4b_same_cellstate_paired_clonal.csv"))
f4c_tp  <- fread(file.path(TAB_DIR, "fig4c_RodriguezMeira_TP53_progression.csv"))
f4c_st  <- fread(file.path(TAB_DIR, "fig4c_RodriguezMeira_TP53_stats.csv"))
f4c_cis <- fread(file.path(TAB_DIR, "fig4c_cytogenetic_cis_dosage_summary.csv"))
f4c_mod <- fread(file.path(TAB_DIR, "fig4c_cytogenetic_module_cis_vs_trans_logFC.csv"))

# Panel 4A: Paired Intra-Patient Clonal Validation
mk_paired_dt <- function(sub_dt, sig_col, label) {
  d <- sub_dt[Malignancy_Strict %in% c("Malignant", "Normal_AML_BM") & n_cells >= 10,
              .(score = weighted.mean(get(sig_col), w = n_cells, na.rm = TRUE)),
              by = .(SampleID_Unique, Malignancy_Strict)]
  keep_s <- d[, .N, by = SampleID_Unique][N == 2]$SampleID_Unique
  d <- d[SampleID_Unique %in% keep_s]
  d[, Contrast := label]
  d
}

p4a_dt <- rbind(
  mk_paired_dt(f4a_smp[!is.na(NPM1) & NPM1 == 1],   "SIG_lightyellow", "NPM1-MUT\nlightyellow (HOX)"),
  mk_paired_dt(f4a_smp[!is.na(RUNX1) & RUNX1 == 1], "SIG_saddlebrown", "RUNX1-MUT\nsaddlebrown (MHC-II)"),
  mk_paired_dt(f4a_smp, "SIG_pink",   "All Genotyped (n=122)\npink (T-Cell Microenv)"),
  mk_paired_dt(f4a_smp, "SIG_grey60", "All Genotyped (n=110)\ngrey60 (Plasma Microenv)")
)
p4a_dt[, Malignancy_Strict := factor(Malignancy_Strict, levels = c("Normal_AML_BM", "Malignant"),
                                     labels = c("Normal BM", "Malignant"))]
p4a_dt[, Contrast := factor(Contrast, levels = c("NPM1-MUT\nlightyellow (HOX)", "RUNX1-MUT\nsaddlebrown (MHC-II)",
                                                 "All Genotyped (n=122)\npink (T-Cell Microenv)",
                                                 "All Genotyped (n=110)\ngrey60 (Plasma Microenv)"))]

p4a_p <- data.table(
  Contrast = factor(levels(p4a_dt$Contrast), levels = levels(p4a_dt$Contrast)),
  p_txt = c("2.8x UP\np = 2.0e-6 (n=27)", "1.4x UP\np = 0.021 (n=13)",
            "25x DOWN\np = 4.5e-21", "5.3x DOWN\np = 9.0e-18")
)

p4a <- ggplot(p4a_dt, aes(x = Malignancy_Strict, y = score, fill = Malignancy_Strict)) +
  geom_line(aes(group = SampleID_Unique), color = "#9CA3AF", alpha = 0.35, linewidth = 0.35) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.85, color = "#1F2937", linewidth = 0.45) +
  geom_point(size = 1.1, alpha = 0.55, color = "#1F2937") +
  geom_text(data = p4a_p, aes(x = 1.5, y = Inf, label = p_txt), inherit.aes = FALSE,
            vjust = 1.3, size = 2.8, fontface = "bold", color = "#111827") +
  facet_wrap(~ Contrast, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Normal BM" = "#5DADE2", "Malignant" = "#CD6155"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(title = "A. Intra-Patient Paired Clonal Validation (Malignant vs Normal Cells in Same Marrow)",
       x = NULL, y = "Mean Module UCell Score") +
  theme_pub(9.0) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

# Panel 4B: Same-Cell-State Matched Intra-Patient Clonal Proof
f4b_sub <- f4b_mat[state_level == "Lineage_Pool" &
                   cell_state %in% c("Primitive_HSPC", "GMP", "Monocytic_DC") &
                   stratum %in% c("NPM1_MUT", "RUNX1_MUT", "AML_MR") &
                   signature %in% c("SIG_lightyellow", "SIG_saddlebrown")]
f4b_sub[, log2FC := log2(pmax(fold_change, 0.1))]
f4b_sub[, sig_star := fifelse(wilcox_p < 0.01, "**", fifelse(wilcox_p < 0.05, "*", fifelse(wilcox_p < 0.10, ".", "")))]
f4b_sub[, Mod_lbl := ifelse(signature == "SIG_lightyellow", "lightyellow (HOX)", "saddlebrown (MHC-II)")]
f4b_sub[, cell_state := factor(cell_state, levels = c("Primitive_HSPC", "GMP", "Monocytic_DC"),
                               labels = c("Primitive HSPC", "GMP", "Monocytic/DC"))]
f4b_sub[, stratum := factor(stratum, levels = c("NPM1_MUT", "RUNX1_MUT", "AML_MR"),
                            labels = c("NPM1-MUT", "RUNX1-MUT", "ELN22 AML-MR"))]

p4b <- ggplot(f4b_sub, aes(x = cell_state, y = log2FC, fill = Mod_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#4B5563", linewidth = 0.5) +
  geom_col(position = position_dodge(0.72), width = 0.65, color = "#1F2937", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2fx%s", fold_change, sig_star),
                vjust = ifelse(log2FC >= 0, -0.4, 1.3)),
            position = position_dodge(0.72), size = 2.7, fontface = "bold") +
  facet_wrap(~ stratum, nrow = 1) +
  scale_fill_manual(values = c("lightyellow (HOX)" = "#D97706", "saddlebrown (MHC-II)" = "#7C3AED"), name = "Module") +
  scale_y_continuous(limits = c(-0.75, 1.25)) +
  labs(title = "B. Same-Cell-State Matched Clonal Contrast (Zero Differentiation Confounding)",
       subtitle = "Paired Malignant vs Normal cells within identical HSPC / GMP states (*p<0.05, **p<0.01)",
       x = "Matched BoneMarrowMap State", y = "log2(Malignant / Normal)") +
  theme_pub(9.0) +
  theme(legend.position = "top", axis.text.x = element_text(angle = 18, hjust = 1))

# Panel 4C (P1-3): RodriguezMeira_2023 Matched Primitive HSPC (HSC MPP + LMPP) Trajectory!
f4c_hspc <- f4c_tp[compartment == "Matched_Primitive_HSPC"]
tp_long <- melt(f4c_hspc, id.vars = c("TP53_Stage", "n_cells"),
                measure.vars = c("SIG_black", "SPEC_TP53_hub352_up", "SIG_darkmagenta", "SIG_saddlebrown"),
                variable.name = "Module", value.name = "Score")
base_v <- tp_long[TP53_Stage == "1_Healthy_BM", .(Module, base_score = Score)]
tp_long <- merge(tp_long, base_v, by = "Module")
tp_long[, Rel_Score := Score / base_score]
tp_long[, Stage_lbl := factor(TP53_Stage,
                              levels = c("1_Healthy_BM", "2_Preleukemic_WT", "3_TP53_Het", "4_TP53_MultiHit"),
                              labels = c("Healthy HSPC\n(2.5k)", "Preleuk WT\n(3.1k)", "TP53 Het\n(0.4k)", "TP53 Multi-Hit\n(3.8k)"))]
tp_long[, Mod_name := factor(Module,
                             levels = c("SIG_black", "SPEC_TP53_hub352_up", "SIG_darkmagenta", "SIG_saddlebrown"),
                             labels = c("black (Mitosis: 2.75x, LMM p=6.6e-4)",
                                        "TP53_hub352_up (1.58x; comp p=0.011)",
                                        "darkmagenta (ISG: 1.32x, p=0.054)",
                                        "saddlebrown (MHC-II: 0.87x, p=0.012)"))]

p4c <- ggplot(tp_long, aes(x = Stage_lbl, y = Rel_Score, color = Mod_name, group = Mod_name)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.5) +
  geom_line(linewidth = 1.15) +
  geom_point(size = 3.1) +
  scale_color_manual(values = c("#C0392B", "#E67E22", "#8E44AD", "#2980B9"), name = NULL) +
  scale_y_continuous(limits = c(0.65, 3.05)) +
  labs(title = "C. TP53 Evolution in Matched HSPCs (RodriguezMeira 2023)",
       subtitle = "Restricted to HSC MPP + LMPP (eliminates healthy-BM progenitor skew; patient-LMM p)",
       x = "Genotyped Clonal Stage (Matched Primitive HSPC)", y = "Activity Relative to Healthy HSPC") +
  theme_pub(8.6) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 7.4)) +
  guides(color = guide_legend(nrow = 2))

# Panel 4D1: Direct Cis-Arm Dosage
f4c_cis[, lbl := factor(cytogenetic_abnormality,
                        levels = c("del7_7q", "del17_17p", "del5_5q", "trisomy_8"),
                        labels = c("del(7q)\nchr7q (n=19)", "del(17p)\nchr17p (n=9)",
                                   "del(5q)\nchr5q (n=15)", "Trisomy 8\nchr8 (n=14)"))]
f4c_cis[, p_lbl := ifelse(cis_vs_trans_wilcox_p == 0, "p < 1e-300", sprintf("p = %.1e", cis_vs_trans_wilcox_p))]

p4d_left <- ggplot(f4c_cis, aes(x = lbl, y = median_cis_log2FC, fill = expected_dosage)) +
  geom_hline(yintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.62, color = "#1F2937", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%+.2f\n%s", median_cis_log2FC, p_lbl),
                vjust = ifelse(median_cis_log2FC < 0, 1.25, -0.35)),
            size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c("Loss" = "#2471A3", "Gain" = "#C0392B"), name = "CNV") +
  scale_y_continuous(limits = c(-0.85, 0.38)) +
  labs(title = "D1. Direct Cis-Arm Dosage",
       subtitle = "Malignant pseudobulk cis-arm log2FC",
       x = NULL, y = "Median Cis-Arm log2FC") +
  theme_pub(8.8) +
  theme(legend.position = "none")

# Panel 4D2 (P2 fix): Trans-Reprogramming (>=92% trans!)
mod_tr_sub <- f4c_mod[module_color %in% c("black", "lightcyan", "darkmagenta", "saddlebrown", "lightyellow") &
                      cytogenetic_abnormality %in% c("del5_5q", "del7_7q", "del17_17p")]
mod_tr_sub[, cyto_lbl := factor(cytogenetic_abnormality,
                                levels = c("del5_5q", "del7_7q", "del17_17p"),
                                labels = c("del(5q)", "del(7q)", "del(17p)"))]
mod_tr_sub[, mod_lbl := factor(module_color,
                               levels = c("lightcyan", "darkmagenta", "black", "saddlebrown", "lightyellow"),
                               labels = c("lightcyan (Eryth)", "darkmagenta (ISG)", "black (Mitosis)",
                                          "saddlebrown (MHC-II)", "lightyellow (HOX)"))]

p4d_right <- ggplot(mod_tr_sub, aes(x = cyto_lbl, y = mod_lbl, fill = mean_trans_only_log2FC)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%+.2f\n(%.0f%% trans)", mean_trans_only_log2FC, 100 - pct_on_target_locus)),
            size = 2.55, color = "#111827") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.5, 0.85), name = "Trans\nlog2FC") +
  labs(title = "D2. Genome-Wide Trans-Reprogramming",
       subtitle = ">=92% of module genes lie OFF deleted arm (>93% in adverse modules)",
       x = NULL, y = NULL) +
  theme_pub(8.8)

fig4 <- p4a / p4b / (p4c | p4d_left | p4d_right) +
  plot_layout(heights = c(1.0, 0.95, 1.08))
save_pub_fig(fig4, "Fig4_clonal_mechanisms", width = 15.8, height = 13.4)

# ==============================================================================
# FIGURE 5: BATCH-FREE DE NOVO LSC MODULES & AML-EXPRESSED TF / PROGENY NETWORK
# ==============================================================================
cat("=== Building Figure 5 ===\n")
lsc_sum  <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_summary.csv"))
lsc_tr   <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_trait_assoc.csv"))
tf_mut   <- fread(file.path(TAB_DIR, "fig5b_tf_mutation_assoc.csv"))
tf_mod   <- fread(file.path(TAB_DIR, "fig5b_tf_module_cor.csv"))
pr_mod   <- fread(file.path(TAB_DIR, "fig5b_progeny_module_cor.csv"))

# Panel 5A (P0-2): 15 Batch-Free De Novo LSC Modules (max R2_cohort = 0.0000!)
# Summarize strongest genetic association (min FDR & top driver) per LSC module across all 11 drivers
lsc_best <- lsc_tr[, .SD[which.min(fdr)], by = lsc_module]
lsc_m <- merge(lsc_sum, lsc_best[, .(lsc_module, top_trait = trait, top_beta = beta, top_p = p_val, min_fdr = fdr)],
               by = "lsc_module", all.x = TRUE)
lsc_m[, neglog10fdr := -log10(pmax(min_fdr, 1e-10))]
lsc_m[, key_genes_short := sapply(strsplit(top10_genes, ", "), function(v) paste(head(v, 3), collapse = "/"))]
lsc_m[, driver_tag := gsub("_", "-", top_trait)]
lsc_m[, driver_tag := gsub("Complex-Karyotype", "Complex", driver_tag)]
lsc_m[, driver_tag := gsub("del7-7q", "del(7q)", driver_tag)]
lsc_m[, driver_tag := gsub("del5-5q", "del(5q)", driver_tag)]
lsc_m[, driver_tag := gsub("AML-MR-ELN2022", "AML-MR", driver_tag)]
lsc_m[lsc_module == "magenta", driver_tag := "TP53↑ / NPM1↓"]
lsc_m[lsc_module == "salmon",  driver_tag := sprintf("del(7q) chr7 cis: %.0f%%", top_chr_pct)]
lsc_m[, cat_type := fifelse(lsc_module == "salmon", "Chr7 Cis-Dosage Module (del7q)",
                    fifelse(lsc_module == "midnightblue", "Recovered ISG/IFN (Complex)",
                    fifelse(lsc_module == "cyan", "Recovered HOX/MSI2 (NPM1)",
                    fifelse(lsc_module == "magenta", "Novel Adverse-AML Trans Blind Spot",
                    fifelse(lsc_module %in% c("red", "pink", "turquoise"), "Novel NPM1-LSC Trans Blind Spot",
                            "Other Novel Trans LSC Module")))))]

p5a <- ggplot(lsc_m, aes(x = max_jaccard_bulk, y = neglog10fdr, color = cat_type, size = n_genes)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_vline(xintercept = 0.15, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_point(alpha = 0.92) +
  geom_text_repel(data = lsc_m[lsc_module %in% c("cyan", "salmon", "magenta", "red", "pink", "turquoise", "midnightblue")],
                  aes(label = sprintf("LSC_%s [%s]\n(%s)", lsc_module, driver_tag, key_genes_short)),
                  size = 2.7, fontface = "bold", max.overlaps = 25, box.padding = 0.60,
                  point.padding = 0.35, force = 4.0, min.segment.length = 0.1, nudge_x = 0.014, seed = 42,
                  segment.color = "#9CA3AF", show.legend = FALSE) +
  scale_x_continuous(limits = c(-0.015, 0.35)) +
  scale_y_continuous(limits = c(-0.25, 6.6)) +
  scale_color_manual(values = c("Chr7 Cis-Dosage Module (del7q)"     = "#0D9488",
                                "Novel Adverse-AML Trans Blind Spot" = "#1D4ED8",
                                "Novel NPM1-LSC Trans Blind Spot"    = "#C0392B",
                                "Other Novel Trans LSC Module"       = "#64748B",
                                "Recovered HOX/MSI2 (NPM1)"          = "#D97706",
                                "Recovered ISG/IFN (Complex)"        = "#7C3AED"), name = "LSC Module Class") +
  scale_size_continuous(range = c(2.6, 7.2), name = "Genes", breaks = c(50, 200, 600)) +
  annotate("text", x = 0.162, y = 5.75, label = "True Max Jaccard vs 36 Bulk Modules\n(14/15 modules < 0.15; R²_cohort = 0.00;\nLSC_salmon = 83.6% chr7 cis-dosage)",
           hjust = 0, size = 2.8, fontface = "italic", color = "#374151") +
  labs(title = "A. Batch-Free De Novo LSC Modules (6,237 Pure HSC/LMPP Metacells)",
       subtitle = "Within-cohort centered WGCNA (R²_cohort=0.00, med R²_patient=0.85); 4 trans + 1 chr7-cis at FDR<0.05",
       x = "True Max Jaccard Overlap Across All 36 Bulk WGCNA Modules",
       y = "-log10(Best Genetic Driver FDR in Pure LSCs)") +
  theme_pub(9.0)

# Panel 5B (P0-3): Master-Regulator AML-Expressed TFs x Preserved Bulk & Batch-Free LSC Modules
key_mods_5b <- c("SIG_lightyellow", "LSC_cyan", "LSC_red", "LSC_pink", "LSC_turquoise",
                 "LSC_magenta", "SIG_saddlebrown", "SIG_darkmagenta", "LSC_midnightblue",
                 "SIG_black", "SIG_cyan", "LSC_salmon")
key_tfs_5b  <- c("SETBP1", "TET1", "HDAC1", "DOT1L", "HOXA9",
                 "ATF5", "KLF6", "KAT5", "E2F6", "ARID4B",
                 "IRF1", "STAT1", "SPI1", "RFX5", "IRF9", "IRF2", "CIITA",
                 "TFDP1", "HCFC1", "E2F4", "E2F1", "DNMT3A", "KLF15", "HIPK2")
tf_sub <- tf_mod[module %in% key_mods_5b & feature %in% key_tfs_5b]
tf_sub[, mod_clean := factor(module, levels = key_mods_5b,
                             labels = c("Bulk: lightyellow", "LSC: cyan (HOX)", "LSC: red (NFkB)",
                                        "LSC: pink (ISR/MCL1)", "LSC: turq (Chrom)",
                                        "LSC: magenta (TP53)", "Bulk: saddlebrown", "Bulk: darkmagenta",
                                        "LSC: midnightblue (ISG)", "Bulk: black (Mitosis)",
                                        "Bulk: cyan (HSC)", "LSC: salmon (chr7 cis)"))]
tf_sub[, feature := factor(feature, levels = rev(key_tfs_5b))]
tf_sub[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]

p5b <- ggplot(tf_sub, aes(x = mod_clean, y = feature, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = star), size = 2.9, color = "#111827", vjust = 0.78) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.75, 0.85), oob = squish, name = "Spearman\nrho") +
  labs(title = "B. AML-Expressed Master TFs Driving Bulk & LSC Modules",
       subtitle = "501 AML-expressed CollecTRI TFs (>=10% malignant PBs; zero non-hematopoietic TFs)",
       x = NULL, y = "AML-Expressed CollecTRI TF") +
  theme_pub(8.8) +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.8),
        axis.text.y = element_text(size = 7.8))

# Panel 5C (P0-3): Mutation-Specific AML-Expressed TFs (Malignant Only)
top_tf_traits <- c("NPM1", "KMT2A_r", "RUNX1_RUNX1T1", "CBFB_MYH11", "TP53", "RUNX1", "Complex_Karyotype")
tf_m_top <- tf_mut[trait %in% top_tf_traits, .SD[order(p_val)][1:4], by = trait]
tf_m_top <- tf_m_top[p_val < 0.01]
tf_m_top[, trait_lbl := gsub("_", "-", trait)]
tf_m_top[, trait_lbl := gsub("Complex-Karyotype", "Complex Karyo", trait_lbl)]
tf_m_top[, dir := ifelse(t_stat > 0, "Activated", "Repressed")]
tf_m_top[, feat_ord := paste0(trait_lbl, "__", feature)]
tf_m_top <- tf_m_top[order(trait_lbl, t_stat)]
tf_m_top[, feat_ord := factor(feat_ord, levels = unique(feat_ord))]

p5c <- ggplot(tf_m_top, aes(x = t_stat, y = feat_ord, fill = dir)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.45) +
  geom_col(width = 0.72) +
  facet_grid(trait_lbl ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*__", "", x)) +
  scale_fill_manual(values = c("Activated" = "#C0392B", "Repressed" = "#2471A3"), name = "TF Activity") +
  labs(title = "C. Mutation-Specific Master TFs (AML-Expressed Only)",
       subtitle = "Cohort-adjusted t-statistic in malignant pseudobulks (top 4 TFs/driver, p < 0.01)",
       x = "Linear Model t-statistic (Mutant vs WT)", y = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0, hjust = 0, size = 7.8))

# Panel 5D (P0-2): PROGENy 14 Signaling Pathways x Bulk & Batch-Free LSC Modules
pr_mods <- c("SIG_black", "SIG_darkmagenta", "LSC_midnightblue", "SIG_saddlebrown",
             "SIG_lightyellow", "LSC_cyan", "LSC_red", "LSC_pink",
             "LSC_turquoise", "LSC_magenta", "LSC_salmon", "SIG_purple")
pr_sub  <- pr_mod[module %in% pr_mods]
pr_sub[, mod_lbl := factor(module, levels = pr_mods,
                           labels = c("black (Mitosis)", "darkmagenta (ISG)", "LSC_midblue (ISG)",
                                      "saddlebrown (MHC-II)", "lightyellow (HOX)", "LSC_cyan (HOX)",
                                      "LSC_red (NFkB)", "LSC_pink (ISR/MCL1)",
                                      "LSC_turq (Chrom)", "LSC_magenta (TP53)",
                                      "LSC_salmon (chr7 cis)", "purple (Mono/VenR)"))]
pr_sub[, star := fifelse(fdr < 0.001, "***", fifelse(fdr < 0.01, "**", fifelse(fdr < 0.05, "*", "")))]
pw_ord <- pr_sub[module == "SIG_black"][order(rho)]$feature
pr_sub[, feature := factor(feature, levels = pw_ord)]

p5d <- ggplot(pr_sub, aes(x = mod_lbl, y = feature, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f%s", rho, star)), size = 2.2, color = "#111827") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-0.80, 0.80), oob = squish, name = "Spearman\nrho") +
  labs(title = "D. PROGENy Signaling Pathways x Bulk & Batch-Free LSC Modules",
       subtitle = "p53 loss -> black (-0.77); JAK-STAT -> ISG (+0.78) & LSC_magenta (+0.49); NFkB -> LSC_red (+0.55) & LSC_pink (+0.39)",
       x = NULL, y = "PROGENy Pathway") +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.6))

fig5 <- (p5a | p5b) / (p5c | p5d) + plot_layout(heights = c(1.08, 1.15))
save_pub_fig(fig5, "Fig5_denovo_LSC_and_TFs", width = 16.4, height = 13.4)

cat("\nDONE: 07a_plot_figs1_2_4_5.R completed cleanly.\n")
