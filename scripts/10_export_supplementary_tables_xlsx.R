# ==============================================================================
# 10_export_supplementary_tables_xlsx.R
# Builds a publication-formatted multi-sheet Excel workbook:
#   results/tables/Supplementary_Tables_S1_to_S10.xlsx
# Path A Revision: Unified taxonomy & Adjusted R2, untruncated TP53_hub352_composite,
#   200-perm cohort-centered preservation, matched HSPC TP53 stats, strict paired
#   Wang_2024 (n=17), 15 batch-free LSC modules, 501 AML-expressed TFs, MRD audit,
#   single-cell filtering ablation controls, BeatAML 2.0 PH/LRT, and deduplicated
#   Monocyte-like + RAS_mut confounder-adjusted drug AUC!
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Arial")

hdr_style <- createStyle(
  fontColour = "#FFFFFF", fgFill = "#1F2937", halign = "left", valign = "center",
  textDecoration = "bold", border = "Bottom", borderColour = "#111827", wrapText = TRUE
)
title_style <- createStyle(fontSize = 12, textDecoration = "bold", fontColour = "#111827")

add_sheet_clean <- function(wb, sheet_name, df, max_rows = 50000L) {
  addWorksheet(wb, sheet_name)
  if (nrow(df) > max_rows) df <- df[seq_len(max_rows), ]
  writeData(wb, sheet = sheet_name, x = df, startRow = 1, headerStyle = hdr_style)
  freezePane(wb, sheet = sheet_name, firstRow = TRUE)
  addFilter(wb, sheet = sheet_name, rows = 1, cols = seq_len(ncol(df)))
  setColWidths(wb, sheet = sheet_name, cols = seq_len(ncol(df)), widths = "auto")
}

# Build Cover Index
index_df <- data.frame(
  Table = paste0("Table S", 1:10),
  Sheet_Name = c(
    "S1_Cohort_and_Power",
    "S2_36Mod_Taxonomy_VarDecomp",
    "S3_3Model_Deconfounding",
    "S4_3Tier_Preservation",
    "S5_Clonal_and_CisTrans",
    "S6_DeNovo_LSC_and_MSigDB",
    "S7_CollecTRI_TF_and_PROGENy",
    "S8_Hub973_and_Longitudinal",
    "S9_Survival_Ablation_BeatAML2",
    "S10_ExVivo_Drug_Confounders"
  ),
  Description = c(
    "14-cohort AML scRNA-seq streaming summary (1.10M cells, 201 AML patients) & ELN2017/2022 genetic/cytogenetic power",
    "Unified 4-class taxonomy, Adjusted R2 variance decomposition (R2_cellstate vs R2_patient), chromosomal localization & 200-perm preservation across all 36 Bulk WGCNA modules",
    "Unified Model 1 SD 3-model genetic deconfounding (Bulk vs Malignant vs Cell-State LMM; 178 Dx AML x 20 traits, incl. untruncated SPEC_TP53_hub352_composite) + Adult-Only & LOCO robustness",
    "Cohort-centered 3-tier WGCNA::modulePreservation (200 permutations; All-Cell, Malignant-Only, Primitive HSC/LMPP; incl. gold calibration & medianRank) + bulk-vs-scRNA kME rank concordance",
    "Intra-patient paired clonal validation (n=122), same-cell-state matched clonal contrasts, RodriguezMeira matched-HSPC TP53 LMM stats, Wang 2024 strict intra-patient paired aneuploid (n=17), & cis/trans dosage",
    "15 batch-free de novo LSC modules (6,237 within-cohort centered HSC MPP + LMPP metacells; max R2_cohort=0.00), mutation associations & MSigDB 2025.1 Hallmark/Reactome ORA",
    "Upstream master-regulator TF activities (501 AML-expressed CollecTRI TFs >=10% malignant PBs) & PROGENy 14 signaling pathways across 174 malignant Diagnosis AML pseudobulks",
    "Single-cell deconfounding audit of all 973 BeatAML hub genes & longitudinal Diagnosis->MRD->Relapse paired audit (Broad n=31 vs Strict Genotyped n=7 MRD confounding)",
    "Locked 11-gene scDeconf-AML signature, 6-cohort ablation survival benchmark (n=1,316; 5 models incl. Unfiltered-Bulk973-EN, scDeconf-Top6, Rejected-Confounded-EN), BeatAML 2.0 Waves 3-4, multivariable Cox & PH/LRT diagnostics",
    "Deduplicated patient-level BeatAML 2.0 drug AUC (n=479 unique patients), multivariable confounder decomposition (adjusting for Monocyte-like + WES RAS_mut), & BeatAML 1.0 module/signature drug map"
  ),
  stringsAsFactors = FALSE
)
add_sheet_clean(wb, "00_Index", index_df)

# S1: Sample-vs-Unique-Patient Reconciliation + Cohort streaming summary + Mutation power
s1_rec <- data.frame(
  Scope = c(
    "Full BoneMarrowMap Atlas (21 Cohorts)",
    "Included 14 Cohorts (All Genotyped)",
    "Included 14 Cohorts: Adult",
    "Included 14 Cohorts: Pediatric",
    "Primary Diagnosis Modeling Set (incl. 8 MPAL, 3 AEL, 2 AMKL)",
    "Exclude-MPAL Diagnosis Sensitivity Set",
    "Strict Pure-AML Diagnosis Sensitivity Set"
  ),
  N_Samples = c(318L, 201L, 144L, 57L, 178L, 170L, 165L),
  N_Unique_Patients = c(274L, 188L, 132L, 56L, 178L, 170L, 165L),
  Notes = c(
    "295 AML, 18 MPAL, 3 AEL, 2 AMKL",
    "13 patients contribute paired Dx+Relapse samples (Ennis 10, Naldini 2, Mumme_AML 1)",
    "84.2% (144/171) of adult samples in full 21-cohort atlas; Lasry_2022 = 20 adult + 22 pediatric",
    "56 unique pediatric patients (57 samples)",
    "165 AML (incl. 8 sAML_TP53), 8 MPAL (1 adult vanGalen + 7 pediatric Mumme_MPAL), 3 AEL, 2 AMKL",
    "Excludes all 8 MPAL diagnosis samples (results invariant; see Table S3 Part C)",
    "Excludes 8 MPAL, 3 AEL, and 2 AMKL (results invariant; see Table S3 Part C)"
  ),
  stringsAsFactors = FALSE
)
s1_str <- fread(file.path(LOG_DIR, "stream_process_summary.csv"))
s1_pow <- fread(file.path(TAB_DIR, "zeng_S7_mutation_karyotype_power.csv"))
addWorksheet(wb, "S1_Cohort_and_Power")
writeData(wb, "S1_Cohort_and_Power", "Part A: Sample vs Unique-Patient Reconciliation Across Atlas Scopes & Sensitivity Subsets", startRow = 1)
addStyle(wb, "S1_Cohort_and_Power", title_style, rows = 1, cols = 1)
writeData(wb, "S1_Cohort_and_Power", s1_rec, startRow = 2, headerStyle = hdr_style)
r_start_b <- nrow(s1_rec) + 4L
writeData(wb, "S1_Cohort_and_Power", "Part B: 14-Cohort AML scRNA-seq Streaming Summary (1,096,229 total cells)", startRow = r_start_b)
addStyle(wb, "S1_Cohort_and_Power", title_style, rows = r_start_b, cols = 1)
writeData(wb, "S1_Cohort_and_Power", s1_str, startRow = r_start_b + 1L, headerStyle = hdr_style)
r_start_c <- r_start_b + nrow(s1_str) + 4L
writeData(wb, "S1_Cohort_and_Power", "Part C: ELN2017 / ELN2022 Genetic & Cytogenetic Sample Power (201 Samples / 188 Unique Patients vs Full 318-Sample / 274-Patient Atlas)", startRow = r_start_c)
addStyle(wb, "S1_Cohort_and_Power", title_style, rows = r_start_c, cols = 1)
writeData(wb, "S1_Cohort_and_Power", s1_pow, startRow = r_start_c + 1L, headerStyle = hdr_style)
setColWidths(wb, "S1_Cohort_and_Power", cols = 1:10, widths = "auto")

# S2: 36-module unified taxonomy + Adjusted R2 variance decomp + chr localization + 200-perm preservation merge
s2_v <- fread(file.path(TAB_DIR, "fig2b_module_specificity_variance_decomp.csv"))
s2_c <- fread(file.path(TAB_DIR, "fig4c_module_chromosomal_cis_vs_trans.csv"))
s2_p <- fread(file.path(TAB_DIR, "fig3_module_preservation_3tier.csv"))
s2_m <- merge(s2_v, s2_c[, .(module = module_color, top_chr, top_chr_pct, top_arm, top_arm_pct, cis_locus_enriched)], by = "module", all.x = TRUE)
s2_m <- merge(s2_m, s2_p[, .(module, AllCell_Zsum, Malig_Zsum, Prim_Zsum, AllCell_medRnk, Malig_medRnk, Prim_medRnk,
                             kME_spearman_mal, delta_Z_micro_drop, delta_Z_hier_drop, pres_tier_malig)], by = "module", all.x = TRUE)
add_sheet_clean(wb, "S2_36Mod_Taxonomy_VarDecomp", s2_m)

# S3: 3-Model Deconfounding + Adult-Only + Exclude-MPAL/Pure-AML + LOCO summary
s3_all  <- fread(file.path(TAB_DIR, "fig2c_deconfounded_3model_results.csv"))[order(pmin(bulk_p, malig_p, lmm_p, na.rm = TRUE))]
s3_ad   <- fread(file.path(TAB_DIR, "figS1_adult_only_deconfounding.csv"))
s3_mpal <- fread(file.path(TAB_DIR, "figS1_exclude_mpal_sensitivity.csv"))
s3_lc   <- fread(file.path(TAB_DIR, "figS1_loco_sensitivity.csv"))
addWorksheet(wb, "S3_3Model_Deconfounding")
writeData(wb, "S3_3Model_Deconfounding", "Part A: 3-Model Genetic Deconfounding Across All 178 Diagnosis Patients (Unified Model 1 SD Scale)", startRow = 1)
addStyle(wb, "S3_3Model_Deconfounding", title_style, rows = 1, cols = 1)
writeData(wb, "S3_3Model_Deconfounding", s3_all, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s3_all) + 5L
writeData(wb, "S3_3Model_Deconfounding", "Part B: Adult-Only AML Sensitivity Analysis (Excluding Pediatric Cohorts)", startRow = r2)
addStyle(wb, "S3_3Model_Deconfounding", title_style, rows = r2, cols = 1)
writeData(wb, "S3_3Model_Deconfounding", s3_ad, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s3_ad) + 4L
writeData(wb, "S3_3Model_Deconfounding", "Part C: Exclude-MPAL (n=170) & Strict Pure-AML-Only (n=165) Sensitivity Analysis vs Full Diagnosis (n=178)", startRow = r3)
addStyle(wb, "S3_3Model_Deconfounding", title_style, rows = r3, cols = 1)
writeData(wb, "S3_3Model_Deconfounding", s3_mpal, startRow = r3 + 1L, headerStyle = hdr_style)
r4 <- r3 + nrow(s3_mpal) + 4L
writeData(wb, "S3_3Model_Deconfounding", "Part D: Leave-One-Cohort-Out (LOCO) LMM Resampling Across All 13 Diagnosis Cohorts", startRow = r4)
addStyle(wb, "S3_3Model_Deconfounding", title_style, rows = r4, cols = 1)
writeData(wb, "S3_3Model_Deconfounding", s3_lc, startRow = r4 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S3_3Model_Deconfounding", cols = 1:18, widths = "auto")

# S4: 3-tier Preservation (200 perms, cohort-centered, incl. gold)
s4_p <- fread(file.path(TAB_DIR, "fig3_module_preservation_3tier.csv"))
add_sheet_clean(wb, "S4_3Tier_Preservation", s4_p)

# S5: Clonal paired + Same-state clonal + RodriguezMeira HSPC LMM + Wang 2024 Paired + Cis-dosage
s5_a <- fread(file.path(TAB_DIR, "fig4a_paired_intrapatient_wilcoxon.csv"))
s5_b <- fread(file.path(TAB_DIR, "fig4b_same_cellstate_paired_clonal.csv"))[wilcox_p < 0.15]
s5_r <- fread(file.path(TAB_DIR, "fig4c_RodriguezMeira_TP53_stats.csv"))
s5_w <- fread(file.path(TAB_DIR, "fig4c_Wang2024_intrapatient_paired_aneuploid.csv"))
s5_c <- fread(file.path(TAB_DIR, "fig4c_cytogenetic_cis_dosage_summary.csv"))
addWorksheet(wb, "S5_Clonal_and_CisTrans")
writeData(wb, "S5_Clonal_and_CisTrans", "Part A: Pan-Cohort Intra-Patient Paired Clonal Validation (Malignant vs Normal_AML_BM, n=122)", startRow = 1)
addStyle(wb, "S5_Clonal_and_CisTrans", title_style, rows = 1, cols = 1)
writeData(wb, "S5_Clonal_and_CisTrans", s5_a, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s5_a) + 5L
writeData(wb, "S5_Clonal_and_CisTrans", "Part B: Same-Cell-State Matched Intra-Patient Clonal Contrasts (p < 0.15)", startRow = r2)
addStyle(wb, "S5_Clonal_and_CisTrans", title_style, rows = r2, cols = 1)
writeData(wb, "S5_Clonal_and_CisTrans", s5_b, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s5_b) + 4L
writeData(wb, "S5_Clonal_and_CisTrans", "Part C: RodriguezMeira 2023 TP53 Clonal Evolution (Matched Primitive HSPC & All-Cell-State Patient-LMM Trend Tests)", startRow = r3)
addStyle(wb, "S5_Clonal_and_CisTrans", title_style, rows = r3, cols = 1)
writeData(wb, "S5_Clonal_and_CisTrans", s5_r, startRow = r3 + 1L, headerStyle = hdr_style)
r4 <- r3 + nrow(s5_r) + 4L
writeData(wb, "S5_Clonal_and_CisTrans", "Part D: Wang 2024 Strict Intra-Patient Paired Aneuploid vs Diploid Contrast (n=17 Paired Patients)", startRow = r4)
addStyle(wb, "S5_Clonal_and_CisTrans", title_style, rows = r4, cols = 1)
writeData(wb, "S5_Clonal_and_CisTrans", s5_w, startRow = r4 + 1L, headerStyle = hdr_style)
r5 <- r4 + nrow(s5_w) + 4L
writeData(wb, "S5_Clonal_and_CisTrans", "Part E: Cytogenetic Chromosomal Cis-Arm Dosage Summary (Malignant-Only Pseudobulk, n=174)", startRow = r5)
addStyle(wb, "S5_Clonal_and_CisTrans", title_style, rows = r5, cols = 1)
writeData(wb, "S5_Clonal_and_CisTrans", s5_c, startRow = r5 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S5_Clonal_and_CisTrans", cols = 1:16, widths = "auto")

# S6: Batch-free 15 De novo LSC modules + trait associations + LSC_salmon chr7 cis audit + MSigDB enrichment
s6_sum   <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_summary.csv"))
s6_tr    <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_module_trait_assoc.csv"))[p_val < 0.05][order(p_val)]
s6_cis   <- fread(file.path(TAB_DIR, "fig5a_LSC_salmon_chr7_cis_audit.csv"))
s6_scora <- fread(file.path(TAB_DIR, "figS3_LSC_salmon_nonchr7_msigdb.csv"))[fdr < 0.10][order(module, p_val)]
s6_ora   <- fread(file.path(TAB_DIR, "figS3_denovo_LSC_msigdb_enrichment.csv"))[fdr < 0.10][order(module, p_val)]
addWorksheet(wb, "S6_DeNovo_LSC_and_MSigDB")
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", "Part A: 15 Batch-Free De Novo LSC Modules (True Max Jaccard Across All 36 Bulk Modules; Chromosomal Cis Audit; max R2_cohort = 0.00)", startRow = 1)
addStyle(wb, "S6_DeNovo_LSC_and_MSigDB", title_style, rows = 1, cols = 1)
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", s6_sum, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s6_sum) + 5L
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", "Part B: De Novo LSC Module-Driver Associations (p < 0.05)", startRow = r2)
addStyle(wb, "S6_DeNovo_LSC_and_MSigDB", title_style, rows = r2, cols = 1)
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", s6_tr, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s6_tr) + 4L
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", "Part C: LSC_salmon Chr7 Cis-Dosage vs Residual Trans Decomposition (Full 55g vs Chr7q/Chr7/Chr5q Removed)", startRow = r3)
addStyle(wb, "S6_DeNovo_LSC_and_MSigDB", title_style, rows = r3, cols = 1)
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", s6_cis, startRow = r3 + 1L, headerStyle = hdr_style)
r4 <- r3 + nrow(s6_cis) + 4L
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", "Part D: LSC_salmon Subset MSigDB 2025.1 ORA (Confirming OXPHOS Disappears After Removing Chr7 + Chr5q Genes; FDR < 0.10)", startRow = r4)
addStyle(wb, "S6_DeNovo_LSC_and_MSigDB", title_style, rows = r4, cols = 1)
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", s6_scora, startRow = r4 + 1L, headerStyle = hdr_style)
r5 <- r4 + nrow(s6_scora) + 4L
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", "Part E: Full 15-Module MSigDB 2025.1 Hallmark & Reactome Over-Representation (FDR < 0.10)", startRow = r5)
addStyle(wb, "S6_DeNovo_LSC_and_MSigDB", title_style, rows = r5, cols = 1)
writeData(wb, "S6_DeNovo_LSC_and_MSigDB", s6_ora, startRow = r5 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S6_DeNovo_LSC_and_MSigDB", cols = 1:17, widths = "auto")

# S7: AML-Expressed CollecTRI TF (FDR < 0.05) + PROGENy pathways
s7_tf  <- fread(file.path(TAB_DIR, "fig5b_tf_mutation_assoc.csv"))[fdr < 0.05]
s7_pr  <- fread(file.path(TAB_DIR, "fig5b_progeny_mutation_assoc.csv"))[p_val < 0.05]
s7_tfm <- fread(file.path(TAB_DIR, "fig5b_tf_module_cor.csv"))[fdr < 0.001 & abs(rho) >= 0.35][order(module, -abs(rho))]
addWorksheet(wb, "S7_CollecTRI_TF_and_PROGENy")
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", "Part A: Significant Mutation-Specific Master TFs (501 AML-Expressed CollecTRI TFs >=10% Malignant PBs; FDR < 0.05)", startRow = 1)
addStyle(wb, "S7_CollecTRI_TF_and_PROGENy", title_style, rows = 1, cols = 1)
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", s7_tf, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s7_tf) + 5L
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", "Part B: PROGENy Signaling Pathways vs AML Drivers (p < 0.05)", startRow = r2)
addStyle(wb, "S7_CollecTRI_TF_and_PROGENy", title_style, rows = r2, cols = 1)
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", s7_pr, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s7_pr) + 4L
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", "Part C: Top Upstream AML-Expressed TFs Correlated with Bulk & Batch-Free LSC Modules (FDR < 0.001, |rho| >= 0.35)", startRow = r3)
addStyle(wb, "S7_CollecTRI_TF_and_PROGENy", title_style, rows = r3, cols = 1)
writeData(wb, "S7_CollecTRI_TF_and_PROGENy", s7_tfm, startRow = r3 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S7_CollecTRI_TF_and_PROGENy", cols = 1:10, widths = "auto")

# S8: 973-Hub Single-Cell Audit + Longitudinal MRD Confounding Audit
s8_h <- fread(file.path(TAB_DIR, "fig6c_hub973_singlecell_audit.csv"))
s8_l <- fread(file.path(TAB_DIR, "fig6b_longitudinal_paired_stats.csv"))
addWorksheet(wb, "S8_Hub973_and_Longitudinal")
writeData(wb, "S8_Hub973_and_Longitudinal", "Part A: Exploratory Longitudinal Paired Audit (Dx->Relapse n=13 & Dx->MRD Broad n=31 vs Matched-7 Broad & Strict Genotyped n=7)", startRow = 1)
addStyle(wb, "S8_Hub973_and_Longitudinal", title_style, rows = 1, cols = 1)
writeData(wb, "S8_Hub973_and_Longitudinal", s8_l, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s8_l) + 5L
writeData(wb, "S8_Hub973_and_Longitudinal", "Part B: Single-Cell Preservation & Malignant-Enrichment Audit of All 973 Archived BeatAML Hub Genes", startRow = r2)
addStyle(wb, "S8_Hub973_and_Longitudinal", title_style, rows = r2, cols = 1)
writeData(wb, "S8_Hub973_and_Longitudinal", s8_h, startRow = r2 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S8_Hub973_and_Longitudinal", cols = 1:14, widths = "auto")

# S9: 11-gene signature + 6-Cohort & BeatAML-Free GEO Meta + 2k Bootstrap Delta C + BeatAML 2.0 + PH/LRT + Multivariable Cox
s9_g    <- fread(file.path(TAB_DIR, "fig6c_scdeconf_signature_genes.csv"))
s9_6    <- fread(file.path(TAB_DIR, "fig6c_multicohort_survival_benchmark.csv"))
s9_bt1  <- fread(file.path(TAB_DIR, "fig6c_paired_bootstrap_deltaC.csv"))
s9_bt2  <- fread(file.path(TAB_DIR, "figS5_beataml2_paired_bootstrap_deltaC.csv"))
s9_bt   <- rbindlist(list(s9_bt1, s9_bt2), fill = TRUE)
s9_b2   <- fread(file.path(TAB_DIR, "figS5_beataml2_prospective_survival.csv"))
s9_mv   <- rbind(fread(file.path(TAB_DIR, "fig6c_beataml_multivariable_cox.csv")),
                 fread(file.path(TAB_DIR, "figS5_beataml2_multivariable_cox.csv")))
s9_lrt  <- fread(file.path(TAB_DIR, "figS5_beataml2_ph_and_lrt_diagnostics.csv"))
addWorksheet(wb, "S9_Survival_Ablation_BeatAML2")
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part A: Locked 11-Gene scDeconf-AML Prognostic Signature (Trained Strictly on TCGA Elastic-Net)", startRow = 1)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = 1, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_g, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s9_g) + 5L
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part B: 6-Cohort & BeatAML-1.0-Free GEO Meta-Analysis Survival Benchmark (META_5 n=1,181; META_4_GEO n=776; META_3_GEO n=697)", startRow = r2)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = r2, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_6, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s9_6) + 4L
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part C: 2,000-Replicate Paired Patient-Level Bootstrap Delta C-Index & 95% CIs (All External Cohorts, BeatAML-Free GEO Meta & BeatAML 2.0)", startRow = r3)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = r3, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_bt, startRow = r3 + 1L, headerStyle = hdr_style)
r4 <- r3 + nrow(s9_bt) + 4L
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part D: BeatAML 2.0 Unique (n=591), Prospective Waves 3+4 (n=179), De Novo & ELN-Intermediate Validation", startRow = r4)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = r4, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_b2, startRow = r4 + 1L, headerStyle = hdr_style)
r5 <- r4 + nrow(s9_b2) + 4L
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part E: BeatAML 2.0 Proportional Hazards (cox.zph) & Incremental C-index / LRT Diagnostics over Age + ELN", startRow = r5)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = r5, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_lrt, startRow = r5 + 1L, headerStyle = hdr_style)
r6 <- r5 + nrow(s9_lrt) + 4L
writeData(wb, "S9_Survival_Ablation_BeatAML2", "Part F: BeatAML 1.0 & BeatAML 2.0 Multivariable Cox Models (Adjusting for Age, ELN, UnfiltEN, Orig6, LSC17)", startRow = r6)
addStyle(wb, "S9_Survival_Ablation_BeatAML2", title_style, rows = r6, cols = 1)
writeData(wb, "S9_Survival_Ablation_BeatAML2", s9_mv, startRow = r6 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S9_Survival_Ablation_BeatAML2", cols = 1:18, widths = "auto")

# S10: Deduplicated BeatAML 2.0 Drug Sensitivity + Confounder Adjustment (Monocyte-like + RAS_mut) + BeatAML 1.0
s10_cf <- fread(file.path(TAB_DIR, "figS5_beataml2_drug_confounder_adjusted.csv"))
s10_2  <- fread(file.path(TAB_DIR, "figS5_beataml2_drug_auc_v4.csv"))[fdr < 0.05]
s10_1  <- fread(file.path(TAB_DIR, "fig6d_signature_and_module_drug_auc.csv"))[fdr < 0.05]
addWorksheet(wb, "S10_ExVivo_Drug_Confounders")
writeData(wb, "S10_ExVivo_Drug_Confounders", "Part A: Multivariable Confounder Decomposition of Deduplicated BeatAML 2.0 Drug AUC (Adjusting for Monocyte-like + WES RAS_mut)", startRow = 1)
addStyle(wb, "S10_ExVivo_Drug_Confounders", title_style, rows = 1, cols = 1)
writeData(wb, "S10_ExVivo_Drug_Confounders", s10_cf, startRow = 2, headerStyle = hdr_style)
r2 <- nrow(s10_cf) + 5L
writeData(wb, "S10_ExVivo_Drug_Confounders", "Part B: Deduplicated Patient-Level BeatAML 2.0 Waves 1-4 Ex-Vivo Drug Sensitivity (n=479 Unique Patients; FDR < 0.05)", startRow = r2)
addStyle(wb, "S10_ExVivo_Drug_Confounders", title_style, rows = r2, cols = 1)
writeData(wb, "S10_ExVivo_Drug_Confounders", s10_2, startRow = r2 + 1L, headerStyle = hdr_style)
r3 <- r2 + nrow(s10_2) + 4L
writeData(wb, "S10_ExVivo_Drug_Confounders", "Part C: BeatAML 1.0 Module Eigengene & Signature Ex-Vivo Drug AUC Correlations (FDR < 0.05, n up to 308)", startRow = r3)
addStyle(wb, "S10_ExVivo_Drug_Confounders", title_style, rows = r3, cols = 1)
writeData(wb, "S10_ExVivo_Drug_Confounders", s10_1, startRow = r3 + 1L, headerStyle = hdr_style)
setColWidths(wb, "S10_ExVivo_Drug_Confounders", cols = 1:14, widths = "auto")

out_xlsx <- file.path(TAB_DIR, "Supplementary_Tables_S1_to_S10.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)
cat(sprintf("Saved formatted multi-sheet Excel workbook -> %s (%.1f KB)\n",
            out_xlsx, file.info(out_xlsx)$size / 1024))
