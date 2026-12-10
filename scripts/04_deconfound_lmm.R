# ==============================================================================
# 04_deconfound_lmm.R
# Figures 1 & 2 Master Analysis:
#   - Fig 1: 14-Cohort / 201-Patient Adult+Pediatric AML Panorama & ELN2017/2022 landscape
#   - Fig 2A: 36 Bulk WGCNA Modules (+ TP53_hub352) x 24 BoneMarrowMap Cell States
#             (Malignant states vs Non-Malignant Immune/Stromal vs Healthy Donor)
#   - Fig 2B: Quantitative Variance Decomposition (eta^2: CellState vs Malignancy vs Study vs Patient)
#   - Fig 2C: Head-to-head Genetic-Module Association across 3 Models:
#               Model 1 (Simulated Bulk): All cells pooled per patient + Study FE
#               Model 2 (Purified Malignant): Malignant cells pooled per patient + Study FE
#               Model 3 (Deconfounded LMM): Malignant CellState-level UCell ~ Mutation + CellType_Broad + Study + (1|SampleID_Unique)
#   - Fig 2D: Data-driven 4-Class Reclassification of all 36 Bulk WGCNA Modules:
#               (1) Cell-Intrinsic Genetic / Transcriptional Program
#               (2) Malignant Differentiation-Hierarchy / Lineage Mediated
#               (3) Non-Malignant Microenvironment Infiltration
#               (4) Technical / Chromosomal-Cis / Non-Coding Bulk Artifact
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
})

pb_dir   <- file.path(DATA_PROC_DIR, "pseudobulk")
pb_files <- sort(list.files(pb_dir, pattern = "_pseudobulk\\.rds$", full.names = TRUE))
if (length(pb_files) == 0) stop("No pseudobulk files in ", pb_dir)

cat(sprintf("=== [1] Loading %d Cohort Pseudobulk Summaries ===\n", length(pb_files)))
cs_list <- list()
for (f in pb_files) {
  x <- readRDS(f)
  m <- x$pb_cellstate$meta
  u <- x$pb_cellstate$ucell_mean
  df <- merge(m, u, by = "group_id", all.x = TRUE)
  df$cohort_id <- x$cohort_id
  cs_list[[x$cohort_id]] <- df
}
pb_cs <- rbindlist(cs_list, fill = TRUE)
cat(sprintf("Merged Sample x Malignancy x CellState table: %d rows | %d samples | %s QC-pass cells\n",
            nrow(pb_cs), uniqueN(pb_cs$SampleID_Unique), format(sum(pb_cs$n_cells), big.mark = ",")))

# P0-1 FIX: Replace zero-inflated UCell pmax(0, up - down) truncation on SPEC_TP53_hub352_signed
# with an untruncated standardized composite: z(SPEC_TP53_hub352_up) - z(SPEC_TP53_hub352_down)
if (all(c("SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down") %in% colnames(pb_cs))) {
  z_up <- as.numeric(scale(pb_cs$SPEC_TP53_hub352_up))
  z_dn <- as.numeric(scale(pb_cs$SPEC_TP53_hub352_down))
  pb_cs[, SPEC_TP53_hub352_composite := z_up - z_dn]
  cat(sprintf("Built untruncated SPEC_TP53_hub352_composite: %.2f%% exact zeros (vs %.2f%% for old truncated signed)\n",
              100 * mean(pb_cs$SPEC_TP53_hub352_composite == 0, na.rm = TRUE),
              100 * mean(pb_cs$SPEC_TP53_hub352_signed == 0, na.rm = TRUE)))
}

# Load harmonized Table S7 patient genomics (join via SampleID_Unique == custombatch)
pat_geno <- fread(file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"))
mod_sum  <- fread(file.path(DATA_BULK_DIR, "beataml_module_summary.csv"))

# ------------------------------------------------------------------------------
# 2. Fig 2A: 36-Module x CellState Attribution Matrix (Weighted Mean UCell)
#    Split by Compartment: Malignant_AML vs Microenv_AML vs Healthy_BM
# ------------------------------------------------------------------------------
cat("\n=== [2] Computing 36-Module x BoneMarrowMap Cell-State Attribution ===\n")
sig_cols <- grep("^(MOD_|SIG_|SPEC_)", colnames(pb_cs), value = TRUE)
mod36_sig_cols <- grep("^SIG_", colnames(pb_cs), value = TRUE)

# Compartment label for clean visualization
pb_cs[, Compartment := fifelse(Malignancy_Broad == "Healthy_Control", "Healthy_BM",
                       fifelse(Malignancy_Broad == "Normal_AML_BM",   "AML_Microenv",
                       fifelse(Malignancy_Broad == "Malignant",       "AML_Malignant",
                       fifelse(Malignancy_Broad == "Preleukemic",     "Preleukemic", "Other"))))]

# Weighted mean UCell across all cohorts per Compartment x CellType_Broad
attr_comp_cs <- pb_cs[CellType_Broad != "Unmapped" & Compartment %in% c("AML_Malignant", "AML_Microenv", "Healthy_BM"),
                      c(.(n_cells = sum(n_cells), n_samples = uniqueN(SampleID_Unique)),
                        lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                      by = .(Compartment, CellType_Broad), .SDcols = sig_cols]
write.csv(attr_comp_cs, file.path(TAB_DIR, "fig2a_module_by_compartment_cellstate_ucell.csv"), row.names = FALSE)

# Also compute overall CellType_Broad profile (pooling AML_Malignant for HSPC/myeloid & AML_Microenv for T/NK/B/Plasma/Stromal)
micro_types <- c("B", "Naive T", "Naïve T", "CD4 Memory T", "CD8 Memory T", "NK", "Plasma Cell", "Stromal")
pb_cs[, Clean_CellGroup := fifelse(Compartment == "AML_Microenv" & CellType_Broad %in% micro_types,
                                   paste0("Microenv: ", CellType_Broad),
                           fifelse(Compartment == "AML_Malignant" & !(CellType_Broad %in% micro_types),
                                   paste0("Malig: ", CellType_Broad), NA_character_))]

attr_clean <- pb_cs[!is.na(Clean_CellGroup),
                    c(.(n_cells = sum(n_cells), n_samples = uniqueN(SampleID_Unique)),
                      lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                    by = Clean_CellGroup, .SDcols = sig_cols]
write.csv(attr_clean, file.path(TAB_DIR, "fig2a_module_by_clean_cellgroup_ucell.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Fig 2B: Specificity & Compartment Enrichment Score for All 36 Modules
#    Compare Malignant vs Microenv (T/NK/B/Plasma/Stromal) + Lineage Variance (eta^2)
# ------------------------------------------------------------------------------
cat("\n=== [3] Quantifying Microenvironment vs Lineage vs Intrinsic Specificity (36 Modules) ===\n")
dx_aml <- pb_cs[grepl("Diagnosis", Timepoint, ignore.case = TRUE) &
                !grepl("^Healthy$", Diagnosis, ignore.case = TRUE) &
                CellType_Broad != "Unmapped" & n_cells >= 10]

# Compute per-module compartment enrichment & cell-state R^2 inside malignant cells
spec_rows <- list()
dx_mal <- dx_aml[Compartment == "AML_Malignant" & !(CellType_Broad %in% micro_types)]
dx_mic <- dx_aml[Compartment == "AML_Microenv"  & (CellType_Broad %in% micro_types)]

for (sc in c(mod36_sig_cols, "SPEC_TP53_hub352_composite", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down")) {
  if (!(sc %in% colnames(dx_aml))) next
  mod_nm <- sub("^SIG_", "", sc)

  # Weighted mean in Malignant vs Microenv
  m_mal <- weighted.mean(dx_mal[[sc]], w = dx_mal$n_cells, na.rm = TRUE)
  m_mic <- weighted.mean(dx_mic[[sc]], w = dx_mic$n_cells, na.rm = TRUE)
  sd_all <- sd(dx_aml[[sc]], na.rm = TRUE)

  # Top Clean_CellGroup and z-score specificity
  cg_vals <- attr_clean[[sc]]
  names(cg_vals) <- attr_clean$Clean_CellGroup
  cg_z <- (cg_vals - mean(cg_vals, na.rm = TRUE)) / max(sd(cg_vals, na.rm = TRUE), 1e-6)
  top_i <- which.max(cg_z)
  top_cg <- names(cg_z)[top_i]
  top_z  <- cg_z[top_i]
  is_top_micro <- grepl("^Microenv:", top_cg)

  # Variance explained by CellType_Broad vs SampleID_Unique inside malignant cells
  # P0-5 FIX: Use Adjusted R^2 (controls for degrees of freedom of 178 patient intercepts!)
  sm_cs <- tryCatch(summary(lm(as.formula(paste0(sc, " ~ CellType_Broad + cohort_id")), data = dx_mal, weights = log1p(n_cells))), error = function(e) NULL)
  sm_st <- tryCatch(summary(lm(as.formula(paste0(sc, " ~ cohort_id")), data = dx_mal, weights = log1p(n_cells))), error = function(e) NULL)
  sm_pt <- tryCatch(summary(lm(as.formula(paste0(sc, " ~ SampleID_Unique + CellType_Broad")), data = dx_mal, weights = log1p(n_cells))), error = function(e) NULL)

  f_cs_adj <- if (!is.null(sm_cs)) sm_cs$adj.r.squared else NA_real_
  f_st_adj <- if (!is.null(sm_st)) sm_st$adj.r.squared else NA_real_
  f_pt_adj <- if (!is.null(sm_pt)) sm_pt$adj.r.squared else NA_real_

  f_cs_raw <- if (!is.null(sm_cs)) sm_cs$r.squared else NA_real_
  f_st_raw <- if (!is.null(sm_st)) sm_st$r.squared else NA_real_
  f_pt_raw <- if (!is.null(sm_pt)) sm_pt$r.squared else NA_real_

  r2_cellstate     <- max(0, f_cs_adj - f_st_adj) # adjusted incremental R^2 of differentiation state beyond Cohort
  r2_patient       <- max(0, f_pt_adj - f_cs_adj) # adjusted incremental R^2 of patient-intrinsic variation beyond CellState
  r2_cellstate_raw <- max(0, f_cs_raw - f_st_raw)
  r2_patient_raw   <- max(0, f_pt_raw - f_cs_raw)

  # Microenvironment enrichment z-diff
  micro_minus_mal_sd <- (m_mic - m_mal) / max(sd_all, 1e-6)

  spec_rows[[sc]] <- data.frame(
    signature            = sc,
    module               = mod_nm,
    mean_malignant       = round(m_mal, 4),
    mean_microenv        = round(m_mic, 4),
    micro_minus_mal_sd   = round(micro_minus_mal_sd, 3),
    top_cellgroup        = top_cg,
    top_cellgroup_z      = round(top_z, 2),
    is_top_microenv      = is_top_micro,
    r2_cellstate_mal     = round(r2_cellstate, 3),
    r2_patient_mal       = round(r2_patient, 3),
    r2_study_mal         = round(f_st_adj, 3),
    r2_cellstate_raw_mal = round(r2_cellstate_raw, 3),
    r2_patient_raw_mal   = round(r2_patient_raw, 3),
    stringsAsFactors     = FALSE
  )
}
spec_df <- do.call(rbind, spec_rows)
rownames(spec_df) <- NULL
spec_df <- merge(spec_df, mod_sum[, .(module = module_color, n_genes_total, top_trait, top_trait_spearman, top10_kME_symbols)],
                 by = "module", all.x = TRUE)

# Authoritative unified 4-class mechanistic taxonomy (consistent across Text, Table 1, Fig 2, Fig 3)
# P0-5 FIX: black -> Class 2 (Differentiation / Cell-Cycle Coupled; adj R2_cs=0.546 vs R2_pt=0.037, LSC collapse);
#           white (73.5% chr6p22 cis) & violet (0% CT45A2, lost) -> Class 4 (Cis-Locus / Artifact)
spec_df$taxonomy_class <- with(spec_df, ifelse(
  module %in% c("pink", "grey60", "darkgreen", "darkred"),
  "3. Microenvironment-Confounded",
  ifelse(
    module %in% c("sienna3", "yellowgreen", "white", "violet", "steelblue",
                  "red", "magenta", "royalblue", "darkgrey", "paleturquoise", "darkolivegreen"),
    "4. Cis-Locus / Tech Artifact",
    ifelse(
      module %in% c("lightyellow", "saddlebrown", "darkmagenta"),
      "1. Cell-Intrinsic Genetic",
      "2. Differentiation / Cell-Cycle Coupled"
    )
  )
))
write.csv(spec_df, file.path(TAB_DIR, "fig2b_module_specificity_variance_decomp.csv"), row.names = FALSE)
cat("Top specificity summary (key modules, Adjusted R^2 + Unified Taxonomy):\n")
print(spec_df[spec_df$module %in% c("lightyellow","violet","saddlebrown","black","lightcyan","greenyellow","lightgreen","cyan","green","pink","grey60","darkgreen","darkturquoise","darkmagenta","sienna3","white","SPEC_TP53_hub352_composite"),
              c("module","taxonomy_class","top_cellgroup","micro_minus_mal_sd","r2_cellstate_mal","r2_patient_mal")], row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Fig 2C: Head-to-Head 3-Model Genetic Association (Bulk-like vs Malig vs LMM)
#    Joined cleanly to Table S7 (201 matched AML patients via SampleID_Unique == custombatch)
# ------------------------------------------------------------------------------
cat("\n=== [4] Running 3-Model Deconfounding Analysis Across Genetic Abnormalities ===\n")
# Merge dx_aml with harmonized Table S7 patient genomics
dat <- merge(dx_aml, pat_geno, by.x = "SampleID_Unique", by.y = "custombatch", all = FALSE, suffixes = c("", "_S7"))
cat(sprintf("Matched Diagnosis scRNA-seq rows to Table S7 genomics: %d rows across %d unique AML patients\n",
            nrow(dat), uniqueN(dat$SampleID_Unique)))

target_traits <- intersect(
  c("NPM1", "FLT3_ITD", "RUNX1", "TP53", "ASXL1", "AML_MR_ELN2022",
    "DNMT3A", "IDH2", "TET2", "CEBPA", "Chromatin_mut", "Spliceosome_mut",
    "RUNX1_RUNX1T1", "CBFB_MYH11", "KMT2A_r", "GATA2_MECOM",
    "Complex_Karyotype", "del5_5q", "del7_7q", "del17_17p", "trisomy_8"),
  colnames(dat)
)

test_sigs <- intersect(c(mod36_sig_cols, "SPEC_TP53_hub352_composite", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down"),
                       colnames(dat))

lmm_rows <- list()
for (tr in target_traits) {
  sub_tr <- dat[!is.na(get(tr))]
  n_pos <- uniqueN(sub_tr$SampleID_Unique[sub_tr[[tr]] == 1])
  n_neg <- uniqueN(sub_tr$SampleID_Unique[sub_tr[[tr]] == 0])
  if (n_pos < 4 || n_neg < 10) next

  cat(sprintf("  Modeling %-18s (n_pos=%2d, n_neg=%3d)...\n", tr, n_pos, n_neg))

  # Subset to malignant compartments for Models 2 & 3
  sub_mal <- sub_tr[Compartment == "AML_Malignant" & !(CellType_Broad %in% micro_types)]

  for (sc in test_sigs) {
    # P0-5 FIX: Unified standardization to patient-level Model 1 (Simulated Bulk) SD,
    # matching 08_reviewer_proofing_and_beataml2.R and Methods verbatim!
    pat_all <- sub_tr[, .(
      y_raw = weighted.mean(get(sc), w = n_cells, na.rm = TRUE),
      trait = data.table::first(get(tr)),
      coh   = data.table::first(cohort_id)
    ), by = SampleID_Unique]
    pat_all <- pat_all[is.finite(y_raw)]
    if (sum(pat_all$trait == 1) < 4 || sum(pat_all$trait == 0) < 10) next
    mu_ref <- mean(pat_all$y_raw, na.rm = TRUE)
    sd_ref <- sd(pat_all$y_raw, na.rm = TRUE)
    if (!is.finite(sd_ref) || sd_ref < 1e-8) next
    pat_all[, y := (y_raw - mu_ref) / sd_ref]
    n_st1 <- uniqueN(pat_all$coh)
    fit1 <- tryCatch(lm(if (n_st1 > 1) y ~ trait + coh else y ~ trait, data = pat_all), error = function(e) NULL)

    # Model 2: Purified Malignant Pseudobulk (scaled to Model 1 patient SD)
    pat_mal <- sub_mal[, .(
      y_raw = weighted.mean(get(sc), w = n_cells, na.rm = TRUE),
      trait = data.table::first(get(tr)),
      coh   = data.table::first(cohort_id)
    ), by = SampleID_Unique]
    pat_mal <- pat_mal[is.finite(y_raw)]
    if (sum(pat_mal$trait == 1) < 4 || sum(pat_mal$trait == 0) < 10) next
    pat_mal[, y := (y_raw - mu_ref) / sd_ref]
    n_st2 <- uniqueN(pat_mal$coh)
    fit2 <- tryCatch(lm(if (n_st2 > 1) y ~ trait + coh else y ~ trait, data = pat_mal), error = function(e) NULL)

    # Model 3: Deconfounded LMM (malignant CellState-level, scaled to Model 1 patient SD)
    df_lmm <- data.frame(
      y     = (sub_mal[[sc]] - mu_ref) / sd_ref,
      trait = sub_mal[[tr]],
      cs    = sub_mal$CellType_Broad,
      coh   = sub_mal$cohort_id,
      pat   = sub_mal$SampleID_Unique,
      w     = log1p(sub_mal$n_cells),
      stringsAsFactors = FALSE
    )
    fit3 <- tryCatch(
      suppressMessages(lmer(if (uniqueN(df_lmm$coh) > 1) y ~ trait + cs + coh + (1 | pat) else y ~ trait + cs + (1 | pat),
                            data = df_lmm, weights = w, REML = TRUE)),
      error = function(e) NULL
    )

    get_est <- function(fit, nm = "trait") {
      if (is.null(fit)) return(c(NA_real_, NA_real_))
      cf <- summary(fit)$coefficients
      if (!(nm %in% rownames(cf))) return(c(NA_real_, NA_real_))
      p_col <- intersect(c("Pr(>|t|)", "Pr(>|z|)"), colnames(cf))[1]
      c(cf[nm, "Estimate"], cf[nm, p_col])
    }
    e1 <- get_est(fit1); e2 <- get_est(fit2); e3 <- get_est(fit3)

    lmm_rows[[length(lmm_rows) + 1]] <- data.frame(
      trait          = tr,
      signature      = sc,
      module         = sub("^SIG_", "", sc),
      n_pos          = n_pos,
      n_neg          = n_neg,
      bulk_beta_sd   = round(e1[1], 4),
      bulk_p         = e1[2],
      malig_beta_sd  = round(e2[1], 4),
      malig_p        = e2[2],
      lmm_beta_sd    = round(e3[1], 4),
      lmm_p          = e3[2],
      atten_malig_pct = ifelse(!is.na(e1[1]) && abs(e1[1]) > 0.05, round(100 * (1 - e2[1] / e1[1]), 1), NA_real_),
      atten_lmm_pct   = ifelse(!is.na(e1[1]) && abs(e1[1]) > 0.05, round(100 * (1 - e3[1] / e1[1]), 1), NA_real_),
      stringsAsFactors = FALSE
    )
  }
}

lmm_df <- do.call(rbind, lmm_rows)
lmm_df$bulk_fdr  <- p.adjust(lmm_df$bulk_p,  method = "BH")
lmm_df$malig_fdr <- p.adjust(lmm_df$malig_p, method = "BH")
lmm_df$lmm_fdr   <- p.adjust(lmm_df$lmm_p,   method = "BH")

# Assign mechanistic mediation class for significant simulated-bulk or LMM hits
lmm_df$deconfound_class <- with(lmm_df, ifelse(
  (bulk_fdr < 0.05 | lmm_fdr < 0.05) & lmm_fdr < 0.05 & sign(lmm_beta_sd) == sign(bulk_beta_sd) & (is.na(atten_lmm_pct) | atten_lmm_pct < 50),
  "Cell-Intrinsic (Preserved after CellState adj)",
  ifelse(
    bulk_fdr < 0.05 & malig_p < 0.05 & sign(malig_beta_sd) == sign(bulk_beta_sd) &
      (is.na(atten_malig_pct) | atten_malig_pct < 40) & (lmm_fdr >= 0.05 | atten_lmm_pct >= 50),
    "Differentiation-Hierarchy Mediated",
    ifelse(
      bulk_fdr < 0.05 & (malig_p >= 0.05 | (!is.na(atten_malig_pct) & atten_malig_pct >= 40)),
      "Microenvironment Confounded",
      ifelse(lmm_fdr < 0.05 & bulk_fdr >= 0.05, "Masked in Bulk (Unmasked in scRNA)", "NS")
    )
  )
))

write.csv(lmm_df, file.path(TAB_DIR, "fig2c_deconfounded_3model_results.csv"), row.names = FALSE)

cat("\n=== Key Highlighted Deconfounding Results (NPM1, RUNX1, AML_MR, TP53, Complex_Karyotype, del5_5q, del7_7q) ===\n")
hi <- lmm_df[lmm_df$trait %in% c("NPM1","RUNX1","AML_MR_ELN2022","TP53","Complex_Karyotype","del5_5q","del7_7q","FLT3_ITD","KMT2A_r","CBFB_MYH11","RUNX1_RUNX1T1") &
             (lmm_df$bulk_fdr < 0.05 | lmm_df$lmm_fdr < 0.05), ]
hi <- hi[order(hi$trait, hi$lmm_p), ]
print(head(hi[, c("trait","module","bulk_beta_sd","bulk_fdr","malig_beta_sd","lmm_beta_sd","lmm_fdr","atten_lmm_pct","deconfound_class")], 40), row.names = FALSE)

cat("\n=== DONE: 04_deconfound_lmm.R ===\n")
