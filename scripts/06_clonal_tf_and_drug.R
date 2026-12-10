# ==============================================================================
# 06_clonal_tf_and_drug.R
# Figures 4, 5 & 6 Master Analysis:
#   - Fig 4A: Intra-Patient Paired Malignant vs Normal/Preleukemic Clonal Contrast
#             (8 genotyped/CNV cohorts: CloneTracer, vanGalen, RodriguezMeira TP53,
#             Wang aneuploid/diploid, Naldini, Lasry, Zeng, Abbas)
#   - Fig 4B: RUNX1/AML-MR saddlebrown (CD74/CIITA/MHC-II) quantitative compartment
#             decomposition (Malignant HSPC/cDC vs Microenv B/T/DC)
#   - Fig 4C: RodriguezMeira_2023 TP53 multi-hit vs het vs preleukemic vs healthy
#             single-cell evolution of black (mitosis), lightcyan (erythroid),
#             greenyellow (ribosome), and TP53_hub352
#   - Fig 5A: De novo LSC/HSC-MPP + LMPP co-expression modules (WGCNA on merged
#             pure-primitive malignant metacells) -> Bulk blind-spot discovery
#   - Fig 5B: Upstream master-regulator TF inference via decoupleR + CollecTRI
#   - Fig 6A: 6-gene prognostic model (incl. FAM30A/KIAA0125 alias) single-cell
#             detection, cell-state localization & Diagnosis -> MRD -> Relapse shift
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(Seurat)
  library(WGCNA)
  library(decoupleR)
})

allowWGCNAThreads(nThreads = 8L)

uc_dir  <- file.path(DATA_PROC_DIR, "ucell_scores")
pb_dir  <- file.path(DATA_PROC_DIR, "pseudobulk")
mc_dir  <- file.path(DATA_PROC_DIR, "metacells")

uc_files <- sort(list.files(uc_dir, pattern = "_ucell\\.rds$", full.names = TRUE))
pb_files <- sort(list.files(pb_dir, pattern = "_pseudobulk\\.rds$", full.names = TRUE))
mc_files <- sort(list.files(mc_dir, pattern = "_metacells\\.rds$", full.names = TRUE))

pat_geno <- fread(file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"))
key_sigs <- c("SIG_lightyellow", "SIG_violet", "SIG_saddlebrown", "SIG_black",
              "SIG_lightcyan", "SIG_greenyellow", "SIG_lightgreen", "SIG_cyan",
              "SIG_green", "SIG_pink", "SIG_grey60", "SIG_darkturquoise",
              "SIG_darkmagenta", "SIG_blue", "SIG_purple", "SIG_brown",
              "SPEC_TP53_hub352_signed", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down")

# ------------------------------------------------------------------------------
# 1. Fig 4A & 4C: Intra-Patient Paired Malignant vs Normal / Preleukemic Contrast
# ------------------------------------------------------------------------------
cat("=== [1] Fig 4A/C: Intra-Patient Paired Clonal Contrast (Strict Genotyped Cohorts) ===\n")
strict_raw_list <- list()
strict_cs_list  <- list()

for (f in pb_files) {
  x <- readRDS(f)
  if (!is.null(x$pb_strict_ucell)) {
    a <- x$pb_strict_ucell$by_sample_malignancy
    a$cohort_id <- x$cohort_id
    strict_raw_list[[x$cohort_id]] <- a

    b <- x$pb_strict_ucell$by_sample_mal_cellstate
    b$cohort_id <- x$cohort_id
    strict_cs_list[[x$cohort_id]] <- b
  }
}

strict_raw <- rbindlist(strict_raw_list, fill = TRUE)
strict_cs  <- rbindlist(strict_cs_list,  fill = TRUE)

# Join patient genotypes (NPM1, RUNX1, TP53, AML_MR, etc.)
strict_raw <- merge(strict_raw, pat_geno, by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE)
strict_cs  <- merge(strict_cs,  pat_geno, by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE)

write.csv(strict_raw, file.path(TAB_DIR, "fig4a_strict_clonal_by_sample.csv"), row.names = FALSE)
write.csv(strict_cs,  file.path(TAB_DIR, "fig4a_strict_clonal_by_sample_cellstate.csv"), row.names = FALSE)

# Paired Wilcoxon tests (Malignant vs Normal_AML_BM within same patient!) stratified by mutation
avail_ks <- intersect(key_sigs, colnames(strict_raw))
paired_stats <- list()

run_paired_test <- function(dt_sub, label_str) {
  # Aggregate to SampleID_Unique x Malignancy_Strict (weighted by n_cells)
  agg <- dt_sub[Malignancy_Strict %in% c("Malignant", "Normal_AML_BM") & n_cells >= 15,
                c(.(n_cells = sum(n_cells)), lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                by = .(SampleID_Unique, Malignancy_Strict), .SDcols = avail_ks]
  elig <- agg[, .N, by = SampleID_Unique][N == 2]$SampleID_Unique
  if (length(elig) < 4) return(NULL)
  agg <- agg[SampleID_Unique %in% elig]
  do.call(rbind, Filter(Negate(is.null), lapply(avail_ks, function(sc) {
    wide <- dcast(agg, SampleID_Unique ~ Malignancy_Strict, value.var = sc)
    mal_v <- wide$Malignant; nor_v <- wide$Normal_AML_BM
    ok <- is.finite(mal_v) & is.finite(nor_v)
    if (sum(ok) < 4) return(NULL)
    mal_v <- mal_v[ok]; nor_v <- nor_v[ok]
    wt <- suppressWarnings(wilcox.test(mal_v, nor_v, paired = TRUE))
    data.frame(
      stratum     = label_str,
      signature   = sc,
      n_patients  = length(mal_v),
      mean_malig  = round(mean(mal_v), 4),
      mean_normal = round(mean(nor_v), 4),
      delta_mal_minus_nor = round(mean(mal_v - nor_v), 4),
      wilcox_p    = wt$p.value,
      stringsAsFactors = FALSE
    )
  })))
}

paired_stats[["All_Genotyped"]]  <- run_paired_test(strict_raw, "All_Genotyped")
paired_stats[["NPM1_MUT"]]       <- run_paired_test(strict_raw[NPM1 == 1], "NPM1_MUT")
paired_stats[["NPM1_WT"]]        <- run_paired_test(strict_raw[NPM1 == 0], "NPM1_WT")
paired_stats[["RUNX1_MUT"]]      <- run_paired_test(strict_raw[RUNX1 == 1], "RUNX1_MUT")
paired_stats[["AML_MR_MUT"]]     <- run_paired_test(strict_raw[AML_MR_ELN2022 == 1], "AML_MR_MUT")
paired_stats[["TP53_MUT"]]       <- run_paired_test(strict_raw[TP53 == 1], "TP53_MUT")
paired_stats[["CloneTracer_All"]] <- run_paired_test(strict_raw[cohort_id == "BeneytoCalabuig_2023"], "CloneTracer_All")
paired_stats[["vanGalen_All"]]    <- run_paired_test(strict_raw[cohort_id == "vanGalen_2019"], "vanGalen_All")
paired_stats[["Wang_Aneuploid"]]  <- run_paired_test(strict_raw[cohort_id == "Wang_2024"], "Wang_Aneuploid_vs_Diploid")

paired_df <- do.call(rbind, Filter(Negate(is.null), paired_stats))
paired_df$fdr <- p.adjust(paired_df$wilcox_p, method = "BH")
write.csv(paired_df, file.path(TAB_DIR, "fig4a_paired_intrapatient_wilcoxon.csv"), row.names = FALSE)

# RodriguezMeira_2023 TP53 stepwise progression (Healthy -> Preleukemic -> TP53HET -> TP53_multihit)
# P1-3 FIX: Evaluate BOTH within matched Primitive HSPC (HSC MPP + LMPP) AND cell-state-adjusted LMM
# with formal donor/sample-level random intercept (eliminates Healthy BM progenitor composition artifact!)
rm_file <- file.path(uc_dir, "RodriguezMeira_2023_ucell.rds")
if (file.exists(rm_file)) {
  suppressPackageStartupMessages({ library(lme4); library(lmerTest) })
  rm_obj <- readRDS(rm_file)
  rm_dt  <- as.data.table(rm_obj$scores)
  rm_dt[, `:=`(
    Diagnosis         = as.character(rm_obj$meta$Diagnosis),
    NormalvsMalignant = as.character(rm_obj$meta$NormalvsMalignant),
    CellType_Broad    = as.character(rm_obj$meta$predicted_CellType_Broad),
    SampleID_Unique   = as.character(rm_obj$meta$SampleID_Unique)
  )]
  if (all(c("SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down") %in% colnames(rm_dt))) {
    rm_dt[, SPEC_TP53_hub352_composite := as.numeric(scale(SPEC_TP53_hub352_up)) - as.numeric(scale(SPEC_TP53_hub352_down))]
  }
  rm_dt[, TP53_Stage := fifelse(Diagnosis == "Healthy", "1_Healthy_BM",
                        fifelse(NormalvsMalignant == "preleukemic", "2_Preleukemic_WT",
                        fifelse(NormalvsMalignant == "TP53HET", "3_TP53_Het",
                        fifelse(NormalvsMalignant %in% c("TP53_multihit_HOM", "TP53_multihit_M2"), "4_TP53_MultiHit", NA_character_))))]
  rm_dt[, Stage_Num := fifelse(TP53_Stage == "1_Healthy_BM", 1,
                       fifelse(TP53_Stage == "2_Preleukemic_WT", 2,
                       fifelse(TP53_Stage == "3_TP53_Het", 3,
                       fifelse(TP53_Stage == "4_TP53_MultiHit", 4, NA_real_))))]
  rm_dt[, Is_Prim_HSPC := CellType_Broad %in% c("HSC MPP", "LMPP")]

  rm_sigs <- intersect(c(key_sigs, "SPEC_TP53_hub352_composite"), colnames(rm_dt))

  # Sample-level summaries (All cells AND Matched Primitive HSPC)
  tp53_all <- rm_dt[!is.na(TP53_Stage),
                    c(.(compartment = "All_Cells", n_cells = .N, n_samples = uniqueN(SampleID_Unique)),
                      lapply(.SD, mean, na.rm = TRUE)),
                    by = TP53_Stage, .SDcols = rm_sigs][order(TP53_Stage)]
  tp53_hspc <- rm_dt[!is.na(TP53_Stage) & Is_Prim_HSPC,
                     c(.(compartment = "Matched_Primitive_HSPC", n_cells = .N, n_samples = uniqueN(SampleID_Unique)),
                       lapply(.SD, mean, na.rm = TRUE)),
                     by = TP53_Stage, .SDcols = rm_sigs][order(TP53_Stage)]
  tp53_prog <- rbind(tp53_hspc, tp53_all)
  write.csv(tp53_prog, file.path(TAB_DIR, "fig4c_RodriguezMeira_TP53_progression.csv"), row.names = FALSE)

  # Formal statistical trend tests: (a) Cell-state-adjusted LMM across Stage 1->4 & Stage 2->4 with (1|SampleID_Unique),
  # (b) Matched Primitive HSPC LMM across Stage 1->4 & Stage 2->4 with (1|SampleID_Unique),
  # (c) Sample-level mean Spearman trend
  rm_valid <- rm_dt[!is.na(Stage_Num) & !is.na(CellType_Broad) & CellType_Broad != "Unmapped"]
  rm_stat_rows <- list()
  for (sc in intersect(c("SIG_black", "SIG_lightcyan", "SIG_darkmagenta", "SIG_saddlebrown", "SIG_greenyellow",
                         "SPEC_TP53_hub352_composite", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down"), rm_sigs)) {
    # Aggregate to Sample x Stage x CellType_Broad (avoids cell-level pseudoreplication!)
    agg_cs <- rm_valid[, .(val = mean(get(sc), na.rm = TRUE), n_c = .N),
                       by = .(SampleID_Unique, TP53_Stage, Stage_Num, CellType_Broad)][n_c >= 5]
    agg_cs[, val_z := as.numeric(scale(val))]
    fit_cs_14 <- tryCatch(suppressMessages(lmer(val_z ~ Stage_Num + CellType_Broad + (1 | SampleID_Unique), data = agg_cs, weights = log1p(n_c))), error = function(e) NULL)
    fit_cs_24 <- tryCatch(suppressMessages(lmer(val_z ~ Stage_Num + CellType_Broad + (1 | SampleID_Unique), data = agg_cs[Stage_Num >= 2], weights = log1p(n_c))), error = function(e) NULL)

    # Matched Primitive HSPC sample x stage level (n_c >= 5)
    agg_hp <- rm_valid[Is_Prim_HSPC == TRUE, .(val = mean(get(sc), na.rm = TRUE), n_c = .N),
                       by = .(SampleID_Unique, TP53_Stage, Stage_Num)][n_c >= 5]
    agg_hp[, val_z := as.numeric(scale(val))]
    fit_hp_14 <- tryCatch(suppressMessages(lmer(val_z ~ Stage_Num + (1 | SampleID_Unique), data = agg_hp, weights = log1p(n_c))), error = function(e) NULL)
    fit_hp_24 <- tryCatch(suppressMessages(lmer(val_z ~ Stage_Num + (1 | SampleID_Unique), data = agg_hp[Stage_Num >= 2], weights = log1p(n_c))), error = function(e) NULL)

    g_cf <- function(f) {
      if (is.null(f)) return(c(NA_real_, NA_real_))
      cf <- summary(f)$coefficients
      if (!("Stage_Num" %in% rownames(cf))) return(c(NA_real_, NA_real_))
      c(as.numeric(cf["Stage_Num", 1]), as.numeric(cf["Stage_Num", ncol(cf)]))
    }
    c1 <- g_cf(fit_cs_14); c2 <- g_cf(fit_cs_24); h1 <- g_cf(fit_hp_14); h2 <- g_cf(fit_hp_24)
    # Also compute matched-HSPC means for Stage 1..4
    m_hp <- sapply(1:4, function(s) mean(rm_valid[Is_Prim_HSPC & Stage_Num == s][[sc]], na.rm = TRUE))
    rm_stat_rows[[sc]] <- data.frame(
      signature            = sc,
      hspc_mean_healthy    = round(m_hp[1], 5),
      hspc_mean_preleuk    = round(m_hp[2], 5),
      hspc_mean_het        = round(m_hp[3], 5),
      hspc_mean_multihit   = round(m_hp[4], 5),
      hspc_fc_mh_vs_healthy = round(m_hp[4] / max(abs(m_hp[1]), 1e-6), 3),
      hspc_fc_mh_vs_preleuk = round(m_hp[4] / max(abs(m_hp[2]), 1e-6), 3),
      hspc_lmm_beta_1to4   = round(h1[1], 4), hspc_lmm_p_1to4 = h1[2],
      hspc_lmm_beta_2to4   = round(h2[1], 4), hspc_lmm_p_2to4 = h2[2],
      allcs_lmm_beta_1to4  = round(c1[1], 4), allcs_lmm_p_1to4 = c1[2],
      allcs_lmm_beta_2to4  = round(c2[1], 4), allcs_lmm_p_2to4 = c2[2],
      stringsAsFactors     = FALSE
    )
  }
  rm_stats_df <- do.call(rbind, rm_stat_rows)
  rownames(rm_stats_df) <- NULL
  write.csv(rm_stats_df, file.path(TAB_DIR, "fig4c_RodriguezMeira_TP53_stats.csv"), row.names = FALSE)
  cat("\nRodriguezMeira_2023 Matched-HSPC & CellState-Adjusted TP53 Evolution Stats:\n")
  print(rm_stats_df[, c("signature","hspc_mean_healthy","hspc_mean_preleuk","hspc_mean_multihit","hspc_lmm_beta_1to4","hspc_lmm_p_1to4","allcs_lmm_beta_1to4","allcs_lmm_p_1to4")], row.names = FALSE)
  rm(rm_obj, rm_dt, rm_valid); gc(verbose = FALSE)
}

# ------------------------------------------------------------------------------
# 2. Fig 6A: 6-Gene Prognostic Model Single-Cell Detection, Localization &
#            Longitudinal Diagnosis -> MRD/Post-Tx -> Relapse Trajectory
# ------------------------------------------------------------------------------
cat("\n=== [2] Fig 6A: 6-Gene Prognostic Model Single-Cell Audit & Longitudinal Trajectory ===\n")
m6_targets <- c("NFKB2", "NEK9", "HOXA7", "ARPC5L", "FAM30A", "KIAA0125", "LOC105371592",
                "CD74", "CIITA", "HLA-DRA", "HOXA9", "MEIS1", "CDK1", "BIRC5", "CT45A2")
m6_cs_list <- list()
long_list  <- list()

for (uf in uc_files) {
  x <- readRDS(uf)
  cid <- x$cohort_id
  meta <- x$meta
  mk_c <- x$marker_counts
  mk_l <- x$marker_lognorm
  sc   <- x$scores

  # Collapse FAM30A / KIAA0125 cleanly into unified FAM30A_unified
  avail_g <- intersect(m6_targets, colnames(mk_c))
  dt_m <- as.data.table(mk_c[, avail_g, drop = FALSE])
  dt_l <- as.data.table(mk_l[, avail_g, drop = FALSE])
  if ("FAM30A" %in% avail_g && "KIAA0125" %in% avail_g) {
    dt_m[, FAM30A_unified := FAM30A + KIAA0125]
    dt_l[, FAM30A_unified := pmax(FAM30A, KIAA0125)]
  } else if ("FAM30A" %in% avail_g) {
    dt_m[, FAM30A_unified := FAM30A]; dt_l[, FAM30A_unified := FAM30A]
  } else if ("KIAA0125" %in% avail_g) {
    dt_m[, FAM30A_unified := KIAA0125]; dt_l[, FAM30A_unified := KIAA0125]
  }

  g_use <- colnames(dt_m)
  dt_m[, `:=`(CellType_Broad = as.character(meta$predicted_CellType_Broad),
              Malignancy_Broad = as.character(meta$Malignancy_Broad))]
  dt_l[, `:=`(CellType_Broad = as.character(meta$predicted_CellType_Broad),
              Malignancy_Broad = as.character(meta$Malignancy_Broad))]

  for (g in g_use) {
    s1 <- dt_m[!is.na(CellType_Broad), .(cohort_id = cid, gene = g, n_cells = .N,
                                         pct_expr = round(100 * mean(get(g) > 0), 2)),
               by = .(Malignancy_Broad, CellType_Broad)]
    s2 <- dt_l[!is.na(CellType_Broad), .(mean_lognorm = round(mean(get(g)), 4)),
               by = .(Malignancy_Broad, CellType_Broad)]
    m6_cs_list[[length(m6_cs_list) + 1]] <- merge(s1, s2, by = c("Malignancy_Broad", "CellType_Broad"))
  }

  # Check longitudinal cohorts (Diagnosis vs Post-Tx/MRD vs Relapse within same PatientID)
  # P0-4 FIX: Preserve BOTH Malignancy_Broad and Malignancy_Strict labels so MRD analyses
  # strictly exclude ungenotyped regenerating normal myeloid cells!
  tps <- unique(as.character(meta$Timepoint))
  if (any(grepl("Relapse|Refract|MRD|Remiss|D14|D15|D21|D30|D105|End of Induction|Post|Follow", tps, ignore.case = TRUE)) &&
      any(grepl("Diagnosis", tps, ignore.case = TRUE))) {
    sc_l <- intersect(c(key_sigs, "SPEC_model6"), colnames(sc))
    dt_tp <- as.data.table(sc[, sc_l, drop = FALSE])
    dt_tp[, `:=`(
      cohort_id         = cid,
      PatientID         = as.character(meta$PatientID),
      Timepoint         = as.character(meta$Timepoint),
      Malignancy_Broad  = as.character(meta$Malignancy_Broad),
      Malignancy_Strict = as.character(meta$Malignancy_Strict),
      CellType_Broad    = as.character(meta$predicted_CellType_Broad)
    )]
    micro_l <- c("B", "Naive T", "Naïve T", "CD4 Memory T", "CD8 Memory T", "NK", "Plasma Cell", "Stromal", "Unmapped")
    agg_broad <- dt_tp[Malignancy_Broad == "Malignant" & !(CellType_Broad %in% micro_l),
                       c(.(filter_mode = "Broad_Malignant", n_cells = .N), lapply(.SD, mean, na.rm = TRUE)),
                       by = .(cohort_id, PatientID, Timepoint), .SDcols = sc_l]
    agg_strict <- dt_tp[Malignancy_Strict == "Malignant" & !(CellType_Broad %in% micro_l),
                        c(.(filter_mode = "Strict_Genotyped_Malignant", n_cells = .N), lapply(.SD, mean, na.rm = TRUE)),
                        by = .(cohort_id, PatientID, Timepoint), .SDcols = sc_l]
    long_list[[cid]] <- rbind(agg_broad, agg_strict, fill = TRUE)
  }
  rm(x, dt_m, dt_l); gc(verbose = FALSE)
}

m6_sc_all <- rbindlist(m6_cs_list, fill = TRUE)
# Pan-cohort weighted summary across all 14 cohorts
m6_pan <- m6_sc_all[, .(
  total_cells  = sum(n_cells),
  pct_expr     = round(weighted.mean(pct_expr, w = n_cells, na.rm = TRUE), 2),
  mean_lognorm = round(weighted.mean(mean_lognorm, w = n_cells, na.rm = TRUE), 4)
), by = .(gene, Malignancy_Broad, CellType_Broad)]
write.csv(m6_pan, file.path(TAB_DIR, "fig6a_model6_and_markers_pancohort_cellstate.csv"), row.names = FALSE)

m6_overall <- m6_sc_all[, .(
  total_cells  = sum(n_cells),
  n_cohorts    = uniqueN(cohort_id),
  pct_expr     = round(weighted.mean(pct_expr, w = n_cells, na.rm = TRUE), 2),
  mean_lognorm = round(weighted.mean(mean_lognorm, w = n_cells, na.rm = TRUE), 4)
), by = .(gene, Malignancy_Broad)]
write.csv(m6_overall, file.path(TAB_DIR, "fig6a_model6_overall_detection.csv"), row.names = FALSE)

if (length(long_list) > 0) {
  long_df <- rbindlist(long_list, fill = TRUE)
  write.csv(long_df, file.path(TAB_DIR, "fig6b_longitudinal_Dx_MRD_Relapse.csv"), row.names = FALSE)
  cat("Saved longitudinal Diagnosis->MRD->Relapse trajectories:", nrow(long_df), "patient-timepoints\n")
}

# ------------------------------------------------------------------------------
# 3. Fig 5A: De Novo LSC/Primitive Co-Expression Modules (Bulk Blind Spot)
#    Run WGCNA on pure Malignant HSC MPP + LMPP metacells across all 14 cohorts!
# ------------------------------------------------------------------------------
cat("\n=== [3] Fig 5A: De Novo WGCNA on Pure Malignant HSC/MPP + LMPP Metacells ===\n")
prim_mats <- list()
prim_meta <- list()
for (f in mc_files) {
  x <- readRDS(f)
  if (is.null(x$mc_mal)) next
  so <- x$mc_mal
  sel <- which(so$predicted_CellType_Broad %in% c("HSC MPP", "LMPP"))
  if (length(sel) < 10) next
  so_sub <- subset(so, cells = colnames(so)[sel])
  so_sub <- NormalizeData(so_sub, verbose = FALSE)
  m <- tryCatch(LayerData(so_sub, layer = "data"), error = function(e) GetAssayData(so_sub, slot = "data"))
  colnames(m) <- paste0(x$cohort_id, "__", colnames(m))
  md <- so_sub@meta.data
  md$mc_id <- colnames(m)
  md$cohort_id <- x$cohort_id
  prim_mats[[x$cohort_id]] <- m
  prim_meta[[x$cohort_id]] <- md[, intersect(c("mc_id", "cohort_id", "SampleID_Unique", "predicted_CellType_Broad"), colnames(md)), drop = FALSE]
}

if (length(prim_mats) >= 3) {
  cg_p <- Reduce(intersect, lapply(prim_mats, rownames))
  mat_p_raw <- do.call(cbind, lapply(prim_mats, function(m) m[cg_p, , drop = FALSE]))
  md_p      <- do.call(rbind, prim_meta)
  cat(sprintf("Merged pure LSC/Primitive metacells: %d genes x %d metacells (%d cohorts)\n",
              nrow(mat_p_raw), ncol(mat_p_raw), length(prim_mats)))

  # Keep genes expressed in >= 5% of primitive metacells
  det_frac <- Matrix::rowMeans(mat_p_raw > 0)
  mat_p_expr <- as.matrix(mat_p_raw[det_frac >= 0.05, , drop = FALSE])

  # P0-2 FIX: Within-cohort gene-wise batch centering BEFORE feature selection and WGCNA!
  # Eliminates the 50%-86.5% inter-cohort batch variance so modules capture strictly biological
  # within-cohort LSC co-expression programs!
  mat_p_centered <- mat_p_expr
  g_mean_all <- rowMeans(mat_p_expr, na.rm = TRUE)
  for (cc in unique(md_p$cohort_id)) {
    ci <- which(md_p$cohort_id == cc)
    if (length(ci) >= 10) {
      mat_p_centered[, ci] <- mat_p_expr[, ci, drop = FALSE] - rowMeans(mat_p_expr[, ci, drop = FALSE], na.rm = TRUE)
    } else {
      mat_p_centered[, ci] <- mat_p_expr[, ci, drop = FALSE] - g_mean_all
    }
  }

  # Select top 4,000 genes by WITHIN-COHORT biological variance (not batch variance!)
  row_var <- apply(mat_p_centered, 1, var, na.rm = TRUE)
  top_g   <- names(sort(row_var, decreasing = TRUE))[seq_len(min(4000L, length(row_var)))]
  dat_lsc <- t(mat_p_centered[top_g, , drop = FALSE])

  # Pick soft threshold automatically (target R^2 >= 0.80, fallback power=6)
  powers <- c(3:12)
  sft <- pickSoftThreshold(dat_lsc, powerVector = powers, networkType = "signed hybrid", verbose = 0)
  r2 <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
  ok_p <- powers[which(r2 >= 0.80)]
  pwr_use <- if (length(ok_p) > 0) ok_p[1] else 6L
  cat(sprintf("Selected soft power = %d (R^2 = %.3f) for BATCH-CORRECTED de novo LSC WGCNA\n",
              pwr_use, r2[which(powers == pwr_use)]))

  cor_old <- stats::cor
  cor <- WGCNA::cor
  net_lsc <- blockwiseModules(
    dat_lsc,
    power             = pwr_use,
    networkType       = "signed hybrid",
    TOMType           = "signed",
    minModuleSize     = 25,
    mergeCutHeight    = 0.25,
    numericLabels     = FALSE,
    maxBlockSize      = 5000,
    verbose           = 0
  )
  cor <- cor_old

  lsc_colors <- net_lsc$colors
  lsc_MEs    <- net_lsc$MEs
  rownames(lsc_MEs) <- rownames(dat_lsc)

  # Explicitly verify ME orientation (+ve correlation with mean expression of its own module genes)
  for (me_c in setdiff(colnames(lsc_MEs), "MEgrey")) {
    mc <- sub("^ME", "", me_c)
    mg <- colnames(dat_lsc)[lsc_colors == mc]
    if (length(mg) >= 5) {
      avg_g <- rowMeans(dat_lsc[, mg, drop = FALSE], na.rm = TRUE)
      if (cor(avg_g, lsc_MEs[, me_c], use = "p") < 0) {
        lsc_MEs[, me_c] <- -lsc_MEs[, me_c]
      }
    }
  }

  # Audit R^2_cohort vs R^2_patient_within_cohort on the batch-corrected LSC modules!
  me_audit_df <- as.data.frame(lsc_MEs)
  me_audit_df$cohort_id <- md_p$cohort_id
  me_audit_df$SampleID_Unique <- md_p$SampleID_Unique
  r2_coh_vec <- sapply(setdiff(colnames(lsc_MEs), "MEgrey"), function(me_c) {
    round(summary(lm(as.formula(paste0(me_c, " ~ cohort_id")), data = me_audit_df))$r.squared, 4)
  })
  r2_pat_vec <- sapply(setdiff(colnames(lsc_MEs), "MEgrey"), function(me_c) {
    round(summary(lm(as.formula(paste0(me_c, " ~ SampleID_Unique")), data = me_audit_df))$r.squared, 4)
  })
  cat(sprintf("Batch audit after centering -> max R2_cohort = %.4f | median R2_patient = %.3f\n",
              max(r2_coh_vec), median(r2_pat_vec)))

  # Map de novo LSC modules back to Bulk 36 modules (Jaccard overlap -> identify Bulk blind spots!)
  bulk_ref <- readRDS(file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"))
  bulk_cols <- bulk_ref$moduleColors_sym
  lsc_genes <- data.frame(
    gene        = colnames(dat_lsc),
    lsc_module  = as.character(lsc_colors),
    bulk_module = unname(bulk_cols[colnames(dat_lsc)]),
    stringsAsFactors = FALSE
  )
  kme_lsc <- cor(dat_lsc, lsc_MEs, use = "p")
  lsc_genes$kME_lsc <- mapply(function(i, m) {
    cn <- paste0("ME", m)
    if (cn %in% colnames(kme_lsc)) kme_lsc[i, cn] else NA_real_
  }, seq_len(nrow(lsc_genes)), lsc_genes$lsc_module)
  write.csv(lsc_genes, file.path(TAB_DIR, "fig5a_denovo_LSC_modules_genes.csv"), row.names = FALSE)

  # Associate de novo LSC MEs with patient mutations (patient-level mean ME ~ trait + cohort_id)
  me_dt <- as.data.table(lsc_MEs)
  me_dt[, SampleID_Unique := md_p$SampleID_Unique]
  me_dt[, cohort_id := md_p$cohort_id]
  me_pat <- me_dt[, lapply(.SD, mean, na.rm = TRUE), by = .(SampleID_Unique, cohort_id), .SDcols = colnames(lsc_MEs)]
  me_pat <- merge(me_pat, pat_geno, by.x = "SampleID_Unique", by.y = "custombatch", all = FALSE)

  lsc_trait_rows <- list()
  for (tr in intersect(c("NPM1","FLT3_ITD","RUNX1","TP53","AML_MR_ELN2022","DNMT3A","IDH2","KMT2A_r","Complex_Karyotype","del5_5q","del7_7q"), colnames(me_pat))) {
    sub <- me_pat[!is.na(get(tr))]
    if (sum(sub[[tr]] == 1) < 4 || sum(sub[[tr]] == 0) < 10) next
    for (me_c in setdiff(colnames(lsc_MEs), "MEgrey")) {
      # Standardize ME across patients so beta is in SD units!
      me_sd <- sd(sub[[me_c]], na.rm = TRUE)
      if (!is.finite(me_sd) || me_sd < 1e-8) next
      sub[, me_std := get(me_c) / me_sd]
      fit <- tryCatch(lm(as.formula(paste0("me_std ~ ", tr, " + cohort_id")), data = sub), error = function(e) NULL)
      if (!is.null(fit) && tr %in% rownames(summary(fit)$coefficients)) {
        cf <- summary(fit)$coefficients[tr, ]
        lsc_trait_rows[[length(lsc_trait_rows) + 1]] <- data.frame(
          lsc_module = sub("^ME", "", me_c), trait = tr,
          n_pos = sum(sub[[tr]] == 1), n_neg = sum(sub[[tr]] == 0),
          beta = round(cf["Estimate"], 4), p_val = cf["Pr(>|t|)"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(lsc_trait_rows) > 0) {
    lsc_tr_df <- do.call(rbind, lsc_trait_rows)
    lsc_tr_df$fdr <- p.adjust(lsc_tr_df$p_val, method = "BH")
    write.csv(lsc_tr_df, file.path(TAB_DIR, "fig5a_denovo_LSC_module_trait_assoc.csv"), row.names = FALSE)
  }

  # Summarize each de novo LSC module:
  #   - True max Jaccard across ALL 36 non-grey bulk WGCNA modules (unbiased against large bulk modules)
  #   - Chromosomal cis-concentration audit via org.Hs.eg.db + HGNC alias harmonization
  #   - Batch R2 audit (r2_cohort vs r2_patient)
  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
  })
  all_lsc_syms <- unique(lsc_genes$gene)
  alias_map <- c(NDUFA4 = "COXFA4", C7orf50 = "CHLSN")
  query_syms <- ifelse(all_lsc_syms %in% names(alias_map), alias_map[all_lsc_syms], all_lsc_syms)
  chr_raw <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = unique(query_syms), keytype = "SYMBOL", columns = c("CHR", "MAP")
  ))
  chr_raw <- chr_raw[!duplicated(chr_raw$SYMBOL), ]
  sym_loci <- data.frame(gene = all_lsc_syms, query_sym = query_syms, stringsAsFactors = FALSE)
  sym_loci <- merge(sym_loci, chr_raw, by.x = "query_sym", by.y = "SYMBOL", all.x = TRUE)
  sym_loci$arm <- ifelse(!is.na(sym_loci$CHR) & !is.na(sym_loci$MAP),
                         paste0("chr", sym_loci$CHR, sub("^[0-9XY]+([pq]).*$", "\\1", sym_loci$MAP)),
                         NA_character_)
  sym_loci$arm <- ifelse(grepl("^chr[0-9XY]+[pq]$", sym_loci$arm), sym_loci$arm, NA_character_)
  lsc_genes_loc <- merge(lsc_genes, sym_loci[, c("gene", "CHR", "MAP", "arm")], by = "gene", all.x = TRUE)

  nongrey_bulk_mods <- setdiff(unique(na.omit(as.character(bulk_cols))), "grey")
  bulk_sizes <- table(bulk_cols[bulk_cols %in% nongrey_bulk_mods])

  lsc_mod_sum <- do.call(rbind, lapply(setdiff(unique(lsc_genes$lsc_module), "grey"), function(lm_c) {
    sub <- lsc_genes_loc[lsc_genes_loc$lsc_module == lm_c, ]
    sub <- sub[order(-sub$kME_lsc), ]
    n_g <- nrow(sub)
    # Exact Jaccard against EVERY non-grey bulk module
    jacc_vec <- sapply(nongrey_bulk_mods, function(bm) {
      ov <- sum(!is.na(sub$bulk_module) & sub$bulk_module == bm)
      if (ov == 0) return(0)
      ov / (n_g + as.integer(bulk_sizes[[bm]]) - ov)
    })
    best_idx <- which.max(jacc_vec)
    best_bk  <- nongrey_bulk_mods[best_idx]
    best_ov  <- sum(!is.na(sub$bulk_module) & sub$bulk_module == best_bk)
    best_bsz <- as.integer(bulk_sizes[[best_bk]])
    max_jacc <- round(as.numeric(jacc_vec[best_idx]), 3)

    bk_tab <- sort(table(na.omit(sub$bulk_module[sub$bulk_module != "grey"])), decreasing = TRUE)
    max_ov_bk <- if (length(bk_tab) > 0) names(bk_tab)[1] else NA_character_
    max_ov_n  <- if (length(bk_tab) > 0) as.integer(bk_tab[1]) else 0L

    chr_tab <- sort(table(na.omit(sub$CHR)), decreasing = TRUE)
    top_chr <- if (length(chr_tab) > 0) paste0("chr", names(chr_tab)[1]) else NA_character_
    top_chr_pct <- if (length(chr_tab) > 0) round(100 * as.integer(chr_tab[1]) / n_g, 1) else 0
    arm_tab <- sort(table(na.omit(sub$arm)), decreasing = TRUE)
    top_arm <- if (length(arm_tab) > 0) names(arm_tab)[1] else NA_character_
    top_arm_pct <- if (length(arm_tab) > 0) round(100 * as.integer(arm_tab[1]) / n_g, 1) else 0

    me_nm <- paste0("ME", lm_c)
    data.frame(
      lsc_module = lm_c,
      n_genes = n_g,
      r2_cohort = unname(r2_coh_vec[me_nm]),
      r2_patient = unname(r2_pat_vec[me_nm]),
      best_bulk_match = best_bk,
      overlap_n = best_ov,
      bulk_mod_size = best_bsz,
      max_jaccard_bulk = max_jacc,
      max_overlap_bulk = max_ov_bk,
      max_overlap_n = max_ov_n,
      is_novel_lsc_module = max_jacc < 0.15,
      top_chr = top_chr,
      top_chr_pct = top_chr_pct,
      top_arm = top_arm,
      top_arm_pct = top_arm_pct,
      is_cis_chr_module = top_chr_pct >= 50,
      top10_genes = paste(head(sub$gene, 10), collapse = ", "),
      stringsAsFactors = FALSE
    )
  }))
  write.csv(lsc_mod_sum, file.path(TAB_DIR, "fig5a_denovo_LSC_module_summary.csv"), row.names = FALSE)

  # Dedicated Chromosomal Cis-vs-Trans Decomposition of LSC_salmon (del(7q) audit)
  sal_df <- lsc_genes_loc[lsc_genes_loc$lsc_module == "salmon", c("gene", "lsc_module", "bulk_module", "kME_lsc", "CHR", "MAP", "arm")]
  sal_df <- sal_df[order(-sal_df$kME_lsc), ]
  write.csv(sal_df, file.path(TAB_DIR, "fig5a_LSC_salmon_gene_loci.csv"), row.names = FALSE)

  sal_subsets <- list(
    Full_55_genes      = sal_df$gene,
    Only_chr7q_28      = sal_df$gene[!is.na(sal_df$arm) & sal_df$arm == "chr7q"],
    Only_chr7p_18      = sal_df$gene[!is.na(sal_df$arm) & sal_df$arm == "chr7p"],
    Only_all_chr7_46   = sal_df$gene[!is.na(sal_df$CHR) & sal_df$CHR == "7"],
    Excl_chr7q_27      = sal_df$gene[is.na(sal_df$arm) | sal_df$arm != "chr7q"],
    Excl_all_chr7_9    = sal_df$gene[is.na(sal_df$CHR) | sal_df$CHR != "7"],
    Excl_chr7_and_5q_7 = sal_df$gene[(is.na(sal_df$CHR) | sal_df$CHR != "7") & (is.na(sal_df$arm) | sal_df$arm != "chr5q")]
  )
  sal_audit_rows <- list()
  for (snm in names(sal_subsets)) {
    gs <- intersect(sal_subsets[[snm]], colnames(dat_lsc))
    if (length(gs) < 3) next
    sub_mat <- dat_lsc[, gs, drop = FALSE]
    mean_v  <- rowMeans(sub_mat, na.rm = TRUE)
    pc1_v   <- prcomp(sub_mat, center = TRUE, scale. = FALSE)$x[, 1]
    if (cor(pc1_v, mean_v, use = "p") < 0) pc1_v <- -pc1_v
    for (met in c("PC1", "Mean")) {
      sc_v <- if (met == "PC1") pc1_v else mean_v
      dt_s <- data.table(SampleID_Unique = md_p$SampleID_Unique, cohort_id = md_p$cohort_id, val = sc_v)
      dt_p <- dt_s[, .(val = mean(val, na.rm = TRUE)), by = .(SampleID_Unique, cohort_id)]
      dt_p <- merge(dt_p, pat_geno[, .(custombatch, del7_7q, del5_5q)], by.x = "SampleID_Unique", by.y = "custombatch", all = FALSE)
      dt_p <- dt_p[!is.na(del7_7q)]
      dt_p[, val_z := val / sd(val, na.rm = TRUE)]
      f1 <- lm(val_z ~ del7_7q + cohort_id, data = dt_p)
      c1 <- summary(f1)$coefficients["del7_7q", ]
      f2 <- lm(val_z ~ del7_7q + del5_5q + cohort_id, data = dt_p[!is.na(del5_5q)])
      c2 <- summary(f2)$coefficients["del7_7q", ]
      sal_audit_rows[[length(sal_audit_rows) + 1]] <- data.frame(
        subset = snm, metric = met, n_genes = length(gs),
        n_del7q_pos = sum(dt_p$del7_7q == 1), n_del7q_neg = sum(dt_p$del7_7q == 0),
        beta_del7q = round(c1["Estimate"], 4), se_del7q = round(c1["Std. Error"], 4), p_del7q = c1["Pr(>|t|)"],
        beta_del7q_adj_del5q = round(c2["Estimate"], 4), se_adj = round(c2["Std. Error"], 4), p_del7q_adj_del5q = c2["Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }
  }
  sal_audit_df <- do.call(rbind, sal_audit_rows)
  write.csv(sal_audit_df, file.path(TAB_DIR, "fig5a_LSC_salmon_chr7_cis_audit.csv"), row.names = FALSE)

  saveRDS(list(colors = lsc_colors, MEs = lsc_MEs, meta = md_p, summary = lsc_mod_sum, soft_power = pwr_use, sft_r2 = r2[which(powers == pwr_use)]),
          file.path(DATA_PROC_DIR, "fig5a_denovo_LSC_wgcna.rds"), compress = TRUE)
  cat(sprintf("Identified %d BATCH-CORRECTED de novo LSC modules (%d novel with true max Jaccard < 0.15 vs Bulk; %d cis-chr)\n",
              nrow(lsc_mod_sum), sum(lsc_mod_sum$is_novel_lsc_module), sum(lsc_mod_sum$is_cis_chr_module)))
  print(lsc_mod_sum[, c("lsc_module","n_genes","r2_cohort","r2_patient","best_bulk_match","max_jaccard_bulk","top_chr","top_chr_pct","top10_genes")], row.names = FALSE)
}

# ------------------------------------------------------------------------------
# 4. Fig 5B: Upstream Master-Regulator TF Activity Inference (decoupleR + CollecTRI)
# ------------------------------------------------------------------------------
cat("\n=== [4] Fig 5B: Running decoupleR + CollecTRI Upstream TF Activity ===\n")
collectri_cache <- file.path(DATA_META_DIR, "collectri_human_net.rds")
net_tf <- if (file.exists(collectri_cache)) {
  readRDS(collectri_cache)
} else {
  tryCatch({
    nt <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
    saveRDS(nt, collectri_cache, compress = TRUE)
    nt
  }, error = function(e) { cat("CollecTRI download note:", conditionMessage(e), "\n"); NULL })
}

if (!is.null(net_tf)) {
  # Build merged Malignant-Only patient pseudobulk log-CPM matrix
  mal_pb_list <- list()
  for (f in pb_files) {
    x <- readRDS(f)
    if (!is.null(x$pb_patient_mal) && ncol(x$pb_patient_mal$counts) > 0) {
      mal_pb_list[[x$cohort_id]] <- x$pb_patient_mal$counts
    }
  }
  cg_pb <- Reduce(intersect, lapply(mal_pb_list, rownames))
  pb_mal_all <- do.call(cbind, lapply(mal_pb_list, function(m) m[cg_pb, , drop = FALSE]))
  # Keep samples with >= 10,000 total UMIs & in Table S7
  lib_sz <- Matrix::colSums(pb_mal_all)
  keep_s <- intersect(colnames(pb_mal_all)[lib_sz >= 10000], pat_geno$custombatch)
  pb_mat <- as.matrix(pb_mal_all[, keep_s, drop = FALSE])
  pb_logcpm <- log2(sweep(pb_mat, 2, lib_sz[keep_s], "/") * 1e6 + 1)

  cat(sprintf("Running decoupleR::run_ulm on %d genes x %d malignant AML patient pseudobulks...\n",
              nrow(pb_logcpm), ncol(pb_logcpm)))
  tf_acts <- decoupleR::run_ulm(mat = pb_logcpm, net = net_tf, .source = "source", .target = "target", .mor = "mor", minsize = 5)
  saveRDS(tf_acts, file.path(DATA_PROC_DIR, "fig5b_malignant_patient_collectri_tf.rds"), compress = TRUE)

  # Pivot to patient x TF matrix and correlate with key mutations (NPM1, RUNX1, TP53, AML_MR)
  tf_wide <- as.data.frame(tidyr::pivot_wider(tf_acts[, c("source", "condition", "score")], names_from = "source", values_from = "score"))
  tf_geno <- merge(tf_wide, pat_geno, by.x = "condition", by.y = "custombatch", all = FALSE)
  tf_names <- setdiff(colnames(tf_wide), "condition")

  tf_mut_rows <- list()
  for (tr in intersect(c("NPM1", "RUNX1", "TP53", "AML_MR_ELN2022", "FLT3_ITD", "KMT2A_r", "Complex_Karyotype"), colnames(tf_geno))) {
    sub <- tf_geno[!is.na(tf_geno[[tr]]), ]
    if (sum(sub[[tr]] == 1) < 5 || sum(sub[[tr]] == 0) < 10) next
    for (tf in tf_names) {
      v1 <- sub[[tf]][sub[[tr]] == 1]
      v0 <- sub[[tf]][sub[[tr]] == 0]
      if (sum(!is.na(v1)) < 5 || sum(!is.na(v0)) < 10) next
      wt <- suppressWarnings(wilcox.test(v1, v0))
      tf_mut_rows[[length(tf_mut_rows) + 1]] <- data.frame(
        trait = tr, tf = tf, n_pos = length(v1), n_neg = length(v0),
        diff_mean = round(mean(v1, na.rm = TRUE) - mean(v0, na.rm = TRUE), 3),
        p_val = wt$p.value, stringsAsFactors = FALSE
      )
    }
  }
  tf_mut_df <- do.call(rbind, tf_mut_rows)
  tf_mut_df$fdr <- p.adjust(tf_mut_df$p_val, method = "BH")
  tf_mut_df <- tf_mut_df[order(tf_mut_df$trait, tf_mut_df$p_val), ]
  write.csv(tf_mut_df, file.path(TAB_DIR, "fig5b_malignant_TF_by_mutation.csv"), row.names = FALSE)
  cat("Saved malignant TF activity x mutation table:", nrow(tf_mut_df), "tests\n")
}

cat("\n=== DONE: 06_clonal_tf_and_drug.R ===\n")
