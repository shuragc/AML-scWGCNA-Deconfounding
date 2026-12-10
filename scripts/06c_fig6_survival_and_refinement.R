# ==============================================================================
# 06c_fig6_survival_and_refinement.R
# Figure 6 Master Analysis:
#   [1] Clean Fig 6A single-cell detection summary of Original 6-Gene Model + markers
#   [2] Fig 6B Longitudinal Diagnosis -> MRD -> Relapse paired shift analysis
#   [3] Single-Cell Deconfounding Audit of all 973 Bulk Hub Genes (integrating Fig 2 + Fig 3
#       + 14-cohort Malignant vs Microenv Pseudobulk Expression)
#   [4] Train Single-Cell-Deconfounded Prognostic Signature (scDeconf-AML) strictly on TCGA
#       and benchmark head-to-head vs Original 6-Gene Model across 6 cohorts (1,324 patients:
#       TCGA train + 5 independent external cohorts BeatAML, GSE12417, GSE37642, GSE6891, GSE71014)
#   [5] BeatAML Multivariable Cox (adjusting for Age, ELN2017/2022, LSC17) + Ex-Vivo Drug AUC
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(survival)
  library(glmnet)
  library(timeROC)
})

# ==============================================================================
# 1. CLEAN FIG 6A TABLE & FIG 6B LONGITUDINAL TRAJECTORY STATS
# ==============================================================================
cat("=== [1] Cleaning Fig 6A & Analyzing Fig 6B Longitudinal Trajectories ===\n")
m6_ov <- fread(file.path(TAB_DIR, "fig6a_model6_overall_detection.csv"))
m6_ov_clean <- m6_ov[!(gene %in% c("CellType_Broad", "Malignancy_Broad"))]
write.csv(m6_ov_clean, file.path(TAB_DIR, "fig6a_model6_overall_detection.csv"), row.names = FALSE)

m6_cs <- fread(file.path(TAB_DIR, "fig6a_model6_and_markers_pancohort_cellstate.csv"))
m6_cs_clean <- m6_cs[!(gene %in% c("CellType_Broad", "Malignancy_Broad"))]
write.csv(m6_cs_clean, file.path(TAB_DIR, "fig6a_model6_and_markers_pancohort_cellstate.csv"), row.names = FALSE)

# P0-4 FIX: Strict longitudinal paired analysis!
# Fix regex to capture Naldini_2023 (D14/D30) and Mumme_2023_AML (End of Induction),
# and evaluate MRD/Post-Tx STRICTLY within genetically confirmed malignant cells (Malignancy_Strict == "Malignant")
# alongside Broad_Malignant for Diagnosis vs Relapse (where blasts dominate).
long_dt <- fread(file.path(TAB_DIR, "fig6b_longitudinal_Dx_MRD_Relapse.csv"))
if (!("filter_mode" %in% colnames(long_dt))) long_dt[, filter_mode := "Broad_Malignant"]
long_dt[, Stage_Group := fifelse(grepl("Diag", Timepoint, ignore.case = TRUE), "Diagnosis",
                         fifelse(grepl("Relap|Refract", Timepoint, ignore.case = TRUE), "Relapse",
                         fifelse(grepl("MRD|Remiss|D14|D15|D21|D30|D105|End of Induction|Post|Follow", Timepoint, ignore.case = TRUE), "MRD_PostTx", "Other")))]

sig_cols_l <- grep("^(SIG_|SPEC_)", colnames(long_dt), value = TRUE)
# Identify the exact 7 patients with paired Strict_Genotyped_Malignant Diagnosis & MRD
strict_lp <- long_dt[filter_mode == "Strict_Genotyped_Malignant" & Stage_Group %in% c("Diagnosis", "MRD_PostTx") & n_cells >= 10L,
                     .(n_cells = sum(n_cells)), by = .(PatientID, Stage_Group)]
strict_mrd_pts <- intersect(strict_lp[Stage_Group == "Diagnosis"]$PatientID,
                            strict_lp[Stage_Group == "MRD_PostTx"]$PatientID)

pair_rows <- list()
eval_modes <- c(unique(long_dt$filter_mode), "Broad_Malignant_Matched7")
for (fmode in eval_modes) {
  src_mode <- if (fmode == "Broad_Malignant_Matched7") "Broad_Malignant" else fmode
  min_c <- if (fmode == "Strict_Genotyped_Malignant") 10L else 20L
  sub_dt <- long_dt[filter_mode == src_mode & Stage_Group %in% c("Diagnosis", "MRD_PostTx", "Relapse") & n_cells >= min_c]
  if (fmode == "Broad_Malignant_Matched7") sub_dt <- sub_dt[PatientID %in% strict_mrd_pts]
  long_pat <- sub_dt[,
                     c(.(n_cells = sum(n_cells), cohort_id = dplyr::first(cohort_id)),
                       lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                     by = .(PatientID, Stage_Group), .SDcols = sig_cols_l]
  cmp_list <- if (fmode == "Broad_Malignant_Matched7") list(c("Diagnosis", "MRD_PostTx")) else list(c("Diagnosis", "Relapse"), c("Diagnosis", "MRD_PostTx"), c("MRD_PostTx", "Relapse"))
  for (cmp in cmp_list) {
    a <- long_pat[Stage_Group == cmp[1]]
    b <- long_pat[Stage_Group == cmp[2]]
    cp <- intersect(a$PatientID, b$PatientID)
    if (length(cp) < 4) next
    a <- a[match(cp, PatientID)]
    b <- b[match(cp, PatientID)]
    for (sg in sig_cols_l) {
      va <- a[[sg]]; vb <- b[[sg]]
      ok <- is.finite(va) & is.finite(vb)
      if (sum(ok) < 4) next
      wt <- tryCatch(wilcox.test(vb[ok], va[ok], paired = TRUE), error = function(e) NULL)
      pair_rows[[length(pair_rows) + 1]] <- data.frame(
        filter_mode = fmode,
        comparison  = paste0(cmp[2], "_vs_", cmp[1]),
        signature   = sg,
        n_patients  = sum(ok),
        mean_base   = round(mean(va[ok]), 5),
        mean_follow = round(mean(vb[ok]), 5),
        median_diff = round(median(vb[ok] - va[ok]), 5),
        fold_change = round(mean(vb[ok]) / max(mean(va[ok]), 1e-6), 3),
        wilcox_p    = if (!is.null(wt)) wt$p.value else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
}
long_stats <- do.call(rbind, pair_rows)
# Adjust BH-FDR within each (filter_mode, comparison) stratum
long_stats <- as.data.table(long_stats)[, fdr := p.adjust(wilcox_p, method = "BH"), by = .(filter_mode, comparison)]
write.csv(long_stats, file.path(TAB_DIR, "fig6b_longitudinal_paired_stats.csv"), row.names = FALSE)
cat("Longitudinal Diagnosis -> MRD / Relapse shifts (nominal p < 0.05, Strict vs Broad):\n")
print(long_stats[wilcox_p < 0.05], row.names = FALSE)

# ==============================================================================
# 2. SINGLE-CELL DECONFOUNDING AUDIT OF ALL 973 BULK HUB GENES
# ==============================================================================
cat("\n=== [2] Auditing All 973 Bulk Hub Genes Against Single-Cell & Fig 2/3 Criteria ===\n")
hub973   <- fread(file.path(DATA_BULK_DIR, "beataml_hub973.csv"))
bulk_all <- fread(file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"))
fig2b    <- fread(file.path(TAB_DIR, "fig2b_module_specificity_variance_decomp.csv"))
fig3_fp  <- file.path(TAB_DIR, "fig3_module_preservation_3tier.csv")
has_fig3 <- file.exists(fig3_fp)
if (!has_fig3) {
  stop("fig3_module_preservation_3tier.csv not yet present! Wait for 05_preservation.R to finish.")
}
fig3 <- fread(fig3_fp)

# Attach symbol_current to hub973
hub_df <- merge(hub973, bulk_all[, .(ensembl_id, symbol_current)], by = "ensembl_id", all.x = TRUE)
hub_df[is.na(symbol_current) | !nzchar(symbol_current), symbol_current := symbol]

# Compute exact pan-cohort Malignant vs Microenv log2(CPM+1) expression for every gene across all 14 cohorts
pb_dir   <- file.path(DATA_PROC_DIR, "pseudobulk")
pb_files <- sort(list.files(pb_dir, pattern = "_pseudobulk\\.rds$", full.names = TRUE))
micro_types <- c("B", "Naive T", "Naïve T", "CD4 Memory T", "CD8 Memory T", "NK", "Plasma Cell", "Stromal")

mal_cpm_list <- list()
mic_cpm_list <- list()
for (f in pb_files) {
  x <- readRDS(f)
  cm <- x$pb_cellstate$counts
  md <- x$pb_cellstate$meta
  is_mal <- md$Malignancy_Broad == "Malignant" & !(md$CellType_Broad %in% micro_types) & md$CellType_Broad != "Unmapped"
  is_mic <- md$Malignancy_Broad == "Normal_AML_BM" & (md$CellType_Broad %in% micro_types)
  if (sum(is_mal) > 0) {
    v_mal <- Matrix::rowSums(cm[, is_mal, drop = FALSE])
    mal_cpm_list[[x$cohort_id]] <- log2(v_mal / max(sum(v_mal), 1) * 1e6 + 1)
  }
  if (sum(is_mic) > 0) {
    v_mic <- Matrix::rowSums(cm[, is_mic, drop = FALSE])
    mic_cpm_list[[x$cohort_id]] <- log2(v_mic / max(sum(v_mic), 1) * 1e6 + 1)
  }
}

# Match each hub gene across cohorts (try symbol_current first, fallback to old symbol)
sc_gene_stats <- rbindlist(lapply(seq_len(nrow(hub_df)), function(i) {
  g_new <- hub_df$symbol_current[i]
  g_old <- hub_df$symbol[i]
  mal_vals <- sapply(mal_cpm_list, function(v) {
    if (g_new %in% names(v)) return(v[[g_new]])
    if (g_old %in% names(v)) return(v[[g_old]])
    NA_real_
  })
  mic_vals <- sapply(mic_cpm_list, function(v) {
    if (g_new %in% names(v)) return(v[[g_new]])
    if (g_old %in% names(v)) return(v[[g_old]])
    NA_real_
  })
  n_det_mal <- sum(!is.na(mal_vals) & mal_vals > 0.1)
  m_mal <- mean(mal_vals, na.rm = TRUE)
  m_mic <- mean(mic_vals, na.rm = TRUE)
  data.table(
    ensembl_id        = hub_df$ensembl_id[i],
    n_cohorts_present = sum(!is.na(mal_vals)),
    n_cohorts_expr    = n_det_mal,
    mean_mal_logcpm   = if (is.finite(m_mal)) round(m_mal, 4) else NA_real_,
    mean_mic_logcpm   = if (is.finite(m_mic)) round(m_mic, 4) else NA_real_,
    log2fc_mal_vs_mic = if (is.finite(m_mal) && is.finite(m_mic)) round(m_mal - m_mic, 4) else NA_real_
  )
}))

hub_audit <- merge(hub_df, sc_gene_stats, by = "ensembl_id", all.x = TRUE)
hub_audit <- merge(hub_audit, fig2b[, .(module, is_top_microenv, top_cellgroup, r2_cellstate_mal, r2_patient_mal)],
                   by.x = "module_color", by.y = "module", all.x = TRUE)
hub_audit <- merge(hub_audit, fig3[, .(module, AllCell_Zsum, Malig_Zsum, Prim_Zsum, kME_spearman_mal, pres_tier_malig)],
                   by.x = "module_color", by.y = "module", all.x = TRUE)

# Flag artifact / microenvironment modules cleanly (P0-5 unified taxonomy: includes white & violet)
micro_or_art_mods <- c("pink", "grey60", "darkgreen", "darkred", "sienna3", "yellowgreen",
                       "white", "violet", "steelblue", "red", "magenta", "royalblue",
                       "darkgrey", "paleturquoise", "darkolivegreen")

# Check availability across all 6 bulk survival cohorts
surv_dir <- file.path(ORIG_ARCHIVE_DIR, "03_COX_km")
cohort_files <- c(
  TCGA     = "tcga2.rda",
  BeatAML  = "beataml.rda",
  GSE12417 = "gse12417.rda",
  GSE37642 = "gse37642.rda",
  GSE6891  = "gse6891.rda",
  GSE71014 = "gse71014.rda"
)

surv_cohorts <- list()
for (cn in names(cohort_files)) {
  e <- new.env()
  objs <- load(file.path(surv_dir, cohort_files[[cn]]), envir = e)
  d <- e[[objs[1]]]
  # Identify time, status, sample ID columns
  t_col <- intersect(c("times", "time"), colnames(d))[1]
  s_col <- intersect(c("status", "event"), colnames(d))[1]
  id_col <- setdiff(colnames(d)[1:3], c(t_col, s_col))
  sample_ids <- if (length(id_col) == 1) as.character(d[[id_col]]) else rownames(d)
  gene_cols <- grep("^ENSG", colnames(d), value = TRUE)
  expr_m <- as.matrix(d[, gene_cols, drop = FALSE])
  storage.mode(expr_m) <- "numeric"
  rownames(expr_m) <- sample_ids
  times_v  <- as.numeric(d[[t_col]])
  status_v <- as.numeric(d[[s_col]])
  # Keep valid positive survival time & non-missing status
  ok <- is.finite(times_v) & times_v > 0 & is.finite(status_v)
  surv_cohorts[[cn]] <- list(
    sample_id = sample_ids[ok],
    times     = times_v[ok],
    status    = status_v[ok],
    expr_raw  = expr_m[ok, , drop = FALSE]
  )
  cat(sprintf("Loaded %-8s: n=%d patients (events=%d), %d ENSG genes\n",
              cn, sum(ok), sum(status_v[ok] == 1), ncol(expr_m)))
}

# Standardize expression per gene (z-score within each cohort, matching Guo et al. 2021)
for (cn in names(surv_cohorts)) {
  em <- surv_cohorts[[cn]]$expr_raw
  # Check if raw counts/RPKM are heavily skewed (max > 50 -> log2(x+1) first? Check distribution!)
  q99 <- quantile(em, 0.99, na.rm = TRUE)
  # Note: tcga2 / beataml / GEO in 03_COX_km/lasso_prepearation.r were scaled directly (scale(data1, T, T))
  # Let's check scale and handle constant columns safely
  em_z <- scale(em, center = TRUE, scale = TRUE)
  # Replace NaN (zero variance genes) with 0
  em_z[!is.finite(em_z)] <- 0
  surv_cohorts[[cn]]$expr_z <- em_z
}

common_ensg_all6 <- Reduce(intersect, lapply(surv_cohorts, function(x) colnames(x$expr_z)))
hub_audit[, in_all6_cohorts := ensembl_id %in% common_ensg_all6]
hub_audit[, pass_sc_deconfound := !(module_color %in% micro_or_art_mods) &
                                  !is.na(Malig_Zsum) & Malig_Zsum >= 10 &
                                  !is.na(n_cohorts_expr) & n_cohorts_expr >= 12 &
                                  !is.na(mean_mal_logcpm) & mean_mal_logcpm >= 1.5 &
                                  !is.na(log2fc_mal_vs_mic) & log2fc_mal_vs_mic >= -0.25 &
                                  in_all6_cohorts]

write.csv(hub_audit, file.path(TAB_DIR, "fig6c_hub973_singlecell_audit.csv"), row.names = FALSE)
cat(sprintf("973 Bulk Hub Audit: %d in all 6 survival cohorts | %d pass strict Single-Cell Deconfounded Malignant-Preserved filter!\n",
            sum(hub_audit$in_all6_cohorts), sum(hub_audit$pass_sc_deconfound)))
cat("Module breakdown of Single-Cell-Deconfounded candidate hubs:\n")
print(sort(table(hub_audit$module_color[hub_audit$pass_sc_deconfound]), decreasing = TRUE))

# ==============================================================================
# 3. TRAIN SINGLE-CELL-DECONFOUNDED SIGNATURE & STRICT ABLATION CONTROLS ON TCGA
#    P1-1 FIX: Head-to-head ablation controls isolate the net gain of single-cell
#    deconfounding from platform availability, gene count, and Elastic-Net stability!
# ==============================================================================
cat("\n=== [3] Training scDeconf-AML + Strict Ablation Controls (Strictly on TCGA) ===\n")
m6_df  <- fread(file.path(DATA_BULK_DIR, "prognostic_model6.csv"))
tcga   <- surv_cohorts$TCGA
y_tcga <- Surv(tcga$times, tcga$status)

train_tcga_en_pipeline <- function(cand_ids, label_str, max_genes = 12L, exact_top_k = NULL, seed = 2026L) {
  uni_rows <- rbindlist(lapply(cand_ids, function(gid) {
    v <- tcga$expr_z[, gid]
    fit <- tryCatch(coxph(y_tcga ~ v), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    s <- summary(fit)$coefficients
    data.table(ensembl_id = gid, hr = s[1, "exp(coef)"], z = s[1, "z"], p = s[1, "Pr(>|z|)"])
  }))
  uni_sig <- uni_rows[p < 0.05]
  cat(sprintf("  [%s] Candidate pool=%d -> TCGA uni-Cox p<0.05: %d genes\n", label_str, length(cand_ids), nrow(uni_sig)))

  X_tr <- tcga$expr_z[, uni_sig$ensembl_id, drop = FALSE]
  set.seed(seed)
  sel_counts <- setNames(integer(ncol(X_tr)), colnames(X_tr))
  coef_sum   <- setNames(numeric(ncol(X_tr)), colnames(X_tr))
  n_rep <- 50L
  for (r in seq_len(n_rep)) {
    cv_fit <- cv.glmnet(X_tr, y_tcga, family = "cox", alpha = 1, nfolds = 10, standardize = FALSE)
    cf <- as.numeric(coef(cv_fit, s = "lambda.min"))
    nz <- which(abs(cf) > 1e-6)
    if (length(nz) > 0) {
      sel_counts[nz] <- sel_counts[nz] + 1L
      coef_sum[nz]   <- coef_sum[nz] + cf[nz]
    }
  }
  stab_df <- data.table(
    ensembl_id = names(sel_counts),
    sel_freq   = sel_counts / n_rep,
    mean_coef  = coef_sum / pmax(sel_counts, 1L)
  )[order(-sel_freq, -abs(mean_coef))]
  stab_df <- merge(stab_df, hub_audit[, .(ensembl_id, symbol, symbol_current, module_color, Malig_Zsum, mean_mal_logcpm, log2fc_mal_vs_mic, top_cellgroup, pass_sc_deconfound)],
                   by = "ensembl_id", all.x = TRUE)[order(-sel_freq, -abs(mean_coef))]

  if (!is.null(exact_top_k)) {
    top_genes <- head(stab_df[sel_freq > 0]$ensembl_id, exact_top_k)
  } else {
    top_genes <- stab_df[sel_freq >= 0.50]$ensembl_id
    if (length(top_genes) < 5) top_genes <- head(stab_df[sel_freq > 0]$ensembl_id, 8)
    if (length(top_genes) > max_genes) top_genes <- head(top_genes, max_genes)
  }

  set.seed(seed)
  cv_final <- cv.glmnet(tcga$expr_z[, top_genes, drop = FALSE], y_tcga, family = "cox", alpha = 0.5, nfolds = 10, standardize = FALSE)
  final_coefs <- as.numeric(coef(cv_final, s = "lambda.min"))
  names(final_coefs) <- top_genes
  final_coefs <- final_coefs[abs(final_coefs) > 1e-6]

  sig_df <- data.table(ensembl_id = names(final_coefs), coef = round(as.numeric(final_coefs), 6))
  sig_df <- merge(sig_df, stab_df[, .(ensembl_id, sel_freq, symbol, symbol_current, module_color, Malig_Zsum, mean_mal_logcpm, log2fc_mal_vs_mic, top_cellgroup, pass_sc_deconfound)],
                  by = "ensembl_id", all.x = TRUE)[order(-abs(coef))]
  list(coefs = setNames(sig_df$coef, sig_df$ensembl_id), sig_df = sig_df, stab_df = stab_df)
}

# Primary model: Single-cell-deconfounded hubs (all 4 single-cell + 6-platform filters)
res_scdeconf  <- train_tcga_en_pipeline(hub_audit$ensembl_id[hub_audit$pass_sc_deconfound], "scDeconf_Refined", max_genes = 12L)
# Ablation 1: Identical 6-platform + TCGA Elastic-Net pipeline WITHOUT single-cell filtering!
res_unfilt    <- train_tcga_en_pipeline(hub_audit$ensembl_id[hub_audit$in_all6_cohorts], "Unfiltered_Bulk973_EN", max_genes = 12L)
# Ablation 2: Matched 6-gene size control (Top-6 scDeconf hubs by TCGA stability/effect, exact 6 vs 6!)
res_sc6       <- train_tcga_en_pipeline(hub_audit$ensembl_id[hub_audit$pass_sc_deconfound], "scDeconf_Top6_EN", exact_top_k = 6L)
# Ablation 3: Rejected/confounded hubs ONLY (in all 6 platforms but FAILED single-cell filter)
res_rejected  <- train_tcga_en_pipeline(hub_audit$ensembl_id[hub_audit$in_all6_cohorts & !hub_audit$pass_sc_deconfound], "Rejected_Confounded_EN", max_genes = 12L)

sc_sig_df <- copy(res_scdeconf$sig_df)
setnames(sc_sig_df, "coef", "scdeconf_coef")
write.csv(sc_sig_df, file.path(TAB_DIR, "fig6c_scdeconf_signature_genes.csv"), row.names = FALSE)
cat(sprintf("\nFinal Single-Cell-Deconfounded Signature (%d genes, locked on TCGA):\n", nrow(sc_sig_df)))
print(sc_sig_df[, .(symbol_current, module_color, Malig_Zsum, mean_mal_logcpm, log2fc_mal_vs_mic, sel_freq, scdeconf_coef)])

cat(sprintf("\nAblation Control 1 (Unfiltered_Bulk973_EN, %d genes; %d failed sc-filter):\n",
            nrow(res_unfilt$sig_df), sum(!res_unfilt$sig_df$pass_sc_deconfound)))
print(res_unfilt$sig_df[, .(symbol_current, module_color, pass_sc_deconfound, log2fc_mal_vs_mic, sel_freq, coef)])

ablation_models <- list(
  Original_6gene_2021    = setNames(m6_df$lasso_coef, m6_df$ensembl_id),
  Unfiltered_Bulk973_EN  = res_unfilt$coefs,
  Rejected_Confounded_EN = res_rejected$coefs,
  scDeconf_Top6_EN       = res_sc6$coefs,
  scDeconf_Refined       = res_scdeconf$coefs
)
saveRDS(list(models = ablation_models,
             scdeconf_df = sc_sig_df,
             unfilt_df   = res_unfilt$sig_df,
             sc6_df      = res_sc6$sig_df,
             rejected_df = res_rejected$sig_df),
        file.path(DATA_PROC_DIR, "fig6c_ablation_models.rds"), compress = TRUE)

# Helper to compute risk score and full survival metrics across a cohort
eval_model_on_cohort <- function(coh_obj, coh_name, coef_vec, model_label) {
  avail <- intersect(names(coef_vec), colnames(coh_obj$expr_z))
  rs <- as.numeric(coh_obj$expr_z[, avail, drop = FALSE] %*% coef_vec[avail])
  rs_z <- as.numeric(scale(rs))
  df <- data.frame(
    sample_id = coh_obj$sample_id,
    times     = coh_obj$times,
    status    = coh_obj$status,
    riskscore = rs,
    risk_z    = rs_z,
    risk_grp  = ifelse(rs >= median(rs, na.rm = TRUE), "High", "Low"),
    stringsAsFactors = FALSE
  )
  # Continuous Cox
  fit_c <- coxph(Surv(times, status) ~ risk_z, data = df)
  sc_c  <- summary(fit_c)
  hr_1sd <- sc_c$coefficients[1, "exp(coef)"]
  p_cont <- sc_c$coefficients[1, "Pr(>|z|)"]
  ci_l   <- sc_c$conf.int[1, "lower .95"]
  ci_u   <- sc_c$conf.int[1, "upper .95"]
  c_idx  <- sc_c$concordance["C"]
  c_se   <- sc_c$concordance["se(C)"]

  # Median-split KM log-rank (strictly unbiased, zero cutpoint optimization!)
  df$risk_grp <- factor(df$risk_grp, levels = c("Low", "High"))
  fit_g <- coxph(Surv(times, status) ~ risk_grp, data = df)
  hr_med <- summary(fit_g)$coefficients[1, "exp(coef)"]
  lr <- survdiff(Surv(times, status) ~ risk_grp, data = df)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)

  # Time-dependent ROC at 1, 3, 5 years
  tr_res <- tryCatch({
    timeROC::timeROC(T = df$times / 365.25, delta = df$status, marker = df$risk_z,
                     cause = 1, times = c(1, 3, 5), iid = FALSE)
  }, error = function(e) NULL)
  auc1 <- if (!is.null(tr_res)) as.numeric(tr_res$AUC[1]) else NA_real_
  auc3 <- if (!is.null(tr_res)) as.numeric(tr_res$AUC[2]) else NA_real_
  auc5 <- if (!is.null(tr_res)) as.numeric(tr_res$AUC[3]) else NA_real_

  list(
    metrics = data.frame(
      cohort       = coh_name,
      role         = if (coh_name == "TCGA") "Training" else "External_Validation",
      model        = model_label,
      n_patients   = nrow(df),
      n_events     = sum(df$status == 1),
      genes_avail  = sprintf("%d/%d", length(avail), length(coef_vec)),
      c_index      = round(as.numeric(c_idx), 4),
      c_se         = round(as.numeric(c_se), 4),
      hr_per_1sd   = round(as.numeric(hr_1sd), 3),
      hr_ci95_lo   = round(as.numeric(ci_l), 3),
      hr_ci95_hi   = round(as.numeric(ci_u), 3),
      cox_p        = as.numeric(p_cont),
      median_hr    = round(as.numeric(hr_med), 3),
      logrank_p    = as.numeric(p_lr),
      auc_1yr      = round(auc1, 4),
      auc_3yr      = round(auc3, 4),
      auc_5yr      = round(auc5, 4),
      stringsAsFactors = FALSE
    ),
    patient_df = df
  )
}

orig6_coefs <- ablation_models$Original_6gene_2021
sc_coefs    <- ablation_models$scDeconf_Refined

bench_rows <- list()
patient_scores <- list()

for (cn in names(surv_cohorts)) {
  ps_cn <- list()
  for (ml in names(ablation_models)) {
    res_m <- eval_model_on_cohort(surv_cohorts[[cn]], cn, ablation_models[[ml]], ml)
    bench_rows[[length(bench_rows) + 1]] <- res_m$metrics
    if (ml == "Original_6gene_2021") ps_cn$orig     <- res_m$patient_df
    if (ml == "scDeconf_Refined")    ps_cn$scdeconf <- res_m$patient_df
    ps_cn[[ml]] <- res_m$patient_df
  }
  patient_scores[[cn]] <- ps_cn
}

bench_df <- do.call(rbind, bench_rows)

# Compute External-Validation Inverse-Variance Meta-Analyzed C-index & HR across:
#   - META_5_EXTERNAL (all 5 external cohorts, n=1,181)
#   - META_4_GEO_ONLY (4 BeatAML-1.0-free GEO cohorts, n=776)
#   - META_3_GEO_EXCL_12417 (3 fully independent GEO cohorts excl. GSE12417, n=697)
meta_strata <- list(
  META_5_EXTERNAL       = c("BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014"),
  META_4_GEO_ONLY       = c("GSE12417", "GSE37642", "GSE6891", "GSE71014"),
  META_3_GEO_EXCL_12417 = c("GSE37642", "GSE6891", "GSE71014")
)
for (m_nm in names(meta_strata)) {
  for (ml in names(ablation_models)) {
    sub <- bench_df[bench_df$model == ml & bench_df$cohort %in% meta_strata[[m_nm]], ]
    w   <- 1 / (sub$c_se^2)
    meta_c <- sum(w * sub$c_index) / sum(w)
    meta_se <- sqrt(1 / sum(w))
    log_hr <- log(sub$hr_per_1sd)
    se_lhr <- (log(sub$hr_ci95_hi) - log(sub$hr_ci95_lo)) / (2 * 1.96)
    w_hr   <- 1 / (se_lhr^2)
    meta_lhr <- sum(w_hr * log_hr) / sum(w_hr)
    meta_lhr_se <- sqrt(1 / sum(w_hr))
    meta_p <- 2 * pnorm(-abs(meta_lhr / meta_lhr_se))
    n_g_ml <- length(ablation_models[[ml]])
    bench_df <- rbind(bench_df, data.frame(
      cohort = m_nm, role = "Meta_External", model = ml,
      n_patients = sum(sub$n_patients), n_events = sum(sub$n_events),
      genes_avail = if (ml == "Original_6gene_2021") "5-6/6" else sprintf("%d/%d", n_g_ml, n_g_ml),
      c_index = round(meta_c, 4), c_se = round(meta_se, 4),
      hr_per_1sd = round(exp(meta_lhr), 3),
      hr_ci95_lo = round(exp(meta_lhr - 1.96 * meta_lhr_se), 3),
      hr_ci95_hi = round(exp(meta_lhr + 1.96 * meta_lhr_se), 3),
      cox_p = meta_p,
      median_hr = round(mean(sub$median_hr), 3),
      logrank_p = NA_real_,
      auc_1yr = round(mean(sub$auc_1yr, na.rm = TRUE), 4),
      auc_3yr = round(mean(sub$auc_3yr, na.rm = TRUE), 4),
      auc_5yr = round(mean(sub$auc_5yr, na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    ))
  }
}

write.csv(bench_df, file.path(TAB_DIR, "fig6c_multicohort_survival_benchmark.csv"), row.names = FALSE)

# 2,000-Replicate Cohort-Stratified Paired Patient-Level Bootstrap Delta C-Index
cat("\n=== [3B] 2,000-Replicate Paired Patient-Level Bootstrap Delta C-Index ===\n")
set.seed(2026)
N_BOOT <- 2000L
boot_pairs <- list(
  c("scDeconf_Refined", "Unfiltered_Bulk973_EN"),
  c("scDeconf_Refined", "Original_6gene_2021"),
  c("scDeconf_Refined", "Rejected_Confounded_EN"),
  c("scDeconf_Top6_EN", "Original_6gene_2021"),
  c("scDeconf_Top6_EN", "Unfiltered_Bulk973_EN"),
  c("Unfiltered_Bulk973_EN", "Rejected_Confounded_EN")
)
boot_strata <- c(meta_strata, setNames(as.list(c("BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014")),
                                       c("BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014")))

calc_c_pair <- function(df_a, df_b, idx) {
  ca <- survival::concordance(Surv(df_a$times[idx], df_a$status[idx]) ~ I(-df_a$score_z[idx]))$concordance
  cb <- survival::concordance(Surv(df_b$times[idx], df_b$status[idx]) ~ I(-df_b$score_z[idx]))$concordance
  c(ca, cb)
}

# Pre-draw stratified bootstrap indices per cohort (paired across all models)
coh_boot_idx <- lapply(c("BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014"), function(cn) {
  n_c <- nrow(patient_scores[[cn]]$scDeconf_Refined)
  replicate(N_BOOT, sample.int(n_c, n_c, replace = TRUE), simplify = FALSE)
})
names(coh_boot_idx) <- c("BeatAML", "GSE12417", "GSE37642", "GSE6891", "GSE71014")

boot_rows <- list()
for (st_nm in names(boot_strata)) {
  c_vec <- boot_strata[[st_nm]]
  n_tot <- sum(sapply(c_vec, function(cn) nrow(patient_scores[[cn]]$scDeconf_Refined)))
  for (pr in boot_pairs) {
    mA <- pr[1]; mB <- pr[2]
    # Point estimates using inverse-variance weights (matching bench_df)
    subA <- bench_df[bench_df$cohort == st_nm & bench_df$model == mA, ]
    subB <- bench_df[bench_df$cohort == st_nm & bench_df$model == mB, ]
    cA_pt <- subA$c_index[1]; cB_pt <- subB$c_index[1]
    d_pt  <- cA_pt - cB_pt
    wA <- 1 / (bench_df[bench_df$cohort %in% c_vec & bench_df$model == mA, ]$c_se^2)
    wB <- 1 / (bench_df[bench_df$cohort %in% c_vec & bench_df$model == mB, ]$c_se^2)
    names(wA) <- bench_df[bench_df$cohort %in% c_vec & bench_df$model == mA, ]$cohort
    names(wB) <- bench_df[bench_df$cohort %in% c_vec & bench_df$model == mB, ]$cohort
    d_boot <- numeric(N_BOOT)
    for (b in seq_len(N_BOOT)) {
      cA_b <- numeric(length(c_vec)); cB_b <- numeric(length(c_vec))
      for (k in seq_along(c_vec)) {
        cn <- c_vec[k]
        cc <- calc_c_pair(patient_scores[[cn]][[mA]], patient_scores[[cn]][[mB]], coh_boot_idx[[cn]][[b]])
        cA_b[k] <- cc[1]; cB_b[k] <- cc[2]
      }
      d_boot[b] <- sum(wA[c_vec] * cA_b) / sum(wA[c_vec]) - sum(wB[c_vec] * cB_b) / sum(wB[c_vec])
    }
    se_b <- sd(d_boot, na.rm = TRUE)
    ci_b <- as.numeric(quantile(d_boot, probs = c(0.025, 0.975), na.rm = TRUE))
    p_b  <- 2 * min((sum(d_boot <= 0, na.rm = TRUE) + 1) / (N_BOOT + 1),
                    (sum(d_boot >= 0, na.rm = TRUE) + 1) / (N_BOOT + 1))
    p_n  <- 2 * pnorm(-abs(d_pt / se_b))
    boot_rows[[length(boot_rows) + 1]] <- data.frame(
      stratum = st_nm, n_patients = n_tot, model_A = mA, model_B = mB,
      c_index_A = round(cA_pt, 4), c_index_B = round(cB_pt, 4),
      delta_C = round(d_pt, 4), boot_ci95_lo = round(ci_b[1], 4), boot_ci95_hi = round(ci_b[2], 4),
      boot_se = round(se_b, 4), boot_p_2sided = signif(min(p_b, 1), 4),
      norm_p_2sided = signif(p_n, 4), n_boot = N_BOOT, stringsAsFactors = FALSE
    )
  }
}
boot_df <- do.call(rbind, boot_rows)
write.csv(boot_df, file.path(TAB_DIR, "fig6c_paired_bootstrap_deltaC.csv"), row.names = FALSE)

cat("\nHead-to-Head Multi-Cohort + Ablation Survival Benchmark (1,316 AML Patients):\n")
print(bench_df[bench_df$cohort %in% c("META_5_EXTERNAL", "META_4_GEO_ONLY"),
               c("cohort", "model", "n_patients", "genes_avail", "c_index", "hr_per_1sd", "cox_p", "auc_1yr", "auc_3yr")],
      row.names = FALSE)

# ==============================================================================
# 4. BEATAML MULTIVARIABLE COX (ELN2017 + AGE + LSC17) & EX-VIVO DRUG AUC
# ==============================================================================
cat("\n=== [4] BeatAML Multivariable Cox & Ex-Vivo Drug Sensitivity Benchmark ===\n")
beat_clin <- fread(file.path(DATA_META_DIR, "BEAT_Clinical_anno.csv"))
beat_drug <- fread(file.path(DATA_META_DIR, "BEAT_AML_DrugResponses.csv"))

beat_sc   <- patient_scores$BeatAML$scdeconf
beat_orig <- patient_scores$BeatAML$orig
beat_m <- data.frame(
  Sample     = beat_sc$sample_id,
  times      = beat_sc$times,
  status     = beat_sc$status,
  scDeconf_z = beat_sc$risk_z,
  Orig6_z    = beat_orig$risk_z[match(beat_sc$sample_id, beat_orig$sample_id)],
  stringsAsFactors = FALSE
)
beat_m <- merge(beat_m, beat_clin[, .(Sample, ageAtDiagnosis, ELN2017, LSC17_Score, NPM1, `FLT3-ITD`, TP53, isDenovo)],
                by = "Sample", all.x = TRUE)
beat_m$Age <- suppressWarnings(as.numeric(beat_m$ageAtDiagnosis))
beat_m$LSC17_z <- as.numeric(scale(suppressWarnings(as.numeric(beat_m$LSC17_Score))))
beat_m$ELN_Adverse <- ifelse(beat_m$ELN2017 == "Adverse", 1L,
                      ifelse(beat_m$ELN2017 %in% c("Favorable", "Intermediate", "FavorableOrIntermediate", "IntermediateOrAdverse"), 0L, NA_integer_))
beat_m$ELN_3grp <- factor(ifelse(beat_m$ELN2017 == "Favorable", "Favorable",
                          ifelse(beat_m$ELN2017 == "Adverse", "Adverse",
                          ifelse(beat_m$ELN2017 %in% c("Intermediate", "FavorableOrIntermediate", "IntermediateOrAdverse"), "Intermediate", NA_character_))),
                          levels = c("Favorable", "Intermediate", "Adverse"))

mv_sub <- beat_m[complete.cases(beat_m[, c("times", "status", "scDeconf_z", "Orig6_z", "Age", "ELN_3grp", "LSC17_z")]), ]
cat(sprintf("BeatAML Multivariable Cox cohort (complete Age + ELN + LSC17): n=%d (events=%d)\n",
            nrow(mv_sub), sum(mv_sub$status == 1)))

extract_cox_df <- function(fit, model_nm) {
  s <- summary(fit)
  data.frame(
    model_spec = model_nm,
    term       = rownames(s$coefficients),
    hr         = round(s$coefficients[, "exp(coef)"], 3),
    ci95_lo    = round(s$conf.int[, "lower .95"], 3),
    ci95_hi    = round(s$conf.int[, "upper .95"], 3),
    z          = round(s$coefficients[, "z"], 3),
    p_val      = s$coefficients[, "Pr(>|z|)"],
    c_index    = round(s$concordance["C"], 4),
    n          = fit$n,
    stringsAsFactors = FALSE
  )
}

mv_res <- rbind(
  extract_cox_df(coxph(Surv(times, status) ~ scDeconf_z + Age + ELN_3grp, data = mv_sub), "scDeconf + Age + ELN"),
  extract_cox_df(coxph(Surv(times, status) ~ Orig6_z + Age + ELN_3grp, data = mv_sub),    "Orig6 + Age + ELN"),
  extract_cox_df(coxph(Surv(times, status) ~ scDeconf_z + Orig6_z + Age + ELN_3grp, data = mv_sub), "HeadToHead: scDeconf + Orig6 + Age + ELN"),
  extract_cox_df(coxph(Surv(times, status) ~ scDeconf_z + LSC17_z + Age + ELN_3grp, data = mv_sub), "scDeconf + LSC17 + Age + ELN")
)
write.csv(mv_res, file.path(TAB_DIR, "fig6c_beataml_multivariable_cox.csv"), row.names = FALSE)
print(mv_res, row.names = FALSE)

# Ex-vivo Drug Sensitivity Associations (scDeconf_z, Orig6_z, LSC17_z, + Key BeatAML Bulk MEs)
bulk_ref <- readRDS(file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"))
me_df    <- as.data.frame(bulk_ref$MEs)
me_df$Sample <- rownames(me_df)
sig_feat <- merge(beat_m[, c("Sample", "scDeconf_z", "Orig6_z", "LSC17_z")],
                  me_df[, intersect(c("Sample", "MElightyellow", "MEsaddlebrown", "MEblack", "MEdarkmagenta",
                                      "MEcyan", "MEblue", "MEpurple", "MElightcyan", "MEgreen", "MEpink", "MEgrey60"),
                                    colnames(me_df)), drop = FALSE],
                  by = "Sample", all = TRUE)

# Aggregate BeatAML drug AUC per Sample x inhibitor
drug_col <- intersect(c("inhibitor", "drug", "Drug"), colnames(beat_drug))[1]
smp_col  <- intersect(c("lab_id", "Sample", "sample_id"), colnames(beat_drug))[1]
auc_col  <- intersect(c("auc", "AUC"), colnames(beat_drug))[1]
drug_agg <- beat_drug[, .(auc = mean(as.numeric(get(auc_col)), na.rm = TRUE)),
                      by = .(Sample = as.character(get(smp_col)), inhibitor = as.character(get(drug_col)))]
drug_agg <- drug_agg[is.finite(auc)]

feat_cols <- setdiff(colnames(sig_feat), "Sample")
drug_rows <- list()
for (dr in unique(drug_agg$inhibitor)) {
  sub_d <- drug_agg[inhibitor == dr]
  m_d   <- merge(sub_d, sig_feat, by = "Sample")
  if (nrow(m_d) < 30) next
  for (fc in feat_cols) {
    v <- m_d[[fc]]
    ok <- is.finite(v) & is.finite(m_d$auc)
    if (sum(ok) < 30) next
    ct <- suppressWarnings(cor.test(v[ok], m_d$auc[ok], method = "spearman", exact = FALSE))
    drug_rows[[length(drug_rows) + 1]] <- data.frame(
      feature   = fc,
      inhibitor = dr,
      n_samples = sum(ok),
      rho       = round(as.numeric(ct$estimate), 4),
      p_val     = ct$p.value,
      direction = ifelse(ct$estimate < 0, "Sensitive", "Resistant"),
      stringsAsFactors = FALSE
    )
  }
}
drug_res <- do.call(rbind, drug_rows)
drug_res$fdr <- p.adjust(drug_res$p_val, method = "BH")
drug_res <- drug_res[order(drug_res$p_val), ]
write.csv(drug_res, file.path(TAB_DIR, "fig6d_signature_and_module_drug_auc.csv"), row.names = FALSE)

cat("\nTop Drug Sensitivity/Resistance Hits for scDeconf_z & Orig6_z:\n")
print(head(drug_res[drug_res$feature == "scDeconf_z", ], 12), row.names = FALSE)
cat("\nKey AML Clinical Drugs (Venetoclax, Trametinib, Panobinostat, Palbociclib, YM-155, Sorafenib, Quizartinib):\n")
key_drugs <- c("Venetoclax", "Trametinib (GSK1120212)", "Panobinostat", "Palbociclib", "YM-155", "Sorafenib", "Quizartinib (AC220)")
print(drug_res[drug_res$feature %in% c("scDeconf_z", "Orig6_z", "MElightyellow", "MEsaddlebrown", "MEblack", "MEblue", "MEpurple") &
               grepl("Venetoclax|Trametinib|Panobinostat|Palbociclib|YM-155|Sorafenib|Quizartinib", drug_res$inhibitor, ignore.case = TRUE) &
               drug_res$fdr < 0.10, ], row.names = FALSE)

saveRDS(list(
  patient_scores = patient_scores,
  sc_sig_df      = sc_sig_df,
  bench_df       = bench_df,
  boot_df        = boot_df,
  beat_mv_df     = mv_sub
), file.path(DATA_PROC_DIR, "fig6_survival_objects.rds"), compress = TRUE)

cat("\nDONE: 06c_fig6_survival_and_refinement.R completed cleanly.\n")
