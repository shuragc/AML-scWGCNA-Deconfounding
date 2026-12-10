# ==============================================================================
# 08_reviewer_proofing_and_beataml2.R
# Reviewer-Proofing Robustness, MSigDB 2025.1 Enrichment, Single-Cell 11-Gene
# Profile, and Prospective BeatAML 2.0 (Waves 3+4) Survival & Drug Validation
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(lme4)
  library(lmerTest)
  library(openxlsx)
  library(survival)
  library(timeROC)
})

# ==============================================================================
# 1. ADULT-ONLY & LEAVE-ONE-COHORT-OUT (LOCO) DECONFOUNDING ROBUSTNESS (FIG S1)
# ==============================================================================
cat("=== [1] Adult-Only & Leave-One-Cohort-Out (LOCO) Deconfounding Robustness ===\n")
pb_dir   <- file.path(DATA_PROC_DIR, "pseudobulk")
pb_files <- sort(list.files(pb_dir, pattern = "_pseudobulk\\.rds$", full.names = TRUE))
pat_geno <- fread(file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"))

cs_list <- list()
for (f in pb_files) {
  x <- readRDS(f)
  df <- merge(x$pb_cellstate$meta, x$pb_cellstate$ucell_mean, by = "group_id", all.x = TRUE)
  df$cohort_id <- x$cohort_id
  cs_list[[x$cohort_id]] <- df
}
pb_cs <- rbindlist(cs_list, fill = TRUE)
# P0-1 FIX: Build untruncated SPEC_TP53_hub352_composite identical to 04_deconfound_lmm.R
if (all(c("SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down") %in% colnames(pb_cs))) {
  pb_cs[, SPEC_TP53_hub352_composite := as.numeric(scale(SPEC_TP53_hub352_up)) - as.numeric(scale(SPEC_TP53_hub352_down))]
}
micro_types <- c("B", "Naive T", "Naïve T", "CD4 Memory T", "CD8 Memory T", "NK", "Plasma Cell", "Stromal")
pb_cs[, Compartment := fifelse(Malignancy_Broad == "Healthy_Control", "Healthy_BM",
                       fifelse(Malignancy_Broad == "Normal_AML_BM",   "AML_Microenv",
                       fifelse(Malignancy_Broad == "Malignant",       "AML_Malignant", "Other")))]

dx_all <- pb_cs[grepl("Diagnosis", Timepoint, ignore.case = TRUE) &
                !grepl("^Healthy$", Diagnosis, ignore.case = TRUE) &
                CellType_Broad != "Unmapped" & n_cells >= 10]
dx_all <- merge(dx_all, pat_geno[, .(custombatch, AgeGroup_s7 = AgeGroup, Diagnosis_s7 = Diagnosis,
                                     NPM1, FLT3_ITD, RUNX1, TP53,
                                     AML_MR_ELN2022, Complex_Karyotype, del5_5q, del7_7q, del17_17p,
                                     RUNX1_RUNX1T1, CBFB_MYH11, KMT2A_r)],
                by.x = "SampleID_Unique", by.y = "custombatch", all = FALSE)

# Helper to run the exact 3-model contrast on any subset of dx_all
run_3model_pair <- function(dt_sub, tr, sc) {
  sub_all <- dt_sub[!is.na(get(tr))]
  # Patient-level simulated bulk (all cells)
  pat_bulk <- sub_all[, .(y = weighted.mean(get(sc), w = n_cells, na.rm = TRUE),
                          tr_v = dplyr::first(get(tr)),
                          coh = dplyr::first(cohort_id)), by = SampleID_Unique]
  pat_bulk <- pat_bulk[is.finite(y)]
  if (sum(pat_bulk$tr_v == 1) < 4 || sum(pat_bulk$tr_v == 0) < 10) return(NULL)
  sd_ref <- sd(pat_bulk$y, na.rm = TRUE)
  if (!is.finite(sd_ref) || sd_ref < 1e-8) return(NULL)
  pat_bulk[, y_z := (y - mean(y)) / sd_ref]

  # Patient-level malignant-only
  sub_mal <- sub_all[Compartment == "AML_Malignant" & !(CellType_Broad %in% micro_types)]
  pat_mal <- sub_mal[, .(y = weighted.mean(get(sc), w = n_cells, na.rm = TRUE),
                         tr_v = dplyr::first(get(tr)),
                         coh = dplyr::first(cohort_id)), by = SampleID_Unique]
  pat_mal <- pat_mal[is.finite(y)]
  if (sum(pat_mal$tr_v == 1) < 4 || sum(pat_mal$tr_v == 0) < 10) return(NULL)
  pat_mal[, y_z := (y - mean(pat_bulk$y)) / sd_ref]

  sub_mal[, y_z := (get(sc) - mean(pat_bulk$y)) / sd_ref]
  sub_mal[, tr_v := get(tr)]
  sub_mal[, w_log := log1p(n_cells)]

  f_b <- tryCatch(lm(y_z ~ tr_v + coh, data = pat_bulk), error = function(e) NULL)
  f_m <- tryCatch(lm(y_z ~ tr_v + coh, data = pat_mal),  error = function(e) NULL)
  f_l <- tryCatch(suppressWarnings(suppressMessages(
    lmer(y_z ~ tr_v + CellType_Broad + cohort_id + (1 | SampleID_Unique),
         data = sub_mal, weights = w_log, REML = TRUE)
  )), error = function(e) NULL)

  get_cf <- function(fit) {
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    sm <- summary(fit)$coefficients
    if (!("tr_v" %in% rownames(sm))) return(c(NA_real_, NA_real_))
    c(as.numeric(sm["tr_v", 1]), as.numeric(sm["tr_v", ncol(sm)]))
  }
  cb <- get_cf(f_b); cm <- get_cf(f_m); cl <- get_cf(f_l)
  data.frame(
    trait = tr, signature = sc, module = sub("^SIG_", "", sc),
    n_pos = sum(pat_mal$tr_v == 1), n_neg = sum(pat_mal$tr_v == 0),
    bulk_beta = round(cb[1], 4), bulk_p = cb[2],
    malig_beta = round(cm[1], 4), malig_p = cm[2],
    lmm_beta = round(cl[1], 4), lmm_p = cl[2],
    stringsAsFactors = FALSE
  )
}

hallmark_pairs <- list(
  c("NPM1", "SIG_lightyellow"),
  c("NPM1", "SIG_saddlebrown"),
  c("NPM1", "SIG_cyan"),
  c("RUNX1", "SIG_saddlebrown"),
  c("AML_MR_ELN2022", "SIG_saddlebrown"),
  c("Complex_Karyotype", "SIG_darkmagenta"),
  c("Complex_Karyotype", "SIG_darkgreen"),
  c("del17_17p", "SPEC_TP53_hub352_composite"),
  c("TP53", "SPEC_TP53_hub352_composite"),
  c("TP53", "SPEC_TP53_hub352_up"),
  c("TP53", "SPEC_TP53_hub352_down"),
  c("TP53", "SIG_black"),
  c("TP53", "SIG_grey60"),
  c("del5_5q", "SIG_lightcyan"),
  c("RUNX1_RUNX1T1", "SIG_blue")
)

# 1A. Adult-only sensitivity analysis
dx_adult <- dx_all[AgeGroup_s7 == "Adult"]
adult_res <- do.call(rbind, lapply(hallmark_pairs, function(p) run_3model_pair(dx_adult, p[1], p[2])))
adult_res$subset <- "Adult_Only"
write.csv(adult_res, file.path(TAB_DIR, "figS1_adult_only_deconfounding.csv"), row.names = FALSE)
cat("Adult-Only Deconfounding Sensitivity Results:\n")
print(adult_res[, c("trait", "module", "n_pos", "bulk_beta", "malig_beta", "lmm_beta", "lmm_p")], row.names = FALSE)

# 1C. Exclude-MPAL (n=170) & Strict Pure-AML-Only (n=165) Sensitivity Analysis vs Full Diagnosis (n=178)
dx_nompal  <- dx_all[!grepl("MPAL", Diagnosis_s7, ignore.case = TRUE)]
dx_pureaml <- dx_all[!grepl("MPAL|AEL|AMKL", Diagnosis_s7, ignore.case = TRUE)]
mpal_sens <- rbind(
  transform(do.call(rbind, lapply(hallmark_pairs, function(p) run_3model_pair(dx_all,     p[1], p[2]))), subset = "Full_Diagnosis_n178"),
  transform(do.call(rbind, lapply(hallmark_pairs, function(p) run_3model_pair(dx_nompal,  p[1], p[2]))), subset = "Exclude_MPAL_n170"),
  transform(do.call(rbind, lapply(hallmark_pairs, function(p) run_3model_pair(dx_pureaml, p[1], p[2]))), subset = "Pure_AML_Only_n165")
)
write.csv(mpal_sens, file.path(TAB_DIR, "figS1_exclude_mpal_sensitivity.csv"), row.names = FALSE)
cat("Saved Exclude-MPAL & Pure-AML sensitivity table:", nrow(mpal_sens), "rows\n")

# 1B. Leave-One-Cohort-Out (LOCO) sensitivity for top 6 key pairs (using untruncated TP53 composite!)
loco_pairs <- list(
  c("NPM1", "SIG_lightyellow"),
  c("NPM1", "SIG_saddlebrown"),
  c("RUNX1", "SIG_saddlebrown"),
  c("Complex_Karyotype", "SIG_darkmagenta"),
  c("TP53", "SPEC_TP53_hub352_composite"),
  c("del17_17p", "SPEC_TP53_hub352_composite"),
  c("TP53", "SIG_grey60")
)
cohs_dx <- unique(dx_all$cohort_id)
loco_rows <- list()
for (drop_c in cohs_dx) {
  sub_loco <- dx_all[cohort_id != drop_c]
  for (p in loco_pairs) {
    r <- run_3model_pair(sub_loco, p[1], p[2])
    if (!is.null(r)) {
      r$dropped_cohort <- drop_c
      loco_rows[[length(loco_rows) + 1]] <- r
    }
  }
}
loco_df <- do.call(rbind, loco_rows)
write.csv(loco_df, file.path(TAB_DIR, "figS1_loco_sensitivity.csv"), row.names = FALSE)
cat("\nLOCO Sensitivity Summary (min/max LMM beta across all dropped cohorts):\n")
loco_sum <- as.data.table(loco_df)[, .(
  n_runs = .N,
  lmm_beta_min = round(min(lmm_beta, na.rm = TRUE), 3),
  lmm_beta_med = round(median(lmm_beta, na.rm = TRUE), 3),
  lmm_beta_max = round(max(lmm_beta, na.rm = TRUE), 3),
  pct_p_lt_05  = round(100 * mean(lmm_p < 0.05, na.rm = TRUE), 1)
), by = .(trait, module)]
print(loco_sum)

# ==============================================================================
# 2. MSigDB 2025.1 HALLMARK & REACTOME ENRICHMENT (DE NOVO LSC & BULK MODULES)
# ==============================================================================
cat("\n=== [2] MSigDB 2025.1 Hallmark & Reactome Enrichment (De Novo LSC + Bulk) ===\n")
read_gmt <- function(fp) {
  lines <- readLines(fp, warn = FALSE)
  res <- lapply(lines, function(ln) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) return(NULL)
    parts[-(1:2)]
  })
  names(res) <- sapply(lines, function(ln) strsplit(ln, "\t", fixed = TRUE)[[1]][1])
  res[!sapply(res, is.null)]
}

msig_dir <- MSIGDB_DIR
gmt_hall <- read_gmt(file.path(msig_dir, "h.all.v2025.1.Hs.symbols.gmt"))
gmt_reac <- read_gmt(file.path(msig_dir, "c2.cp.reactome.v2025.1.Hs.symbols.gmt"))
cat(sprintf("Loaded MSigDB 2025.1: %d Hallmark sets + %d Reactome pathways\n", length(gmt_hall), length(gmt_reac)))

run_ora <- function(gene_sets_by_mod, universe, gmt_list, db_label, min_ov = 3L) {
  universe <- unique(universe)
  N_univ <- length(universe)
  # Intersect each pathway with universe once
  gmt_u <- lapply(gmt_list, function(g) intersect(g, universe))
  gmt_u <- gmt_u[sapply(gmt_u, length) >= 10 & sapply(gmt_u, length) <= 500]
  rows <- list()
  for (mn in names(gene_sets_by_mod)) {
    mg <- intersect(unique(gene_sets_by_mod[[mn]]), universe)
    K <- length(mg)
    if (K < 10) next
    p_rows <- lapply(names(gmt_u), function(pw) {
      pg <- gmt_u[[pw]]
      ov <- intersect(mg, pg)
      q <- length(ov)
      if (q < min_ov) return(NULL)
      m <- length(pg)
      pval <- phyper(q - 1, m, N_univ - m, K, lower.tail = FALSE)
      exp_n <- K * m / N_univ
      data.frame(
        module = mn, database = db_label, pathway = pw,
        module_size = K, pathway_size = m, overlap = q,
        fold_enrichment = round(q / max(exp_n, 1e-6), 2),
        p_val = pval,
        overlap_genes = paste(head(ov, 10), collapse = ", "),
        stringsAsFactors = FALSE
      )
    })
    p_rows <- p_rows[!sapply(p_rows, is.null)]
    if (length(p_rows) > 0) {
      df_m <- do.call(rbind, p_rows)
      df_m$fdr <- p.adjust(df_m$p_val, method = "BH")
      rows[[mn]] <- df_m[order(df_m$p_val), ]
    }
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}

# 2A. De Novo LSC modules enrichment
lsc_genes <- fread(file.path(TAB_DIR, "fig5a_denovo_LSC_modules_genes.csv"))
lsc_univ  <- unique(lsc_genes$gene)
lsc_sets  <- split(lsc_genes[lsc_module != "grey"]$gene, lsc_genes[lsc_module != "grey"]$lsc_module)
lsc_ora <- rbind(
  run_ora(lsc_sets, lsc_univ, gmt_hall, "Hallmark", min_ov = 2L),
  run_ora(lsc_sets, lsc_univ, gmt_reac, "Reactome", min_ov = 3L)
)
write.csv(lsc_ora, file.path(TAB_DIR, "figS3_denovo_LSC_msigdb_enrichment.csv"), row.names = FALSE)

# 2A-bis. LSC_salmon subset MSigDB v2025.1 ORA (verifying OXPHOS vanishes after removing chr7 & chr5q cis genes)
sal_loc_fp <- file.path(TAB_DIR, "fig5a_LSC_salmon_gene_loci.csv")
if (file.exists(sal_loc_fp)) {
  sal_loc <- fread(sal_loc_fp)
  sal_ora_sets <- list(
    LSC_salmon_Full_55      = sal_loc$gene,
    LSC_salmon_Excl_chr7q_27 = sal_loc[is.na(arm) | arm != "chr7q"]$gene,
    LSC_salmon_Excl_all_chr7_9 = sal_loc[is.na(CHR) | as.character(CHR) != "7"]$gene,
    LSC_salmon_Excl_chr7_5q_7  = sal_loc[(is.na(CHR) | as.character(CHR) != "7") & (is.na(arm) | arm != "chr5q")]$gene
  )
  sal_nonchr7_ora <- rbind(
    run_ora(sal_ora_sets, lsc_univ, gmt_hall, "Hallmark", min_ov = 2L),
    run_ora(sal_ora_sets, lsc_univ, gmt_reac, "Reactome", min_ov = 2L)
  )
  write.csv(sal_nonchr7_ora, file.path(TAB_DIR, "figS3_LSC_salmon_nonchr7_msigdb.csv"), row.names = FALSE)
}

cat("Top MSigDB Enrichments for Novel NPM1-LSC Modules & Recovered LSC Modules:\n")
for (lm in c("magenta", "tan", "yellow", "green", "lightgreen", "grey60", "salmon", "black")) {
  sub <- lsc_ora[lsc_ora$module == lm & lsc_ora$fdr < 0.15, ]
  if (nrow(sub) > 0) {
    top3 <- head(sub[order(sub$p_val), ], 3)
    cat(sprintf("  LSC_%-10s: %s\n", lm,
                paste(sprintf("%s (FE=%.1f, FDR=%.2e)", sub("^(HALLMARK|REACTOME)_", "", top3$pathway), top3$fold_enrichment, top3$fdr), collapse = " | ")))
  } else {
    sub2 <- head(lsc_ora[lsc_ora$module == lm, ], 2)
    if (nrow(sub2) > 0) {
      cat(sprintf("  LSC_%-10s: %s (nominal)\n", lm,
                  paste(sprintf("%s (FE=%.1f, p=%.3f)", sub("^(HALLMARK|REACTOME)_", "", sub2$pathway), sub2$fold_enrichment, sub2$p_val), collapse = " | ")))
    }
  }
}

# 2B. Key Preserved Bulk Modules enrichment
bulk_all <- fread(file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"))
key_bk <- c("lightyellow", "saddlebrown", "black", "darkmagenta", "purple", "blue", "cyan", "green", "lightcyan", "darkturquoise", "brown", "tan")
bk_sets <- split(bulk_all[module_color %in% key_bk]$symbol_current, bulk_all[module_color %in% key_bk]$module_color)
bk_ora <- rbind(
  run_ora(bk_sets, unique(bulk_all$symbol_current), gmt_hall, "Hallmark", min_ov = 3L),
  run_ora(bk_sets, unique(bulk_all$symbol_current), gmt_reac, "Reactome", min_ov = 4L)
)
write.csv(bk_ora, file.path(TAB_DIR, "figS3_bulk_modules_msigdb_enrichment.csv"), row.names = FALSE)

# ==============================================================================
# 3. SINGLE-CELL 24-STATE PROFILE OF ALL 11 scDeconf-AML GENES (FIG S4)
# ==============================================================================
cat("\n=== [3] Extracting 24-State Single-Cell Profile of All 11 scDeconf-AML Genes ===\n")
sc11 <- fread(file.path(TAB_DIR, "fig6c_scdeconf_signature_genes.csv"))
m6   <- fread(file.path(DATA_BULK_DIR, "prognostic_model6.csv"))
target_genes <- unique(c(sc11$symbol_current, sc11$symbol, m6$symbol, "KIAA0125", "FAM30A"))

# Aggregate raw counts across all 14 cohorts per Clean_CellGroup
cg_counts_list <- list()
cg_cells_list  <- list()
for (f in pb_files) {
  x <- readRDS(f)
  cm <- x$pb_cellstate$counts
  md <- as.data.table(x$pb_cellstate$meta)
  md[, Compartment := fifelse(Malignancy_Broad == "Healthy_Control", "Healthy_BM",
                      fifelse(Malignancy_Broad == "Normal_AML_BM",   "AML_Microenv",
                      fifelse(Malignancy_Broad == "Malignant",       "AML_Malignant", "Other")))]
  md[, Clean_CellGroup := fifelse(Compartment == "AML_Microenv" & CellType_Broad %in% micro_types,
                                  paste0("Microenv: ", CellType_Broad),
                          fifelse(Compartment == "AML_Malignant" & !(CellType_Broad %in% micro_types) & CellType_Broad != "Unmapped",
                                  paste0("Malig: ", CellType_Broad), NA_character_))]
  valid_g <- which(!is.na(md$Clean_CellGroup))
  if (length(valid_g) == 0) next
  md_v <- md[valid_g]
  cm_v <- cm[, valid_g, drop = FALSE]
  lib_g <- Matrix::colSums(cm_v)
  # Extract target genes (harmonizing KIAA0125 -> FAM30A)
  avail <- intersect(target_genes, rownames(cm_v))
  sub_m <- as.matrix(cm_v[avail, , drop = FALSE])
  # Harmonize FAM30A / KIAA0125 inside cohort
  if (!("FAM30A" %in% rownames(sub_m)) && ("KIAA0125" %in% rownames(sub_m))) {
    rownames(sub_m)[rownames(sub_m) == "KIAA0125"] <- "FAM30A"
  }
  for (cg in unique(md_v$Clean_CellGroup)) {
    ci <- which(md_v$Clean_CellGroup == cg)
    tot_lib <- sum(lib_g[ci])
    tot_nc  <- sum(md_v$n_cells[ci])
    if (tot_lib <= 0) next
    g_sum <- rowSums(sub_m[, ci, drop = FALSE])
    cpm_v <- log2(g_sum / tot_lib * 1e6 + 1)
    cg_counts_list[[length(cg_counts_list) + 1]] <- data.table(
      cohort_id = x$cohort_id, Clean_CellGroup = cg, n_cells = tot_nc,
      gene = names(cpm_v), log2cpm = as.numeric(cpm_v)
    )
  }
}
cg_gene_dt <- rbindlist(cg_counts_list)
cg_gene_pan <- cg_gene_dt[gene %in% c(sc11$symbol_current, "NFKB2", "NEK9", "ARPC5L", "LOC105371592"),
                          .(total_cells = sum(n_cells),
                            n_cohorts   = uniqueN(cohort_id),
                            mean_log2cpm = round(weighted.mean(log2cpm, w = n_cells, na.rm = TRUE), 4)),
                          by = .(gene, Clean_CellGroup)]
write.csv(cg_gene_pan, file.path(TAB_DIR, "figS4_scdeconf11_cellstate_profile.csv"), row.names = FALSE)
cat(sprintf("Saved 24-state single-cell expression profile for %d signature genes\n", uniqueN(cg_gene_pan$gene)))

# ==============================================================================
# 4. PROSPECTIVE BEATAML 2.0 (WAVES 1-4 & HELD-OUT WAVES 3+4) VALIDATION (FIG S5)
# ==============================================================================
cat("\n=== [4] BeatAML 2.0 Prospective Validation (Waves 3+4 & Full Waves 1-4) ===\n")
b2_dir  <- BEATAML2_DIR
b2_exp  <- fread(BEATAML2_EXPR)
b2_clin <- as.data.table(read.xlsx(BEATAML2_CLIN, sheet = 1))
b2_drug <- fread(BEATAML2_DRUG)

# Extract expression matrix (genes = stable_id ENSG, cols = BA*R RNA-seq samples)
ensg_ids <- as.character(b2_exp$stable_id)
sym_ids  <- as.character(b2_exp$display_label)
smp_cols <- setdiff(colnames(b2_exp), c("stable_id", "display_label", "description", "biotype"))
b2_mat   <- as.matrix(b2_exp[, ..smp_cols])
rownames(b2_mat) <- ensg_ids
# Deduplicate ENSG if any
b2_mat <- b2_mat[!duplicated(rownames(b2_mat)), , drop = FALSE]
cat(sprintf("BeatAML 2.0 RNA-seq matrix: %d ENSG genes x %d specimens\n", nrow(b2_mat), ncol(b2_mat)))

# Match to clinical table, keep AML specimens with RNA-seq & valid OS, deduplicate 1 earliest specimen per subject!
b2_cl <- b2_clin[!is.na(dbgap_rnaseq_sample) & dbgap_rnaseq_sample %in% colnames(b2_mat)]
b2_cl[, os_days := suppressWarnings(as.numeric(overallSurvival))]
b2_cl[, os_evt  := fifelse(vitalStatus == "Dead", 1L, fifelse(vitalStatus == "Alive", 0L, NA_integer_))]
b2_cl[, age_num := suppressWarnings(as.numeric(ageAtDiagnosis))]
b2_cl[, t_acq   := suppressWarnings(as.numeric(timeOfSampleCollectionRelativeToInclusion))]
b2_cl[is.na(t_acq), t_acq := 99999]
# Keep non-healthy AML patients (exclude Healthy / non-AML)
b2_cl <- b2_cl[!grepl("Healthy", dxAtInclusion, ignore.case = TRUE) &
               !grepl("Healthy", specimenGroups, ignore.case = TRUE)]
# Deduplicate to 1 earliest specimen per dbgap_subject_id (strict patient-level independence!)
setorder(b2_cl, dbgap_subject_id, t_acq)
b2_pat <- unique(b2_cl, by = "dbgap_subject_id")
b2_pat_os <- b2_pat[is.finite(os_days) & os_days > 0 & !is.na(os_evt)]
cat(sprintf("BeatAML 2.0 Unique AML Patients with RNA-seq + OS: n=%d (Waves1+2=%d, Waves3+4=%d, Both=%d)\n",
            nrow(b2_pat_os),
            sum(b2_pat_os$cohort == "Waves1+2", na.rm = TRUE),
            sum(b2_pat_os$cohort == "Waves3+4", na.rm = TRUE),
            sum(b2_pat_os$cohort == "Both", na.rm = TRUE)))

# Standardize expression across BeatAML 2.0 unique patients
b2_expr_sub <- t(b2_mat[, b2_pat_os$dbgap_rnaseq_sample, drop = FALSE])
b2_expr_z   <- scale(b2_expr_sub, center = TRUE, scale = TRUE)
b2_expr_z[!is.finite(b2_expr_z)] <- 0

# Compute locked scores (incl. P1-1 ablation benchmarks!):
abl_obj <- readRDS(file.path(DATA_PROC_DIR, "fig6c_ablation_models.rds"))
score_from_coefs <- function(mat_z, coefs) {
  av <- intersect(names(coefs), colnames(mat_z))
  raw <- as.numeric(mat_z[, av, drop = FALSE] %*% coefs[av])
  list(raw = raw, z = as.numeric(scale(raw)), n_avail = length(av), n_tot = length(coefs))
}

# (1) scDeconf-AML (locked on TCGA!)
sc_coefs <- setNames(sc11$scdeconf_coef, sc11$ensembl_id)
s_sc <- score_from_coefs(b2_expr_z, sc_coefs)
b2_pat_os[, `:=`(scDeconf_raw = s_sc$raw, scDeconf_z = s_sc$z)]

# (2) Original 6-Gene Model (Guo et al. 2021)
orig6_coefs <- setNames(m6$lasso_coef, m6$ensembl_id)
s_o6 <- score_from_coefs(b2_expr_z, orig6_coefs)
b2_pat_os[, `:=`(Orig6_raw = s_o6$raw, Orig6_z = s_o6$z)]

# (3) Ablation controls: Unfiltered_Bulk973_EN, scDeconf_Top6_EN, Rejected_Confounded_EN
s_unf <- score_from_coefs(b2_expr_z, abl_obj$models$Unfiltered_Bulk973_EN)
s_sc6 <- score_from_coefs(b2_expr_z, abl_obj$models$scDeconf_Top6_EN)
s_rej <- score_from_coefs(b2_expr_z, abl_obj$models$Rejected_Confounded_EN)
b2_pat_os[, `:=`(UnfiltEN_z = s_unf$z, scDeconf6_z = s_sc6$z, RejectedEN_z = s_rej$z)]

# (4) Published LSC17 Score (Ng et al., Nature 2016 exact published weights)
lsc17_w <- c(
  DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138,
  LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196,
  CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226,
  EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402, GPR56 = 0.0501
)
alias_lsc17 <- c(KIAA0125 = "FAM30A", NGFRAP1 = "BEX3", GPR56 = "ADGRG1", SMIM24 = "C19orf77")
sym_to_ensg <- setNames(b2_exp$stable_id, b2_exp$display_label)
lsc17_ensg  <- sapply(names(lsc17_w), function(g) {
  if (g %in% names(sym_to_ensg)) return(sym_to_ensg[[g]])
  if (g %in% names(alias_lsc17) && alias_lsc17[[g]] %in% names(sym_to_ensg)) return(sym_to_ensg[[alias_lsc17[[g]]]])
  NA_character_
})
ok_l17 <- !is.na(lsc17_ensg) & lsc17_ensg %in% colnames(b2_expr_sub)
cat(sprintf("BeatAML 2.0 gene coverage -> scDeconf-AML: %d/%d | UnfiltEN: %d/%d | Orig6: %d/6 | LSC17: %d/17\n",
            s_sc$n_avail, s_sc$n_tot, s_unf$n_avail, s_unf$n_tot, s_o6$n_avail, sum(ok_l17)))
b2_pat_os[, LSC17_raw := as.numeric(b2_expr_sub[, lsc17_ensg[ok_l17], drop = FALSE] %*% lsc17_w[ok_l17])]
b2_pat_os[, LSC17_z   := as.numeric(scale(LSC17_raw))]

b2_pat_os[, ELN_3grp := factor(fifelse(ELN2017 == "Favorable", "Favorable",
                               fifelse(ELN2017 == "Adverse", "Adverse",
                               fifelse(ELN2017 %in% c("Intermediate", "FavorableOrIntermediate", "IntermediateOrAdverse"), "Intermediate", NA_character_))),
                               levels = c("Favorable", "Intermediate", "Adverse"))]

eval_b2_stratum <- function(dt, stratum_nm) {
  out <- list()
  for (ml in list(c("scDeconf_z",   "scDeconf-AML"),
                  c("scDeconf6_z",  "scDeconf-Top6 (Ablation)"),
                  c("UnfiltEN_z",   "Unfiltered-Bulk973-EN (Ablation)"),
                  c("RejectedEN_z", "Rejected-Confounded-EN (Ablation)"),
                  c("Orig6_z",      "Original 6-Gene (2021)"),
                  c("LSC17_z",      "LSC17 (Ng 2016)"))) {
    col_m <- ml[1]; lbl_m <- ml[2]
    d <- copy(dt)
    d[, score_z := as.numeric(scale(get(col_m)))]
    d[, grp := factor(ifelse(score_z >= median(score_z, na.rm = TRUE), "High", "Low"), levels = c("Low", "High"))]
    fc <- coxph(Surv(os_days, os_evt) ~ score_z, data = d)
    sc <- summary(fc)
    ph <- tryCatch(cox.zph(fc)$table["score_z", "p"], error = function(e) NA_real_)
    fg <- coxph(Surv(os_days, os_evt) ~ grp, data = d)
    lr <- survdiff(Surv(os_days, os_evt) ~ grp, data = d)
    tr <- tryCatch(timeROC::timeROC(T = d$os_days / 365.25, delta = d$os_evt, marker = d$score_z,
                                    cause = 1, times = c(1, 3), iid = FALSE), error = function(e) NULL)
    out[[lbl_m]] <- data.frame(
      stratum     = stratum_nm,
      model       = lbl_m,
      n_patients  = nrow(d),
      n_events    = sum(d$os_evt == 1),
      c_index     = round(as.numeric(sc$concordance["C"]), 4),
      c_se        = round(as.numeric(sc$concordance["se(C)"]), 4),
      hr_per_1sd  = round(as.numeric(sc$coefficients[1, "exp(coef)"]), 3),
      hr_ci95_lo  = round(as.numeric(sc$conf.int[1, "lower .95"]), 3),
      hr_ci95_hi  = round(as.numeric(sc$conf.int[1, "upper .95"]), 3),
      cox_p       = as.numeric(sc$coefficients[1, "Pr(>|z|)"]),
      ph_zph_p    = round(as.numeric(ph), 4),
      median_hr   = round(as.numeric(summary(fg)$coefficients[1, "exp(coef)"]), 3),
      logrank_p   = 1 - pchisq(lr$chisq, df = 1),
      auc_1yr     = if (!is.null(tr)) round(as.numeric(tr$AUC[1]), 4) else NA_real_,
      auc_3yr     = if (!is.null(tr)) round(as.numeric(tr$AUC[2]), 4) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}

b2_surv_res <- rbind(
  eval_b2_stratum(b2_pat_os, "BeatAML2_All_Unique"),
  eval_b2_stratum(b2_pat_os[cohort == "Waves3+4"], "BeatAML2_Prospective_Waves3_4"),
  eval_b2_stratum(b2_pat_os[ELN_3grp == "Intermediate"], "BeatAML2_ELN_Intermediate"),
  eval_b2_stratum(b2_pat_os[isDenovo == "TRUE" | isDenovo == TRUE], "BeatAML2_DeNovo_AML")
)
write.csv(b2_surv_res, file.path(TAB_DIR, "figS5_beataml2_prospective_survival.csv"), row.names = FALSE)
cat("\nBeatAML 2.0 Prospective & Ablation Survival Validation:\n")
print(b2_surv_res[b2_surv_res$stratum %in% c("BeatAML2_All_Unique", "BeatAML2_Prospective_Waves3_4"),
                  c("stratum", "model", "n_patients", "c_index", "hr_per_1sd", "cox_p", "ph_zph_p", "auc_1yr")], row.names = FALSE)

# BeatAML 2.0 2,000-Replicate Paired Patient-Level Bootstrap Delta C-Index
set.seed(2026)
N_BOOT_B2 <- 2000L
b2_col_map <- c(
  "scDeconf-AML"                      = "scDeconf_z",
  "scDeconf-Top6 (Ablation)"          = "scTop6_z",
  "Unfiltered-Bulk973-EN (Ablation)"  = "UnfiltEN_z",
  "Original 6-Gene (2021)"            = "Orig6_z",
  "Rejected-Confounded-EN (Ablation)" = "RejectEN_z",
  "LSC17 (Ng 2016)"                   = "LSC17_z"
)
b2_boot_pairs <- list(
  c("scDeconf-AML", "Unfiltered-Bulk973-EN (Ablation)"),
  c("scDeconf-AML", "Original 6-Gene (2021)"),
  c("scDeconf-AML", "Rejected-Confounded-EN (Ablation)"),
  c("scDeconf-AML", "LSC17 (Ng 2016)"),
  c("scDeconf-Top6 (Ablation)", "Original 6-Gene (2021)"),
  c("Unfiltered-Bulk973-EN (Ablation)", "Rejected-Confounded-EN (Ablation)")
)
b2_strata_list <- list(
  BeatAML2_All_Unique           = b2_pat_os,
  BeatAML2_Prospective_Waves3_4 = b2_pat_os[cohort == "Waves3+4"]
)
b2_boot_rows <- list()
for (snm in names(b2_strata_list)) {
  ds <- b2_strata_list[[snm]]
  n_s <- nrow(ds)
  idx_list <- replicate(N_BOOT_B2, sample.int(n_s, n_s, replace = TRUE), simplify = FALSE)
  for (pr in b2_boot_pairs) {
    mA <- pr[1]; mB <- pr[2]
    colA <- b2_col_map[[mA]]; colB <- b2_col_map[[mB]]
    cA_pt <- survival::concordance(Surv(ds$os_days, ds$os_evt) ~ I(-ds[[colA]]))$concordance
    cB_pt <- survival::concordance(Surv(ds$os_days, ds$os_evt) ~ I(-ds[[colB]]))$concordance
    d_pt  <- cA_pt - cB_pt
    d_b <- vapply(idx_list, function(ix) {
      ca <- survival::concordance(Surv(ds$os_days[ix], ds$os_evt[ix]) ~ I(-ds[[colA]][ix]))$concordance
      cb <- survival::concordance(Surv(ds$os_days[ix], ds$os_evt[ix]) ~ I(-ds[[colB]][ix]))$concordance
      ca - cb
    }, numeric(1))
    ci_b <- as.numeric(quantile(d_b, probs = c(0.025, 0.975), na.rm = TRUE))
    p_b  <- 2 * min((sum(d_b <= 0, na.rm = TRUE) + 1) / (N_BOOT_B2 + 1),
                    (sum(d_b >= 0, na.rm = TRUE) + 1) / (N_BOOT_B2 + 1))
    b2_boot_rows[[length(b2_boot_rows) + 1]] <- data.frame(
      stratum = snm, n_patients = n_s, model_A = mA, model_B = mB,
      c_index_A = round(cA_pt, 4), c_index_B = round(cB_pt, 4),
      delta_C = round(d_pt, 4), boot_ci95_lo = round(ci_b[1], 4), boot_ci95_hi = round(ci_b[2], 4),
      boot_se = round(sd(d_b, na.rm = TRUE), 4), boot_p_2sided = signif(min(p_b, 1), 4),
      n_boot = N_BOOT_B2, stringsAsFactors = FALSE
    )
  }
}
b2_boot_df <- do.call(rbind, b2_boot_rows)
write.csv(b2_boot_df, file.path(TAB_DIR, "figS5_beataml2_paired_bootstrap_deltaC.csv"), row.names = FALSE)

# Multivariable Cox + P1-5 Incremental C-index & LRT Diagnostics vs Age + ELN baseline!
b2_mv <- b2_pat_os[complete.cases(b2_pat_os[, .(os_days, os_evt, scDeconf_z, UnfiltEN_z, Orig6_z, LSC17_z, age_num, ELN_3grp)])]
ext_cox <- function(fit, nm) {
  s <- summary(fit)
  data.frame(
    model_spec = nm, term = rownames(s$coefficients),
    hr = round(s$coefficients[, "exp(coef)"], 3),
    ci95_lo = round(s$conf.int[, "lower .95"], 3),
    ci95_hi = round(s$conf.int[, "upper .95"], 3),
    z = round(s$coefficients[, "z"], 3),
    p_val = s$coefficients[, "Pr(>|z|)"],
    c_index = round(s$concordance["C"], 4),
    n = fit$n, stringsAsFactors = FALSE
  )
}
b2_mv_res <- rbind(
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + age_num + ELN_3grp, data = b2_mv), "BeatAML2: scDeconf + Age + ELN"),
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + Orig6_z + age_num + ELN_3grp, data = b2_mv), "BeatAML2: scDeconf + Orig6 + Age + ELN"),
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + UnfiltEN_z + age_num + ELN_3grp, data = b2_mv), "BeatAML2: scDeconf + UnfiltEN + Age + ELN"),
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + LSC17_z + age_num + ELN_3grp, data = b2_mv), "BeatAML2: scDeconf + LSC17 + Age + ELN"),
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + age_num + ELN_3grp, data = b2_mv[cohort == "Waves3+4"]), "Waves3+4 Prospective: scDeconf + Age + ELN"),
  ext_cox(coxph(Surv(os_days, os_evt) ~ scDeconf_z + LSC17_z + age_num + ELN_3grp, data = b2_mv[cohort == "Waves3+4"]), "Waves3+4 Prospective: scDeconf + LSC17 + Age + ELN")
)
write.csv(b2_mv_res, file.path(TAB_DIR, "figS5_beataml2_multivariable_cox.csv"), row.names = FALSE)

# Incremental LRT & C-index summary over Age + ELN baseline (P1-5)
lrt_rows <- list()
for (st_nm in c("BeatAML2_Full", "Waves3+4_Prospective")) {
  d_sub <- if (st_nm == "BeatAML2_Full") b2_mv else b2_mv[cohort == "Waves3+4"]
  f0 <- coxph(Surv(os_days, os_evt) ~ age_num + ELN_3grp, data = d_sub)
  c0 <- as.numeric(summary(f0)$concordance["C"])
  for (cand in c("scDeconf_z", "UnfiltEN_z", "Orig6_z", "LSC17_z")) {
    f1 <- coxph(as.formula(paste0("Surv(os_days, os_evt) ~ ", cand, " + age_num + ELN_3grp")), data = d_sub)
    c1 <- as.numeric(summary(f1)$concordance["C"])
    lrt_p <- as.numeric(anova(f0, f1)[2, 4])
    ph_g <- tryCatch(cox.zph(f1)$table[cand, "p"], error = function(e) NA_real_)
    lrt_rows[[length(lrt_rows) + 1]] <- data.frame(
      stratum = st_nm, n = nrow(d_sub), events = sum(d_sub$os_evt == 1),
      added_score = cand, base_c_index = round(c0, 4), new_c_index = round(c1, 4),
      delta_c = round(c1 - c0, 4), lrt_p = lrt_p, ph_zph_p = round(ph_g, 4),
      stringsAsFactors = FALSE
    )
  }
}
lrt_df <- do.call(rbind, lrt_rows)
write.csv(lrt_df, file.path(TAB_DIR, "figS5_beataml2_ph_and_lrt_diagnostics.csv"), row.names = FALSE)
cat("\nBeatAML 2.0 Incremental C-index & LRT over Age + ELN Baseline:\n")
print(lrt_df, row.names = FALSE)

# ==============================================================================
# P1-4 FIX: DEDUPLICATED PATIENT-LEVEL BeatAML 2.0 DRUG SENSITIVITY +
#           MULTIVARIABLE ADJUSTMENT FOR MONOCYTE-LIKE & RAS MUTATIONS!
# ==============================================================================
cat("\n=== [4B] Deduplicated Patient-Level BeatAML 2.0 Drug AUC & Confounder Decomposition ===\n")
# Keep 1 earliest drug-tested + RNA-seq-profiled specimen per unique dbgap_subject_id!
b2_dr_raw <- b2_drug[paper_inclusion == TRUE & !is.na(dbgap_rnaseq_sample) & is.finite(auc) & dbgap_rnaseq_sample %in% colnames(b2_mat),
                     .(dbgap_rnaseq_sample, inhibitor, auc, type)]
b2_clin_rna <- unique(b2_clin[!is.na(dbgap_rnaseq_sample),
                              .(dbgap_rnaseq_sample, dbgap_subject_id, dbgap_dnaseq_sample,
                                t_acq = suppressWarnings(as.numeric(timeOfSampleCollectionRelativeToInclusion)),
                                dxAtInclusion, specimenGroups)],
                      by = "dbgap_rnaseq_sample")
b2_dr_cl  <- merge(b2_dr_raw, b2_clin_rna, by = "dbgap_rnaseq_sample", all.x = TRUE)
b2_dr_cl <- b2_dr_cl[!is.na(dbgap_subject_id) & !grepl("Healthy", dxAtInclusion, ignore.case = TRUE) &
                     !grepl("Healthy", specimenGroups, ignore.case = TRUE)]
b2_dr_cl[is.na(t_acq), t_acq := 99999]

# Pick 1 earliest RNA-seq specimen per unique patient among drug-tested samples
pat_dr_spec <- unique(b2_dr_cl[order(dbgap_subject_id, t_acq)], by = "dbgap_subject_id")[, .(dbgap_subject_id, dbgap_rnaseq_sample, dbgap_dnaseq_sample)]
cat(sprintf("BeatAML 2.0 Deduplicated Unique Drug-Tested AML Patients: n=%d (vs %d raw specimens)\n",
            nrow(pat_dr_spec), uniqueN(b2_dr_raw$dbgap_rnaseq_sample)))

# Standardize expression across deduplicated drug-tested unique patients
dr_expr_sub <- t(b2_mat[, pat_dr_spec$dbgap_rnaseq_sample, drop = FALSE])
dr_expr_z   <- scale(dr_expr_sub, center = TRUE, scale = TRUE)
dr_expr_z[!is.finite(dr_expr_z)] <- 0
spec_scores <- data.table(
  dbgap_subject_id    = pat_dr_spec$dbgap_subject_id,
  dbgap_rnaseq_sample = pat_dr_spec$dbgap_rnaseq_sample,
  dbgap_dnaseq_sample = pat_dr_spec$dbgap_dnaseq_sample,
  scDeconf_z = score_from_coefs(dr_expr_z, sc_coefs)$z,
  UnfiltEN_z = score_from_coefs(dr_expr_z, abl_obj$models$Unfiltered_Bulk973_EN)$z,
  Orig6_z    = score_from_coefs(dr_expr_z, orig6_coefs)$z,
  LSC17_z    = as.numeric(scale(as.numeric(dr_expr_sub[, lsc17_ensg[ok_l17], drop = FALSE] %*% lsc17_w[ok_l17])))
)

# Attach BeatAML 2.0 published van Galen cell-type scores (Monocyte-like, Promono-like, HSC-like)
vg_cts <- as.data.table(read.xlsx(BEATAML2_VGCTS, sheet = 1))
spec_scores <- merge(spec_scores, vg_cts[, .(dbgap_rnaseq_sample,
                                             Mono_like = as.numeric(`Monocyte-like`),
                                             Promono_like = as.numeric(`Promono-like`),
                                             HSC_like = as.numeric(`HSC-like`))],
                     by = "dbgap_rnaseq_sample", all.x = TRUE)
spec_scores[, Mono_z := as.numeric(scale(Mono_like))]

# Attach BeatAML 2.0 WES RAS-pathway mutations (NRAS / KRAS / PTPN11 / NF1 / CBL)
wes_dt <- fread(BEATAML2_WES, select = c("dbgap_sample_id", "symbol"))
wes_smps <- unique(wes_dt$dbgap_sample_id)
ras_smps <- unique(wes_dt[symbol %in% c("NRAS", "KRAS", "PTPN11", "NF1", "CBL")]$dbgap_sample_id)
nras_kras_smps <- unique(wes_dt[symbol %in% c("NRAS", "KRAS")]$dbgap_sample_id)
spec_scores[, RAS_mut := fifelse(is.na(dbgap_dnaseq_sample) | !(dbgap_dnaseq_sample %in% wes_smps), NA_integer_,
                         fifelse(dbgap_dnaseq_sample %in% ras_smps, 1L, 0L))]
spec_scores[, NRAS_KRAS_mut := fifelse(is.na(dbgap_dnaseq_sample) | !(dbgap_dnaseq_sample %in% wes_smps), NA_integer_,
                               fifelse(dbgap_dnaseq_sample %in% nras_kras_smps, 1L, 0L))]
cat(sprintf("Confounder coverage in deduplicated drug patients: Mono_like=%d | WES RAS_mut=%d (%d RAS-pos)\n",
            sum(is.finite(spec_scores$Mono_z)), sum(!is.na(spec_scores$RAS_mut)), sum(spec_scores$RAS_mut == 1, na.rm = TRUE)))

b2_dr_agg <- b2_dr_cl[dbgap_rnaseq_sample %in% pat_dr_spec$dbgap_rnaseq_sample,
                      .(auc = mean(auc, na.rm = TRUE), drug_type = dplyr::first(type)),
                      by = .(dbgap_rnaseq_sample, inhibitor)]
b2_dr_m <- merge(b2_dr_agg, spec_scores, by = "dbgap_rnaseq_sample")

dr_v4_rows <- list()
for (dr in unique(b2_dr_m$inhibitor)) {
  sub <- b2_dr_m[inhibitor == dr]
  if (nrow(sub) < 40) next
  for (fc in c("scDeconf_z", "UnfiltEN_z", "Orig6_z", "LSC17_z")) {
    ct <- suppressWarnings(cor.test(sub[[fc]], sub$auc, method = "spearman", exact = FALSE))
    dr_v4_rows[[length(dr_v4_rows) + 1]] <- data.frame(
      feature = fc, inhibitor = dr, drug_type = sub$drug_type[1],
      n_patients = nrow(sub), rho = round(as.numeric(ct$estimate), 4),
      p_val = ct$p.value, direction = ifelse(ct$estimate < 0, "Sensitive", "Resistant"),
      stringsAsFactors = FALSE
    )
  }
}
b2_dr_res <- do.call(rbind, dr_v4_rows)
b2_dr_res$fdr <- p.adjust(b2_dr_res$p_val, method = "BH")
b2_dr_res <- b2_dr_res[order(b2_dr_res$p_val), ]
write.csv(b2_dr_res, file.path(TAB_DIR, "figS5_beataml2_drug_auc_v4.csv"), row.names = FALSE)

# Multivariable confounder decomposition for top significant drugs (AUC ~ scDeconf_z + Mono_z + RAS_mut)
top_drugs_check <- unique(c(head(b2_dr_res$inhibitor[b2_dr_res$feature == "scDeconf_z"], 15),
                            "Selumetinib (AZD6244)", "Trametinib (GSK1120212)", "CI-1040 (PD184352)", "Venetoclax", "Panobinostat"))
top_drugs_check <- intersect(top_drugs_check, unique(b2_dr_m$inhibitor))

conf_rows <- list()
for (dr in top_drugs_check) {
  sub <- b2_dr_m[inhibitor == dr & is.finite(auc) & is.finite(scDeconf_z)]
  sub[, auc_z := as.numeric(scale(auc))]
  sub_full <- sub[is.finite(Mono_z) & !is.na(RAS_mut)]
  if (nrow(sub_full) < 40) next
  m0 <- lm(auc_z ~ scDeconf_z, data = sub_full)
  m1 <- lm(auc_z ~ scDeconf_z + Mono_z, data = sub_full)
  m2 <- lm(auc_z ~ scDeconf_z + RAS_mut, data = sub_full)
  m3 <- lm(auc_z ~ scDeconf_z + Mono_z + RAS_mut, data = sub_full)
  gc_lm <- function(fit, term = "scDeconf_z") {
    sm <- summary(fit)$coefficients
    if (!(term %in% rownames(sm))) return(c(NA_real_, NA_real_))
    c(as.numeric(sm[term, "Estimate"]), as.numeric(sm[term, "Pr(>|t|)"]))
  }
  c0 <- gc_lm(m0); c1 <- gc_lm(m1); c2 <- gc_lm(m2); c3 <- gc_lm(m3)
  cm <- gc_lm(m3, "Mono_z"); cr <- gc_lm(m3, "RAS_mut")
  conf_rows[[dr]] <- data.frame(
    inhibitor = dr, n_complete = nrow(sub_full), n_ras_pos = sum(sub_full$RAS_mut == 1),
    beta_unadj = round(c0[1], 4), p_unadj = c0[2],
    beta_adj_mono = round(c1[1], 4), p_adj_mono = c1[2],
    beta_adj_ras  = round(c2[1], 4), p_adj_ras  = c2[2],
    beta_adj_both = round(c3[1], 4), p_adj_both = c3[2],
    mono_beta_full = round(cm[1], 4), mono_p_full = cm[2],
    ras_beta_full  = round(cr[1], 4), ras_p_full  = cr[2],
    pct_explained_by_mono_ras = round(100 * (1 - c3[1] / c0[1]), 1),
    stringsAsFactors = FALSE
  )
}
conf_df <- do.call(rbind, conf_rows)
rownames(conf_df) <- NULL
write.csv(conf_df, file.path(TAB_DIR, "figS5_beataml2_drug_confounder_adjusted.csv"), row.names = FALSE)

cat("\nTop 12 Deduplicated BeatAML 2.0 Drug Vulnerabilities for scDeconf-AML:\n")
print(head(b2_dr_res[b2_dr_res$feature == "scDeconf_z", ], 12), row.names = FALSE)
cat("\nConfounder Decomposition (scDeconf_z adjusted for Monocyte-like & RAS mutations):\n")
print(conf_df[, c("inhibitor","n_complete","beta_unadj","p_unadj","beta_adj_mono","p_adj_mono","beta_adj_ras","beta_adj_both","p_adj_both","pct_explained_by_mono_ras")], row.names = FALSE)

saveRDS(list(b2_pat_os = as.data.frame(b2_pat_os), b2_mv = as.data.frame(b2_mv),
             b2_surv_res = b2_surv_res, b2_mv_res = b2_mv_res, lrt_df = lrt_df, conf_df = conf_df),
        file.path(DATA_PROC_DIR, "beataml2_validation_objects.rds"), compress = TRUE)

cat("\nDONE: 08_reviewer_proofing_and_beataml2.R completed cleanly.\n")
