# ==============================================================================
# 06b_tf_progeny_and_cis_trans.R
# Completes Fig 4B/C & Fig 5B:
#   [1] Fig 4B: Same-Cell-State Matched Intra-Patient Clonal Contrasts
#               (Malignant vs Normal_AML_BM within identical patient & BoneMarrowMap state)
#               for NPM1 (lightyellow UP / saddlebrown DOWN) & RUNX1/AML-MR (saddlebrown UP)
#   [2] Fig 4C: Chromosomal Cis-Dosage vs Trans-Reprogramming Analysis
#               (chr5q / del5q, chr7q / del7q, chr17p / del17p, chr8 / +8, chrY / sienna3,
#                chr5q31 / yellowgreen; plus Wang_2024 aneuploid vs diploid single-cell audit)
#   [3] Fig 5B: Master-Regulator TF (CollecTRI via direct OmniPath TSV + decoupleR ULM)
#               & Signaling Pathway Activity (PROGENy top500 + decoupleR MLM)
#               on Malignant-Only Diagnosis AML Pseudobulks (n ~ 170 patients)
#               -> Mutation associations + Bulk & De Novo LSC Module correlations
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(httr)
  library(decoupleR)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

pat_geno <- fread(file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"))
bulk_all <- fread(file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"))
tp53_h   <- fread(file.path(DATA_BULK_DIR, "beataml_tp53_hub352.csv"))

# ==============================================================================
# 1. FIG 4B: Same-Cell-State Matched Intra-Patient Clonal Contrasts
# ==============================================================================
cat("=== [1] Fig 4B: Same-Cell-State Matched Intra-Patient Clonal Contrasts ===\n")
st_cs <- fread(file.path(TAB_DIR, "fig4a_strict_clonal_by_sample_cellstate.csv"))

key_sigs <- c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black", "SIG_lightcyan",
              "SIG_darkmagenta", "SIG_cyan", "SIG_green", "SIG_blue", "SIG_purple",
              "SIG_pink", "SIG_grey60", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down",
              "SPEC_model6")
key_sigs <- intersect(key_sigs, colnames(st_cs))

# Normalize cell-state groups for matched HSPC / Myeloid intra-patient comparisons
# Compare both individual BoneMarrowMap states AND pooled Primitive (HSC MPP + LMPP) & Myeloid (Early/Late GMP + ProMono + Monocyte + cDC)
st_cs[, Lineage_Pool := fifelse(CellType_Broad %in% c("HSC MPP", "LMPP"), "Primitive_HSPC",
                        fifelse(CellType_Broad %in% c("Early GMP", "Late GMP"), "GMP",
                        fifelse(CellType_Broad %in% c("ProMonocyte", "Monocyte", "cDC"), "Monocytic_DC",
                        fifelse(CellType_Broad %in% c("MEP", "Early Erythroid", "Late Erythroid", "Megakaryocyte Precursor"), "Erythroid_Mk",
                                CellType_Broad))))]

# Aggregate by SampleID_Unique x Malignancy_Strict x Lineage_Pool (weighted by n_cells)
st_pool <- st_cs[Malignancy_Strict %in% c("Malignant", "Normal_AML_BM") & CellType_Broad != "Unmapped",
                 c(.(n_cells = sum(n_cells)),
                   lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                 by = .(SampleID_Unique, Malignancy_Strict, Lineage_Pool),
                 .SDcols = key_sigs]
st_pool <- merge(st_pool, pat_geno[, .(custombatch, Study, Timepoint, NPM1, FLT3_ITD, RUNX1, TP53, AML_MR_ELN2022, Complex_Karyotype, del5_5q, del7_7q, del17_17p)],
                 by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE)

run_matched_paired <- function(dt, state_col, states, strat_list, min_cells_each = 5L) {
  out <- list()
  for (st_nm in states) {
    sub_st <- dt[get(state_col) == st_nm & n_cells >= min_cells_each]
    mal <- sub_st[Malignancy_Strict == "Malignant"]
    nor <- sub_st[Malignancy_Strict == "Normal_AML_BM"]
    common_s <- intersect(mal$SampleID_Unique, nor$SampleID_Unique)
    if (length(common_s) < 4) next
    mal <- mal[match(common_s, SampleID_Unique)]
    nor <- nor[match(common_s, SampleID_Unique)]

    for (sn in names(strat_list)) {
      idx <- strat_list[[sn]](mal)
      if (sum(idx, na.rm = TRUE) < 4) next
      for (sg in key_sigs) {
        v_m <- mal[[sg]][idx]
        v_n <- nor[[sg]][idx]
        ok <- is.finite(v_m) & is.finite(v_n)
        if (sum(ok) < 4) next
        wt <- tryCatch(wilcox.test(v_m[ok], v_n[ok], paired = TRUE), error = function(e) NULL)
        out[[length(out) + 1]] <- data.frame(
          state_level = state_col,
          cell_state  = st_nm,
          stratum     = sn,
          signature   = sg,
          n_paired    = sum(ok),
          mean_mal    = round(mean(v_m[ok]), 5),
          mean_nor    = round(mean(v_n[ok]), 5),
          median_diff = round(median(v_m[ok] - v_n[ok]), 5),
          fold_change = round(mean(v_m[ok]) / max(mean(v_n[ok]), 1e-6), 3),
          wilcox_p    = if (!is.null(wt)) wt$p.value else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(out) == 0) return(data.frame())
  res <- do.call(rbind, out)
  res$fdr <- p.adjust(res$wilcox_p, method = "BH")
  res
}

strats <- list(
  ALL       = function(d) rep(TRUE, nrow(d)),
  NPM1_MUT  = function(d) !is.na(d$NPM1) & d$NPM1 == 1,
  NPM1_WT   = function(d) !is.na(d$NPM1) & d$NPM1 == 0,
  RUNX1_MUT = function(d) !is.na(d$RUNX1) & d$RUNX1 == 1,
  AML_MR    = function(d) !is.na(d$AML_MR_ELN2022) & d$AML_MR_ELN2022 == 1,
  TP53_MUT  = function(d) !is.na(d$TP53) & d$TP53 == 1
)

res_pool <- run_matched_paired(st_pool, "Lineage_Pool",
                               c("Primitive_HSPC", "GMP", "Monocytic_DC", "Erythroid_Mk"), strats, min_cells_each = 5L)
res_fine <- run_matched_paired(st_cs[Malignancy_Strict %in% c("Malignant", "Normal_AML_BM")], "CellType_Broad",
                               c("HSC MPP", "LMPP", "Early GMP", "Monocyte", "cDC"), strats, min_cells_each = 5L)
matched_clonal_res <- rbind(res_pool, res_fine)
write.csv(matched_clonal_res, file.path(TAB_DIR, "fig4b_same_cellstate_paired_clonal.csv"), row.names = FALSE)

cat("Top Same-Cell-State Matched Clonal Findings (NPM1 & RUNX1/AML-MR):\n")
print(matched_clonal_res[matched_clonal_res$signature %in% c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black") &
                         matched_clonal_res$stratum %in% c("ALL", "NPM1_MUT", "NPM1_WT", "RUNX1_MUT", "AML_MR") &
                         matched_clonal_res$state_level == "Lineage_Pool" &
                         matched_clonal_res$cell_state %in% c("Primitive_HSPC", "GMP", "Monocytic_DC"),
                         c("cell_state", "stratum", "signature", "n_paired", "mean_mal", "mean_nor", "fold_change", "wilcox_p")],
      row.names = FALSE)

# P1-3 FIX: Wang_2024 intra-patient PAIRED aneuploid vs diploid test (eliminates inter-patient genotype confounding!)
st_smp <- fread(file.path(TAB_DIR, "fig4a_strict_clonal_by_sample.csv"))
wang_sub <- st_smp[cohort_id == "Wang_2024"]
if (nrow(wang_sub) > 0) {
  w_sigs <- intersect(c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black", "SIG_lightcyan",
                        "SIG_darkmagenta", "SIG_pink", "SIG_grey60", "SPEC_TP53_hub352_up", "SPEC_TP53_hub352_down"),
                      colnames(wang_sub))
  # Pooled summary kept only for reference cell counts
  wang_sum <- wang_sub[, c(.(n_samples = uniqueN(SampleID_Unique), total_cells = sum(n_cells)),
                           lapply(.SD, function(v) round(weighted.mean(v, w = n_cells, na.rm = TRUE), 5))),
                       by = .(Malignancy_Strict, NormalvsMalignant_raw),
                       .SDcols = w_sigs]
  write.csv(wang_sum, file.path(TAB_DIR, "fig4c_Wang2024_aneuploid_vs_diploid.csv"), row.names = FALSE)

  # Strict intra-patient paired aneuploid (Malignant) vs diploid (Normal_AML_BM) test (min 15 cells each)
  w_agg <- wang_sub[Malignancy_Strict %in% c("Malignant", "Normal_AML_BM") & n_cells >= 15,
                    c(.(n_cells = sum(n_cells)), lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE))),
                    by = .(SampleID_Unique, Malignancy_Strict), .SDcols = w_sigs]
  elig_w <- w_agg[, .N, by = SampleID_Unique][N == 2]$SampleID_Unique
  w_pair_rows <- lapply(w_sigs, function(sg) {
    wd <- dcast(w_agg[SampleID_Unique %in% elig_w], SampleID_Unique ~ Malignancy_Strict, value.var = sg)
    vm <- wd$Malignant; vn <- wd$Normal_AML_BM
    ok <- is.finite(vm) & is.finite(vn)
    if (sum(ok) < 4) return(NULL)
    wt <- suppressWarnings(wilcox.test(vm[ok], vn[ok], paired = TRUE))
    data.frame(
      signature      = sg,
      n_paired_pts   = sum(ok),
      mean_aneuploid = round(mean(vm[ok]), 5),
      mean_diploid   = round(mean(vn[ok]), 5),
      fold_change    = round(mean(vm[ok]) / max(mean(vn[ok]), 1e-6), 3),
      median_diff    = round(median(vm[ok] - vn[ok]), 5),
      wilcox_p       = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
  w_pair_df <- do.call(rbind, Filter(Negate(is.null), w_pair_rows))
  w_pair_df$fdr <- p.adjust(w_pair_df$wilcox_p, method = "BH")
  write.csv(w_pair_df, file.path(TAB_DIR, "fig4c_Wang2024_intrapatient_paired_aneuploid.csv"), row.names = FALSE)
  cat("\nWang_2024 STRICT Intra-Patient Paired Aneuploid vs Diploid Wilcoxon Results:\n")
  print(w_pair_df, row.names = FALSE)
}

# ==============================================================================
# 2. BUILD MERGED MALIGNANT-ONLY PATIENT PSEUDOBULK MATRIX (ALL 14 COHORTS)
# ==============================================================================
cat("\n=== [2] Merging Malignant-Only Patient Pseudobulk Expression Matrix ===\n")
pb_dir   <- file.path(DATA_PROC_DIR, "pseudobulk")
pb_files <- sort(list.files(pb_dir, pattern = "_pseudobulk\\.rds$", full.names = TRUE))

mal_cnt_list <- list()
mal_meta_list <- list()
for (f in pb_files) {
  x <- readRDS(f)
  if (is.null(x$pb_patient_mal)) next
  cm <- x$pb_patient_mal$counts
  nc <- as.integer(x$pb_patient_mal$n_cells)
  if (is.null(names(nc))) names(nc) <- colnames(cm)
  keep_idx <- which(nc >= 50)
  if (length(keep_idx) == 0) next
  keep_s <- colnames(cm)[keep_idx]
  cm <- cm[, keep_idx, drop = FALSE]
  mal_cnt_list[[x$cohort_id]] <- cm
  si <- x$sample_info[match(keep_s, x$sample_info$SampleID_Unique), , drop = FALSE]
  si$SampleID_Unique <- keep_s
  si$cohort_id <- x$cohort_id
  si$n_mal_cells <- as.integer(nc[keep_idx])
  mal_meta_list[[x$cohort_id]] <- si
}

# Intersect genes expressed across cohorts (allow genes present in >= 12/14 cohorts -> fill missing with 0? Better: exact intersection across all 14!)
common_genes <- Reduce(intersect, lapply(mal_cnt_list, rownames))
cat(sprintf("Exact common genes across all %d cohorts: %d\n", length(mal_cnt_list), length(common_genes)))
# Also check union with >=12/14 coverage to ensure key markers aren't lost; inspect common_genes count first
mat_counts <- do.call(cbind, lapply(mal_cnt_list, function(m) m[common_genes, , drop = FALSE]))
pat_meta   <- rbindlist(mal_meta_list, fill = TRUE)
# Deduplicate SampleID_Unique if any overlap across cohorts
dup_idx <- duplicated(colnames(mat_counts))
if (any(dup_idx)) {
  mat_counts <- mat_counts[, !dup_idx, drop = FALSE]
  pat_meta   <- pat_meta[!dup_idx]
}

# Join with harmonized genomics and keep Diagnosis AML patients
pat_meta <- merge(pat_meta, pat_geno, by.x = "SampleID_Unique", by.y = "custombatch", all.x = TRUE, suffixes = c("", "_s7"))
dx_mask  <- grepl("Diagnosis", pat_meta$Timepoint, ignore.case = TRUE) &
            !grepl("^Healthy$", pat_meta$Diagnosis, ignore.case = TRUE) &
            !is.na(pat_meta$in_local_14rds)
dx_meta  <- pat_meta[dx_mask]
dx_counts <- mat_counts[, dx_meta$SampleID_Unique, drop = FALSE]
cat(sprintf("Diagnosis AML Malignant-Only Pseudobulk: %d genes x %d patients (across %d cohorts)\n",
            nrow(dx_counts), ncol(dx_counts), uniqueN(dx_meta$cohort_id)))

# Compute log2(CPM + 1)
lib_sizes <- Matrix::colSums(dx_counts)
cpm_mat   <- Matrix::t(Matrix::t(dx_counts) / pmax(lib_sizes, 1) * 1e6)
logcpm    <- as.matrix(log2(cpm_mat + 1))

# Filter genes expressed (log2CPM > 0.5 in >= 10% of patients)
keep_g <- rowMeans(logcpm > 0.5) >= 0.10
logcpm_f <- logcpm[keep_g, , drop = FALSE]
cat(sprintf("Expressed genes retained (log2CPM>0.5 in >=10%% patients): %d\n", nrow(logcpm_f)))

# ==============================================================================
# 3. FIG 4C: CHROMOSOMAL CIS-DOSAGE vs TRANS-REPROGRAMMING AUDIT
# ==============================================================================
cat("\n=== [3] Fig 4C: Chromosomal Cis-Dosage vs Trans-Reprogramming Audit ===\n")

# Map human gene symbols to chromosome & cytogenetic band via org.Hs.eg.db
all_syms <- unique(c(rownames(logcpm), bulk_all$symbol_current, bulk_all$symbol))
all_syms <- all_syms[!is.na(all_syms) & nzchar(all_syms)]
chr_map <- tryCatch({
  AnnotationDbi::select(org.Hs.eg.db, keys = all_syms, keytype = "SYMBOL", columns = c("CHR", "MAP"))
}, error = function(e) {
  data.frame(SYMBOL = character(), CHR = character(), MAP = character())
})
chr_map <- as.data.table(chr_map)[!is.na(CHR)]
chr_map <- chr_map[, .(CHR = dplyr::first(CHR), MAP = dplyr::first(MAP)), by = SYMBOL]
chr_map[, arm := fifelse(grepl("p", MAP), paste0("chr", CHR, "p"),
                 fifelse(grepl("q", MAP), paste0("chr", CHR, "q"), paste0("chr", CHR)))]

# 3A. Chromosomal composition of every Bulk WGCNA module (+ TP53_hub352)
mod_chr_df <- merge(bulk_all[, .(symbol, symbol_current, module_color)], chr_map,
                    by.x = "symbol_current", by.y = "SYMBOL", all.x = TRUE)
# Fallback to old symbol where missing
miss_i <- which(is.na(mod_chr_df$CHR))
if (length(miss_i) > 0) {
  fb <- chr_map[match(mod_chr_df$symbol[miss_i], SYMBOL)]
  mod_chr_df$CHR[miss_i] <- fb$CHR
  mod_chr_df$MAP[miss_i] <- fb$MAP
  mod_chr_df$arm[miss_i] <- fb$arm
}

mod_chr_sum <- mod_chr_df[module_color != "grey", {
  mapped <- .SD[!is.na(CHR)]
  n_tot  <- .N
  n_map  <- nrow(mapped)
  if (n_map > 0) {
    tb_chr <- sort(table(mapped$CHR), decreasing = TRUE)
    tb_arm <- sort(table(mapped$arm), decreasing = TRUE)
    top_c  <- names(tb_chr)[1]
    top_cp <- round(100 * as.numeric(tb_chr[1]) / n_map, 2)
    top_a  <- names(tb_arm)[1]
    top_ap <- round(100 * as.numeric(tb_arm[1]) / n_map, 2)
  } else {
    top_c <- NA; top_cp <- NA; top_a <- NA; top_ap <- NA
  }
  .(n_genes     = n_tot,
    n_mapped    = n_map,
    top_chr     = top_c,
    top_chr_pct = top_cp,
    top_arm     = top_a,
    top_arm_pct = top_ap,
    chr5q_pct   = round(100 * sum(mapped$arm == "chr5q", na.rm = TRUE) / max(n_map, 1), 2),
    chr7q_pct   = round(100 * sum(mapped$arm == "chr7q", na.rm = TRUE) / max(n_map, 1), 2),
    chr17p_pct  = round(100 * sum(mapped$arm == "chr17p", na.rm = TRUE) / max(n_map, 1), 2),
    chrY_pct    = round(100 * sum(mapped$CHR == "Y", na.rm = TRUE) / max(n_map, 1), 2),
    cis_locus_enriched = !is.na(top_ap) & top_ap >= 30
  )
}, by = module_color][order(-top_arm_pct)]

# Add TP53_hub352 row
tp_chr <- merge(tp53_h[, .(symbol)], chr_map, by.x = "symbol", by.y = "SYMBOL", all.x = TRUE)
tp_mapped <- tp_chr[!is.na(CHR)]
tb_ta <- sort(table(tp_mapped$arm), decreasing = TRUE)
tb_tc <- sort(table(tp_mapped$CHR), decreasing = TRUE)
tp_row <- data.table(
  module_color = "TP53_hub352",
  n_genes = nrow(tp53_h), n_mapped = nrow(tp_mapped),
  top_chr = names(tb_tc)[1], top_chr_pct = round(100 * as.numeric(tb_tc[1]) / nrow(tp_mapped), 2),
  top_arm = names(tb_ta)[1], top_arm_pct = round(100 * as.numeric(tb_ta[1]) / nrow(tp_mapped), 2),
  chr5q_pct = round(100 * sum(tp_mapped$arm == "chr5q") / nrow(tp_mapped), 2),
  chr7q_pct = round(100 * sum(tp_mapped$arm == "chr7q") / nrow(tp_mapped), 2),
  chr17p_pct = round(100 * sum(tp_mapped$arm == "chr17p") / nrow(tp_mapped), 2),
  chrY_pct = round(100 * sum(tp_mapped$CHR == "Y") / nrow(tp_mapped), 2),
  cis_locus_enriched = FALSE
)
mod_chr_sum <- rbind(mod_chr_sum, tp_row)
write.csv(mod_chr_sum, file.path(TAB_DIR, "fig4c_module_chromosomal_cis_vs_trans.csv"), row.names = FALSE)

cat("Modules with strongest chromosomal localization (top 8):\n")
print(head(mod_chr_sum, 8))

# 3B. Direct Cis-Arm Expression Dosage Shift in Malignant-Only Pseudobulk
#     For del5_5q (chr5q), del7_7q (chr7q), del17_17p (chr17p), trisomy_8 (chr8):
#     compute Study-adjusted log2FC for every expressed gene -> compare Cis-arm vs Trans-genome!
cyto_tests <- list(
  list(trait = "del5_5q",   target_col = "arm", target_val = "chr5q",  expected_dir = "Loss"),
  list(trait = "del7_7q",   target_col = "arm", target_val = "chr7q",  expected_dir = "Loss"),
  list(trait = "del17_17p", target_col = "arm", target_val = "chr17p", expected_dir = "Loss"),
  list(trait = "trisomy_8", target_col = "CHR", target_val = "8",      expected_dir = "Gain")
)

gene_chr_f <- chr_map[match(rownames(logcpm_f), SYMBOL)]
cis_summary_rows <- list()
cis_arm_gene_list <- list()

for (ct in cyto_tests) {
  tr <- ct$trait
  valid <- which(!is.na(dx_meta[[tr]]))
  y_tr  <- dx_meta[[tr]][valid]
  if (sum(y_tr == 1) < 4 || sum(y_tr == 0) < 10) next
  sub_expr <- logcpm_f[, valid, drop = FALSE]
  coh_f    <- factor(dx_meta$cohort_id[valid])
  # Vectorized OLS controlling for cohort_id
  design   <- model.matrix(~ y_tr + coh_f)
  # QR solve for all genes simultaneously!
  coef_mat <- qr.solve(design, t(sub_expr))
  logfc_tr <- coef_mat["y_tr", ]

  is_cis <- !is.na(gene_chr_f[[ct$target_col]]) & gene_chr_f[[ct$target_col]] == ct$target_val
  is_trans <- !is.na(gene_chr_f[[ct$target_col]]) & gene_chr_f[[ct$target_col]] != ct$target_val

  wt <- wilcox.test(logfc_tr[is_cis], logfc_tr[is_trans])
  cis_summary_rows[[tr]] <- data.frame(
    cytogenetic_abnormality = tr,
    target_locus = ct$target_val,
    expected_dosage = ct$expected_dir,
    n_pos = sum(y_tr == 1),
    n_neg = sum(y_tr == 0),
    n_cis_genes = sum(is_cis),
    median_cis_log2FC = round(median(logfc_tr[is_cis], na.rm = TRUE), 4),
    mean_cis_log2FC   = round(mean(logfc_tr[is_cis], na.rm = TRUE), 4),
    pct_cis_down      = round(100 * mean(logfc_tr[is_cis] < 0, na.rm = TRUE), 1),
    median_trans_log2FC = round(median(logfc_tr[is_trans], na.rm = TRUE), 4),
    cis_vs_trans_wilcox_p = wt$p.value,
    stringsAsFactors = FALSE
  )

  # Also compute mean log2FC of each key WGCNA module's genes split by cis vs trans
  for (mcol in c("black", "lightcyan", "darkmagenta", "saddlebrown", "lightyellow", "yellowgreen", "greenyellow", "lightgreen")) {
    mg <- intersect(rownames(sub_expr), bulk_all$symbol_current[bulk_all$module_color == mcol])
    if (length(mg) < 5) next
    gi <- match(mg, rownames(sub_expr))
    cis_in_m <- sum(is_cis[gi], na.rm = TRUE)
    cis_arm_gene_list[[length(cis_arm_gene_list) + 1]] <- data.frame(
      cytogenetic_abnormality = tr,
      target_locus = ct$target_val,
      module_color = mcol,
      n_expr_genes = length(mg),
      n_on_target_locus = cis_in_m,
      pct_on_target_locus = round(100 * cis_in_m / length(mg), 1),
      mean_mod_log2FC = round(mean(logfc_tr[gi], na.rm = TRUE), 4),
      mean_trans_only_log2FC = round(mean(logfc_tr[gi[!is_cis[gi]]], na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  }
}

cis_sum_df <- do.call(rbind, cis_summary_rows)
cis_mod_df <- do.call(rbind, cis_arm_gene_list)
write.csv(cis_sum_df, file.path(TAB_DIR, "fig4c_cytogenetic_cis_dosage_summary.csv"), row.names = FALSE)
write.csv(cis_mod_df, file.path(TAB_DIR, "fig4c_cytogenetic_module_cis_vs_trans_logFC.csv"), row.names = FALSE)
cat("\nDirect Malignant-Cell Chromosomal Cis-Dosage Verification:\n")
print(cis_sum_df, row.names = FALSE)

# ==============================================================================
# 4. FIG 5B: MASTER-REGULATOR TF (CollecTRI) & SIGNALING PATHWAYS (PROGENy)
# ==============================================================================
cat("\n=== [4] Fig 5B: decoupleR TF (CollecTRI) & Pathway (PROGENy) Inference ===\n")

# 4A. Fetch or load cached CollecTRI human network directly via httr::GET
collectri_rds <- file.path(DATA_META_DIR, "collectri_human_net.rds")
if (file.exists(collectri_rds)) {
  collectri_net <- readRDS(collectri_rds)
  cat(sprintf("Loaded cached CollecTRI network: %d edges, %d TFs\n",
              nrow(collectri_net), uniqueN(collectri_net$source)))
} else {
  cat("Downloading human CollecTRI regulatory network directly from OmniPath...\n")
  url_ct <- "https://omnipathdb.org/interactions?datasets=collectri&organisms=9606&genesymbols=1&fields=sources,references,curation_effort"
  resp <- httr::GET(url_ct, httr::timeout(90))
  stopifnot(httr::status_code(resp) == 200)
  raw_txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  ct_raw  <- data.table::fread(text = raw_txt, sep = "\t", header = TRUE)
  cat(sprintf("Downloaded raw CollecTRI table: %d rows\n", nrow(ct_raw)))

  # Clean into decoupleR format (source, target, mor)
  ct_raw <- ct_raw[!is.na(source_genesymbol) & nzchar(source_genesymbol) &
                   !is.na(target_genesymbol) & nzchar(target_genesymbol)]
  ct_raw[, mor := fifelse(consensus_inhibition == 1 & consensus_stimulation == 0, -1,
                  fifelse(is_inhibition == 1 & is_stimulation == 0, -1, 1))]
  # Deduplicate (source, target) preferring higher curation_effort
  setorder(ct_raw, -curation_effort)
  collectri_net <- unique(ct_raw[, .(source = source_genesymbol, target = target_genesymbol, mor = as.numeric(mor))],
                          by = c("source", "target"))
  collectri_net <- as_tibble(collectri_net)
  saveRDS(collectri_net, collectri_rds, compress = TRUE)
  cat(sprintf("Saved clean CollecTRI network: %d edges, %d unique TFs -> %s\n",
              nrow(collectri_net), dplyr::n_distinct(collectri_net$source), basename(collectri_rds)))
}

# 4B. Load local PROGENy top-500 pathway footprint weights
progeny_fp <- PROGENY_FILE
prog_raw   <- fread(progeny_fp)
progeny_net <- tibble::tibble(
  source = as.character(prog_raw$pathway),
  target = as.character(prog_raw$gene),
  mor    = as.numeric(prog_raw$weight)
)
cat(sprintf("Loaded local PROGENy network: %d weights across %d pathways\n",
            nrow(progeny_net), dplyr::n_distinct(progeny_net$source)))

# 4C. Cohort-centered (within-study batch-adjusted) z-scored malignant pseudobulk matrix
#     Ensures cross-platform 10x v2/v3 baseline shifts don't confound TF/pathway scores
expr_adj <- logcpm_f
cohs <- unique(dx_meta$cohort_id)
for (cc in cohs) {
  ci <- which(dx_meta$cohort_id == cc)
  if (length(ci) >= 3) {
    rm_c <- rowMeans(expr_adj[, ci, drop = FALSE])
    expr_adj[, ci] <- expr_adj[, ci, drop = FALSE] - rm_c
  } else {
    rm_g <- rowMeans(expr_adj)
    expr_adj[, ci] <- expr_adj[, ci, drop = FALSE] - rm_g
  }
}
# Standardize each gene to SD=1 across all Diagnosis AML patients
row_sd <- apply(expr_adj, 1, sd)
expr_z <- expr_adj[row_sd > 1e-4, , drop = FALSE]
expr_z <- t(scale(t(expr_z)))

cat("Running decoupleR::run_ulm (AML-expressed CollecTRI TFs) & run_mlm (PROGENy pathways)...\n")
# P0-3 FIX: Filter CollecTRI TFs strictly to transcription factors ACTUALLY EXPRESSED in malignant AML
# pseudobulks (log2(CPM+1) > 0.5 in >= 10% of Diagnosis AML patients -> rownames(logcpm_f))!
# Eliminates non-hematopoietic organ false positives (HNF4G, PDX1, NKX2-5, ONECUT1, SCX, PAX3, LHX3, ISL1).
aml_expressed_genes <- rownames(logcpm_f)
n_tf_raw <- dplyr::n_distinct(collectri_net$source)
collectri_aml <- collectri_net %>% dplyr::filter(source %in% aml_expressed_genes)
n_tf_filt <- dplyr::n_distinct(collectri_aml$source)
cat(sprintf("CollecTRI AML-expression TF filter: retained %d / %d TFs expressed in >=10%% malignant AML patients\n",
            n_tf_filt, n_tf_raw))

tf_res <- decoupleR::run_ulm(
  mat     = expr_z,
  net     = collectri_aml,
  .source = "source",
  .target = "target",
  .mor    = "mor",
  minsize = 5
)
tf_mat <- tf_res %>%
  dplyr::select(source, condition, score) %>%
  tidyr::pivot_wider(names_from = condition, values_from = score) %>%
  as.data.frame()
rownames(tf_mat) <- tf_mat$source
tf_mat$source <- NULL
tf_mat <- as.matrix(tf_mat)
cat(sprintf("Inferred TF activity matrix: %d TFs x %d Diagnosis AML patients\n", nrow(tf_mat), ncol(tf_mat)))

prog_res <- decoupleR::run_mlm(
  mat     = expr_z,
  net     = progeny_net,
  .source = "source",
  .target = "target",
  .mor    = "mor",
  minsize = 5
)
prog_mat <- prog_res %>%
  dplyr::select(source, condition, score) %>%
  tidyr::pivot_wider(names_from = condition, values_from = score) %>%
  as.data.frame()
rownames(prog_mat) <- prog_mat$source
prog_mat$source <- NULL
prog_mat <- as.matrix(prog_mat)
cat(sprintf("Inferred PROGENy pathway activity matrix: %d pathways x %d Diagnosis AML patients\n", nrow(prog_mat), ncol(prog_mat)))

saveRDS(list(tf_mat = tf_mat, prog_mat = prog_mat, dx_meta = as.data.frame(dx_meta)),
        file.path(DATA_PROC_DIR, "fig5b_decoupler_tf_progeny.rds"), compress = TRUE)

# 4D. Associate TF & PROGENy activities with Mutations / Karyotypes (controlling for cohort_id)
traits_use <- intersect(
  c("NPM1", "FLT3_ITD", "DNMT3A", "IDH1", "IDH2", "TET2", "RUNX1", "ASXL1", "SRSF2",
    "TP53", "AML_MR_ELN2022", "Complex_Karyotype", "del5_5q", "del7_7q", "del17_17p",
    "RUNX1_RUNX1T1", "CBFB_MYH11", "KMT2A_r"),
  colnames(dx_meta)
)

test_activity_vs_traits <- function(act_mat, meta_dt, traits) {
  rows <- list()
  s_ord <- colnames(act_mat)
  md <- meta_dt[match(s_ord, SampleID_Unique)]
  for (tr in traits) {
    v <- md[[tr]]
    ok <- which(!is.na(v))
    if (sum(v[ok] == 1) < 4 || sum(v[ok] == 0) < 10) next
    sub_m <- act_mat[, ok, drop = FALSE]
    y_v   <- v[ok]
    coh_v <- factor(md$cohort_id[ok])
    for (feat in rownames(sub_m)) {
      df_f <- data.frame(score = as.numeric(sub_m[feat, ]), tr_v = y_v, coh = coh_v)
      fit  <- tryCatch(lm(score ~ tr_v + coh, data = df_f), error = function(e) NULL)
      if (is.null(fit)) next
      sm <- summary(fit)$coefficients
      if (!("tr_v" %in% rownames(sm))) next
      rows[[length(rows) + 1]] <- data.frame(
        feature = feat,
        trait   = tr,
        n_pos   = sum(y_v == 1),
        n_neg   = sum(y_v == 0),
        beta    = round(sm["tr_v", "Estimate"], 4),
        t_stat  = round(sm["tr_v", "t value"], 3),
        p_val   = sm["tr_v", "Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }
  }
  res <- do.call(rbind, rows)
  res$fdr <- p.adjust(res$p_val, method = "BH")
  res <- res[order(res$p_val), ]
  res
}

tf_trait_df   <- test_activity_vs_traits(tf_mat, dx_meta, traits_use)
prog_trait_df <- test_activity_vs_traits(prog_mat, dx_meta, traits_use)
write.csv(tf_trait_df,   file.path(TAB_DIR, "fig5b_tf_mutation_assoc.csv"), row.names = FALSE)
write.csv(prog_trait_df, file.path(TAB_DIR, "fig5b_progeny_mutation_assoc.csv"), row.names = FALSE)

cat("\nTop 20 Significant TF-Mutation Associations (Malignant-Only Pseudobulk):\n")
print(head(tf_trait_df, 20), row.names = FALSE)

cat("\nTop 15 Significant PROGENy Pathway-Mutation Associations:\n")
print(head(prog_trait_df, 15), row.names = FALSE)

# 4E. Correlate TF & PROGENy Activities with Key Bulk Modules AND De Novo LSC Modules!
# Load patient-level malignant module UCell means
pb_cs_list <- list()
for (f in pb_files) {
  x <- readRDS(f)
  m <- x$pb_cellstate$meta
  u <- x$pb_cellstate$ucell_mean
  df <- merge(m, u, by = "group_id", all.x = TRUE)
  pb_cs_list[[x$cohort_id]] <- df
}
pb_cs_all <- rbindlist(pb_cs_list, fill = TRUE)
key_bulk_sigs <- intersect(
  c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black", "SIG_lightcyan",
    "SIG_darkmagenta", "SIG_cyan", "SIG_blue", "SIG_purple", "SIG_green",
    "SIG_brown", "SIG_greenyellow", "SPEC_TP53_hub352_up", "SPEC_model6"),
  colnames(pb_cs_all)
)
pat_mal_sig <- pb_cs_all[Malignancy_Broad == "Malignant" & CellType_Broad != "Unmapped",
                         lapply(.SD, function(v) weighted.mean(v, w = n_cells, na.rm = TRUE)),
                         by = SampleID_Unique, .SDcols = key_bulk_sigs]

# Also attach De Novo LSC module patient mean MEs
lsc_obj <- readRDS(file.path(DATA_PROC_DIR, "fig5a_denovo_LSC_wgcna.rds"))
lsc_me_dt <- as.data.table(lsc_obj$MEs)
setnames(lsc_me_dt, colnames(lsc_me_dt), paste0("LSC_", sub("^ME", "", colnames(lsc_me_dt))))
lsc_me_dt[, SampleID_Unique := lsc_obj$meta$SampleID_Unique]
lsc_cols <- setdiff(grep("^LSC_", colnames(lsc_me_dt), value = TRUE), "LSC_grey")
pat_lsc_me <- lsc_me_dt[, lapply(.SD, mean, na.rm = TRUE), by = SampleID_Unique, .SDcols = lsc_cols]

mod_pat_all <- merge(pat_mal_sig, pat_lsc_me, by = "SampleID_Unique", all.x = TRUE)

cor_act_vs_mods <- function(act_mat, mod_dt) {
  common_p <- intersect(colnames(act_mat), mod_dt$SampleID_Unique)
  A <- t(act_mat[, common_p, drop = FALSE])
  M <- as.matrix(mod_dt[match(common_p, SampleID_Unique), -1, with = FALSE])
  rownames(M) <- common_p
  out <- list()
  for (mn in colnames(M)) {
    mv <- M[, mn]
    ok <- is.finite(mv)
    if (sum(ok) < 20) next
    r_v <- apply(A[ok, , drop = FALSE], 2, function(a) suppressWarnings(cor(a, mv[ok], method = "spearman", use = "complete.obs")))
    p_v <- apply(A[ok, , drop = FALSE], 2, function(a) {
      tryCatch(cor.test(a, mv[ok], method = "spearman", exact = FALSE)$p.value, error = function(e) NA_real_)
    })
    out[[mn]] <- data.frame(
      module  = mn,
      feature = names(r_v),
      n_pat   = sum(ok),
      rho     = round(as.numeric(r_v), 4),
      p_val   = as.numeric(p_v),
      stringsAsFactors = FALSE
    )
  }
  res <- do.call(rbind, out)
  res$fdr <- p.adjust(res$p_val, method = "BH")
  res <- res[order(res$module, -abs(res$rho)), ]
  res
}

tf_mod_cor   <- cor_act_vs_mods(tf_mat, mod_pat_all)
prog_mod_cor <- cor_act_vs_mods(prog_mat, mod_pat_all)
write.csv(tf_mod_cor,   file.path(TAB_DIR, "fig5b_tf_module_cor.csv"), row.names = FALSE)
write.csv(prog_mod_cor, file.path(TAB_DIR, "fig5b_progeny_module_cor.csv"), row.names = FALSE)

cat("\nTop 5 Upstream TFs per Key Module (Bulk Preserved + Novel LSC):\n")
for (m_show in c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black", "SIG_darkmagenta", "SIG_cyan",
                 "LSC_lightgreen", "LSC_magenta", "LSC_tan", "LSC_yellow", "LSC_grey60")) {
  sub <- tf_mod_cor[tf_mod_cor$module == m_show & !is.na(tf_mod_cor$rho), ]
  sub <- sub[order(-sub$rho), ]
  if (nrow(sub) > 0) {
    top5 <- head(sub, 5)
    cat(sprintf("  %-18s: %s\n", m_show,
                paste(sprintf("%s(r=%.2f)", top5$feature, top5$rho), collapse = ", ")))
  }
}

cat("\nTop 3 PROGENy Pathways per Key Module:\n")
for (m_show in c("SIG_lightyellow", "SIG_saddlebrown", "SIG_black", "SIG_darkmagenta", "SIG_purple",
                 "LSC_magenta", "LSC_tan", "LSC_yellow")) {
  sub <- prog_mod_cor[prog_mod_cor$module == m_show & !is.na(prog_mod_cor$rho), ]
  sub <- sub[order(-abs(sub$rho)), ]
  if (nrow(sub) > 0) {
    top3 <- head(sub, 3)
    cat(sprintf("  %-18s: %s\n", m_show,
                paste(sprintf("%s(r=%+.2f)", top3$feature, top3$rho), collapse = ", ")))
  }
}

cat("\nDONE: 06b_tf_progeny_and_cis_trans.R completed cleanly.\n")
