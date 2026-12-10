# ==============================================================================
# 03_stream_process.R
# Production Per-Cohort Streaming Engine for 14 Local Zeng et al. (2025) Cohorts
# (13 intact .rds in ZENG_RDS_DIR + lossless reconstructed vanGalen_2019 in RAW_COHORT_DIR).
# Optimized for 64 GB RAM / 24 logical cores on Windows:
#   - Streams smallest-to-largest one cohort at a time, frees RAM immediately
#   - Dynamically harmonizes HGNC gene aliases per cohort (e.g., KIAA0125 <-> FAM30A)
#   - Standardizes Malignancy_Strict (8 genotyped/CNV cohorts) & Malignancy_Broad (all 14)
#   - Safe 25,000-cell chunked UCell scoring on 8 workers (76 signatures)
#   - Dual Pseudobulk (CellState, Patient_All, Patient_Mal, Patient_Strict)
#   - Dual hdWGCNA Metacells (Malignant-Only + All-Cell, Diagnosis QC-pass)
#   - Automatic checkpoint skip if cohort already completed
#
# Usage:
#   Rscript scripts/03_stream_process.R                  # stream all 14 cohorts
#   Rscript scripts/03_stream_process.R Bailur vanGalen  # filter specific cohorts
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = TRUE)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(Seurat)
  library(UCell)
  library(BiocParallel)
  library(hdWGCNA)
})

args <- commandArgs(trailingOnly = TRUE)

# ------------------------------------------------------------------------------
# 1. Load Standardized Bulk WGCNA Gene Sets & HGNC Alias Map
# ------------------------------------------------------------------------------
gs_obj   <- readRDS(file.path(DATA_BULK_DIR, "beataml_module_genesets.rds"))
alias_df <- if (file.exists(file.path(DATA_BULK_DIR, "beataml_hgnc_symbol_updates.csv"))) {
  read.csv(file.path(DATA_BULK_DIR, "beataml_hgnc_symbol_updates.csv"), stringsAsFactors = FALSE)
} else {
  data.frame(symbol = character(0), symbol_current = character(0), stringsAsFactors = FALSE)
}

# Build bidirectional alias map (orig -> current & current -> orig)
orig_to_curr <- setNames(alias_df$symbol_current, alias_df$symbol)
curr_to_orig <- setNames(alias_df$symbol, alias_df$symbol_current)

# Resolve a UCell signature vector (possibly with +/- suffix) against a cohort's rownames
resolve_sig_for_cohort <- function(sig_vec, avail_genes) {
  out <- character(0)
  for (item in sig_vec) {
    sfx <- ""
    g <- item
    if (grepl("[+-]$", item)) {
      sfx <- substr(item, nchar(item), nchar(item))
      g   <- substr(item, 1, nchar(item) - 1)
    }
    matched <- NA_character_
    if (g %in% avail_genes) {
      matched <- g
    } else if (g %in% names(orig_to_curr) && orig_to_curr[[g]] %in% avail_genes) {
      matched <- orig_to_curr[[g]]
    } else if (g %in% names(curr_to_orig) && curr_to_orig[[g]] %in% avail_genes) {
      matched <- curr_to_orig[[g]]
    }
    if (!is.na(matched)) out <- c(out, paste0(matched, sfx))
  }
  unique(out)
}

base_sigs <- c(
  setNames(gs_obj$modules_top100, paste0("MOD_", names(gs_obj$modules_top100))),
  setNames(gs_obj$modules_signed, paste0("SIG_", names(gs_obj$modules_signed))),
  list(
    SPEC_TP53_hub352_up     = gs_obj$special_sets$TP53_hub352_up,
    SPEC_TP53_hub352_down   = gs_obj$special_sets$TP53_hub352_down,
    SPEC_TP53_hub352_signed = gs_obj$special_sets$TP53_hub352_signed,
    SPEC_model6             = gs_obj$special_sets$model6_genes
  )
)

# Key genes to retain single-cell counts for (6-gene model + aliases + core markers)
key_marker_genes <- unique(c(
  "NFKB2", "NEK9", "HOXA7", "ARPC5L", "FAM30A", "KIAA0125", "LOC105371592",
  "HOXA9", "HOXA10", "MEIS1", "PBX3", "CT45A1", "CT45A2", "CT45A3", "CT45A5",
  "CD74", "CIITA", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1",
  "CDK1", "CCNB1", "CCNA2", "BUB1", "BUB1B", "CDC20", "AURKA", "TOP2A", "PLK1", "BIRC5", "MKI67",
  "HBB", "GYPA", "ANK1", "AHSP", "GATA1", "KLF1", "PF4", "GP9", "ITGB3",
  "CD34", "MPO", "ELANE", "LTF", "PGLYRP1", "CEACAM8", "CD14", "S100A8", "CD1C", "CLEC9A", "LILRA4",
  "CD3D", "CD3E", "LCK", "NKG7", "MS4A1", "CD79A", "MZB1", "COL3A1", "TNC", "RPS4Y1", "DDX3Y"
))

# ------------------------------------------------------------------------------
# 2. Build Exact 14-Cohort Input Manifest (Ordered Smallest -> Largest)
# ------------------------------------------------------------------------------
zeng_rds <- list.files(ZENG_RDS_DIR, pattern = "\\.rds$", full.names = TRUE)
# Exclude the truncated vanGalen file from ZENG_RDS_DIR and use our lossless rebuilt copy
zeng_rds <- zeng_rds[!grepl("vanGalen_2019", basename(zeng_rds), ignore.case = TRUE)]
rebuilt_vg <- file.path(RAW_COHORT_DIR, "scAML_vanGalen_2019_projected_cleaned.rds")
if (file.exists(rebuilt_vg)) {
  all_rds <- c(zeng_rds, rebuilt_vg)
} else {
  all_rds <- zeng_rds
}

# Sort smallest -> largest for fast early verification and efficient disk I/O
rds_sizes <- file.info(all_rds)$size
ord <- order(rds_sizes)
all_rds   <- all_rds[ord]
rds_sizes <- rds_sizes[ord]

if (length(args) > 0) {
  pat <- paste(args, collapse = "|")
  keep <- grepl(pat, basename(all_rds), ignore.case = TRUE)
  all_rds   <- all_rds[keep]
  rds_sizes <- rds_sizes[keep]
}

if (length(all_rds) == 0) stop("No matching cohort .rds files found!")
cat(sprintf("Queued %d cohorts (total %.2f GB):\n", length(all_rds), sum(rds_sizes) / 1024^3))
for (i in seq_along(all_rds)) {
  cat(sprintf("  [%02d] %-52s (%.1f MB)\n", i, basename(all_rds[i]), rds_sizes[i] / 1024^2))
}

# Output directories
out_ucell_dir <- file.path(DATA_PROC_DIR, "ucell_scores")
out_pb_dir    <- file.path(DATA_PROC_DIR, "pseudobulk")
out_mc_dir    <- file.path(DATA_PROC_DIR, "metacells")
for (d in c(out_ucell_dir, out_pb_dir, out_mc_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ------------------------------------------------------------------------------
# 3. Helper Functions
# ------------------------------------------------------------------------------
# Harmonize NormalvsMalignant across all 14 Zeng studies
harmonize_malignancy <- function(meta) {
  n <- nrow(meta)
  study <- as.character(meta$Study)
  diag  <- as.character(meta$Diagnosis)
  nvm   <- as.character(meta$NormalvsMalignant)
  broad <- as.character(meta$predicted_CellType_Broad)

  # Mature non-malignant immune/stromal compartments (Zeng et al. 2025 convention)
  microenv_broad <- c("B", "Naive T", "Naïve T", "CD4 Memory T", "CD8 Memory T",
                      "NK", "Plasma Cell", "Stromal")
  is_micro_lin <- broad %in% microenv_broad
  is_healthy   <- grepl("^Healthy$", diag, ignore.case = TRUE) | grepl("^Control$", as.character(meta$Timepoint), ignore.case = TRUE)

  # Tier 1: Malignancy_Strict (only explicitly called/genotyped cells)
  strict <- rep("Unassigned", n)
  strict[is_healthy] <- "Healthy_Control"
  strict[!is_healthy & nvm %in% c("malignant", "leukemic", "AML", "Disease", "MUT", "aneuploid",
                                  "TP53_multihit_HOM", "TP53_multihit_M2", "TP53HET")] <- "Malignant"
  strict[!is_healthy & nvm %in% c("normal", "healthy", "Normal", "microenvironment", "Patient",
                                  "WT", "diploid", "B", "T", "Plasma")] <- "Normal_AML_BM"
  strict[!is_healthy & nvm %in% c("preleukemic")] <- "Preleukemic"
  strict[!is_healthy & nvm %in% c("unsure", "NoCall", "ND", "unassigned")] <- "Ambiguous"

  # Tier 2: Malignancy_Broad (all 14 cohorts: uses Strict when available, else lineage-based)
  broad_mal <- strict
  need_inf <- broad_mal %in% c("Unassigned", "Ambiguous")
  broad_mal[need_inf & !is_healthy & is_micro_lin]  <- "Normal_AML_BM"
  broad_mal[need_inf & !is_healthy & !is_micro_lin & !is.na(broad)] <- "Malignant"

  # Note: in Zeng_2025/Lasry/Abbas/Wang, mature T/NK/B/Plasma rarely mislabeled as malignant -> flag clean
  data.frame(
    Malignancy_Strict = strict,
    Malignancy_Broad  = broad_mal,
    stringsAsFactors  = FALSE
  )
}

get_counts_matrix <- function(obj) {
  assay_nm <- DefaultAssay(obj)
  mat <- tryCatch(
    LayerData(obj, assay = assay_nm, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay_nm, slot = "counts")
  )
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) {
    mat <- tryCatch(
      LayerData(obj, assay = assay_nm, layer = "data"),
      error = function(e) GetAssayData(obj, assay = assay_nm, slot = "data")
    )
  }
  mat
}

aggregate_sparse_counts <- function(counts_mat, group_vec) {
  keep <- !is.na(group_vec) & nzchar(group_vec)
  counts_mat <- counts_mat[, keep, drop = FALSE]
  grp <- factor(group_vec[keep])
  mm <- Matrix::sparse.model.matrix(~ 0 + grp)
  colnames(mm) <- levels(grp)
  pb <- counts_mat %*% mm
  list(counts = pb, n_cells = as.integer(table(grp)))
}

# Safe chunked UCell scoring (25,000 cells per slice on 8 workers -> low RAM, no socket overflow)
run_ucell_chunked <- function(counts_mat, sig_list, slice_size = 25000L, n_workers = 8L) {
  n_cells <- ncol(counts_mat)
  bp <- SnowParam(workers = min(n_workers, max(1L, ceiling(n_cells / 2500))), type = "SOCK", progressbar = FALSE)
  on.exit(try(bpstop(bp), silent = TRUE), add = TRUE)

  if (n_cells <= slice_size) {
    sc <- UCell::ScoreSignatures_UCell(
      matrix = counts_mat, features = sig_list, maxRank = 1500,
      chunk.size = 2500, BPPARAM = bp
    )
    colnames(sc) <- sub("_UCell$", "", colnames(sc))
    return(sc)
  }

  starts <- seq(1L, n_cells, by = slice_size)
  parts <- vector("list", length(starts))
  for (k in seq_along(starts)) {
    i1 <- starts[k]
    i2 <- min(n_cells, i1 + slice_size - 1L)
    cat(sprintf("    UCell slice %d/%d (cells %d..%d)...\n", k, length(starts), i1, i2))
    sc_k <- UCell::ScoreSignatures_UCell(
      matrix = counts_mat[, i1:i2, drop = FALSE],
      features = sig_list, maxRank = 1500,
      chunk.size = 2500, BPPARAM = bp
    )
    colnames(sc_k) <- sub("_UCell$", "", colnames(sc_k))
    parts[[k]] <- sc_k
  }
  do.call(rbind, parts)
}

# Fast, reliable metacell construction (hdWGCNA::MetacellsByGroups per subset)
build_cohort_metacells <- function(counts_mat, meta_df, cohort_id, subset_label,
                                   group_cols = "SampleID_Unique",
                                   k_nn = 25L, max_shared = 10L, min_cells = 40L, max_mc_per_grp = 60L) {
  if (ncol(counts_mat) < min_cells) return(NULL)
  # Clean NA in grouping columns
  for (gc in group_cols) {
    meta_df[[gc]] <- ifelse(is.na(meta_df[[gc]]) | !nzchar(as.character(meta_df[[gc]])),
                            "Unmapped", as.character(meta_df[[gc]]))
  }
  grp_key <- if (length(group_cols) == 1) meta_df[[group_cols]] else apply(meta_df[, group_cols, drop = FALSE], 1, paste, collapse = "__")
  grp_tbl <- table(grp_key)
  elig_grps <- names(grp_tbl)[grp_tbl >= min_cells]
  if (length(elig_grps) == 0) return(NULL)
  keep <- grp_key %in% elig_grps
  counts_sub <- counts_mat[, keep, drop = FALSE]
  meta_sub   <- meta_df[keep, , drop = FALSE]
  if (ncol(counts_sub) < min_cells) return(NULL)

  # Create clean lightweight Seurat v5 object for hdWGCNA
  so <- CreateSeuratObject(counts = counts_sub, meta.data = meta_sub, project = cohort_id)
  so <- NormalizeData(so, verbose = FALSE)
  so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
  so <- ScaleData(so, features = VariableFeatures(so), verbose = FALSE)
  npcs_use <- min(30L, ncol(so) - 2L, length(VariableFeatures(so)) - 1L)
  so <- RunPCA(so, features = VariableFeatures(so), npcs = npcs_use, verbose = FALSE)

  so <- hdWGCNA::SetupForWGCNA(so, gene_select = "fraction", fraction = 0.02, wgcna_name = subset_label)
  so <- hdWGCNA::MetacellsByGroups(
    seurat_obj   = so,
    group.by     = group_cols,
    reduction    = "pca",
    k            = k_nn,
    max_shared   = max_shared,
    min_cells    = min_cells,
    target_metacells = max_mc_per_grp,
    ident.group  = group_cols[1],
    verbose      = FALSE
  )
  mc_obj <- hdWGCNA::GetMetacellObject(so, wgcna_name = subset_label)
  mc_obj$cohort_id    <- cohort_id
  mc_obj$subset_label <- subset_label
  mc_obj
}

# ------------------------------------------------------------------------------
# 4. Main Streaming Loop (1 Cohort at a Time -> Clean GC After Every Cohort)
# ------------------------------------------------------------------------------
manifest_log <- list()

for (idx in seq_along(all_rds)) {
  rf <- all_rds[idx]
  cohort_id <- sub("^scAML_(.*)_projected_cleaned\\.rds$", "\\1", basename(rf), ignore.case = TRUE)
  out_uc_fp <- file.path(out_ucell_dir, paste0(cohort_id, "_ucell.rds"))
  out_pb_fp <- file.path(out_pb_dir,    paste0(cohort_id, "_pseudobulk.rds"))
  out_mc_fp <- file.path(out_mc_dir,    paste0(cohort_id, "_metacells.rds"))

  if (file.exists(out_uc_fp) && file.exists(out_pb_fp) && file.exists(out_mc_fp)) {
    cat(sprintf("\n[%02d/%02d] [SKIP] %s already completed.\n", idx, length(all_rds), cohort_id))
    next
  }

  t0 <- Sys.time()
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("[%02d/%02d] STREAMING: %s (%.1f MB on disk)\n", idx, length(all_rds), cohort_id, rds_sizes[idx] / 1024^2))

  obj    <- readRDS(rf)
  counts <- get_counts_matrix(obj)
  meta   <- as.data.frame(obj@meta.data)
  meta$cell_barcode <- colnames(counts)
  rownames(meta)    <- colnames(counts)
  rm(obj); gc(verbose = FALSE)

  cat(sprintf("  Loaded matrix: %d genes x %d cells\n", nrow(counts), ncol(counts)))

  # Harmonize malignancy labels
  mal_df <- harmonize_malignancy(meta)
  meta$Malignancy_Strict <- mal_df$Malignancy_Strict
  meta$Malignancy_Broad  <- mal_df$Malignancy_Broad
  cat("  Malignancy_Broad :", paste(sprintf("%s=%d", names(table(meta$Malignancy_Broad)), table(meta$Malignancy_Broad)), collapse = ", "), "\n")

  # Resolve UCell signatures dynamically against this cohort's gene symbols
  avail_genes <- rownames(counts)
  cohort_sigs <- lapply(base_sigs, resolve_sig_for_cohort, avail_genes = avail_genes)
  # Record coverage of each signature
  cov_vec <- sapply(cohort_sigs, length)
  cat(sprintf("  Resolved %d signatures (median genes/sig = %d, min = %d)\n",
              length(cohort_sigs), as.integer(median(cov_vec)), min(cov_vec)))
  # Drop any empty signature (just in case)
  cohort_sigs <- cohort_sigs[cov_vec >= 3]

  # [1/3] UCell scoring (skip if already computed on disk)
  if (file.exists(out_uc_fp)) {
    cat("  [1/3] Reusing existing UCell scores from disk...\n")
    uc_prev <- readRDS(out_uc_fp)
    scores <- uc_prev$scores
    rm(uc_prev)
  } else {
    cat("  [1/3] Running chunked UCell scoring...\n")
    t_uc <- Sys.time()
    scores <- run_ucell_chunked(counts, cohort_sigs, slice_size = 25000L, n_workers = 8L)
    cat(sprintf("    UCell done in %.2f min (%d cells x %d signatures)\n",
                as.numeric(difftime(Sys.time(), t_uc, units = "mins")), nrow(scores), ncol(scores)))

    # Extract key marker counts + normalized expression (log1p CPM/10k)
    avail_mk <- intersect(key_marker_genes, avail_genes)
    lib_sz <- Matrix::colSums(counts)
    mk_counts <- as.matrix(t(counts[avail_mk, , drop = FALSE]))
    mk_lognorm <- log1p(sweep(mk_counts, 1, pmax(lib_sz, 1), "/") * 10000)

    # Compact cell-level metadata + UCell scores (keep essential columns to keep RDS compact)
    keep_meta_cols <- intersect(c(
      "cell_barcode", "Study", "SampleID_Unique", "PatientID", "Sample",
      "Diagnosis", "Timepoint", "AgeGroup", "nCount_RNA", "nFeature_RNA", "pct_Mito",
      "AuthorCellType", "NormalvsMalignant", "Malignancy_Strict", "Malignancy_Broad",
      "mapping_error_score", "mapping_error_QC", "predicted_CellType", "predicted_CellType_prob",
      "predicted_CellType_Broad", "Differentiation_State", "predicted_Pseudotime",
      "UMAP1_projected", "UMAP2_projected",
      "LSC104_Ng2016_UP_AUC", "LSPC_Quiescent_AUC", "LSPC_Primed_Top100_AUC",
      "LSPC_Cycle_Top100_AUC", "GMP_like_Top100_AUC", "ProMono_like_Top100_AUC",
      "Mono_like_Top100_AUC", "cDC_like_Top100_AUC"
    ), colnames(meta))

    saveRDS(list(
      cohort_id      = cohort_id,
      meta           = meta[, keep_meta_cols, drop = FALSE],
      scores         = round(scores, 4),
      sig_coverage   = cov_vec,
      marker_counts  = mk_counts,
      marker_lognorm = round(mk_lognorm, 4)
    ), out_uc_fp, compress = TRUE)
    rm(mk_counts, mk_lognorm)
  }

  # [2/3] Multi-Level Pseudobulk Aggregation (QC-pass cells)
  cat("  [2/3] Aggregating Multi-Level Pseudobulk (CellState + Simulated Bulk + Malignant + Strict)...\n")
  qc_pass <- if ("mapping_error_QC" %in% colnames(meta)) {
    !is.na(meta$mapping_error_QC) & meta$mapping_error_QC == "Pass"
  } else {
    rep(TRUE, nrow(meta))
  }
  # Fallback if mapping_error_QC has very few Pass
  if (sum(qc_pass) < 100) qc_pass <- rep(TRUE, nrow(meta))

  idx_qc <- which(qc_pass)
  c_qc   <- counts[, idx_qc, drop = FALSE]
  m_qc   <- meta[idx_qc, , drop = FALSE]
  s_qc   <- scores[idx_qc, , drop = FALSE]

  # Level A: SampleID_Unique || Malignancy_Broad || predicted_CellType_Broad
  cs_lbl <- ifelse(is.na(m_qc$predicted_CellType_Broad) | !nzchar(m_qc$predicted_CellType_Broad),
                   "Unmapped", as.character(m_qc$predicted_CellType_Broad))
  grp_cs <- paste(m_qc$SampleID_Unique, m_qc$Malignancy_Broad, cs_lbl, sep = "||")
  pb_cs  <- aggregate_sparse_counts(c_qc, grp_cs)

  sc_dt <- as.data.table(s_qc)
  sc_dt[, group_id := grp_cs]
  sc_dt[, pseudotime := suppressWarnings(as.numeric(m_qc$predicted_Pseudotime))]
  pb_cs_ucell <- sc_dt[, lapply(.SD, mean, na.rm = TRUE), by = group_id]

  # Attach static sample-level metadata (Study, PatientID, Diagnosis, Timepoint, AgeGroup)
  smp_info <- m_qc %>%
    dplyr::group_by(SampleID_Unique) %>%
    dplyr::summarise(
      Study     = dplyr::first(Study),
      PatientID = dplyr::first(PatientID),
      Diagnosis = dplyr::first(Diagnosis),
      Timepoint = dplyr::first(Timepoint),
      AgeGroup  = dplyr::first(AgeGroup),
      .groups   = "drop"
    )

  pb_cs_meta <- data.frame(
    group_id         = colnames(pb_cs$counts),
    SampleID_Unique  = sapply(strsplit(colnames(pb_cs$counts), "\\|\\|"), `[`, 1),
    Malignancy_Broad = sapply(strsplit(colnames(pb_cs$counts), "\\|\\|"), `[`, 2),
    CellType_Broad   = sapply(strsplit(colnames(pb_cs$counts), "\\|\\|"), `[`, 3),
    n_cells          = pb_cs$n_cells,
    stringsAsFactors = FALSE
  ) %>% left_join(smp_info, by = "SampleID_Unique")

  # Level B: Patient-level Simulated Bulk (All cells) vs Malignant-Only
  pb_all <- aggregate_sparse_counts(c_qc, m_qc$SampleID_Unique)
  mal_idx <- which(m_qc$Malignancy_Broad == "Malignant")
  pb_mal <- if (length(mal_idx) >= 20) {
    aggregate_sparse_counts(c_qc[, mal_idx, drop = FALSE], m_qc$SampleID_Unique[mal_idx])
  } else NULL

  # Level C: Strictly genotyped Malignant vs Normal/Preleukemic within same patient
  strict_idx <- which(m_qc$Malignancy_Strict %in% c("Malignant", "Normal_AML_BM", "Preleukemic"))
  pb_strict_ucell <- NULL
  if (length(strict_idx) >= 40) {
    st_dt <- as.data.table(s_qc[strict_idx, , drop = FALSE])
    st_dt[, SampleID_Unique := m_qc$SampleID_Unique[strict_idx]]
    st_dt[, Malignancy_Strict := m_qc$Malignancy_Strict[strict_idx]]
    st_dt[, CellType_Broad := cs_lbl[strict_idx]]
    st_dt[, NormalvsMalignant_raw := as.character(m_qc$NormalvsMalignant[strict_idx])]
    pb_strict_ucell <- list(
      by_sample_malignancy = as.data.frame(st_dt[, c(.(n_cells = .N), lapply(.SD, mean, na.rm = TRUE)),
                                                 by = .(SampleID_Unique, Malignancy_Strict, NormalvsMalignant_raw),
                                                 .SDcols = colnames(s_qc)]),
      by_sample_mal_cellstate = as.data.frame(st_dt[, c(.(n_cells = .N), lapply(.SD, mean, na.rm = TRUE)),
                                                    by = .(SampleID_Unique, Malignancy_Strict, CellType_Broad),
                                                    .SDcols = colnames(s_qc)])
    )
  }

  saveRDS(list(
    cohort_id        = cohort_id,
    pb_cellstate     = list(counts = pb_cs$counts, meta = pb_cs_meta, ucell_mean = as.data.frame(pb_cs_ucell)),
    pb_patient_all   = pb_all,
    pb_patient_mal   = pb_mal,
    pb_strict_ucell  = pb_strict_ucell,
    sample_info      = smp_info
  ), out_pb_fp, compress = TRUE)

  # [3/3] Dual hdWGCNA Metacells (Diagnosis AML/AEL/AMKL/sAML_TP53 QC-pass)
  cat("  [3/3] Constructing Dual hdWGCNA Metacells (Malignant PatientxCellState + All-Cell Patient)...\n")
  t_mc <- Sys.time()
  is_dx_leuk <- grepl("Diagnosis", as.character(m_qc$Timepoint), ignore.case = TRUE) &
                !grepl("^Healthy$", as.character(m_qc$Diagnosis), ignore.case = TRUE)
  # Fallback for Abbas_2021 (Relapse Pre-ICB AML cohort, no Diagnosis timepoint)
  if (sum(is_dx_leuk) < 100) {
    is_dx_leuk <- !grepl("^Healthy$", as.character(m_qc$Diagnosis), ignore.case = TRUE)
  }

  mc_mal <- tryCatch({
    sel_m <- which(is_dx_leuk & m_qc$Malignancy_Broad == "Malignant")
    build_cohort_metacells(c_qc[, sel_m, drop = FALSE], m_qc[sel_m, , drop = FALSE],
                           cohort_id, "malignant",
                           group_cols = c("SampleID_Unique", "predicted_CellType_Broad"),
                           k_nn = 20L, max_shared = 8L, min_cells = 30L, max_mc_per_grp = 35L)
  }, error = function(e) { cat("    mc_mal warning:", conditionMessage(e), "\n"); NULL })

  mc_all <- tryCatch({
    sel_a <- which(is_dx_leuk)
    build_cohort_metacells(c_qc[, sel_a, drop = FALSE], m_qc[sel_a, , drop = FALSE],
                           cohort_id, "all_cells",
                           group_cols = "SampleID_Unique",
                           k_nn = 25L, max_shared = 10L, min_cells = 40L, max_mc_per_grp = 60L)
  }, error = function(e) { cat("    mc_all warning:", conditionMessage(e), "\n"); NULL })

  saveRDS(list(
    cohort_id = cohort_id,
    mc_mal    = mc_mal,
    mc_all    = mc_all
  ), out_mc_fp, compress = TRUE)

  n_mc_m <- if (!is.null(mc_mal)) ncol(mc_mal) else 0L
  n_mc_a <- if (!is.null(mc_all)) ncol(mc_all) else 0L
  cat(sprintf("    Metacells done in %.2f min (Malignant=%d, All-cell=%d)\n",
              as.numeric(difftime(Sys.time(), t_mc, units = "mins")), n_mc_m, n_mc_a))

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  cat(sprintf("[DONE %02d/%02d] %s finished in %.2f min | ucell=%.1f MB, pb=%.1f MB, mc=%.1f MB\n",
              idx, length(all_rds), cohort_id, elapsed,
              file.info(out_uc_fp)$size / 1024^2,
              file.info(out_pb_fp)$size / 1024^2,
              file.info(out_mc_fp)$size / 1024^2))

  # Append immediately to persistent batch progress CSV so progress is never lost
  row_log <- data.frame(
    cohort_id = cohort_id,
    n_cells   = nrow(meta),
    n_qc_pass = sum(qc_pass),
    n_mal_broad = sum(m_qc$Malignancy_Broad == "Malignant"),
    n_mc_mal  = n_mc_m,
    n_mc_all  = n_mc_a,
    elapsed_min = elapsed,
    finished_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE
  )
  manifest_log[[cohort_id]] <- row_log
  log_fp <- file.path(LOG_DIR, "stream_process_summary.csv")
  if (file.exists(log_fp)) {
    old <- read.csv(log_fp, stringsAsFactors = FALSE)
    old_keep <- old[old$cohort_id != cohort_id, , drop = FALSE]
    # Align columns if schema upgraded
    if (!("finished_at" %in% colnames(old_keep))) old_keep$finished_at <- NA_character_
    write.csv(rbind(old_keep[, colnames(row_log), drop = FALSE], row_log), log_fp, row.names = FALSE)
  } else {
    write.csv(row_log, log_fp, row.names = FALSE)
  }

  rm(counts, meta, scores, c_qc, m_qc, s_qc, pb_cs, pb_all, pb_mal, mc_mal, mc_all, sc_dt)
  gc(verbose = FALSE)
}

if (length(manifest_log) > 0) {
  log_df <- do.call(rbind, manifest_log)
  log_fp <- file.path(LOG_DIR, "stream_process_summary.csv")
  if (file.exists(log_fp)) {
    old <- read.csv(log_fp, stringsAsFactors = FALSE)
    log_df <- rbind(old[!(old$cohort_id %in% log_df$cohort_id), ], log_df)
  }
  write.csv(log_df, log_fp, row.names = FALSE)
  cat("\n=== Streaming Batch Summary ===\n")
  print(log_df, row.names = FALSE)
}
cat("\n=== ALL QUEUED COHORTS COMPLETE ===\n")
