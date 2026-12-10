# ==============================================================================
# 02g_rebuild_vangalen2019.R
# Losslessly reconstruct scAML_vanGalen_2019_projected_cleaned.rds (21,210 cells)
# into RAW_COHORT_DIR using:
#   - Raw GEO counts: GSE116256_DIR/*.dem.txt.gz (NCBI GEO GSE116256)
#   - Intact Zeng 2025 BoneMarrowMap annotations:
#     ZENG_META_DIR/scAML_vanGalen_2019_projected_cleaned.metadata.csv.gz
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
})

out_rds <- file.path(RAW_COHORT_DIR, "scAML_vanGalen_2019_projected_cleaned.rds")
meta_gz <- file.path(ZENG_META_DIR, "scAML_vanGalen_2019_projected_cleaned.metadata.csv.gz")
gse_dir <- GSE116256_DIR

cat("=== [1] Reading Intact vanGalen_2019 BoneMarrowMap Metadata ===\n")
meta_dt <- fread(meta_gz)
target_cells <- meta_dt$Cell
target_samples <- sort(unique(meta_dt$Sample))
cat(sprintf("Target cells: %d across %d samples\n", length(target_cells), length(target_samples)))

dem_files <- list.files(gse_dir, pattern = "\\.dem\\.txt\\.gz$", full.names = TRUE)
cat(sprintf("Available GSE116256 .dem.txt.gz files: %d\n", length(dem_files)))

# Match each target sample to its exact .dem.txt.gz file
mats <- list()
common_genes <- NULL
matched_total <- 0L

for (smp in target_samples) {
  # Exact filename match: GSM..._<smp>.dem.txt.gz
  pat <- paste0("_", gsub("([\\+\\.\\-\\(\\)])", "\\\\\\1", smp), "\\.dem\\.txt\\.gz$")
  hit <- dem_files[grepl(pat, basename(dem_files))]
  if (length(hit) != 1) {
    stop("Expected 1 dem file for sample ", smp, ", found ", length(hit))
  }
  dt <- fread(hit, nThread = 8)
  genes <- dt[[1]]
  cell_cols <- colnames(dt)[-1]
  keep_cols <- intersect(cell_cols, target_cells)
  if (length(keep_cols) == 0) {
    warning("0 overlapping barcodes for ", smp)
    next
  }
  sub_mat <- as.matrix(dt[, ..keep_cols])
  storage.mode(sub_mat) <- "numeric"
  sp_mat <- Matrix::Matrix(sub_mat, sparse = TRUE)
  rownames(sp_mat) <- genes
  colnames(sp_mat) <- keep_cols

  if (is.null(common_genes)) {
    common_genes <- genes
  } else if (!identical(common_genes, genes)) {
    common_genes <- intersect(common_genes, genes)
  }
  mats[[smp]] <- sp_mat
  matched_total <- matched_total + ncol(sp_mat)
  cat(sprintf("  %-14s : matched %4d / %4d cells (%s)\n",
              smp, ncol(sp_mat), sum(meta_dt$Sample == smp), basename(hit)))
}

cat(sprintf("\nTotal matched cells: %d / %d (%.2f%%) | Genes: %d\n",
            matched_total, nrow(meta_dt), 100 * matched_total / nrow(meta_dt), length(common_genes)))

counts_all <- do.call(cbind, lapply(mats, function(m) m[common_genes, , drop = FALSE]))
# Reorder to exact metadata order
keep_cells <- intersect(target_cells, colnames(counts_all))
counts_all <- counts_all[, keep_cells, drop = FALSE]

meta_df <- as.data.frame(meta_dt[match(keep_cells, meta_dt$Cell), ])
rownames(meta_df) <- meta_df$Cell
meta_df$Cell <- NULL

obj <- CreateSeuratObject(counts = counts_all, meta.data = meta_df, project = "vanGalen_2019")
obj <- NormalizeData(obj, verbose = FALSE)

saveRDS(obj, out_rds, compress = TRUE)
cat(sprintf("Saved lossless reconstructed vanGalen_2019 RDS: %s (%.2f MB, %d genes x %d cells)\n",
            out_rds, file.info(out_rds)$size / 1024^2, nrow(obj), ncol(obj)))
