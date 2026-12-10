# ==============================================================================
# 02f_check_malignancy_and_vangalen.R
# 1. Inspect NormalvsMalignant, Diagnosis, Timepoint across all 14 local cohorts.
# 2. Check exact barcode matching between vanGalen_2019 metadata.csv.gz and
#    local GSE116256 raw dem.txt.gz count files for lossless reconstruction.
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
library(jsonlite)
library(data.table)

rds_names <- basename(list.files(ZENG_RDS_DIR, pattern = "\\.rds$"))
json_files <- sort(list.files(ZENG_META_DIR, pattern = "\\.inspection\\.json$", full.names = TRUE))

cat("=== [1] NormalvsMalignant & Diagnosis Labels Across All 14 Local Cohorts ===\n")
mal_rows <- list()
for (jf in json_files) {
  j <- fromJSON(jf)
  if (!(j$file %in% rds_names)) next
  st <- names(j$categories$Study)[1]
  mv <- j$categories$NormalvsMalignant
  dv <- j$categories$Diagnosis
  tv <- j$categories$Timepoint
  cat(sprintf("\n[%s] cells=%d | genes=%s\n", st, j$cells,
              tryCatch(j$assays$layers$counts$dim[[1]][1], error = function(e) "NA")))
  cat("  Diagnosis        :", paste(sprintf("%s=%d", names(dv), unlist(dv)), collapse = ", "), "\n")
  cat("  Timepoint        :", paste(sprintf("%s=%d", names(tv), unlist(tv)), collapse = ", "), "\n")
  cat("  NormalvsMalignant:", paste(sprintf("%s=%d", names(mv), unlist(mv)), collapse = ", "), "\n")
  if (!is.null(mv)) {
    mal_rows[[st]] <- data.frame(
      study = st, label = names(mv), n_cells = as.integer(unlist(mv)), stringsAsFactors = FALSE
    )
  }
}
mal_df <- do.call(rbind, mal_rows)
write.csv(mal_df, file.path(TAB_DIR, "zeng_14cohorts_malignancy_labels.csv"), row.names = FALSE)

# Also inspect cross-tab of Diagnosis x NormalvsMalignant from vanGalen & BeneytoCalabuig metadata.csv.gz
cat("\n=== [2] Checking Numeric Codes (e.g. '3', '5') in metadata.csv.gz ===\n")
for (st_file in c("scAML_vanGalen_2019_projected_cleaned.metadata.csv.gz",
                  "scAML_BeneytoCalabuig_2023_projected_cleaned.metadata.csv.gz",
                  "scAML_Lasry_2022_projected_cleaned.metadata.csv.gz",
                  "scAML_Zeng_2025_projected_cleaned.metadata.csv.gz")) {
  fp <- file.path(ZENG_META_DIR, st_file)
  if (file.exists(fp)) {
    dt <- fread(fp, select = intersect(c("cell_barcode", "V1", "Sample", "Diagnosis", "NormalvsMalignant", "predicted_CellType_Broad", "mapping_error_QC"),
                                       names(fread(fp, nrows = 1))))
    cat("\n---", st_file, "(nrow=", nrow(dt), ") ---\n")
    print(table(dt$Diagnosis, dt$NormalvsMalignant, useNA = "ifany"))
  }
}

# 3. Inspect vanGalen metadata barcodes vs GSE116256 raw files
cat("\n=== [3] Checking vanGalen_2019 Barcode Format vs GSE116256 Raw Files ===\n")
vg_meta_fp <- file.path(ZENG_META_DIR, "scAML_vanGalen_2019_projected_cleaned.metadata.csv.gz")
vg_meta <- fread(vg_meta_fp)
cat("vanGalen metadata dim:", dim(vg_meta), "\n")
cat("First 5 col names:", paste(head(colnames(vg_meta), 8), collapse = ", "), "\n")
cat("First 5 barcodes (col 1):", paste(head(vg_meta[[1]], 5), collapse = " | "), "\n")
cat("Unique Samples in vanGalen metadata (n=", length(unique(vg_meta$Sample)), "):\n", sep = "")
print(sort(unique(vg_meta$Sample)))

gse_dir <- GSE116256_DIR
dem_files <- sort(list.files(gse_dir, pattern = "\\.dem\\.txt\\.gz$", full.names = TRUE))
cat("Found", length(dem_files), ".dem.txt.gz files in GSE116256_DIR\n")
if (length(dem_files) > 0) {
  hdr <- colnames(fread(dem_files[1], nrows = 2))
  cat("Sample dem file:", basename(dem_files[1]), "first 5 cols:", paste(head(hdr, 6), collapse = " | "), "\n")
}
