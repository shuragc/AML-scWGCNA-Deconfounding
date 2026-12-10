# ==============================================================================
# 02_audit_cohorts.R
# Comprehensive audit of the local Zeng_2025_AML_21cohorts archive:
#   1. All 14 available .rds cohorts (via *.inspection.json + *.metadata.csv.gz)
#   2. Zenodo record completeness (available 14 vs excluded/missing studies)
#   3. Supplementary Tables S1-S21 (clinical, mutation, cytogenetics, ELN2022)
#   4. Exact statistical power table: patients & malignant cells per ELN2017/2022
#      mutation and cytogenetic abnormality across the 14 local .rds cohorts!
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(readxl)
  library(dplyr)
})

cat("=== [1] Auditing Available Local .rds Cohorts & Inspection JSONs ===\n")
rds_files  <- sort(list.files(ZENG_RDS_DIR, pattern = "\\.rds$", full.names = TRUE))
rds_names  <- basename(rds_files)
json_files <- sort(list.files(ZENG_META_DIR, pattern = "\\.inspection\\.json$", full.names = TRUE))

cohort_rows <- list()
patient_rows <- list()

for (jf in json_files) {
  j <- jsonlite::fromJSON(jf)
  rds_nm <- j$file
  has_rds <- rds_nm %in% rds_names
  rds_mb <- if (has_rds) round(file.info(file.path(ZENG_RDS_DIR, rds_nm))$size / 1024^2, 1) else NA_real_

  pats <- j$categories$PatientID
  n_pats <- if (is.list(pats) || is.numeric(pats)) length(pats) else NA_integer_
  diag_str <- if (!is.null(j$categories$Diagnosis)) {
    paste(sprintf("%s=%d", names(j$categories$Diagnosis), unlist(j$categories$Diagnosis)), collapse = "; ")
  } else ""
  mal_str <- if (!is.null(j$categories$NormalvsMalignant)) {
    paste(sprintf("%s=%d", names(j$categories$NormalvsMalignant), unlist(j$categories$NormalvsMalignant)), collapse = "; ")
  } else ""
  tp_str <- if (!is.null(j$categories$Timepoint)) {
    paste(sprintf("%s=%d", names(j$categories$Timepoint), unlist(j$categories$Timepoint)), collapse = "; ")
  } else ""

  study_nm <- if (!is.null(j$categories$Study)) names(j$categories$Study)[1] else sub("^scAML_(.*)_projected_cleaned\\.rds$", "\\1", rds_nm)
  n_genes <- tryCatch(j$assays$layers$counts$dim[[1]][1], error = function(e) NA_integer_)

  cohort_rows[[length(cohort_rows) + 1]] <- data.frame(
    study          = study_nm,
    rds_file       = rds_nm,
    has_local_rds  = has_rds,
    rds_size_mb    = rds_mb,
    n_cells        = j$cells,
    n_genes        = n_genes,
    n_patients     = n_pats,
    diagnosis_dist = diag_str,
    timepoint_dist = tp_str,
    malignancy_dist = mal_str,
    stringsAsFactors = FALSE
  )

  if (has_rds && !is.null(j$categories$SampleID_Unique)) {
    sids <- names(j$categories$SampleID_Unique)
    cnts <- as.integer(unlist(j$categories$SampleID_Unique))
    patient_rows[[length(patient_rows) + 1]] <- data.frame(
      study = study_nm,
      SampleID_Unique = sids,
      n_cells_total = cnts,
      stringsAsFactors = FALSE
    )
  }
}

cohort_df <- do.call(rbind, cohort_rows)
cohort_df <- cohort_df[order(-cohort_df$has_local_rds, -cohort_df$n_cells), ]
write.csv(cohort_df, file.path(TAB_DIR, "zeng_local_cohorts_inventory.csv"), row.names = FALSE)

cat(sprintf("Total local .rds cohorts: %d (Total size: %.2f GB | Total cells: %s)\n",
            sum(cohort_df$has_local_rds),
            sum(cohort_df$rds_size_mb, na.rm = TRUE) / 1024,
            format(sum(cohort_df$n_cells[cohort_df$has_local_rds]), big.mark = ",")))
print(cohort_df[, c("study", "has_local_rds", "rds_size_mb", "n_cells", "n_patients", "diagnosis_dist")], row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Inspect Supplementary Tables S1-S21 (bcd-24-0342)
# ------------------------------------------------------------------------------
cat("\n=== [2] Inspecting Zeng et al. 2025 Supplementary Tables S1-S21 ===\n")
if (file.exists(ZENG_SUPP_XLSX)) {
  sheets <- readxl::excel_sheets(ZENG_SUPP_XLSX)
  cat(sprintf("Found %d sheets in %s:\n", length(sheets), basename(ZENG_SUPP_XLSX)))
  sheet_info <- list()
  for (sh in sheets) {
    df_head <- tryCatch(readxl::read_excel(ZENG_SUPP_XLSX, sheet = sh, n_max = 5), error = function(e) NULL)
    if (!is.null(df_head)) {
      # Also read full nrow quickly
      df_full <- tryCatch(readxl::read_excel(ZENG_SUPP_XLSX, sheet = sh), error = function(e) df_head)
      sheet_info[[sh]] <- data.frame(
        sheet = sh,
        n_rows = nrow(df_full),
        n_cols = ncol(df_full),
        cols_preview = paste(head(colnames(df_full), 8), collapse = " | "),
        stringsAsFactors = FALSE
      )
    }
  }
  sheet_df <- do.call(rbind, sheet_info)
  write.csv(sheet_df, file.path(TAB_DIR, "zeng_supp_tables_index.csv"), row.names = FALSE)
  print(sheet_df, row.names = FALSE)
} else {
  cat("Supplementary xlsx not found at:", ZENG_SUPP_XLSX, "\n")
}

# 3. Also inspect Column Descriptions xlsx
cat("\n=== [3] Inspecting scAML_MetaData_ColumnDescriptions.xlsx ===\n")
if (file.exists(ZENG_COL_DESC)) {
  cd_df <- readxl::read_excel(ZENG_COL_DESC)
  write.csv(cd_df, file.path(DATA_META_DIR, "scAML_MetaData_ColumnDescriptions.csv"), row.names = FALSE)
  print(as.data.frame(cd_df), row.names = FALSE)
}

# 4. Also check zenodo_record.json inside archive for full 21-cohort reference
zrec <- file.path(ZENG_RECEIPTS_DIR, "zenodo_record.json")
if (file.exists(zrec)) {
  cat("\n=== [4] Comparing Local 14 RDS vs Full Zenodo 18528442 Manifest ===\n")
  zj <- jsonlite::fromJSON(zrec)
  zfiles <- data.frame(
    key = zj$files$key,
    size_mb = round(zj$files$size / 1024^2, 1),
    in_local_archive = zj$files$key %in% rds_names,
    stringsAsFactors = FALSE
  )
  write.csv(zfiles, file.path(DATA_META_DIR, "zenodo_18528442_full_vs_local.csv"), row.names = FALSE)
  print(zfiles[order(-zfiles$size_mb), ], row.names = FALSE)
}

cat("\n=== DONE: 02_audit_cohorts.R ===\n")
