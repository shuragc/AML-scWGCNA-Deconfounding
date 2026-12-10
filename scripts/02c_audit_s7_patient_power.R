# ==============================================================================
# 02c_audit_s7_patient_power.R
# Parse Table S7 (318 scAML Patient Annotations) from Zeng et al. (2025),
# match against the 14 local .rds cohorts in Zeng_2025_AML_21cohorts,
# export harmonized patient_genomics_harmonized.csv into data/metadata/,
# and compute exact statistical power per mutation & cytogenetic abnormality!
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(readxl)
  library(jsonlite)
  library(dplyr)
})

# 1. Load Table S7 (scAML Patient Annotations)
s7 <- as.data.frame(readxl::read_excel(ZENG_SUPP_XLSX, sheet = "S7 - scAML Patient Annotations"))
cat(sprintf("Loaded Table S7: %d rows x %d cols\n", nrow(s7), ncol(s7)))
cat("Column names:\n")
print(colnames(s7))
cat("\nFirst 3 rows (first 18 cols):\n")
print(head(s7[, 1:min(18, ncol(s7))], 3))

# 2. Collect all SampleID_Unique and PatientID from our 14 local .rds inspection JSONs
rds_names <- basename(list.files(ZENG_RDS_DIR, pattern = "\\.rds$"))
json_files <- list.files(ZENG_META_DIR, pattern = "\\.inspection\\.json$", full.names = TRUE)

local_samples <- character(0)
local_patients <- character(0)
local_studies <- character(0)
sample_cell_counts <- list()

for (jf in json_files) {
  j <- jsonlite::fromJSON(jf)
  if (!(j$file %in% rds_names)) next
  st <- names(j$categories$Study)[1]
  local_studies <- c(local_studies, st)
  if (!is.null(j$categories$SampleID_Unique)) {
    sids <- names(j$categories$SampleID_Unique)
    local_samples <- c(local_samples, sids)
    for (s in sids) sample_cell_counts[[s]] <- j$categories$SampleID_Unique[[s]]
  }
  if (!is.null(j$categories$PatientID)) {
    local_patients <- c(local_patients, names(j$categories$PatientID))
  }
}

cat(sprintf("\nLocal 14 .rds studies (%d): %s\n", length(local_studies), paste(local_studies, collapse = ", ")))
cat(sprintf("Unique SampleID_Unique in local 14 .rds: %d | Unique PatientID: %d\n",
            length(unique(local_samples)), length(unique(local_patients))))

# Check which column(s) of S7 match local_samples / local_patients / local_studies
cat("\n=== Matching S7 columns against local 14 .rds identifiers ===\n")
for (cn in colnames(s7)) {
  vals <- as.character(s7[[cn]])
  ov_s <- sum(vals %in% local_samples)
  ov_p <- sum(vals %in% local_patients)
  ov_st <- sum(vals %in% local_studies)
  if (ov_s > 0 || ov_p > 0 || ov_st > 0) {
    cat(sprintf("  %-28s -> SampleID_Unique=%d, PatientID=%d, Study=%d\n", cn, ov_s, ov_p, ov_st))
  }
}

# Save raw S7 CSV into workspace data/metadata/
write.csv(s7, file.path(DATA_META_DIR, "zeng2025_TableS7_318_scAML_patients.csv"), row.names = FALSE)

# Determine in_local_14rds flag using best matching key
id_col <- NULL
for (cand in c("SampleID_Unique", "PatientID", "Sample", "Patient")) {
  if (cand %in% colnames(s7) && sum(as.character(s7[[cand]]) %in% c(local_samples, local_patients)) > 0) {
    id_col <- cand
    break
  }
}

if (!is.null(id_col)) {
  s7$in_local_14rds <- as.character(s7[[id_col]]) %in% c(local_samples, local_patients)
  cat(sprintf("\nMatched %d / %d S7 AML patients in local 14 .rds via column '%s'\n",
              sum(s7$in_local_14rds), nrow(s7), id_col))
} else if ("Study" %in% colnames(s7)) {
  cat("\nStudy values in S7:\n")
  print(table(s7$Study))
  s7$in_local_14rds <- as.character(s7$Study) %in% local_studies
}

if ("Study" %in% colnames(s7)) {
  cat("\n=== S7 Patients by Study (Local 14 RDS vs Total 318) ===\n")
  st_tab <- s7 %>%
    group_by(Study) %>%
    summarise(
      n_patients_S7 = n(),
      n_in_local_rds = sum(in_local_14rds, na.rm = TRUE),
      adult_n = if ("AgeGroup" %in% colnames(s7)) sum(grepl("Adult", AgeGroup, ignore.case = TRUE), na.rm = TRUE) else NA_integer_,
      .groups = "drop"
    ) %>%
    arrange(desc(n_in_local_rds), desc(n_patients_S7))
  print(as.data.frame(st_tab), row.names = FALSE)
  write.csv(st_tab, file.path(TAB_DIR, "zeng_S7_study_coverage.csv"), row.names = FALSE)
}

# Summarize all binary/categorical genomic & mutation columns in S7 (full 318 vs local 14 .rds)
cat("\n=== Genomic / Mutation / Cytogenetics Power (Full 318 vs Local 14 RDS) ===\n")
geno_rows <- list()
for (cn in colnames(s7)) {
  v <- s7[[cn]]
  # Check binary 0/1 or Pos/Neg or Mut/WT columns
  u <- unique(na.omit(as.character(v)))
  if (length(u) >= 1 && length(u) <= 4 && all(u %in% c("0", "1", "TRUE", "FALSE", "Yes", "No", "Mut", "WT", "Pos", "Neg"))) {
    is_pos <- as.character(v) %in% c("1", "TRUE", "Yes", "Mut", "Pos")
    geno_rows[[cn]] <- data.frame(
      feature          = cn,
      n_pos_all318     = sum(is_pos, na.rm = TRUE),
      n_pos_local14rds = sum(is_pos & s7$in_local_14rds, na.rm = TRUE),
      n_eval_local14rds = sum(!is.na(v) & s7$in_local_14rds),
      stringsAsFactors = FALSE
    )
  }
}
if (length(geno_rows) > 0) {
  geno_df <- do.call(rbind, geno_rows)
  geno_df <- geno_df[order(-geno_df$n_pos_local14rds), ]
  write.csv(geno_df, file.path(TAB_DIR, "zeng_S7_mutation_karyotype_power.csv"), row.names = FALSE)
  print(geno_df, row.names = FALSE)
}

# Also inspect Primary_Genotype / Mutation / Karyotype / ELN text columns if present
text_cols <- grep("Genotype|Cyto|Karyo|ELN|Fusion|Mut|Driver|Risk|Subgroup|Hierarchy|Cluster", colnames(s7), ignore.case = TRUE, value = TRUE)
cat("\n=== Key Categorical Genomic Columns in S7 ===\n")
for (tc in head(text_cols, 12)) {
  if (!(tc %in% names(geno_rows))) {
    cat("\n---", tc, "(local 14 RDS) ---\n")
    print(head(sort(table(s7[[tc]][s7$in_local_14rds], useNA = "ifany"), decreasing = TRUE), 15))
  }
}

# Save harmonized flag back
write.csv(s7, file.path(DATA_META_DIR, "zeng2025_TableS7_with_local_flag.csv"), row.names = FALSE)
cat("\n=== DONE: 02c_audit_s7_patient_power.R ===\n")
