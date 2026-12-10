# ==============================================================================
# 02d_harmonize_s7_and_verify_vangalen.R
# 1. Harmonize Zeng et al. (2025) Table S7 (318 patients) with the 14 local .rds
#    cohorts (including mapping This_Study -> Zeng_2025 => 201 matched AML patients,
#    144/171 = 84% of all adult AML patients!).
# 2. Export clean binary patient_genomics_harmonized.csv for Fig 1-6 models.
# 3. Smoke-test loading scAML_vanGalen_2019_projected_cleaned.rds (6.5 MB).
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(readxl)
  library(jsonlite)
  library(dplyr)
  library(Seurat)
})

# 1. Load Table S7 and local inspection JSONs
s7 <- as.data.frame(readxl::read_excel(ZENG_SUPP_XLSX, sheet = "S7 - scAML Patient Annotations"))
rds_names <- basename(list.files(ZENG_RDS_DIR, pattern = "\\.rds$"))
json_files <- list.files(ZENG_META_DIR, pattern = "\\.inspection\\.json$", full.names = TRUE)

local_map <- list()
for (jf in json_files) {
  j <- jsonlite::fromJSON(jf)
  if (!(j$file %in% rds_names)) next
  st <- names(j$categories$Study)[1]
  sids <- names(j$categories$SampleID_Unique)
  pids <- names(j$categories$PatientID)
  local_map[[st]] <- list(study = st, rds_file = j$file, sample_ids = sids, patient_ids = pids,
                          sample_counts = unlist(j$categories$SampleID_Unique))
}

all_local_samples  <- unique(unlist(lapply(local_map, `[[`, "sample_ids")))
all_local_patients <- unique(unlist(lapply(local_map, `[[`, "patient_ids")))
all_local_studies  <- names(local_map)

# Harmonize Study name (This_Study in S7 == Zeng_2025 in .rds)
s7$Study_RDS <- ifelse(s7$Study == "This_Study", "Zeng_2025", as.character(s7$Study))
s7$patientID_RDS <- sub("^This_Study__", "Zeng_2025__", as.character(s7$patientID))

s7$match_by_sample  <- as.character(s7$custombatch) %in% all_local_samples
s7$match_by_patient <- s7$patientID_RDS %in% all_local_patients
s7$match_by_study   <- s7$Study_RDS %in% all_local_studies
s7$in_local_14rds   <- s7$match_by_sample | s7$match_by_patient | s7$match_by_study

cat(sprintf("Total S7 AML patients: %d | In local 14 .rds: %d (match_sample=%d, match_patient=%d, match_study=%d)\n",
            nrow(s7), sum(s7$in_local_14rds), sum(s7$match_by_sample), sum(s7$match_by_patient), sum(s7$match_by_study)))
cat(sprintf("Adult AML in S7: %d | In local 14 .rds: %d (%.1f%%)\n",
            sum(s7$AgeGroup == "Adult", na.rm = TRUE),
            sum(s7$AgeGroup == "Adult" & s7$in_local_14rds, na.rm = TRUE),
            100 * sum(s7$AgeGroup == "Adult" & s7$in_local_14rds, na.rm = TRUE) / sum(s7$AgeGroup == "Adult", na.rm = TRUE)))

# Check how Zeng_2025 PatientIDs look vs This_Study
cat("\nZeng_2025 local SampleID_Unique examples:\n")
print(head(local_map[["Zeng_2025"]]$sample_ids, 10))
cat("S7 This_Study custombatch examples:\n")
print(head(s7$custombatch[s7$Study == "This_Study"], 10))

# Inspect unique values of mutation & cytogenetic columns
mut_cols <- c("ASXL1","BCOR","BCORL1","CALR","CSF3R","CEBPA","DNMT3A","EZH2",
              "FLT3_ITD","FLT3_TKD","FLT3","GATA2","IDH1","IDH2","JAK2","KIT",
              "KMT2A","KRAS","NRAS","NF1","NOTCH1","NPM1","PHF6","PTPN11",
              "RAD21","RUNX1","SF3B1","SMC1A","SMC3","SRSF2","STAG2","TET2",
              "TP53","U2AF1","WT1","ZRSR2","Chromatin_mut","Spliceosome_mut",
              "del7_7q","del5_5q","del17_17p","trisomy_8")
mut_cols <- intersect(mut_cols, colnames(s7))

cat("\nUnique values in sample mutation columns (NPM1, RUNX1, TP53, del7_7q):\n")
for (mc in c("NPM1", "RUNX1", "TP53", "del7_7q")) {
  cat(" ", mc, ":", paste(unique(s7[[mc]]), collapse = ", "), "\n")
}

# Parse binary status robustly (MUT/YES/1/POS/DEL -> 1, WT/NO/0/NEG -> 0, NA -> NA)
to_bin <- function(x) {
  v <- toupper(trimws(as.character(x)))
  out <- rep(NA_integer_, length(v))
  out[v %in% c("MUT", "MUTATED", "YES", "1", "TRUE", "POS", "POSITIVE", "DEL", "PRESENT", "GAIN")] <- 1L
  out[v %in% c("WT", "WILDTYPE", "NO", "0", "FALSE", "NEG", "NEGATIVE", "ABSENT", "NONE")] <- 0L
  out
}

harm <- data.frame(
  custombatch      = as.character(s7$custombatch),
  Study            = s7$Study_RDS,
  Sample_ID        = as.character(s7$Sample_ID),
  patientID        = s7$patientID_RDS,
  in_local_14rds   = s7$in_local_14rds,
  Diagnosis        = as.character(s7$Diagnosis),
  Timepoint        = as.character(s7$Timepoint),
  AgeGroup         = as.character(s7$AgeGroup),
  Age_at_Diagnosis = suppressWarnings(as.numeric(s7$Age_at_Diagnosis)),
  Risk_Class       = as.character(s7$Risk_Class),
  Hierarchy_Class  = as.character(s7$Hierarchy_Class),
  Differentiation_Pattern = as.character(s7$Differentiation_Pattern),
  Fusion           = as.character(s7$Fusion),
  Key_Fusions      = as.character(s7$Key_Fusions),
  Karyotype        = as.character(s7$Karyotype),
  Cytogenetics     = as.character(s7$Cytogenetics),
  stringsAsFactors = FALSE
)

for (mc in mut_cols) {
  harm[[mc]] <- to_bin(s7[[mc]])
}

# Derived ELN2017 / ELN2022 composite indicators
mr_genes <- intersect(c("ASXL1","BCOR","EZH2","RUNX1","SF3B1","SRSF2","STAG2","U2AF1","ZRSR2"), colnames(harm))
mr_mat <- as.matrix(harm[, mr_genes, drop = FALSE])
harm$AML_MR_ELN2022 <- ifelse(rowSums(mr_mat == 1, na.rm = TRUE) > 0, 1L,
                       ifelse(rowSums(!is.na(mr_mat)) >= 3, 0L, NA_integer_))
harm$Complex_Karyotype <- ifelse(grepl("Complex", harm$Karyotype, ignore.case = TRUE), 1L,
                          ifelse(!is.na(harm$Karyotype) & harm$Karyotype != "NA", 0L, NA_integer_))
harm$RUNX1_RUNX1T1 <- ifelse(grepl("RUNX1-RUNX1T1", harm$Fusion, ignore.case = TRUE) | grepl("RUNX1-RUNX1T1", harm$Key_Fusions, ignore.case = TRUE), 1L,
                      ifelse(!is.na(harm$Key_Fusions) & harm$Key_Fusions != "NA", 0L, NA_integer_))
harm$CBFB_MYH11    <- ifelse(grepl("CBFB-MYH11", harm$Fusion, ignore.case = TRUE) | grepl("CBFB-MYH11", harm$Key_Fusions, ignore.case = TRUE), 1L,
                      ifelse(!is.na(harm$Key_Fusions) & harm$Key_Fusions != "NA", 0L, NA_integer_))
harm$KMT2A_r       <- ifelse(grepl("MLL-r|KMT2A", harm$Key_Fusions, ignore.case = TRUE) | grepl("KMT2A|MLL", harm$Fusion, ignore.case = TRUE), 1L,
                      ifelse(!is.na(harm$Key_Fusions) & harm$Key_Fusions != "NA", 0L, NA_integer_))
harm$GATA2_MECOM   <- ifelse(grepl("MECOM|EVI1", harm$Fusion, ignore.case = TRUE) | grepl("EVI1|inv\\(3\\)", harm$Cytogenetics, ignore.case = TRUE), 1L,
                      ifelse(!is.na(harm$Key_Fusions) & harm$Key_Fusions != "NA", 0L, NA_integer_))

write.csv(harm, file.path(DATA_META_DIR, "patient_genomics_harmonized.csv"), row.names = FALSE)

# Print exact power table for all binary genomic features
bin_features <- c("NPM1", "FLT3_ITD", "FLT3", "DNMT3A", "RUNX1", "TP53", "ASXL1", "AML_MR_ELN2022",
                  "CEBPA", "IDH1", "IDH2", "TET2", "NRAS", "KRAS", "PTPN11", "WT1", "KIT",
                  "SRSF2", "SF3B1", "U2AF1", "BCOR", "STAG2", "EZH2", "Chromatin_mut", "Spliceosome_mut",
                  "RUNX1_RUNX1T1", "CBFB_MYH11", "KMT2A_r", "GATA2_MECOM",
                  "Complex_Karyotype", "del5_5q", "del7_7q", "del17_17p", "trisomy_8")
bin_features <- intersect(bin_features, colnames(harm))

pow_df <- do.call(rbind, lapply(bin_features, function(f) {
  v_all <- harm[[f]]
  v_loc <- harm[[f]][harm$in_local_14rds]
  v_adu <- harm[[f]][harm$in_local_14rds & harm$AgeGroup == "Adult"]
  data.frame(
    feature         = f,
    all318_pos      = sum(v_all == 1, na.rm = TRUE),
    local14_pos     = sum(v_loc == 1, na.rm = TRUE),
    local14_wt      = sum(v_loc == 0, na.rm = TRUE),
    local14_adult_pos = sum(v_adu == 1, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
pow_df <- pow_df[order(-pow_df$local14_pos), ]
write.csv(pow_df, file.path(TAB_DIR, "zeng_S7_mutation_karyotype_power.csv"), row.names = FALSE)
cat("\n=== EXACT STATISTICAL POWER: LOCAL 14 RDS COHORTS (n = 201 AML) vs FULL 318 ===\n")
print(pow_df, row.names = FALSE)

# 3. Verify loading scAML_vanGalen_2019_projected_cleaned.rds!
cat("\n=== [3] Smoke-Test Loading scAML_vanGalen_2019_projected_cleaned.rds ===\n")
vg_path <- file.path(ZENG_RDS_DIR, "scAML_vanGalen_2019_projected_cleaned.rds")
cat("File size on disk:", round(file.info(vg_path)$size / 1024^2, 2), "MB\n")
tryCatch({
  obj <- readRDS(vg_path)
  cat("Loaded successfully! Class:", paste(class(obj), collapse = ", "), "\n")
  cat("Dim:", paste(dim(obj), collapse = " x "), "\n")
  cat("Assays:", paste(Assays(obj), collapse = ", "), "\n")
  cat("Metadata cols:", ncol(obj@meta.data), "\n")
  cat("SampleID_Unique n:", length(unique(obj$SampleID_Unique)), "\n")
  cat("NormalvsMalignant table:\n")
  print(table(obj$NormalvsMalignant, useNA = "ifany"))
  cat("predicted_CellType_Broad table:\n")
  print(head(sort(table(obj$predicted_CellType_Broad, useNA = "ifany"), decreasing = TRUE), 15))
}, error = function(e) {
  cat("READ ERROR on vanGalen_2019:", conditionMessage(e), "\n")
})
