# ==============================================================================
# Project Configuration: Single-Cell Deconstruction of Bulk AML WGCNA Modules
# ==============================================================================
# 100% portable across local workstations, HPC clusters, and CI environments.
#
# Quick-start (reproducing all 11 figures & Supplementary Tables S1-S10 from
# the precomputed tables in results/tables/):
#   No environment variables are required; run directly from the repository root.
#
# Full end-to-end reproduction from raw public datasets:
#   Copy `.Renviron.example` to `.Renviron` (gitignored), fill in the paths to
#   your downloaded public repositories (or place them under `data/external/`),
#   and run scripts `01` through `10` sequentially.
# ==============================================================================

# Ensure R curl/httr/OmnipathR honor custom CA bundles when configured
if (nzchar(Sys.getenv("CURL_CA_BUNDLE"))) {
  Sys.setenv(CURL_SSL_BACKEND = "openssl")
}

.detect_project_root <- function() {
  env_dir <- Sys.getenv("AML_SC_PROJ_DIR", unset = "")
  if (nzchar(env_dir) && dir.exists(env_dir)) {
    return(normalizePath(env_dir, winslash = "/"))
  }
  wd <- normalizePath(getwd(), winslash = "/")
  if (file.exists(file.path(wd, "scripts", "config.R"))) return(wd)
  if (file.exists(file.path(dirname(wd), "scripts", "config.R"))) return(dirname(wd))
  wd
}

.env_path <- function(var_name, default_path) {
  val <- Sys.getenv(var_name, unset = "")
  if (nzchar(val)) val else default_path
}

# 1. Core Repository & External Dataset Paths (all env-var overridable)
PROJECT_DIR      <- .detect_project_root()
DATA_DIR         <- file.path(PROJECT_DIR, "data")
DATA_BULK_DIR    <- file.path(DATA_DIR, "bulk_modules")
DATA_META_DIR    <- file.path(DATA_DIR, "metadata")
DATA_PROC_DIR    <- file.path(DATA_DIR, "processed")
SCRIPT_DIR       <- file.path(PROJECT_DIR, "scripts")
RESULTS_DIR      <- file.path(PROJECT_DIR, "results")
FIG_DIR          <- file.path(RESULTS_DIR, "figures")
TAB_DIR          <- file.path(RESULTS_DIR, "tables")
LOG_DIR          <- file.path(RESULTS_DIR, "logs")

# External public dataset roots (see DATA_AVAILABILITY.md & .Renviron.example)
RAW_SC_DIR       <- .env_path("AML_SC_RAW_DIR",       file.path(DATA_DIR, "raw_sc"))
WAREHOUSE_DIR    <- .env_path("AML_SC_WAREHOUSE_DIR", file.path(DATA_DIR, "external"))
ORIG_ARCHIVE_DIR <- .env_path("AML_SC_ORIG_ARCHIVE",  file.path(WAREHOUSE_DIR, "Guo2021_archive"))
ZENG_ARCHIVE_DIR <- .env_path("AML_SC_ZENG_DIR",      file.path(WAREHOUSE_DIR, "Zeng_2025_AML_21cohorts"))

# Zeng et al. (Blood Cancer Discovery 2025; Zenodo 18528442) subpaths
ZENG_RDS_DIR      <- .env_path("AML_SC_ZENG_RDS_DIR",      file.path(ZENG_ARCHIVE_DIR, "rds"))
ZENG_META_DIR     <- .env_path("AML_SC_ZENG_META_DIR",     file.path(ZENG_ARCHIVE_DIR, "metadata"))
ZENG_RECEIPTS_DIR <- .env_path("AML_SC_ZENG_RECEIPTS_DIR", file.path(ZENG_ARCHIVE_DIR, "receipts"))
ZENG_SUPP_XLSX    <- .env_path("AML_SC_ZENG_SUPP_XLSX",
                               file.path(ZENG_META_DIR, "bcd-24-0342_supplementary_tables_s1-s21_suppst1.xlsx"))
ZENG_COL_DESC     <- .env_path("AML_SC_ZENG_COL_DESC",
                               file.path(ZENG_META_DIR, "scAML_MetaData_ColumnDescriptions.xlsx"))

# Auxiliary public datasets (GEO GSE116256, PROGENy, MSigDB v2025.1, BeatAML 2.0)
GSE116256_DIR    <- .env_path("AML_SC_GSE116256_DIR", file.path(WAREHOUSE_DIR, "GSE116256"))
PROGENY_FILE     <- .env_path("AML_SC_PROGENY_FILE",  file.path(WAREHOUSE_DIR, "PROGENy", "PROGENy_top500_weights.csv"))
MSIGDB_DIR       <- .env_path("AML_SC_MSIGDB_DIR",    file.path(WAREHOUSE_DIR, "MSigDB_2025.1.Hs"))
BEATAML2_DIR     <- .env_path("AML_SC_BEATAML2_DIR",  file.path(WAREHOUSE_DIR, "BeatAML2"))
BEATAML2_EXPR    <- .env_path("AML_SC_BEATAML2_EXPR",  file.path(BEATAML2_DIR, "BeatAML_normalized_expression.txt"))
BEATAML2_CLIN    <- .env_path("AML_SC_BEATAML2_CLIN",  file.path(BEATAML2_DIR, "BeatAML_clinical.xlsx"))
BEATAML2_DRUG    <- .env_path("AML_SC_BEATAML2_DRUG",  file.path(BEATAML2_DIR, "beataml_probit_curve_fits_v4_dbgap.txt"))
BEATAML2_VGCTS   <- .env_path("AML_SC_BEATAML2_VGCTS", file.path(BEATAML2_DIR, "beataml2_manuscript_vg_cts.xlsx"))
BEATAML2_WES     <- .env_path("AML_SC_BEATAML2_WES",   file.path(BEATAML2_DIR, "beataml_wes_wv1to4_mutations_dbgap.txt"))

# 2. Large Raw Working Subdirectories
RAW_COHORT_DIR   <- file.path(RAW_SC_DIR, "cohorts_rds")
RAW_TMP_DIR      <- file.path(RAW_SC_DIR, "tmp_cache")

# 3. Public Data Source Metadata (Zeng et al., Blood Cancer Discovery 2025)
ZENODO_RECORD_ID <- "18528442"
ZENODO_DOI       <- "10.5281/zenodo.18528442"
ZENODO_API_URL   <- paste0("https://zenodo.org/api/records/", ZENODO_RECORD_ID)
GITHUB_REPO_URL  <- "https://github.com/andygxzeng/AMLHierarchies"

# 4. Hardware & Parallel Computing Configuration
TOTAL_RAM_GB       <- as.numeric(Sys.getenv("AML_SC_RAM_GB", unset = "64"))
N_CORES_TOTAL      <- as.integer(Sys.getenv("AML_SC_CORES",
                                            unset = as.character(max(4L, parallel::detectCores(logical = TRUE)))))
N_CORES_UCELL      <- min(12L, max(2L, N_CORES_TOTAL %/% 2L))
N_CORES_WGCNA      <- min(16L, max(2L, N_CORES_TOTAL - 4L))
FUTURE_MAX_SIZE_GB <- 24

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = FUTURE_MAX_SIZE_GB * 1024^3,
  timeout = 3600
)

# 5. Helper: ensure directories exist
init_project_dirs <- function(include_raw = FALSE) {
  dirs <- c(
    DATA_DIR, DATA_BULK_DIR, DATA_META_DIR, DATA_PROC_DIR,
    SCRIPT_DIR, RESULTS_DIR, FIG_DIR, file.path(FIG_DIR, "supplementary"),
    TAB_DIR, LOG_DIR
  )
  if (include_raw) {
    dirs <- c(dirs, RAW_SC_DIR, RAW_COHORT_DIR, RAW_TMP_DIR)
  }
  for (d in dirs) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(dirs)
}
