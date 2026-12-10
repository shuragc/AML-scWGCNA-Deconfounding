# ==============================================================================
# 00_setup_env.R
# Audit local R 4.6.2 environment, Rtools, and required packages.
# Set INSTALL_MISSING <- TRUE (or pass --install) to install missing packages.
# ==============================================================================

if (nzchar(Sys.getenv("CURL_CA_BUNDLE"))) {
  Sys.setenv(CURL_SSL_BACKEND = "openssl")
}
source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = TRUE)

args <- commandArgs(trailingOnly = TRUE)
INSTALL_MISSING <- "--install" %in% args

cat("=== R Environment Audit ===\n")
cat("R version :", R.version.string, "\n")
cat("Platform  :", R.version$platform, "\n")
cat("CPU cores :", parallel::detectCores(), "\n")
cat("Lib paths :\n")
print(.libPaths())

cat("\n=== Build Tools Check (Rtools / gcc / make) ===\n")
cat("gcc  :", Sys.which("gcc"), "\n")
cat("make :", Sys.which("make"), "\n")
if (.Platform$OS.type == "windows") {
  sys_root <- paste0(Sys.getenv("SystemDrive", "C:"), "/")
  rtools_dirs <- grep("rtools", list.dirs(sys_root, recursive = FALSE, full.names = TRUE), ignore.case = TRUE, value = TRUE)
  cat("Rtools dirs :", paste(rtools_dirs, collapse = ", "), "\n")
}

# Required packages categorized by source
cran_pkgs <- c(
  "data.table", "dplyr", "tidyr", "tibble", "readr", "stringr", "purrr",
  "ggplot2", "patchwork", "ggrepel", "pheatmap", "RColorBrewer", "viridis", "scales",
  "Matrix", "Seurat", "SeuratObject", "harmony",
  "WGCNA", "lme4", "lmerTest", "broom", "broom.mixed",
  "survival", "survminer", "glmnet", "timeROC",
  "openxlsx", "readxl", "jsonlite", "httr", "curl", "remotes", "BiocManager"
)

bioc_pkgs <- c(
  "UCell", "BiocParallel", "limma", "edgeR", "DESeq2",
  "ComplexHeatmap", "circlize", "decoupleR", "OmnipathR",
  "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "SingleCellExperiment"
)

github_pkgs <- c(
  "hdWGCNA"       = "smorabit/hdWGCNA",
  "BoneMarrowMap" = "andygxzeng/BoneMarrowMap",
  "CellChat"      = "jinworks/CellChat",
  "presto"        = "immunogenomics/presto"
)

installed <- rownames(installed.packages())

check_group <- function(pkg_vec, group_name) {
  present <- pkg_vec %in% installed
  cat(sprintf("\n--- %s (%d / %d installed) ---\n", group_name, sum(present), length(pkg_vec)))
  df <- data.frame(
    package   = pkg_vec,
    installed = present,
    version   = ifelse(present, sapply(pkg_vec, function(p) if (p %in% installed) as.character(packageVersion(p)) else NA_character_), NA_character_),
    stringsAsFactors = FALSE
  )
  print(df, row.names = FALSE)
  df
}

df_cran <- check_group(cran_pkgs, "CRAN")
df_bioc <- check_group(bioc_pkgs, "Bioconductor")
df_gh   <- check_group(names(github_pkgs), "GitHub")

# Save audit report
audit_df <- rbind(
  cbind(source = "CRAN", df_cran),
  cbind(source = "Bioconductor", df_bioc),
  cbind(source = "GitHub", df_gh)
)
write.csv(audit_df, file.path(LOG_DIR, "r_env_audit.csv"), row.names = FALSE)
cat("\nAudit saved to:", file.path(LOG_DIR, "r_env_audit.csv"), "\n")

if (INSTALL_MISSING) {
  cat("\n=== Installing Missing Packages (Precompiled Windows Binaries via TUNA Mirrors) ===\n")
  options(
    repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
    BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor",
    pkgType = "binary",
    install.packages.compile.from.source = "never",
    timeout = 120
  )

  # 1. Bioconductor binaries (in small reliable batches via TUNA mirror)
  bioc_batches <- list(
    c("UCell", "ComplexHeatmap", "circlize"),
    c("impute", "preprocessCore", "GeneOverlap"),
    c("DESeq2", "clusterProfiler")
  )
  for (bt in bioc_batches) {
    installed_now <- rownames(installed.packages())
    need <- setdiff(bt, installed_now)
    if (length(need) > 0) {
      cat("Installing Bioconductor batch:", paste(need, collapse = ", "), "\n")
      tryCatch(
        BiocManager::install(need, type = "binary", update = FALSE, ask = FALSE),
        error = function(e) message("Batch warning: ", conditionMessage(e))
      )
    }
  }

  # 2. CRAN binaries (in clean batches via TUNA mirror)
  cran_batches <- list(
    c("SeuratObject", "Seurat", "harmony", "igraph"),
    c("WGCNA", "tester", "proxy", "remotes", "ggraph", "tidygraph", "enrichR"),
    c("lme4", "lmerTest", "broom.mixed"),
    c("glmnet", "survminer", "timeROC", "openxlsx")
  )
  for (bt in cran_batches) {
    installed_now <- rownames(installed.packages())
    need <- setdiff(bt, installed_now)
    if (length(need) > 0) {
      cat("Installing CRAN batch:", paste(need, collapse = ", "), "\n")
      tryCatch(
        install.packages(need, type = "binary", dependencies = TRUE),
        error = function(e) message("CRAN batch warning: ", conditionMessage(e))
      )
    }
  }

  # 1b. Pure-data Bioconductor AnnotationData package (GO.db has no Windows binary; installs as pure source without Rtools)
  if (!("GO.db" %in% rownames(installed.packages()))) {
    cat("Installing Bioconductor AnnotationData source package: GO.db ...\n")
    tryCatch(
      BiocManager::install("GO.db", type = "source", update = FALSE, ask = FALSE),
      error = function(e) message("GO.db warning: ", conditionMessage(e))
    )
  }

  # 3. GitHub pure-R package: hdWGCNA (download via httr OpenSSL to avoid Windows Schannel issue)
  installed_now <- rownames(installed.packages())
  if (!("hdWGCNA" %in% installed_now) && ("remotes" %in% installed_now)) {
    cat("Installing GitHub pure-R package: smorabit/hdWGCNA ...\n")
    tryCatch({
      tar_tmp <- tempfile(fileext = ".tar.gz")
      r_hd <- httr::GET("https://api.github.com/repos/smorabit/hdWGCNA/tarball/HEAD",
                        httr::user_agent("AML-scWGCNA-Research/1.0"),
                        httr::write_disk(tar_tmp, overwrite = TRUE),
                        httr::timeout(120))
      httr::stop_for_status(r_hd)
      remotes::install_local(tar_tmp, upgrade = "never", dependencies = FALSE, build_vignettes = FALSE)
      unlink(tar_tmp)
    }, error = function(e) message("Failed to install hdWGCNA: ", conditionMessage(e)))
  }

  # Smoke-test loading the 7 core runtime packages
  cat("\n=== Runtime Load Smoke Test ===\n")
  for (pk in c("Seurat", "UCell", "WGCNA", "hdWGCNA", "lme4", "ComplexHeatmap", "decoupleR")) {
    ok <- tryCatch({ suppressPackageStartupMessages(library(pk, character.only = TRUE)); TRUE },
                   error = function(e) { cat("  FAIL", pk, ":", conditionMessage(e), "\n"); FALSE })
    if (ok) cat(sprintf("  OK   %-16s (%s)\n", pk, as.character(packageVersion(pk))))
  }

  # Re-audit after installation
  installed_final <- rownames(installed.packages())
  core_check <- c("Seurat", "SeuratObject", "UCell", "WGCNA", "hdWGCNA",
                  "lme4", "lmerTest", "broom.mixed", "harmony", "ComplexHeatmap",
                  "circlize", "clusterProfiler", "DESeq2", "glmnet", "survminer",
                  "timeROC", "openxlsx", "remotes")
  cat("\n=== Post-Install Core Verification ===\n")
  ver_df <- data.frame(
    package   = core_check,
    installed = core_check %in% installed_final,
    version   = ifelse(core_check %in% installed_final,
                       sapply(core_check, function(p) if (p %in% installed_final) as.character(packageVersion(p)) else NA_character_),
                       NA_character_),
    stringsAsFactors = FALSE
  )
  print(ver_df, row.names = FALSE)
  write.csv(ver_df, file.path(LOG_DIR, "r_env_post_install.csv"), row.names = FALSE)
}
