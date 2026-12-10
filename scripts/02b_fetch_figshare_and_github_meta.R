# ==============================================================================
# 02b_fetch_figshare_and_github_meta.R
# Download Zeng et al. (Blood Cancer Discovery 2025, PMC12209776) supplementary
# tables S1-S21 from Figshare API + BoneMarrowMap GitHub documentation &
# BeatAML drug-response reference tables.
# ==============================================================================

if (nzchar(Sys.getenv("CURL_CA_BUNDLE"))) {
  Sys.setenv(CURL_SSL_BACKEND = "openssl")
}

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

library(httr)
library(jsonlite)

ua <- httr::user_agent("AML-scWGCNA-Research/1.0 (R httr)")

# 1. Fetch BoneMarrowMap & BoneMarrowMap_Extras READMEs from GitHub
cat("=== [1] Fetching GitHub READMEs ===\n")
for (repo in c("BoneMarrowMap", "BoneMarrowMap_Extras")) {
  u <- sprintf("https://raw.githubusercontent.com/andygxzeng/%s/main/README.md", repo)
  r <- httr::GET(u, ua, httr::timeout(20))
  if (httr::status_code(r) == 200) {
    txt <- httr::content(r, as = "text", encoding = "UTF-8")
    out <- file.path(DATA_META_DIR, paste0(repo, "_README.md"))
    writeLines(txt, out)
    cat(sprintf("Saved %s (%d chars)\n", basename(out), nchar(txt)))
    # Print any URLs mentioning zenodo, figshare, cellxgene, or scAML
    hits <- grep("zenodo|figshare|cellxgene|scAML|18528442", strsplit(txt, "\n")[[1]], ignore.case = TRUE, value = TRUE)
    if (length(hits) > 0) {
      cat("  Data links found:\n")
      cat(paste0("    ", head(hits, 15)), sep = "\n")
    }
  } else {
    cat(sprintf("%s README HTTP %d\n", repo, httr::status_code(r)))
  }
}

# 2. Query Figshare API for BCD-24-0342 supplementary tables & BoneMarrowMap deposits
cat("\n=== [2] Querying Figshare API for BCD-24-0342 & BoneMarrowMap ===\n")
fs_queries <- list(
  list(search_for = "bcd-24-0342", page_size = 20),
  list(search_for = "BoneMarrowMap", page_size = 20)
)
found_ids <- integer(0)
for (q in fs_queries) {
  r_fs <- tryCatch(
    httr::POST("https://api.figshare.com/v2/articles/search", body = q, encode = "json", ua, httr::timeout(30)),
    error = function(e) { cat("Figshare err:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(r_fs) && httr::status_code(r_fs) == 200) {
    arts <- jsonlite::fromJSON(httr::content(r_fs, as = "text", encoding = "UTF-8"))
    if (is.data.frame(arts) && nrow(arts) > 0) {
      cat(sprintf("Query '%s' -> %d articles:\n", q$search_for, nrow(arts)))
      print(arts[, intersect(c("id", "title", "doi"), colnames(arts))], row.names = FALSE)
      found_ids <- unique(c(found_ids, arts$id))
    }
  } else if (!is.null(r_fs)) {
    cat(sprintf("Figshare HTTP %d\n", httr::status_code(r_fs)))
  }
}

# Inspect files in matched Figshare articles and download supplementary tables (.xlsx/.csv)
fs_files_all <- list()
for (aid in found_ids) {
  r_art <- httr::GET(sprintf("https://api.figshare.com/v2/articles/%s", aid), ua, httr::timeout(30))
  if (httr::status_code(r_art) == 200) {
    aj <- jsonlite::fromJSON(httr::content(r_art, as = "text", encoding = "UTF-8"))
    if (is.data.frame(aj$files) && nrow(aj$files) > 0) {
      fdf <- data.frame(
        article_id   = aid,
        article_title = aj$title,
        file_name    = aj$files$name,
        size_mb      = round(aj$files$size / 1024^2, 2),
        download_url = aj$files$download_url,
        stringsAsFactors = FALSE
      )
      fs_files_all[[as.character(aid)]] <- fdf
      # Download supplementary tables xlsx/csv (< 50 MB)
      for (k in seq_len(nrow(fdf))) {
        fn <- fdf$file_name[k]
        if (grepl("supplementary_tables|suppst|s1-s21|ModelWeights|Annotations", fn, ignore.case = TRUE) && fdf$size_mb[k] < 50) {
          dest <- file.path(DATA_META_DIR, fn)
          if (!file.exists(dest)) {
            cat(sprintf("Downloading %s (%.2f MB) ...\n", fn, fdf$size_mb[k]))
            dl <- httr::GET(fdf$download_url[k], ua, httr::write_disk(dest, overwrite = TRUE), httr::timeout(120))
            cat(sprintf("  -> HTTP %d, saved %.2f MB\n", httr::status_code(dl), file.info(dest)$size / 1024^2))
          }
        }
      }
    }
  }
}

if (length(fs_files_all) > 0) {
  fs_tbl <- do.call(rbind, fs_files_all)
  rownames(fs_tbl) <- NULL
  write.csv(fs_tbl, file.path(DATA_META_DIR, "figshare_BoneMarrowMap_files.csv"), row.names = FALSE)
  cat("\n=== All Figshare Files Found ===\n")
  print(fs_tbl[, c("article_id", "file_name", "size_mb")], row.names = FALSE)
}

# 3. Also download BeatAML drug response table from GitHub AMLHierarchies (for Fig 6)
cat("\n=== [3] Fetching BeatAML Drug Responses from GitHub AMLHierarchies ===\n")
gh_dl <- list(
  "BEAT_AML_DrugResponses.csv" = "https://raw.githubusercontent.com/andygxzeng/AMLHierarchies/main/Data/Fig4_DrugResponse_LinClass7/BEAT_AML_DrugResponses.csv",
  "BEAT_Clinical_anno.csv"     = "https://raw.githubusercontent.com/andygxzeng/AMLHierarchies/main/Data/Fig2_Cohort_Deconvolution/BEAT_Clinical_anno.csv",
  "scAML_DiffState_ModelWeights.csv" = "https://raw.githubusercontent.com/andygxzeng/BoneMarrowMap_Extras/main/scAML_DiffState_ModelWeights.csv"
)
for (fn in names(gh_dl)) {
  dest <- file.path(DATA_META_DIR, fn)
  r <- httr::GET(gh_dl[[fn]], ua, httr::write_disk(dest, overwrite = TRUE), httr::timeout(60))
  cat(sprintf("%-36s -> HTTP %d (%.2f MB)\n", fn, httr::status_code(r), file.info(dest)$size / 1024^2))
}
