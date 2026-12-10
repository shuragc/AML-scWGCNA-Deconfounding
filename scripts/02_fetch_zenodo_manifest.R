# ==============================================================================
# 02_fetch_zenodo_manifest.R
# Fetch Zenodo record 18528442 file manifest & GitHub AMLHierarchies metadata
# file list using OpenSSL CA verification (respects CURL_CA_BUNDLE on Windows).
# ==============================================================================

if (nzchar(Sys.getenv("CURL_CA_BUNDLE"))) {
  Sys.setenv(CURL_SSL_BACKEND = "openssl")
}

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

library(httr)
library(jsonlite)

cat("CURL_SSL_BACKEND:", Sys.getenv("CURL_SSL_BACKEND"), "\n")
cat("CURL_CA_BUNDLE  :", Sys.getenv("CURL_CA_BUNDLE"), "\n")

# 1. Query Zenodo API (with retry for transient 502/503/504)
cat("\n=== Querying Zenodo Record", ZENODO_RECORD_ID, "===\n")
ua <- httr::user_agent("AML-scWGCNA-Research/1.0 (R httr)")
tryCatch({
  res_z <- httr::RETRY("GET", ZENODO_API_URL, ua, httr::timeout(45), times = 3, pause_base = 3)
  cat("Zenodo HTTP status:", httr::status_code(res_z), "\n")
  if (httr::status_code(res_z) == 200) {
    raw_txt <- httr::content(res_z, as = "text", encoding = "UTF-8")
    z_json <- jsonlite::fromJSON(raw_txt, flatten = TRUE)
    writeLines(raw_txt, file.path(DATA_META_DIR, "zenodo_18528442_record.json"))

    files_df <- data.frame(
      key        = z_json$files$key,
      size_bytes = z_json$files$size,
      size_mb    = round(z_json$files$size / 1024^2, 2),
      checksum   = z_json$files$checksum,
      url        = z_json$files$links.self,
      stringsAsFactors = FALSE
    )
    files_df <- files_df[order(files_df$size_bytes), ]
    write.csv(files_df, file.path(DATA_META_DIR, "zenodo_18528442_files.csv"), row.names = FALSE)

    cat(sprintf("Found %d files (Total size: %.2f GB):\n",
                nrow(files_df), sum(files_df$size_bytes) / 1024^3))
    print(files_df[, c("key", "size_mb")], row.names = FALSE)
  } else {
    cat("Zenodo response snippet:\n", substr(httr::content(res_z, as = "text", encoding = "UTF-8"), 1, 400), "\n")
  }
}, error = function(e) {
  cat("Zenodo query error:", conditionMessage(e), "\n")
})

# 2. Query GitHub andygxzeng repos + BoneMarrowMap_Extras + AMLHierarchies
cat("\n=== Querying GitHub user: andygxzeng ===\n")
tryCatch({
  res_repos <- httr::GET("https://api.github.com/users/andygxzeng/repos?per_page=100", ua, httr::timeout(30))
  httr::stop_for_status(res_repos)
  repos_df <- jsonlite::fromJSON(httr::content(res_repos, as = "text", encoding = "UTF-8"))
  print(repos_df[, c("name", "description", "updated_at")], row.names = FALSE)
  write.csv(repos_df[, c("name", "html_url", "description", "updated_at")],
            file.path(DATA_META_DIR, "github_andygxzeng_repos.csv"), row.names = FALSE)

  for (repo in c("BoneMarrowMap_Extras", "BoneMarrowMap", "AML_BoneMarrowMap", "BoneMarrowMap_Paper")) {
    if (repo %in% repos_df$name) {
      cat("\n--- Repo tree:", repo, "---\n")
      r_tree <- httr::GET(sprintf("https://api.github.com/repos/andygxzeng/%s/git/trees/main?recursive=1", repo), ua, httr::timeout(30))
      if (httr::status_code(r_tree) != 200) {
        r_tree <- httr::GET(sprintf("https://api.github.com/repos/andygxzeng/%s/git/trees/master?recursive=1", repo), ua, httr::timeout(30))
      }
      if (httr::status_code(r_tree) == 200) {
        tj <- jsonlite::fromJSON(httr::content(r_tree, as = "text", encoding = "UTF-8"))
        tdf <- data.frame(path = tj$tree$path, type = tj$tree$type, stringsAsFactors = FALSE)
        write.csv(tdf, file.path(DATA_META_DIR, paste0("github_", repo, "_tree.csv")), row.names = FALSE)
        print(head(tdf, 60), row.names = FALSE)
      }
    }
  }
}, error = function(e) {
  cat("GitHub query note:", conditionMessage(e), "\n")
})

# 3. Quick check of CRAN & Bioconductor reachability (official + TUNA mirror)
cat("\n=== Checking CRAN / Bioconductor / Mirror Reachability ===\n")
for (u in c("https://cloud.r-project.org", "https://mirrors.tuna.tsinghua.edu.cn/CRAN/", "https://bioconductor.org/config.yaml", "https://zenodo.org")) {
  st <- tryCatch(httr::status_code(httr::HEAD(u, ua, httr::timeout(10))), error = function(e) conditionMessage(e))
  cat(sprintf("%-48s -> %s\n", u, st))
}
