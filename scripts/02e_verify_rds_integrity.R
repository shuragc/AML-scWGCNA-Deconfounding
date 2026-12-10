source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
library(jsonlite)

rec_dir <- ZENG_RECEIPTS_DIR
rds_files <- sort(list.files(ZENG_RDS_DIR, pattern = "\\.rds$", full.names = TRUE))

rows <- lapply(rds_files, function(f) {
  bn <- basename(f)
  actual <- file.info(f)$size
  rf <- file.path(rec_dir, paste0(bn, ".receipt.json"))
  exp_sz <- if (file.exists(rf)) jsonlite::fromJSON(rf)$size else NA_real_
  data.frame(
    file        = bn,
    actual_mb   = round(actual / 1024^2, 2),
    expected_mb = round(exp_sz / 1024^2, 2),
    diff_bytes  = actual - exp_sz,
    exact_match = isTRUE(actual == exp_sz),
    stringsAsFactors = FALSE
  )
})
df <- do.call(rbind, rows)
write.csv(df, file.path(TAB_DIR, "zeng_local_rds_integrity.csv"), row.names = FALSE)
print(df, row.names = FALSE)
cat(sprintf("\nExact byte-size matches: %d / %d (Intact total: %.2f GB)\n",
            sum(df$exact_match), nrow(df), sum(df$actual_mb[df$exact_match]) / 1024))

# Check raw GSE116256 (vanGalen 2019) in warehouse as backup for vanGalen_2019
gse_dir <- GSE116256_DIR
if (dir.exists(gse_dir)) {
  gfiles <- list.files(gse_dir)
  cat(sprintf("\nBackup raw GSE116256 (vanGalen 2019) sequencing files in warehouse: %d files (e.g., %s)\n",
              length(gfiles), paste(head(gfiles, 5), collapse = ", ")))
}
