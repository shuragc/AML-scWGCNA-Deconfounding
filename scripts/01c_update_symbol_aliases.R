# ==============================================================================
# 01c_update_symbol_aliases.R
# Map every BeatAML Ensembl ID (22,843 genes) to BOTH original BeatAML symbol
# AND current HGNC symbol via org.Hs.eg.db (resolving KIAA0125<->FAM30A,
# HIST1H*<->H2BC*/H3C*, FAM65B<->RIPOR2, etc.) so per-cohort single-cell UCell
# and ModulePreservation maximize gene recovery across all GRCh38 versions.
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

gdf <- read.csv(file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"), stringsAsFactors = FALSE)
curr <- suppressMessages(mapIds(org.Hs.eg.db, keys = gdf$ensembl_id, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
gdf$symbol_current <- ifelse(!is.na(curr) & nzchar(curr), unname(curr), gdf$symbol)

n_changed <- sum(gdf$symbol_current != gdf$symbol, na.rm = TRUE)
cat(sprintf("Updated HGNC symbols differing from 2018 BeatAML symbol: %d / %d genes\n", n_changed, nrow(gdf)))

# Build lookup table: orig_symbol -> current_symbol (and reverse) for dynamic per-cohort matching
alias_df <- unique(gdf[gdf$symbol != gdf$symbol_current, c("ensembl_id", "symbol", "symbol_current", "module_color")])
write.csv(alias_df, file.path(DATA_BULK_DIR, "beataml_hgnc_symbol_updates.csv"), row.names = FALSE)
write.csv(gdf, file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"), row.names = FALSE)

# Print notable examples (e.g. FAM30A/KIAA0125, white/HIST1H, darkred/FAM65B)
cat("Notable updated symbols:\n")
print(head(alias_df[alias_df$module_color %in% c("cyan", "lightyellow", "saddlebrown", "white", "black", "darkred"), ], 20), row.names = FALSE)
