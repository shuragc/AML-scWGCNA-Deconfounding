# ==============================================================================
# 01_extract_clean_modules.R
# Extract, verify, and standardize all Bulk WGCNA assets from Guo et al. (2021)
# (BeatAML 37 colors = 36 modules + grey, 973 hubs, TP53_hub352, 6-gene model,
# and TCGA-LAML cross-reference) into clean workspace RDS/CSV artifacts.
# Pure base-R compatible (no external packages required for this extraction step).
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

cat("=== [Step 1] Loading Original BeatAML WGCNA Archive ===\n")
beat_dir <- file.path(ORIG_ARCHIVE_DIR, "01_BeatAML")
tcga_dir <- file.path(ORIG_ARCHIVE_DIR, "02_TCGA")
cox_dir  <- file.path(ORIG_ARCHIVE_DIR, "03_COX_km")

e_beat <- new.env()
load(file.path(beat_dir, "01-dataInput.RData"), envir = e_beat)
load(file.path(beat_dir, "02-networkConstruction-auto.RData"), envir = e_beat)

datExpr      <- as.matrix(e_beat$datExpr)       # 421 samples x 22843 ENSG genes
datTraits    <- as.data.frame(e_beat$datTraits) # 421 samples x 14 ELN2017 traits
moduleLabels <- as.integer(e_beat$moduleLabels)
moduleColors <- as.character(e_beat$moduleColors)
MEs_raw      <- as.matrix(e_beat$MEs)

n_samples <- nrow(datExpr)
n_genes   <- ncol(datExpr)
cat(sprintf("BeatAML datExpr: %d samples x %d genes\n", n_samples, n_genes))
cat(sprintf("BeatAML datTraits: %d samples x %d traits\n", nrow(datTraits), ncol(datTraits)))

# Map ME numeric names -> color names
lbl_col_map <- unique(data.frame(
  module_label = moduleLabels,
  module_color = moduleColors,
  stringsAsFactors = FALSE
))
lbl_col_map <- lbl_col_map[order(lbl_col_map$module_label), ]
me_lookup <- setNames(paste0("ME", lbl_col_map$module_color), paste0("ME", lbl_col_map$module_label))
MEs <- MEs_raw
colnames(MEs) <- unname(me_lookup[colnames(MEs_raw)])

# Order MEs by label (grey last)
me_order <- paste0("ME", c(lbl_col_map$module_color[lbl_col_map$module_color != "grey"], "grey"))
MEs <- MEs[, me_order, drop = FALSE]

# ------------------------------------------------------------------------------
# 2. Map Ensembl IDs -> Gene Symbols using original BeatAML gene_id.txt
# ------------------------------------------------------------------------------
cat("\n=== [Step 2] Mapping Ensembl IDs to Gene Symbols ===\n")
gid_df <- read.delim(file.path(beat_dir, "gene_id.txt"), stringsAsFactors = FALSE)
colnames(gid_df) <- c("ensembl_id", "symbol")
gid_df$symbol <- trimws(gid_df$symbol)
gid_df$symbol[gid_df$symbol == "" | gid_df$symbol == "NA"] <- NA_character_

ensg_ids <- colnames(datExpr)
m_idx <- match(ensg_ids, gid_df$ensembl_id)
symbols <- gid_df$symbol[m_idx]

cat(sprintf("Matched in gene_id.txt: %d / %d (missing symbol: %d)\n",
            sum(!is.na(symbols)), length(ensg_ids), sum(is.na(symbols))))

# ------------------------------------------------------------------------------
# 3. Compute exact kME (Pearson with own ME) and GS (Spearman with traits)
# ------------------------------------------------------------------------------
cat("\n=== [Step 3] Computing kME and Module-Trait Correlations ===\n")

cor_student_p <- function(r, n) {
  r_clip <- pmin(pmax(r, -0.9999999), 0.9999999)
  t_stat <- r_clip * sqrt((n - 2) / (1 - r_clip^2))
  2 * pt(abs(t_stat), df = n - 2, lower.tail = FALSE)
}

# Full gene x ME Pearson correlation matrix
kme_mat <- cor(datExpr, MEs, use = "pairwise.complete.obs", method = "pearson")
own_me_col <- paste0("ME", moduleColors)
kme_own <- mapply(function(i, col_nm) kme_mat[i, col_nm], seq_len(n_genes), own_me_col)
kme_p   <- cor_student_p(kme_own, n_samples)

# Module-trait Spearman & Pearson correlations
mt_cor_spearman <- cor(MEs, datTraits, use = "pairwise.complete.obs", method = "spearman")
mt_p_spearman   <- cor_student_p(mt_cor_spearman, n_samples)
mt_cor_pearson  <- cor(MEs, datTraits, use = "pairwise.complete.obs", method = "pearson")
mt_p_pearson    <- cor_student_p(mt_cor_pearson, n_samples)

# Flatten module-trait table
mt_rows <- expand.grid(
  module = sub("^ME", "", rownames(mt_cor_spearman)),
  trait  = colnames(mt_cor_spearman),
  stringsAsFactors = FALSE
)
mt_rows$spearman_r <- as.vector(mt_cor_spearman)
mt_rows$spearman_p <- as.vector(mt_p_spearman)
mt_rows$spearman_fdr <- p.adjust(mt_rows$spearman_p, method = "BH")
mt_rows$pearson_r  <- as.vector(mt_cor_pearson)
mt_rows$pearson_p  <- as.vector(mt_p_pearson)
write.csv(mt_rows, file.path(DATA_BULK_DIR, "beataml_module_trait_cor.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Load 973 Hub Genes, Trait-Specific Hubs, TP53_hub352, and 6-Gene Model
# ------------------------------------------------------------------------------
cat("\n=== [Step 4] Extracting 973 Hubs, TP53_hub352, and 6-Gene Model ===\n")

hub973_ids <- trimws(readLines(file.path(beat_dir, "hubgenelist.txt")))
hub973_ids <- hub973_ids[nzchar(hub973_ids)]

hub_trait_dir <- file.path(beat_dir, "hubgenes_trait")
hub_files <- list.files(hub_trait_dir, pattern = "^hubgenes\\..*\\.txt$", full.names = TRUE)

trait_hub_list <- list()
gene_to_traits <- list()
for (hf in hub_files) {
  tr_name <- sub("^hubgenes\\.(.*)\\.txt$", "\\1", basename(hf))
  df <- read.table(hf, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (nrow(df) > 0) {
    df$trait <- tr_name
    trait_hub_list[[tr_name]] <- df
    for (g in df$ENSEMBL) {
      gene_to_traits[[g]] <- unique(c(gene_to_traits[[g]], tr_name))
    }
  }
}
trait_hub_df <- do.call(rbind, trait_hub_list)
rownames(trait_hub_df) <- NULL
write.csv(trait_hub_df, file.path(DATA_BULK_DIR, "beataml_trait_hubs_long.csv"), row.names = FALSE)

# TP53 352-gene signature (identical to core modules/lightgreen.txt & hubgenes.TP53.txt)
tp53_df <- trait_hub_list[["TP53"]]
tp53_df$module_color <- moduleColors[match(tp53_df$ENSEMBL, ensg_ids)]
tp53_df$beataml_symbol <- symbols[match(tp53_df$ENSEMBL, ensg_ids)]
tp53_df$kME_own <- kme_own[match(tp53_df$ENSEMBL, ensg_ids)]
tp53_df$direction_TP53 <- ifelse(tp53_df$GS > 0, "TP53_up", "TP53_down")
write.csv(tp53_df, file.path(DATA_BULK_DIR, "beataml_tp53_hub352.csv"), row.names = FALSE)

# 6-gene prognostic model (robust read handling trailing tab)
m6_lines <- readLines(file.path(cox_dir, "model.txt"))
m6_split <- strsplit(m6_lines[-1], "\t")
model6_df <- data.frame(
  ensembl_id     = sapply(m6_split, `[`, 2),
  symbol         = sapply(m6_split, `[`, 3),
  gene_name      = sapply(m6_split, `[`, 4),
  lasso_coef     = as.numeric(sapply(m6_split, `[`, 5)),
  stringsAsFactors = FALSE
)
m6_pos <- match(model6_df$ensembl_id, ensg_ids)
model6_df$module_color <- moduleColors[m6_pos]
model6_df$kME_own      <- kme_own[m6_pos]
model6_df$is_hub973    <- model6_df$ensembl_id %in% hub973_ids
model6_df$hub_traits   <- sapply(model6_df$ensembl_id, function(g) paste(gene_to_traits[[g]], collapse = ";"))
write.csv(model6_df, file.path(DATA_BULK_DIR, "prognostic_model6.csv"), row.names = FALSE)
print(model6_df)

# ------------------------------------------------------------------------------
# 5. Build Master Gene Table (22,843 genes) & Deduplicated Symbol Reference
# ------------------------------------------------------------------------------
cat("\n=== [Step 5] Building Master Gene Table & Checking Symbol Duplicates ===\n")

mean_expr <- colMeans(datExpr, na.rm = TRUE)
sd_expr   <- apply(datExpr, 2, sd, na.rm = TRUE)

gene_df <- data.frame(
  ensembl_id     = ensg_ids,
  symbol         = symbols,
  module_label   = moduleLabels,
  module_color   = moduleColors,
  kME            = kme_own,
  kME_abs        = abs(kme_own),
  kME_p          = kme_p,
  mean_expr      = mean_expr,
  sd_expr        = sd_expr,
  is_hub973      = ensg_ids %in% hub973_ids,
  is_tp53_hub352 = ensg_ids %in% tp53_df$ENSEMBL,
  is_model6      = ensg_ids %in% model6_df$ensembl_id,
  hub_traits     = sapply(ensg_ids, function(g) {
    tr <- gene_to_traits[[g]]
    if (is.null(tr)) "" else paste(tr, collapse = ";")
  }),
  stringsAsFactors = FALSE
)

# Rank within each module by descending kME (signed) and abs(kME)
gene_df$kME_rank_signed <- NA_integer_
gene_df$kME_rank_abs    <- NA_integer_
for (mc in unique(gene_df$module_color)) {
  idx <- which(gene_df$module_color == mc)
  gene_df$kME_rank_signed[idx] <- rank(-gene_df$kME[idx], ties.method = "first")
  gene_df$kME_rank_abs[idx]    <- rank(-gene_df$kME_abs[idx], ties.method = "first")
}

# Handle duplicate symbols (keep highest kME_abs, tie-break by mean_expr)
valid_sym <- !is.na(gene_df$symbol) & nzchar(gene_df$symbol)
dup_syms  <- unique(gene_df$symbol[valid_sym & duplicated(gene_df$symbol)])
cat(sprintf("Valid symbols: %d | Unique symbols: %d | Duplicated symbol names: %d\n",
            sum(valid_sym), length(unique(gene_df$symbol[valid_sym])), length(dup_syms)))

ord_rep <- order(-gene_df$kME_abs, -gene_df$mean_expr)
gene_df$is_primary_symbol <- FALSE
seen_sym <- character(0)
primary_idx <- integer(0)
for (i in ord_rep) {
  s <- gene_df$symbol[i]
  if (!is.na(s) && nzchar(s) && !(s %in% seen_sym)) {
    seen_sym <- c(seen_sym, s)
    primary_idx <- c(primary_idx, i)
  }
}
gene_df$is_primary_symbol[primary_idx] <- TRUE

write.csv(gene_df, file.path(DATA_BULK_DIR, "beataml_all_genes_modules.csv"), row.names = FALSE)
write.csv(gene_df[gene_df$is_hub973, ], file.path(DATA_BULK_DIR, "beataml_hub973.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Build Module Summary Table (All 37 Colors)
# ------------------------------------------------------------------------------
cat("\n=== [Step 6] Summarizing All 37 Colors (36 Modules + grey) ===\n")

mod_summary_list <- list()
for (r in seq_len(nrow(lbl_col_map))) {
  mc  <- lbl_col_map$module_color[r]
  ml  <- lbl_col_map$module_label[r]
  sub <- gene_df[gene_df$module_color == mc, ]
  sub_sym <- sub[sub$is_primary_symbol, ]
  sub_pos <- sub_sym[order(-sub_sym$kME), ]

  # Top Spearman trait
  tr_vals <- mt_cor_spearman[paste0("ME", mc), ]
  tr_p    <- mt_p_spearman[paste0("ME", mc), ]
  best_i  <- which.max(abs(tr_vals))

  mod_summary_list[[r]] <- data.frame(
    module_label        = ml,
    module_color        = mc,
    n_genes_total       = nrow(sub),
    n_unique_symbols    = nrow(sub_sym),
    n_pos_kME           = sum(sub_sym$kME > 0, na.rm = TRUE),
    n_neg_kME           = sum(sub_sym$kME < 0, na.rm = TRUE),
    median_kME          = round(median(sub$kME, na.rm = TRUE), 3),
    n_kME_gt_05         = sum(sub_sym$kME > 0.5, na.rm = TRUE),
    n_hub973            = sum(sub$is_hub973),
    n_tp53_hub352       = sum(sub$is_tp53_hub352),
    top_trait           = names(tr_vals)[best_i],
    top_trait_spearman  = round(tr_vals[best_i], 3),
    top_trait_p         = signif(tr_p[best_i], 3),
    top10_kME_symbols   = paste(head(sub_pos$symbol, 10), collapse = ", "),
    stringsAsFactors    = FALSE
  )
}
mod_summary <- do.call(rbind, mod_summary_list)
write.csv(mod_summary, file.path(DATA_BULK_DIR, "beataml_module_summary.csv"), row.names = FALSE)
print(mod_summary[, c("module_label", "module_color", "n_genes_total", "n_pos_kME", "n_neg_kME", "top_trait", "top_trait_spearman")], row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. Construct Clean Gene Sets for Single-Cell UCell Scoring
#    Note: UCell handles positive (+) and negative (-) gene weights!
#    For each of the 36 modules, build:
#      (a) modules_full_pos : all positive-kME unique symbols (for modules <= 500)
#      (b) modules_top100   : top 100 positive-kME unique symbols (uniform scale,
#                             ideal for UCell maxRank=1500 across all 36 modules!)
#      (c) modules_top50    : top 50 positive-kME unique symbols (high-specificity core)
#      (d) modules_signed   : UCell signed syntax (top 100 pos + "-" for neg kME < -0.5)
#      (e) special_sets     : TP53_hub352_up, TP53_hub352_down, TP53_hub352_signed,
#                             lightyellow_all143, saddlebrown_all60, lightgreen_all204,
#                             model6_genes, trait-specific hubs
# ------------------------------------------------------------------------------
cat("\n=== [Step 7] Building Single-Cell Ready Gene Sets (UCell / hdWGCNA) ===\n")

non_grey_mods <- mod_summary$module_color[mod_summary$module_color != "grey"]

gs_full_pos <- list()
gs_top100   <- list()
gs_top50    <- list()
gs_signed   <- list()

for (mc in non_grey_mods) {
  sub <- gene_df[gene_df$module_color == mc & gene_df$is_primary_symbol, ]
  sub_pos <- sub[sub$kME > 0, ]
  sub_pos <- sub_pos[order(-sub_pos$kME), ]
  sub_neg <- sub[sub$kME < -0.5, ]
  sub_neg <- sub_neg[order(sub_neg$kME), ]

  gs_full_pos[[mc]] <- sub_pos$symbol
  gs_top100[[mc]]   <- head(sub_pos$symbol, 100)
  gs_top50[[mc]]    <- head(sub_pos$symbol, 50)

  # UCell signed gene set (if module has both strong pos & neg kME genes)
  pos_vec <- paste0(head(sub_pos$symbol, 100), "+")
  neg_vec <- if (nrow(sub_neg) >= 5) paste0(head(sub_neg$symbol, 50), "-") else character(0)
  gs_signed[[mc]] <- c(pos_vec, neg_vec)
}

tp53_up_sym   <- unique(na.omit(tp53_df$beataml_symbol[tp53_df$GS > 0]))
tp53_down_sym <- unique(na.omit(tp53_df$beataml_symbol[tp53_df$GS < 0]))

special_sets <- list(
  TP53_hub352_up     = tp53_up_sym,
  TP53_hub352_down   = tp53_down_sym,
  TP53_hub352_signed = c(paste0(tp53_up_sym, "+"), paste0(tp53_down_sym, "-")),
  lightyellow_full   = unique(na.omit(gene_df$symbol[gene_df$module_color == "lightyellow"])),
  saddlebrown_full   = unique(na.omit(gene_df$symbol[gene_df$module_color == "saddlebrown"])),
  lightgreen_full    = unique(na.omit(gene_df$symbol[gene_df$module_color == "lightgreen"])),
  violet_full        = unique(na.omit(gene_df$symbol[gene_df$module_color == "violet"])),
  black_mitosis_top100 = gs_top100[["black"]],
  grey60_erythroid_top100 = gs_top100[["grey60"]],
  greenyellow_ribo_top100 = gs_top100[["greenyellow"]],
  model6_genes       = model6_df$symbol
)

genesets_obj <- list(
  modules_full_pos = gs_full_pos,
  modules_top100   = gs_top100,
  modules_top50    = gs_top50,
  modules_signed   = gs_signed,
  special_sets     = special_sets,
  created_at       = Sys.time()
)
saveRDS(genesets_obj, file.path(DATA_BULK_DIR, "beataml_module_genesets.rds"))

# ------------------------------------------------------------------------------
# 8. Save Compact BeatAML Bulk Reference RDS (Symbol-Indexed for ModulePreservation)
# ------------------------------------------------------------------------------
cat("\n=== [Step 8] Saving Compact Symbol-Indexed BeatAML Bulk Reference RDS ===\n")
prim_rows <- which(gene_df$is_primary_symbol)
datExpr_sym <- datExpr[, prim_rows, drop = FALSE]
colnames(datExpr_sym) <- gene_df$symbol[prim_rows]
moduleColors_sym <- setNames(gene_df$module_color[prim_rows], gene_df$symbol[prim_rows])
kME_sym <- setNames(gene_df$kME[prim_rows], gene_df$symbol[prim_rows])

beataml_ref <- list(
  datExpr_sym      = datExpr_sym,      # 421 samples x ~22k unique symbols
  datTraits        = datTraits,        # 421 samples x 14 ELN2017 traits
  MEs              = MEs,              # 421 samples x 37 MEs
  moduleColors_sym = moduleColors_sym, # named character vector (symbol -> color)
  kME_sym          = kME_sym,          # named numeric vector (symbol -> own kME)
  wgcna_params     = list(power = 6, networkType = "signed hybrid", TOMType = "unsigned",
                          minModuleSize = 30, mergeCutHeight = 0.20)
)
saveRDS(beataml_ref, file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"), compress = "xz")
cat(sprintf("Saved beataml_bulk_ref.rds (%d samples x %d unique symbols, %.1f MB)\n",
            nrow(datExpr_sym), ncol(datExpr_sym),
            file.info(file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"))$size / 1024^2))

# ------------------------------------------------------------------------------
# 9. Also Extract Lightweight TCGA-LAML WGCNA Summary for Cross-Validation
# ------------------------------------------------------------------------------
cat("\n=== [Step 9] Extracting TCGA-LAML WGCNA Cross-Reference ===\n")
e_tcga <- new.env()
load(file.path(tcga_dir, "01-dataInput.RData"), envir = e_tcga)
load(file.path(tcga_dir, "02-networkConstruction-auto.RData"), envir = e_tcga)

tcga_gene_df <- data.frame(
  symbol       = colnames(e_tcga$datExpr),
  module_label = as.integer(e_tcga$moduleLabels),
  module_color = as.character(e_tcga$moduleColors),
  stringsAsFactors = FALSE
)
write.csv(tcga_gene_df, file.path(DATA_BULK_DIR, "tcga_all_genes_modules.csv"), row.names = FALSE)
cat(sprintf("Saved tcga_all_genes_modules.csv (%d genes, %d colors)\n",
            nrow(tcga_gene_df), length(unique(tcga_gene_df$module_color))))

cat("\n=== DONE: 01_extract_clean_modules.R completed successfully ===\n")
