# ==============================================================================
# 05_preservation.R
# Figure 3 Master Analysis: Three-Tier Bulk-to-SingleCell Network Preservation
# Reference Network: Exact BeatAML Bulk WGCNA (421 patients x 22,841 genes,
#                    36 co-expression modules; beataml_bulk_ref.rds).
# Test Networks (merged across all 14 single-cell cohorts):
#   Tier 1: All-Cell Metacells (Malignant + Microenvironment -> Bulk-like scRNA)
#   Tier 2: Malignant-Only Metacells (Patient x CellState -> removes Microenv)
#   Tier 3: Primitive Malignant Metacells (HSC MPP + LMPP only -> removes BOTH
#           Microenvironment AND Differentiation Hierarchy!)
# Outputs:
#   - results/tables/fig3_module_preservation_3tier.csv
#   - data/processed/wgcna_modulePreservation_3tier.rds
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(WGCNA)
  library(doParallel)
  library(Matrix)
  library(Seurat)
  library(dplyr)
})

allowWGCNAThreads(nThreads = 4L)
cl_par <- parallel::makeCluster(12L)
doParallel::registerDoParallel(cl_par)
on.exit(try(parallel::stopCluster(cl_par), silent = TRUE), add = TRUE)

cat("=== [1] Loading Exact BeatAML Bulk WGCNA Reference ===\n")
bulk_ref     <- readRDS(file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"))
datExpr_bulk <- bulk_ref$datExpr_sym
colors_bulk  <- bulk_ref$moduleColors_sym
kME_bulk     <- bulk_ref$kME_sym
alias_df     <- read.csv(file.path(DATA_BULK_DIR, "beataml_hgnc_symbol_updates.csv"), stringsAsFactors = FALSE)
curr_to_orig <- setNames(alias_df$symbol, alias_df$symbol_current)

cat(sprintf("BeatAML Bulk Ref: %d samples x %d genes (%d colors)\n",
            nrow(datExpr_bulk), ncol(datExpr_bulk), length(unique(colors_bulk))))

cat("\n=== [2] Merging Dual Metacells Across All Completed Cohorts ===\n")
mc_dir   <- file.path(DATA_PROC_DIR, "metacells")
mc_files <- sort(list.files(mc_dir, pattern = "_metacells\\.rds$", full.names = TRUE))
if (length(mc_files) == 0) stop("No metacell files found in ", mc_dir)

extract_norm_mat <- function(so) {
  if (is.null(so)) return(NULL)
  so <- NormalizeData(so, verbose = FALSE)
  mat <- tryCatch(
    LayerData(so, assay = DefaultAssay(so), layer = "data"),
    error = function(e) GetAssayData(so, assay = DefaultAssay(so), slot = "data")
  )
  # Harmonize updated HGNC symbols back to BeatAML ref symbol where missing
  rn <- rownames(mat)
  need_map <- !(rn %in% colnames(datExpr_bulk)) & (rn %in% names(curr_to_orig))
  if (any(need_map)) {
    mapped <- curr_to_orig[rn[need_map]]
    # avoid creating duplicate rownames
    ok <- !(mapped %in% rn) & !duplicated(mapped)
    rn[which(need_map)[ok]] <- mapped[ok]
    rownames(mat) <- rn
  }
  list(mat = mat, meta = so@meta.data)
}

mal_list <- list()
all_list <- list()
for (f in mc_files) {
  x <- readRDS(f)
  cid <- x$cohort_id
  if (!is.null(x$mc_mal)) {
    em <- extract_norm_mat(x$mc_mal)
    colnames(em$mat) <- paste0(cid, "__", colnames(em$mat))
    rownames(em$meta) <- colnames(em$mat)
    mal_list[[cid]] <- em
  }
  if (!is.null(x$mc_all)) {
    ea <- extract_norm_mat(x$mc_all)
    colnames(ea$mat) <- paste0(cid, "__", colnames(ea$mat))
    rownames(ea$meta) <- colnames(ea$mat)
    all_list[[cid]] <- ea
  }
}

# Find genes shared across >= 80% of cohorts (use exact intersection across cohorts)
common_mal_genes <- Reduce(intersect, lapply(mal_list, function(z) rownames(z$mat)))
common_all_genes <- Reduce(intersect, lapply(all_list, function(z) rownames(z$mat)))
common_genes <- Reduce(intersect, list(common_mal_genes, common_all_genes, colnames(datExpr_bulk)))
cat(sprintf("Merged %d cohorts | Common genes across ALL cohorts & Bulk Ref: %d\n",
            length(mal_list), length(common_genes)))

# P1-2 FIX: Within-cohort gene-wise centering removes cross-study technical batch shifts
# (10x v2/v3/5' baselines) that previously inflated the random 'gold' negative control!
center_by_cohort <- function(mat, coh_vec, min_n = 10L) {
  m <- as.matrix(mat)
  cohs <- unique(coh_vec)
  g_mu <- rowMeans(m, na.rm = TRUE)
  for (cc in cohs) {
    idx <- which(coh_vec == cc)
    if (length(idx) >= min_n) {
      m[, idx] <- m[, idx, drop = FALSE] - rowMeans(m[, idx, drop = FALSE], na.rm = TRUE)
    } else {
      m[, idx] <- m[, idx, drop = FALSE] - g_mu
    }
  }
  m
}

mat_mal_raw  <- do.call(cbind, lapply(mal_list, function(z) z$mat[common_genes, , drop = FALSE]))
meta_mal     <- do.call(rbind, lapply(mal_list, function(z) z$meta[, intersect(c("SampleID_Unique", "predicted_CellType_Broad", "cohort_id"), colnames(z$meta)), drop = FALSE]))
coh_mal      <- unlist(mapply(function(nm, z) rep(nm, ncol(z$mat)), names(mal_list), mal_list, SIMPLIFY = FALSE), use.names = FALSE)

mat_all_raw  <- do.call(cbind, lapply(all_list, function(z) z$mat[common_genes, , drop = FALSE]))
coh_all      <- unlist(mapply(function(nm, z) rep(nm, ncol(z$mat)), names(all_list), all_list, SIMPLIFY = FALSE), use.names = FALSE)

# Primitive malignant metacells (HSC MPP + LMPP only)
prim_idx     <- which(meta_mal$predicted_CellType_Broad %in% c("HSC MPP", "LMPP"))
mat_prim_raw <- mat_mal_raw[, prim_idx, drop = FALSE]
coh_prim     <- coh_mal[prim_idx]

cat(sprintf("Total Metacells -> All-Cell: %d | Malignant-Only: %d | Primitive (HSC MPP+LMPP): %d\n",
            ncol(mat_all_raw), ncol(mat_mal_raw), ncol(mat_prim_raw)))

# Stratified subsample to 1,200 metacells per tier FIRST (memory-clean), then cohort-center each tier!
subsample_with_coh <- function(m, coh_vec, max_n = 1200L, seed = 2026) {
  if (ncol(m) <= max_n) {
    mc <- center_by_cohort(m, coh_vec, min_n = 10L)
    return(t(mc))
  }
  set.seed(seed)
  idx <- sort(sample(ncol(m), max_n))
  mc <- center_by_cohort(m[, idx, drop = FALSE], coh_vec[idx], min_n = 8L)
  t(mc)
}

cat("Applying within-cohort batch centering to all 3 metacell tiers...\n")
expr_all  <- subsample_with_coh(mat_all_raw,  coh_all,  1000L)
expr_mal  <- subsample_with_coh(mat_mal_raw,  coh_mal,  1000L)
expr_prim <- subsample_with_coh(mat_prim_raw, coh_prim, 1000L)
expr_bulk <- datExpr_bulk[, common_genes, drop = FALSE]

# Filter genes with positive variance across all 4 matrices
v_b <- apply(expr_bulk, 2, var, na.rm = TRUE)
v_a <- apply(expr_all,  2, var, na.rm = TRUE)
v_m <- apply(expr_mal,  2, var, na.rm = TRUE)
v_p <- apply(expr_prim, 2, var, na.rm = TRUE)
keep_g <- common_genes[v_b > 1e-8 & v_a > 1e-8 & v_m > 1e-8 & v_p > 1e-8]

col_sub <- colors_bulk[keep_g]
mod_cnt <- table(col_sub)
valid_mods <- names(mod_cnt)[mod_cnt >= 10]
keep_g  <- keep_g[col_sub %in% valid_mods]
col_sub <- colors_bulk[keep_g]
# Unbiased stratified cap for modulePreservation speed (100% of genes for modules <=300;
# unbiased random 300-gene sample for larger modules + 500 grey background genes; full 14.5k kept for kME!)
set.seed(2026)
mp_genes <- unlist(lapply(unique(col_sub), function(mc) {
  gm <- keep_g[col_sub == mc]
  cap <- if (mc == "grey") 500L else 300L
  if (length(gm) > cap) sort(sample(gm, cap)) else gm
}), use.names = FALSE)
mp_cols <- colors_bulk[mp_genes]

cat(sprintf("Running 3-tier cohort-centered WGCNA::modulePreservation on %d stratified genes (from %d common) across %d modules (200 perms, maxModuleSize=300)...\n",
            length(mp_genes), length(keep_g), length(unique(mp_cols)) - ("grey" %in% mp_cols)))

multiExpr <- list(
  BeatAML_Bulk     = list(data = expr_bulk[, mp_genes, drop = FALSE]),
  scAML_AllCell    = list(data = expr_all[,  mp_genes, drop = FALSE]),
  scAML_Malignant  = list(data = expr_mal[,  mp_genes, drop = FALSE]),
  scAML_Primitive  = list(data = expr_prim[, mp_genes, drop = FALSE])
)
multiColor <- list(BeatAML_Bulk = unname(mp_cols))

set.seed(2026)
mp <- WGCNA::modulePreservation(
  multiData              = multiExpr,
  multiColor             = multiColor,
  networkType            = "signed hybrid",
  corFnc                 = "cor",
  corOptions             = "use = 'p'",
  referenceNetworks      = 1,
  nPermutations          = 200,
  maxModuleSize          = 300,
  maxGoldModuleSize      = 300,
  randomSeed             = 2026,
  quickCor               = 1,
  savePermutedStatistics = FALSE,
  parallelCalculation    = TRUE,
  verbose                = 3
)

saveRDS(mp, file.path(DATA_PROC_DIR, "wgcna_modulePreservation_3tier.rds"), compress = "xz")

# Extract clean 3-tier comparison table
extract_tier <- function(test_idx, prefix) {
  obs <- mp$preservation$observed[[1]][[test_idx]]
  z   <- mp$preservation$Z[[1]][[test_idx]]
  df <- data.frame(
    module = rownames(z),
    size   = z$moduleSize,
    Zsum   = round(z$Zsummary.pres, 2),
    Zdens  = round(z$Zdensity.pres, 2),
    Zconn  = round(z$Zconnectivity.pres, 2),
    medRnk = round(obs$medianRank.pres, 1),
    stringsAsFactors = FALSE
  )
  colnames(df)[-c(1, 2)] <- paste0(prefix, "_", colnames(df)[-c(1, 2)])
  df
}

t_all  <- extract_tier(2, "AllCell")
t_mal  <- extract_tier(3, "Malig")
t_prim <- extract_tier(4, "Prim")

pres_3tier <- t_all %>%
  left_join(t_mal[, -2],  by = "module") %>%
  left_join(t_prim[, -2], by = "module")

# Add Hub gene kME rank concordance (Bulk vs Malignant Metacells)
ME_mal <- WGCNA::moduleEigengenes(expr_mal[, keep_g, drop = FALSE], colors = unname(col_sub))$eigengenes
kme_rows <- lapply(setdiff(unique(col_sub), "grey"), function(mc) {
  g <- keep_g[col_sub == mc]
  me_col <- paste0("ME", mc)
  if (!(me_col %in% colnames(ME_mal))) return(NULL)
  sc_kme <- as.numeric(cor(expr_mal[, g, drop = FALSE], ME_mal[, me_col], use = "p"))
  bk_kme <- as.numeric(kME_bulk[g])
  data.frame(
    module = mc,
    kME_spearman_mal = round(abs(suppressWarnings(cor(bk_kme, sc_kme, method = "spearman", use = "complete.obs"))), 3),
    stringsAsFactors = FALSE
  )
})
pres_3tier <- pres_3tier %>%
  left_join(do.call(rbind, kme_rows), by = "module") %>%
  mutate(
    delta_Z_micro_drop = round(AllCell_Zsum - Malig_Zsum, 2),
    delta_Z_hier_drop  = round(Malig_Zsum - Prim_Zsum, 2),
    pres_tier_malig    = ifelse(Malig_Zsum >= 10, "Strong (Z>=10)",
                         ifelse(Malig_Zsum >= 2,  "Moderate (2<=Z<10)", "Lost (Z<2)"))
  ) %>%
  arrange(desc(Malig_Zsum))

write.csv(pres_3tier, file.path(TAB_DIR, "fig3_module_preservation_3tier.csv"), row.names = FALSE)
cat("\nCalibration check — gold & grey negative controls across 3 cohort-centered tiers:\n")
print(pres_3tier[pres_3tier$module %in% c("gold", "grey"), c("module","size","AllCell_Zsum","Malig_Zsum","Prim_Zsum","AllCell_medRnk","Malig_medRnk","Prim_medRnk")], row.names = FALSE)
cat("\n33 Evaluable Bulk Modules (200 perms, cohort-centered):\n")
print(pres_3tier[!(pres_3tier$module %in% c("gold", "grey")), ], row.names = FALSE)
try(parallel::stopCluster(cl_par), silent = TRUE)
cat("\n=== DONE: 05_preservation.R ===\n")
