# ==============================================================================
# 01b_bulk_benchmark_eln2022_drug.R
# Baseline Bulk Benchmark connecting Guo et al. (2021) 36 BeatAML WGCNA modules
# & 6-gene model directly to:
#   (1) ELN2022 / AML-MR mutation landscape (BEAT_Clinical_anno.csv)
#   (2) Zeng et al. (2025) 13 BoneMarrowMap AML differentiation state scores
#   (3) BeatAML ex-vivo drug sensitivity AUCs (Venetoclax, Azacitidine, etc.)
# Runs purely in base R inside workspace (<5 seconds).
# ==============================================================================

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

cat("=== [1] Loading Standardized BeatAML Bulk Ref & Zeng Metadata ===\n")
ref    <- readRDS(file.path(DATA_BULK_DIR, "beataml_bulk_ref.rds"))
expr   <- ref$datExpr_sym    # 421 samples x 22,841 unique symbols
MEs    <- ref$MEs            # 421 samples x 37 MEs
traits <- ref$datTraits      # 421 samples x 14 ELN2017 traits
model6 <- read.csv(file.path(DATA_BULK_DIR, "prognostic_model6.csv"), stringsAsFactors = FALSE)

clin   <- read.csv(file.path(DATA_META_DIR, "BEAT_Clinical_anno.csv"), stringsAsFactors = FALSE, check.names = FALSE)
drugs  <- read.csv(file.path(DATA_META_DIR, "BEAT_AML_DrugResponses.csv"), stringsAsFactors = FALSE)
diff_w <- read.csv(file.path(DATA_META_DIR, "scAML_DiffState_ModelWeights.csv"), stringsAsFactors = FALSE)

ov_clin <- intersect(rownames(expr), clin$Sample)
cat(sprintf("BeatAML WGCNA samples overlapping BEAT_Clinical_anno.csv: %d / %d\n", length(ov_clin), nrow(expr)))

clin_sub <- clin[match(ov_clin, clin$Sample), ]
expr_sub <- expr[ov_clin, , drop = FALSE]
MEs_sub  <- MEs[ov_clin, setdiff(colnames(MEs), "MEgrey"), drop = FALSE]

# Helper: compute 6-gene risk score on BeatAML (exact coefficients from Guo et al. 2021)
m6_syms <- intersect(model6$symbol, colnames(expr_sub))
coef_vec <- setNames(model6$lasso_coef, model6$symbol)[m6_syms]
risk_score_6g <- as.numeric(expr_sub[, m6_syms, drop = FALSE] %*% coef_vec)
names(risk_score_6g) <- ov_clin

# Helper: parse BeatAML mutation column (non-empty and not "negative" -> 1)
is_mut <- function(x) {
  x <- trimws(as.character(x))
  as.integer(!is.na(x) & nzchar(x) & tolower(x) != "negative" & tolower(x) != "n" & tolower(x) != "false")
}

# 1. Construct ELN2022 / AML-MR mutation matrix
aml_mr_genes <- c("ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2")
extra_genes  <- c("NPM1", "FLT3-ITD", "TP53", "DNMT3A", "IDH1", "IDH2", "TET2", "KRAS", "NRAS", "PTPN11", "WT1", "CEBPA")
all_mut_cols <- intersect(c(aml_mr_genes, extra_genes), colnames(clin_sub))

mut_mat <- sapply(all_mut_cols, function(g) is_mut(clin_sub[[g]]))
rownames(mut_mat) <- ov_clin
# Composite ELN2022 AML-MR flag (any of the 9 myelodysplasia-related genes mutated)
mr_avail <- intersect(aml_mr_genes, colnames(mut_mat))
aml_mr_flag <- as.integer(rowSums(mut_mat[, mr_avail, drop = FALSE], na.rm = TRUE) > 0)
mut_mat <- cbind(mut_mat, AML_MR_ELN2022 = aml_mr_flag)

cat("\n=== ELN2022 / AML-MR Mutation Counts in Matched BeatAML Cohort (n =", length(ov_clin), ") ===\n")
print(sort(colSums(mut_mat), decreasing = TRUE))

# Correlate 36 MEs + 6-gene risk score with ELN2022 mutations & LSC17_Score
cor_p <- function(r, n) {
  rc <- pmin(pmax(r, -0.9999999), 0.9999999)
  2 * pt(abs(rc * sqrt((n - 2) / (1 - rc^2))), df = n - 2, lower.tail = FALSE)
}

feat_mat <- cbind(MEs_sub, RiskScore_6gene = risk_score_6g)
eln2022_traits <- cbind(mut_mat, LSC17_Score = as.numeric(clin_sub$LSC17_Score))

c_eln <- cor(feat_mat, eln2022_traits, use = "pairwise.complete.obs", method = "spearman")
n_eln <- crossprod(!is.na(feat_mat), !is.na(eln2022_traits))
p_eln <- cor_p(c_eln, n_eln)

eln_long <- expand.grid(feature = rownames(c_eln), trait = colnames(c_eln), stringsAsFactors = FALSE)
eln_long$spearman_r <- as.vector(c_eln)
eln_long$p_value    <- as.vector(p_eln)
eln_long$fdr        <- p.adjust(eln_long$p_value, method = "BH")
write.csv(eln_long, file.path(TAB_DIR, "bulk_benchmark_ME_vs_ELN2022.csv"), row.names = FALSE)

cat("\n=== Top Module Associations with AML_MR_ELN2022, RUNX1, NPM1, TP53, LSC17_Score ===\n")
for (tr in c("AML_MR_ELN2022", "RUNX1", "NPM1", "TP53", "LSC17_Score")) {
  sub <- eln_long[eln_long$trait == tr, ]
  sub <- sub[order(-abs(sub$spearman_r)), ]
  top5 <- head(sub, 5)
  cat(sprintf("%-16s: %s\n", tr, paste(sprintf("%s(r=%.3f,p=%.1e)", top5$feature, top5$spearman_r, top5$p_value), collapse = ", ")))
}

# 2. Project Zeng et al. (2025) 13 BoneMarrowMap AML Differentiation States onto BeatAML Bulk
cat("\n=== [2] Correlating 36 Modules with 13 BoneMarrowMap Differentiation States (Bulk Preview) ===\n")
ov_w_genes <- intersect(diff_w$Gene, colnames(expr_sub))
cat(sprintf("Overlap with BoneMarrowMap 400-gene state model: %d / %d genes\n", length(ov_w_genes), nrow(diff_w)))
W_mat <- as.matrix(diff_w[match(ov_w_genes, diff_w$Gene), -1, drop = FALSE])
rownames(W_mat) <- ov_w_genes
expr_z <- scale(expr_sub[, ov_w_genes, drop = FALSE])
state_scores <- expr_z %*% W_mat # samples x 13 states

c_state <- cor(feat_mat, state_scores, use = "pairwise.complete.obs", method = "spearman")
state_summary <- data.frame(
  feature = rownames(c_state),
  top_state_pos = colnames(c_state)[apply(c_state, 1, which.max)],
  top_r_pos     = round(apply(c_state, 1, max), 3),
  top_state_neg = colnames(c_state)[apply(c_state, 1, which.min)],
  top_r_neg     = round(apply(c_state, 1, min), 3),
  stringsAsFactors = FALSE
)
write.csv(c_state, file.path(TAB_DIR, "bulk_benchmark_ME_vs_13DiffStates_matrix.csv"))
write.csv(state_summary, file.path(TAB_DIR, "bulk_benchmark_ME_vs_13DiffStates_top.csv"), row.names = FALSE)
print(state_summary[state_summary$feature %in% c("MElightyellow","MEviolet","MEsaddlebrown","MEblack","MElightcyan","MElightgreen","MEgreenyellow","MEcyan","MEgreen","MEpink","MEgrey60","MEdarkturquoise","MEdarkgreen","MEdarkmagenta","RiskScore_6gene"), ], row.names = FALSE)

# 3. BeatAML Ex-Vivo Drug Sensitivity Associations (Key AML Drugs + Top Overall)
cat("\n=== [3] BeatAML Ex-Vivo Drug Sensitivity Correlations (AUC: lower = more sensitive) ===\n")
drugs_ov <- drugs[drugs$lab_id %in% ov_clin, ]
cat(sprintf("Matched drug assays: %d measurements across %d unique drugs and %d patients\n",
            nrow(drugs_ov), length(unique(drugs_ov$inhibitor)), length(unique(drugs_ov$lab_id))))

# Build sample x drug AUC matrix (drugs tested in >= 50 matched patients)
drug_counts <- table(drugs_ov$inhibitor)
valid_drugs <- names(drug_counts)[drug_counts >= 50]
auc_mat <- matrix(NA_real_, nrow = length(ov_clin), ncol = length(valid_drugs),
                  dimnames = list(ov_clin, valid_drugs))
for (dr in valid_drugs) {
  sub_d <- drugs_ov[drugs_ov$inhibitor == dr, ]
  # average if replicate
  agg_d <- tapply(sub_d$auc, sub_d$lab_id, mean, na.rm = TRUE)
  auc_mat[names(agg_d), dr] <- as.numeric(agg_d)
}

c_drug <- cor(feat_mat, auc_mat, use = "pairwise.complete.obs", method = "spearman")
n_drug <- crossprod(!is.na(feat_mat), !is.na(auc_mat))
p_drug <- cor_p(c_drug, n_drug)

drug_long <- expand.grid(feature = rownames(c_drug), drug = colnames(c_drug), stringsAsFactors = FALSE)
drug_long$n_samples  <- as.vector(n_drug)
drug_long$spearman_r <- as.vector(c_drug)
drug_long$p_value    <- as.vector(p_drug)
drug_long$fdr        <- p.adjust(drug_long$p_value, method = "BH")
write.csv(drug_long, file.path(TAB_DIR, "bulk_benchmark_ME_vs_BeatAML_drugAUC.csv"), row.names = FALSE)

key_mods <- c("MElightyellow", "MEsaddlebrown", "MEblack", "MElightcyan", "MEcyan", "RiskScore_6gene")
for (km in key_mods) {
  sub <- drug_long[drug_long$feature == km & drug_long$fdr < 0.05, ]
  if (nrow(sub) == 0) {
    sub <- drug_long[drug_long$feature == km, ]
  }
  sens <- head(sub[order(sub$spearman_r), ], 3)  # negative r => higher module -> lower AUC -> MORE SENSITIVE
  res  <- head(sub[order(-sub$spearman_r), ], 3) # positive r => higher module -> higher AUC -> MORE RESISTANT
  cat(sprintf("\n%s (FDR<0.05 hits=%d):\n", km, sum(drug_long$feature == km & drug_long$fdr < 0.05, na.rm=TRUE)))
  cat("  Sensitive (r<0):", paste(sprintf("%s(r=%.2f,p=%.1e)", sens$drug, sens$spearman_r, sens$p_value), collapse = ", "), "\n")
  cat("  Resistant (r>0):", paste(sprintf("%s(r=%.2f,p=%.1e)", res$drug, res$spearman_r, res$p_value), collapse = ", "), "\n")
}

# Print Venetoclax specifically across all modules!
if ("Venetoclax" %in% colnames(c_drug)) {
  ven <- drug_long[drug_long$drug == "Venetoclax", ]
  ven <- ven[order(-abs(ven$spearman_r)), ]
  cat("\n=== Top Modules Correlating with Venetoclax AUC (n =", ven$n_samples[1], ") ===\n")
  print(head(ven[, c("feature", "spearman_r", "p_value", "fdr")], 10), row.names = FALSE)
}

cat("\n=== DONE: 01b_bulk_benchmark_eln2022_drug.R ===\n")
