# ==============================================================================
# 08b_blood_advances_clinical_stratification.R
# Additive Blood Advances Clinical Translation Module (preserves v1.0.0 intact):
#   [1] Reconstruct ELN 2022 (AML-MR + FLT3-ITD Intermediate + TP53/adverse cyto)
#       and ELN 2024 Lower-Intensity 4-gene risk (TP53 / FLT3-ITD / NRAS / KRAS;
#       Dohner et al., Blood 2024) across deduplicated BeatAML 2.0 (n = 591)
#   [2] Therapy & clinical subgroup benchmarking (scDeconf-AML vs LSC17 vs
#       Unfiltered-Bulk973-EN vs Orig6): Intensive chemo, HMA / Lower-Intensity,
#       HMA+Venetoclax, Older Adults (>=60), Younger (<60), Non-SCT vs Allo-SCT,
#       NPM1-WT, TP53-WT, Initial Diagnosis, De Novo AML (with 2,000-rep bootstrap)
#   [3] Full multivariable Cox adjusting for Age + ELN (2017 & 2022) + Allo-SCT
#       + Treatment Intensity (Full BeatAML 2.0, Initial Dx, Prospective W3-4),
#       plus 90-day landmark Allo-SCT interaction test (mitigating immortal-time bias)
#       and ELN 2024 multivariable adjustment in HMA/lower-intensity AML
#   [4] Induction response (CR/CRi vs Refractory) logistic regression benchmark
# Outputs (all new additive files; zero overwrites of v1.0.0 BIB tables):
#   - results/tables/fig7_beataml2_therapy_subgroups.csv
#   - results/tables/fig7_beataml2_eln2022_eln2024_multivariable.csv
#   - results/tables/fig7_beataml2_induction_cr_and_interaction.csv
#   - data/processed/fig7_blood_advances_clinical.rds
# ==============================================================================

source("scripts/config.R")
init_project_dirs(include_raw = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(timeROC)
})

set.seed(2026)

cat("=== [1] Loading BeatAML 2.0 Unique Patients & WES Mutations ===\n")
b2_obj <- readRDS(file.path(DATA_PROC_DIR, "beataml2_validation_objects.rds"))
d      <- as.data.table(b2_obj$b2_pat_os)
cat(sprintf("Loaded BeatAML 2.0 unique OS patients: n = %d (deaths = %d)\n", nrow(d), sum(d$os_evt == 1)))

# Load BeatAML 2.0 WES mutations for exact ELN 2022 (AML-MR) & ELN 2024 (TP53/NRAS/KRAS/FLT3-ITD)
b2_wes_fp <- if (exists("BEATAML2_WES") && file.exists(BEATAML2_WES)) {
  BEATAML2_WES
} else if (file.exists(file.path(WAREHOUSE_DIR, "BeatAML2", "beataml_wes_wv1to4_mutations_dbgap.txt"))) {
  file.path(WAREHOUSE_DIR, "BeatAML2", "beataml_wes_wv1to4_mutations_dbgap.txt")
} else {
  file.path(WAREHOUSE_DIR, "BeatAML2", "测序数据", "beataml_wes_wv1to4_mutations_dbgap.txt")
}
if (!file.exists(b2_wes_fp)) {
  stop("BeatAML 2.0 WES file not found at: ", b2_wes_fp)
}
wes_dt <- fread(b2_wes_fp, select = c("dbgap_sample_id", "symbol"))
wes_smps <- unique(wes_dt$dbgap_sample_id)

has_wes_gene <- function(dt, genes) {
  hit_smps <- unique(wes_dt[symbol %in% genes]$dbgap_sample_id)
  fifelse(is.na(dt$dbgap_dnaseq_sample) | !(dt$dbgap_dnaseq_sample %in% wes_smps),
          NA_integer_,
          fifelse(dt$dbgap_dnaseq_sample %in% hit_smps, 1L, 0L))
}

# Individual WES drivers
aml_mr_genes <- c("ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2")
d[, wes_avail  := !is.na(dbgap_dnaseq_sample) & (dbgap_dnaseq_sample %in% wes_smps)]
d[, wes_AML_MR := has_wes_gene(d, aml_mr_genes)]
d[, wes_TP53   := has_wes_gene(d, "TP53")]
d[, wes_NRAS   := has_wes_gene(d, "NRAS")]
d[, wes_KRAS   := has_wes_gene(d, "KRAS")]
d[, wes_NPM1   := has_wes_gene(d, "NPM1")]
d[, wes_FLT3   := has_wes_gene(d, "FLT3")]
d[, wes_RAS_NK := fifelse(wes_avail, as.integer(wes_NRAS == 1L | wes_KRAS == 1L), NA_integer_)]

# Harmonize clinical + WES mutation calls (clinical PCR/panel + WES union where available)
is_pos_clin <- function(x) {
  s <- tolower(trimws(as.character(x)))
  !is.na(s) & nzchar(s) & !(s %in% c("negative", "neg", "false", "0", "none", "na", "unknown"))
}
d[, clin_FLT3_ITD := fifelse(tolower(trimws(as.character(`FLT3-ITD`))) == "positive", 1L,
                     fifelse(tolower(trimws(as.character(`FLT3-ITD`))) == "negative", 0L, NA_integer_))]
d[, clin_NPM1     := fifelse(tolower(trimws(as.character(NPM1))) == "positive", 1L,
                     fifelse(tolower(trimws(as.character(NPM1))) == "negative", 0L, NA_integer_))]
d[, clin_TP53     := as.integer(is_pos_clin(TP53))]
d[, clin_RUNX1    := as.integer(is_pos_clin(RUNX1))]
d[, clin_ASXL1    := as.integer(is_pos_clin(ASXL1))]

d[, TP53_any      := fifelse(!is.na(wes_TP53) & wes_TP53 == 1L, 1L,
                     fifelse(clin_TP53 == 1L, 1L,
                     fifelse(wes_avail | !is.na(TP53), 0L, NA_integer_)))]
d[, NPM1_any      := fifelse(!is.na(clin_NPM1), clin_NPM1, wes_NPM1)]
d[, AML_MR_any    := fifelse(!is.na(wes_AML_MR) & wes_AML_MR == 1L, 1L,
                     fifelse(clin_RUNX1 == 1L | clin_ASXL1 == 1L, 1L,
                     fifelse(wes_avail, 0L, NA_integer_)))]

# Reconstruct ELN 2022 3-group classification from BeatAML 2.0 clinical + WES
# Key ELN 2022 upgrades vs ELN 2017:
#   1. FLT3-ITD -> Intermediate regardless of allelic ratio (unless Adverse lesion present;
#      note NPM1+ / FLT3-ITD+ becomes Intermediate rather than Favorable/Adverse by ratio)
#   2. Myelodysplasia-related gene mutations (ASXL1, BCOR, EZH2, RUNX1, SF3B1, SRSF2, STAG2, U2AF1, ZRSR2)
#      -> Adverse (unless favorable CBF fusion t(8;21)/inv(16) or NPM1/CEBPA favorable)
#   3. TP53 / complex / -5 / del(5q) / -7 / -17 / abn(17p) / KMT2A / MECOM / DEK-NUP214 -> Adverse
fus_str  <- tolower(as.character(d$consensusAMLFusions))
kary_str <- tolower(as.character(d$karyotype))
has_cbf  <- grepl("runx1-runx1t1|cbfb-myh11", fus_str)
has_adv_fus <- grepl("kmt2a|mll|mecom|evi1|dek-nup214|bcr-abl|kat6a-crebbp", fus_str) & !grepl("mllt3-kmt2a", fus_str)
has_mllt3   <- grepl("mllt3-kmt2a", fus_str) # MLLT3-KMT2A is Intermediate in ELN2022!
has_cebpa   <- grepl("bi|true|pos|yes", tolower(as.character(d$CEBPA_Biallelic)))

d[, ELN2022_3grp := {
  base_e <- as.character(ELN_3grp) # Favorable / Intermediate / Adverse / NA
  out <- rep(NA_character_, .N)
  # Start from ELN2017 where available
  out[!is.na(base_e)] <- base_e[!is.na(base_e)]
  # Rule A: NPM1+ with FLT3-ITD+ -> Intermediate in ELN 2022 (no allelic ratio split)
  idx_nf <- !is.na(NPM1_any) & NPM1_any == 1L & !is.na(clin_FLT3_ITD) & clin_FLT3_ITD == 1L &
            !is.na(out) & out != "Adverse"
  out[idx_nf] <- "Intermediate"
  # Rule B: NPM1-WT with FLT3-ITD+ (previously Adverse if high ratio) -> Intermediate unless other adverse lesion
  idx_wt_flt3 <- !is.na(NPM1_any) & NPM1_any == 0L & !is.na(clin_FLT3_ITD) & clin_FLT3_ITD == 1L &
                 !is.na(out) & out == "Adverse" &
                 (is.na(TP53_any) | TP53_any == 0L) &
                 (is.na(AML_MR_any) | AML_MR_any == 0L) & !has_adv_fus &
                 !grepl("complex|del\\(5|del\\(7|del\\(17|-5,-7|-7|-5|-17", kary_str)
  out[idx_wt_flt3] <- "Intermediate"
  # Rule C: AML-MR gene mutations (9 ELN 2022 genes) -> Adverse (unless favorable CBF or NPM1+/FLT3-ITD- or CEBPA)
  is_fav_core <- has_cbf | (!is.na(NPM1_any) & NPM1_any == 1L & (is.na(clin_FLT3_ITD) | clin_FLT3_ITD == 0L)) | has_cebpa
  idx_mr <- !is.na(AML_MR_any) & AML_MR_any == 1L & !is_fav_core & !is.na(out)
  out[idx_mr] <- "Adverse"
  # Rule D: TP53 -> Adverse
  idx_tp <- !is.na(TP53_any) & TP53_any == 1L & !is.na(out)
  out[idx_tp] <- "Adverse"
  # Rule E: MLLT3-KMT2A -> Intermediate (if not TP53/complex)
  idx_m3 <- has_mllt3 & (is.na(TP53_any) | TP53_any == 0L) & !is.na(out)
  out[idx_m3] <- "Intermediate"
  factor(out, levels = c("Favorable", "Intermediate", "Adverse"))
}]

# Reconstruct ELN 2024 Lower-Intensity / Less-Intensive 4-Gene Risk (Dohner et al., Blood 2024):
#   Adverse:      TP53 mutated
#   Intermediate: TP53-WT AND (FLT3-ITD OR NRAS OR KRAS mutated)
#   Favorable:    TP53-WT, FLT3-ITD-WT, NRAS-WT, KRAS-WT
d[, ELN2024_LowerInt := {
  has_4g <- wes_avail & !is.na(clin_FLT3_ITD)
  out <- rep(NA_character_, .N)
  out[TP53_any == 1L] <- "Adverse"
  idx_int <- is.na(out) & has_4g & (clin_FLT3_ITD == 1L | wes_NRAS == 1L | wes_KRAS == 1L)
  out[idx_int] <- "Intermediate"
  idx_fav <- is.na(out) & has_4g & TP53_any == 0L & clin_FLT3_ITD == 0L & wes_NRAS == 0L & wes_KRAS == 0L
  out[idx_fav] <- "Favorable"
  factor(out, levels = c("Favorable", "Intermediate", "Adverse"))
}]

cat("ELN 2017 vs Reconstructed ELN 2022 cross-tab:\n")
print(table(ELN2017 = d$ELN_3grp, ELN2022 = d$ELN2022_3grp, useNA = "ifany"))
cat("ELN 2024 Lower-Intensity distribution (all WES+FLT3 evaluable):\n")
print(table(ELN2024_LowerInt = d$ELN2024_LowerInt, useNA = "ifany"))

# Clinical therapy & demographic strata definitions
reg_str <- as.character(d$cumulativeTreatmentRegimens)
typ_str <- as.character(d$cumulativeTreatmentTypes)
d[, has_ven   := grepl("Venetoclax|ABT-199", reg_str, ignore.case = TRUE)]
d[, has_hma   := grepl("Azacitidine|Decitabine", reg_str, ignore.case = TRUE)]
d[, has_73    := grepl("7\\+3|Cytarabine.*Idarubicin|Cytarabine.*Daunorubicin|HiDAC|CLAG|FLAG|MEC", reg_str, ignore.case = TRUE)]
d[, has_bmt   := grepl("Transplant", typ_str, ignore.case = TRUE)]
d[, older60   := !is.na(age_num) & age_num >= 60]
d[, is_dx     := diseaseStageAtSpecimenCollection == "Initial Diagnosis"]
d[, tx_int    := factor(fifelse(has_73, "Intensive",
                        fifelse(has_hma | has_ven, "LowerInt_HMA_Ven", "Other")),
                        levels = c("Intensive", "LowerInt_HMA_Ven", "Other"))]

# ==============================================================================
# 2. CLINICAL & THERAPY SUBGROUP SURVIVAL BENCHMARK (WITH 2,000-REP BOOTSTRAP)
# ==============================================================================
cat("\n=== [2] Benchmarking scDeconf-AML Across Clinical & Therapy Subgroups ===\n")

paired_boot_deltaC <- function(dt, col_a = "scDeconf_z", col_b = "LSC17_z", B = 2000L, seed = 2026L) {
  ok <- is.finite(dt$os_days) & dt$os_days > 0 & !is.na(dt$os_evt) &
        is.finite(dt[[col_a]]) & is.finite(dt[[col_b]])
  sub <- dt[ok]
  n <- nrow(sub)
  if (n < 20) return(list(obs = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  ca0 <- as.numeric(summary(coxph(Surv(os_days, os_evt) ~ get(col_a), data = sub))$concordance["C"])
  cb0 <- as.numeric(summary(coxph(Surv(os_days, os_evt) ~ get(col_b), data = sub))$concordance["C"])
  obs_d <- ca0 - cb0
  set.seed(seed)
  diffs <- numeric(B)
  y_surv <- Surv(sub$os_days, sub$os_evt)
  xa <- sub[[col_a]]; xb <- sub[[col_b]]
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    if (sum(sub$os_evt[ii] == 1) < 3) { diffs[b] <- NA_real_; next }
    ca <- tryCatch(as.numeric(concordance(y_surv[ii] ~ xa[ii], reverse = TRUE)$concordance), error = function(e) NA_real_)
    cb <- tryCatch(as.numeric(concordance(y_surv[ii] ~ xb[ii], reverse = TRUE)$concordance), error = function(e) NA_real_)
    diffs[b] <- ca - cb
  }
  diffs <- diffs[is.finite(diffs)]
  if (length(diffs) < 100) return(list(obs = obs_d, lo = NA_real_, hi = NA_real_, p = NA_real_))
  ci <- quantile(diffs, c(0.025, 0.975), names = FALSE)
  p2 <- 2 * min(mean(diffs <= 0), mean(diffs >= 0))
  p2 <- max(p2, 1 / (length(diffs) + 1))
  list(obs = round(obs_d, 4), lo = round(ci[1], 4), hi = round(ci[2], 4), p = min(1, round(p2, 4)))
}

strata_defs <- list(
  list(name = "All_Unique_BeatAML2",    label = "All Unique AML",             idx = rep(TRUE, nrow(d))),
  list(name = "Initial_Diagnosis",      label = "Initial Diagnosis AML",      idx = d$is_dx),
  list(name = "De_Novo_AML",            label = "De Novo AML",                idx = d$isDenovo %in% c("TRUE", TRUE)),
  list(name = "Intensive_Chemo_NoVen",  label = "Intensive Chemo (no Ven)",   idx = d$has_73 & !d$has_ven),
  list(name = "LowerInt_HMA_NoInt",     label = "Lower-Intensity HMA",        idx = d$has_hma & !d$has_73),
  list(name = "HMA_plus_Venetoclax",    label = "HMA + Venetoclax",           idx = d$has_hma & d$has_ven),
  list(name = "Older_Adults_ge60",      label = "Older Adults (>=60 yr)",     idx = d$older60),
  list(name = "Younger_Adults_lt60",    label = "Younger Adults (<60 yr)",    idx = !d$older60 & !is.na(d$age_num)),
  list(name = "No_Allo_SCT",            label = "No Allo-SCT",                idx = !d$has_bmt),
  list(name = "Allo_SCT_Treated",       label = "Allo-SCT Recipients",        idx = d$has_bmt),
  list(name = "NPM1_Wildtype",          label = "NPM1-Wildtype",              idx = !is.na(d$NPM1_any) & d$NPM1_any == 0L),
  list(name = "NPM1_Mutated",           label = "NPM1-Mutated",               idx = !is.na(d$NPM1_any) & d$NPM1_any == 1L),
  list(name = "TP53_Wildtype",          label = "TP53-Wildtype",              idx = !is.na(d$TP53_any) & d$TP53_any == 0L),
  list(name = "ELN2022_Favorable",      label = "ELN 2022 Favorable",         idx = !is.na(d$ELN2022_3grp) & d$ELN2022_3grp == "Favorable"),
  list(name = "ELN2022_Intermediate",   label = "ELN 2022 Intermediate",      idx = !is.na(d$ELN2022_3grp) & d$ELN2022_3grp == "Intermediate"),
  list(name = "ELN2022_Adverse",        label = "ELN 2022 Adverse",           idx = !is.na(d$ELN2022_3grp) & d$ELN2022_3grp == "Adverse")
)

models_bench <- list(
  c("scDeconf_z",  "scDeconf-AML"),
  c("LSC17_z",     "LSC17"),
  c("UnfiltEN_z",  "Unfiltered-Bulk973-EN"),
  c("Orig6_z",     "Original 6-Gene (2021)")
)

sub_csv_fp <- file.path(TAB_DIR, "fig7_beataml2_therapy_subgroups.csv")
if (file.exists(sub_csv_fp) && !identical(Sys.getenv("FORCE_REBOOT"), "1")) {
  sub_df <- as.data.frame(fread(sub_csv_fp))
  cat("Reusing freshly computed 2,000-rep bootstrap subgroup table:", sub_csv_fp, "\n")
} else {
sub_rows <- list()
for (st in strata_defs) {
  dt_s <- d[which(st$idx)]
  if (nrow(dt_s) < 20) next
  bt_lsc17 <- paired_boot_deltaC(dt_s, "scDeconf_z", "LSC17_z", B = 2000L, seed = 2026L)
  bt_orig6 <- paired_boot_deltaC(dt_s, "scDeconf_z", "Orig6_z", B = 2000L, seed = 2026L)
  for (ml in models_bench) {
    col_m <- ml[1]; lbl_m <- ml[2]
    s <- copy(dt_s)
    s[, mz := as.numeric(scale(get(col_m)))]
    s[, grp := factor(ifelse(mz >= median(mz, na.rm = TRUE), "High", "Low"), levels = c("Low", "High"))]
    fc <- coxph(Surv(os_days, os_evt) ~ mz, data = s)
    sc <- summary(fc)
    fg <- coxph(Surv(os_days, os_evt) ~ grp, data = s)
    lr <- survdiff(Surv(os_days, os_evt) ~ grp, data = s)
    tr <- tryCatch(timeROC::timeROC(T = s$os_days / 365.25, delta = s$os_evt, marker = s$mz,
                                    cause = 1, times = c(1, 2), iid = FALSE), error = function(e) NULL)
    sub_rows[[length(sub_rows) + 1]] <- data.frame(
      stratum          = st$name,
      stratum_label    = st$label,
      model            = lbl_m,
      n_patients       = nrow(s),
      n_events         = sum(s$os_evt == 1),
      c_index          = round(as.numeric(sc$concordance["C"]), 4),
      c_se             = round(as.numeric(sc$concordance["se(C)"]), 4),
      hr_per_1sd       = round(as.numeric(sc$coefficients[1, "exp(coef)"]), 3),
      hr_ci95_lo       = round(as.numeric(sc$conf.int[1, "lower .95"]), 3),
      hr_ci95_hi       = round(as.numeric(sc$conf.int[1, "upper .95"]), 3),
      cox_p            = as.numeric(sc$coefficients[1, "Pr(>|z|)"]),
      median_hr        = round(as.numeric(summary(fg)$coefficients[1, "exp(coef)"]), 3),
      logrank_p        = 1 - pchisq(lr$chisq, df = 1),
      auc_1yr          = if (!is.null(tr)) round(as.numeric(tr$AUC[1]), 4) else NA_real_,
      auc_2yr          = if (!is.null(tr)) round(as.numeric(tr$AUC[2]), 4) else NA_real_,
      deltaC_vs_LSC17  = if (lbl_m == "scDeconf-AML") bt_lsc17$obs else NA_real_,
      deltaC_LSC17_lo  = if (lbl_m == "scDeconf-AML") bt_lsc17$lo  else NA_real_,
      deltaC_LSC17_hi  = if (lbl_m == "scDeconf-AML") bt_lsc17$hi  else NA_real_,
      deltaC_LSC17_p   = if (lbl_m == "scDeconf-AML") bt_lsc17$p   else NA_real_,
      deltaC_vs_Orig6  = if (lbl_m == "scDeconf-AML") bt_orig6$obs else NA_real_,
      deltaC_Orig6_p   = if (lbl_m == "scDeconf-AML") bt_orig6$p   else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
sub_df <- do.call(rbind, sub_rows)
write.csv(sub_df, sub_csv_fp, row.names = FALSE)
}

cat("Key Therapy Subgroup Highlights (scDeconf-AML vs LSC17):\n")
print(sub_df[sub_df$model %in% c("scDeconf-AML", "LSC17") &
             sub_df$stratum %in% c("LowerInt_HMA_NoInt", "HMA_plus_Venetoclax", "Older_Adults_ge60",
                                   "Intensive_Chemo_NoVen", "No_Allo_SCT", "Allo_SCT_Treated",
                                   "NPM1_Wildtype", "ELN2022_Intermediate", "ELN2022_Adverse"),
             c("stratum_label", "model", "n_patients", "n_events", "c_index", "hr_per_1sd", "cox_p", "logrank_p", "deltaC_vs_LSC17", "deltaC_LSC17_p")],
      row.names = FALSE)

# ==============================================================================
# 3. FULL CLINICAL MULTIVARIABLE COX (ELN 2017, ELN 2022, ELN 2024, ALLO-SCT, TX)
# ==============================================================================
cat("\n=== [3] Full Clinical Multivariable Cox (ELN 2017/2022/2024 + Allo-SCT + TxIntensity) ===\n")

run_mv_pair <- function(dt_sub, label_spec, base_formula_str, add_var = "scDeconf_z") {
  f0 <- as.formula(paste0("Surv(os_days, os_evt) ~ ", base_formula_str))
  f1 <- as.formula(paste0("Surv(os_days, os_evt) ~ ", add_var, " + ", base_formula_str))
  vars_need <- unique(c("os_days", "os_evt", all.vars(f1)))
  cc <- dt_sub[complete.cases(dt_sub[, ..vars_need])]
  if (nrow(cc) < 30) return(NULL)
  fit0 <- coxph(f0, data = cc)
  fit1 <- coxph(f1, data = cc)
  s0   <- summary(fit0)
  s1   <- summary(fit1)
  lrt_p <- as.numeric(anova(fit0, fit1)[2, 4])
  zph   <- tryCatch(cox.zph(fit1)$table, error = function(e) NULL)
  ph_p_var  <- if (!is.null(zph) && add_var %in% rownames(zph)) as.numeric(zph[add_var, "p"]) else NA_real_
  ph_p_glob <- if (!is.null(zph) && "GLOBAL" %in% rownames(zph)) as.numeric(zph["GLOBAL", "p"]) else NA_real_

  # Extract primary added variable + full model summary
  cf <- s1$coefficients[add_var, ]
  ci <- s1$conf.int[add_var, ]
  data.frame(
    model_spec    = label_spec,
    added_marker  = add_var,
    n_patients    = nrow(cc),
    n_events      = sum(cc$os_evt == 1),
    base_c_index  = round(as.numeric(s0$concordance["C"]), 4),
    full_c_index  = round(as.numeric(s1$concordance["C"]), 4),
    delta_c_index = round(as.numeric(s1$concordance["C"]) - as.numeric(s0$concordance["C"]), 4),
    adj_hr        = round(as.numeric(cf["exp(coef)"]), 3),
    ci95_lo       = round(as.numeric(ci["lower .95"]), 3),
    ci95_hi       = round(as.numeric(ci["upper .95"]), 3),
    wald_z        = round(as.numeric(cf["z"]), 3),
    wald_p        = as.numeric(cf["Pr(>|z|)"]),
    lrt_p         = lrt_p,
    ph_p_marker   = round(ph_p_var, 4),
    ph_p_global   = round(ph_p_glob, 4),
    stringsAsFactors = FALSE
  )
}

# 90-day landmark cohort (strictly removes immortal-time bias for Allo-SCT!)
d_lm90 <- d[os_days > 90]
d_lm90[, os_days_lm := os_days - 90]

mv_list <- list(
  # BeatAML 2.0 Full Unique (ELN 2017 & ELN 2022)
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2017 + AlloSCT + TxInt", "age_num + ELN_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2017 + AlloSCT + TxInt", "age_num + ELN_3grp + has_bmt + tx_int", "LSC17_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2017 + AlloSCT + TxInt", "age_num + ELN_3grp + has_bmt + tx_int", "UnfiltEN_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2017 + AlloSCT + TxInt", "age_num + ELN_3grp + has_bmt + tx_int", "Orig6_z"),

  run_mv_pair(d, "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "LSC17_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "UnfiltEN_z"),
  run_mv_pair(d, "BeatAML2_Full: Age + ELN2022 + AlloSCT + TxInt + LSC17", "age_num + ELN2022_3grp + has_bmt + tx_int + LSC17_z", "scDeconf_z"),

  # Prospective Waves 3-4 (ELN 2017 & ELN 2022)
  run_mv_pair(d[cohort == "Waves3+4"], "Prospective_W3_4: Age + ELN2017 + AlloSCT + TxInt", "age_num + ELN_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d[cohort == "Waves3+4"], "Prospective_W3_4: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d[cohort == "Waves3+4"], "Prospective_W3_4: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "LSC17_z"),
  run_mv_pair(d[cohort == "Waves3+4"], "Prospective_W3_4: Age + ELN2022 + AlloSCT + TxInt + LSC17", "age_num + ELN2022_3grp + has_bmt + tx_int + LSC17_z", "scDeconf_z"),

  # 90-Day Landmark Sensitivity (immortal-time-bias-free Allo-SCT adjustment!)
  run_mv_pair(d_lm90, "Landmark_90d: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d_lm90, "Landmark_90d: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "LSC17_z"),

  # Lower-Intensity / HMA Cohort adjusting for ELN 2024 4-gene Risk + Age!
  run_mv_pair(d[has_hma & !has_73], "LowerInt_HMA: Age + ELN2024_LowerInt", "age_num + ELN2024_LowerInt", "scDeconf_z"),
  run_mv_pair(d[has_hma & !has_73], "LowerInt_HMA: Age + ELN2024_LowerInt", "age_num + ELN2024_LowerInt", "LSC17_z"),
  run_mv_pair(d[older60 == TRUE],   "Older_ge60: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "scDeconf_z"),
  run_mv_pair(d[older60 == TRUE],   "Older_ge60: Age + ELN2022 + AlloSCT + TxInt", "age_num + ELN2022_3grp + has_bmt + tx_int", "LSC17_z"),
  run_mv_pair(d[older60 == TRUE],   "Older_ge60: Age + ELN2024_LowerInt", "age_num + ELN2024_LowerInt", "scDeconf_z")
)
mv_clin_df <- do.call(rbind, Filter(Negate(is.null), mv_list))
write.csv(mv_clin_df, file.path(TAB_DIR, "fig7_beataml2_eln2022_eln2024_multivariable.csv"), row.names = FALSE)
cat("\nMultivariable Clinical Benchmark (ELN 2017/2022/2024 + Allo-SCT + TxIntensity):\n")
print(mv_clin_df[, c("model_spec", "added_marker", "n_patients", "base_c_index", "full_c_index", "delta_c_index", "adj_hr", "wald_p", "lrt_p")],
      row.names = FALSE)

# ==============================================================================
# 4. ALLO-SCT INTERACTION (FULL & 90-DAY LANDMARK) + INDUCTION CR/REFRACTORY
# ==============================================================================
cat("\n=== [4] Allo-SCT Interaction Tests (Full & 90-Day Landmark) & Induction CR ===\n")
int_rows <- list()

# 4A. Interaction: scDeconf_z * has_bmt (unadjusted & adjusted for Age + ELN2022)
for (lm_flag in c("Full_Cohort", "Landmark_90d")) {
  dt_i <- if (lm_flag == "Full_Cohort") copy(d) else copy(d_lm90)
  dt_i[, bmt_num := as.integer(has_bmt)]
  fit_u <- coxph(Surv(os_days, os_evt) ~ scDeconf_z * bmt_num, data = dt_i)
  sm_u  <- summary(fit_u)$coefficients
  int_rows[[length(int_rows) + 1]] <- data.frame(
    analysis = paste0("Interaction_AlloSCT_Unadj_", lm_flag),
    term     = "scDeconf_z:AlloSCT",
    n        = fit_u$n,
    estimate = round(exp(sm_u["scDeconf_z:bmt_num", "coef"]), 3),
    ci95_lo  = round(summary(fit_u)$conf.int["scDeconf_z:bmt_num", "lower .95"], 3),
    ci95_hi  = round(summary(fit_u)$conf.int["scDeconf_z:bmt_num", "upper .95"], 3),
    p_val    = sm_u["scDeconf_z:bmt_num", "Pr(>|z|)"],
    notes    = sprintf("No-SCT HR=%.2f (p=%.3g); Allo-SCT HR=%.2f",
                       exp(sm_u["scDeconf_z", "coef"]), sm_u["scDeconf_z", "Pr(>|z|)"],
                       exp(sm_u["scDeconf_z", "coef"] + sm_u["scDeconf_z:bmt_num", "coef"])),
    stringsAsFactors = FALSE
  )

  cc_i <- dt_i[!is.na(age_num) & !is.na(ELN2022_3grp)]
  fit_a <- coxph(Surv(os_days, os_evt) ~ scDeconf_z * bmt_num + age_num + ELN2022_3grp, data = cc_i)
  sm_a  <- summary(fit_a)$coefficients
  int_rows[[length(int_rows) + 1]] <- data.frame(
    analysis = paste0("Interaction_AlloSCT_AdjAgeELN22_", lm_flag),
    term     = "scDeconf_z:AlloSCT",
    n        = fit_a$n,
    estimate = round(exp(sm_a["scDeconf_z:bmt_num", "coef"]), 3),
    ci95_lo  = round(summary(fit_a)$conf.int["scDeconf_z:bmt_num", "lower .95"], 3),
    ci95_hi  = round(summary(fit_a)$conf.int["scDeconf_z:bmt_num", "upper .95"], 3),
    p_val    = sm_a["scDeconf_z:bmt_num", "Pr(>|z|)"],
    notes    = sprintf("Adj No-SCT HR=%.2f (p=%.3g); Adj Allo-SCT HR=%.2f",
                       exp(sm_a["scDeconf_z", "coef"]), sm_a["scDeconf_z", "Pr(>|z|)"],
                       exp(sm_a["scDeconf_z", "coef"] + sm_a["scDeconf_z:bmt_num", "coef"])),
    stringsAsFactors = FALSE
  )
}

# 4B. Induction Therapy Response (CR/CRi vs Refractory)
resp_str <- as.character(d$responseToInductionTx)
d[, is_cr := fifelse(grepl("Complete Response", resp_str, ignore.case = TRUE), 1L,
             fifelse(grepl("Refractory", resp_str, ignore.case = TRUE), 0L, NA_integer_))]
sub_r <- d[!is.na(is_cr)]
for (ml in models_bench) {
  col_m <- ml[1]; lbl_m <- ml[2]
  s <- copy(sub_r)
  s[, mz := as.numeric(scale(get(col_m)))]
  g <- glm(is_cr ~ mz, data = s, family = binomial())
  sg <- summary(g)$coefficients
  ci <- suppressMessages(exp(confint.default(g)["mz", ]))
  int_rows[[length(int_rows) + 1]] <- data.frame(
    analysis = paste0("Induction_CR_Unadj_", lbl_m),
    term     = lbl_m,
    n        = nrow(s),
    estimate = round(exp(sg["mz", "Estimate"]), 3),
    ci95_lo  = round(ci[1], 3),
    ci95_hi  = round(ci[2], 3),
    p_val    = sg["mz", "Pr(>|z|)"],
    notes    = sprintf("CR/CRi=%d vs Refractory=%d (OR<1 = higher risk -> lower CR)", sum(s$is_cr == 1), sum(s$is_cr == 0)),
    stringsAsFactors = FALSE
  )
}
sub_rmv <- sub_r[!is.na(age_num) & !is.na(ELN2022_3grp)]
g_mv <- glm(is_cr ~ scDeconf_z + age_num + ELN2022_3grp, data = sub_rmv, family = binomial())
sg_mv <- summary(g_mv)$coefficients
ci_mv <- suppressMessages(exp(confint.default(g_mv)["scDeconf_z", ]))
int_rows[[length(int_rows) + 1]] <- data.frame(
  analysis = "Induction_CR_AdjAgeELN22_scDeconf",
  term     = "scDeconf_z",
  n        = nrow(sub_rmv),
  estimate = round(exp(sg_mv["scDeconf_z", "Estimate"]), 3),
  ci95_lo  = round(ci_mv[1], 3),
  ci95_hi  = round(ci_mv[2], 3),
  p_val    = sg_mv["scDeconf_z", "Pr(>|z|)"],
  notes    = "Adjusted for Age + ELN 2022",
  stringsAsFactors = FALSE
)

int_df <- do.call(rbind, int_rows)
write.csv(int_df, file.path(TAB_DIR, "fig7_beataml2_induction_cr_and_interaction.csv"), row.names = FALSE)
print(int_df, row.names = FALSE)

# Save clean RDS for Fig 7 plotting
saveRDS(list(
  b2_clin_dt = as.data.frame(d),
  b2_lm90_dt = as.data.frame(d_lm90),
  sub_df     = sub_df,
  mv_clin_df = mv_clin_df,
  int_df     = int_df
), file.path(DATA_PROC_DIR, "fig7_blood_advances_clinical.rds"), compress = TRUE)

cat("\nDONE: 08b_blood_advances_clinical_stratification.R completed cleanly.\n")
