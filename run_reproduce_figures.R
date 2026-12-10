# ==============================================================================
# run_reproduce_figures.R
# One-command offline reproduction of all 7 main figures (Fig. 1-7), the ASH
# Blood Advances Visual Abstract, 5 supplementary figures (Fig. S1-S5), and
# Supplementary Tables S1-S10 & S1-S11 (.xlsx) directly from the precomputed
# source tables in results/tables/.
#
# Usage (from repository root):
#   Rscript run_reproduce_figures.R
# ==============================================================================

t0 <- proc.time()
cat("======================================================================\n")
cat("Reproducing All Publication Figures (Fig 1-7, VA, S1-S5) & Tables S1-S11\n")
cat("======================================================================\n")

source(if (file.exists("scripts/config.R")) "scripts/config.R" else "config.R")
init_project_dirs(include_raw = FALSE)

steps <- c(
  "scripts/07a_plot_figs1_2_4_5.R",
  "scripts/07b_plot_figs3_6.R",
  "scripts/07c_plot_fig7_and_visual_abstract.R",
  "scripts/09_plot_supplementary_figs.R",
  "scripts/10_export_supplementary_tables_xlsx.R",
  "scripts/10b_export_blood_advances_supp_tables.R"
)

for (sp in steps) {
  cat(sprintf("\n>>> Running %s ...\n", sp))
  sys.source(sp, envir = new.env(parent = globalenv()))
}

elapsed <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("\n======================================================================\n"))
cat(sprintf("ALL 13 FIGURES & SUPPLEMENTARY WORKBOOKS REPRODUCED IN %.1f sec\n", elapsed))
cat(sprintf("  Main Figures : %s\n", FIG_DIR))
cat(sprintf("  Supp Figures : %s\n", file.path(FIG_DIR, "supplementary")))
cat(sprintf("  Supp Tables  : %s\n", file.path(TAB_DIR, "Supplementary_Tables_S1_to_S11_Blood_Advances.xlsx")))
cat("======================================================================\n")
