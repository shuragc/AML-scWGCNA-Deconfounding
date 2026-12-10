# Data Availability & Public Dataset Preparation Guide

All analyses in this study exclusively re-analyze de-identified, publicly available single-cell RNA-seq, bulk RNA-seq, clinical microarray, whole-exome sequencing (WES), and *ex vivo* drug-sensitivity datasets.

> **Note for Reviewers & Quick-Start Users:** You do **not** need to download raw single-cell `.rds` files to verify or regenerate all 13 publication figures (`Fig. 1–7`, `Visual_Abstract_Blood_Advances`, `Fig. S1–S5`) and Supplementary Tables (`Supplementary_Tables_S1_to_S10.xlsx` and `Supplementary_Tables_S1_to_S11_Blood_Advances.xlsx`). All 62 harmonized summary tables (`results/tables/*.csv`) and the lightweight Kaplan–Meier survival objects (`data/processed/fig6_survival_objects.rds`, 148 KB; `data/processed/fig7_blood_advances_clinical.rds`, 301 KB) are included directly in this repository; simply run `Rscript run_reproduce_figures.R`.

---

## 1. Public Datasets Required for Full End-to-End Pipeline Reproduction

| Resource | Accession / Repository | Target Folder (Default under `data/external/`) | Scripts Using Resource |
| :--- | :--- | :--- | :--- |
| **Zeng et al. *BoneMarrowMap* AML scRNA-seq Atlas** (*Blood Cancer Discovery*, 2025) | Zenodo: [10.5281/zenodo.18528442](https://doi.org/10.5281/zenodo.18528442)<br>GitHub: [andygxzeng/AMLHierarchies](https://github.com/andygxzeng/AMLHierarchies) | `Zeng_2025_AML_21cohorts/rds/` (14 cohort `.rds` files)<br>`Zeng_2025_AML_21cohorts/metadata/` (Table S7 `.xlsx`, column descriptions, `vanGalen_2019` metadata) | `02*`, `03_stream_process.R` |
| **van Galen et al. Raw UMI Counts** (*Cell*, 2019; for lossless reconstruction of truncated `vanGalen_2019` RDS) | NCBI GEO: [GSE116256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116256) (`*.dem.txt.gz`) | `GSE116256/` | `02e`, `02f`, `02g_rebuild_vangalen2019.R` |
| **BeatAML 1.0 Bulk WGCNA Reference & 6-Cohort Survival Archive** (Guo et al., *J Transl Med*, 2021) | Original BeatAML 1.0 ([Nature 2018](https://doi.org/10.1038/s41586-018-0623-z)), TCGA-LAML ([GDC Portal](https://portal.gdc.cancer.gov/)), GEO [GSE12417](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12417), [GSE37642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37642), [GSE6891](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6891), [GSE71014](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71014) | `Guo2021_archive/` (`01_BeatAML/*.RData`, `03_COX_km/*.RData`)<br>*(Note: harmonized 36-module definitions, 973 hubs, `TP53_hub352`, and 6-gene model CSVs are already included in `data/bulk_modules/`.)* | `01_extract_clean_modules.R`, `06c_fig6_survival_and_refinement.R` |
| **BeatAML 2.0 Waves 1–4 Expression, Clinical, WES & Drug AUC** (Bottomly et al., *Cancer Cell*, 2022) | [https://biodev.github.io/BeatAML2/](https://biodev.github.io/BeatAML2/) | `BeatAML2/` (`BeatAML_normalized_expression.txt`, `BeatAML_clinical.xlsx`, `beataml_probit_curve_fits_v4_dbgap.txt`, `beataml2_manuscript_vg_cts.xlsx`, `beataml_wes_wv1to4_mutations_dbgap.txt`) | `08_reviewer_proofing_and_beataml2.R`, `08b_blood_advances_clinical_stratification.R` |
| **CollecTRI Human Regulon Network** | Fetched automatically via `decoupleR::get_collectri()` / OmniPath | Cached automatically to `data/metadata/collectri_human_net.rds` | `06_clonal_tf_and_drug.R`, `06b_tf_progeny_and_cis_trans.R` |
| **PROGENy Top-500 Pathway Weights** | [OmniPath / decoupleR](https://saezlab.github.io/decoupleR/) (`PROGENy_top500_weights.csv`) | `PROGENy/PROGENy_top500_weights.csv` (falls back automatically to `decoupleR::get_progeny()` if absent locally) | `06b_tf_progeny_and_cis_trans.R` |
| **MSigDB v2025.1.Hs Gene Sets** | [GSEA / MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/) (`h.all.v2025.1.Hs.symbols.gmt`, `c2.cp.reactome.v2025.1.Hs.symbols.gmt`) | `MSigDB_2025.1.Hs/` | `08_reviewer_proofing_and_beataml2.R` |

---

## 2. Included 14 Single-Cell AML Cohorts (1,096,229 Cells; 1,046,763 QC-Pass)

1. `Lasry_2022` (210,057 cells; 20 adult + 22 pediatric patients)
2. `Zeng_2025` (131,630 cells)
3. `Abbas_2021` (126,330 cells)
4. `Naldini_2023` (107,243 cells)
5. `Ennis_2023` (95,958 cells)
6. `Petti_2019` (94,638 cells)
7. `BeneytoCalabuig_2023` (88,602 cells; CloneTracer)
8. `Mumme_2023_AML` (87,960 cells)
9. `Wang_2024` (55,711 cells; CNV aneuploid/diploid)
10. `Mumme_2023_MPAL` (27,339 cells; excluded in Exclude-MPAL & Pure-AML sensitivity sets)
11. `vanGalen_2019` (21,210 cells; losslessly rebuilt from GEO GSE116256 + *BoneMarrowMap* metadata)
12. `RodriguezMeira_2023` (18,577 cells; multistep *TP53* clonal evolution)
13. `Kuusanmaki_2023` (15,543 cells)
14. `Bailur_2020` (15,431 cells)

---

## 3. Customizing Local Directory Layouts

If your local storage uses a different directory structure, copy `.Renviron.example` to `.Renviron` in the repository root and set the corresponding environment variables (`AML_SC_ZENG_RDS_DIR`, `AML_SC_BEATAML2_DIR`, `AML_SC_MSIGDB_DIR`, etc.). `scripts/config.R` resolves every path dynamically without editing any analysis script.
