# Single-Cell Deconstruction of Bulk Gene Co-Expression Networks in AML (`AML-scWGCNA-Deconfounding`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25172873.svg)](https://doi.org/10.5281/zenodo.25172873)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A scalable, reproducible computational auditing and benchmarking framework that deconstructs bulk weighted gene co-expression network analysis (WGCNA) modules at single-cell resolution—separating **malignant cell-intrinsic genetic reprogramming** from **differentiation/cell-cycle coupling**, **non-malignant microenvironment confounding**, and **chromosomal cis-dosage or platform-specific artifacts**.

Demonstrated by systematically auditing 36 archived BeatAML bulk WGCNA modules, 973 intramodular hubs, the untruncated 352-gene *TP53* composite, and a published 6-gene risk model (Guo et al., *J Transl Med* 2021) across:
- **14 AML scRNA-seq cohorts** (**1,096,229 total cells**; **1,046,763 QC-pass**; **723,795 malignant**; **201 genotyped samples from 188 unique patients**, covering 84.2% of adult samples in the Zeng et al. *BoneMarrowMap* atlas),
- **6 independent bulk AML survival cohorts** (**1,316 patients**, including BeatAML-1.0-free GEO meta-analyses `META_4_GEO_ONLY` [*n* = 776] and `META_3_GEO_EXCL_12417` [*n* = 697]),
- **BeatAML 2.0 Waves 1–4** (**591 unique patients**, including **179 temporally prospective Waves 3–4 patients**), and
- **Deduplicated BeatAML 2.0 *ex vivo* drug screens** (**479 unique patients**, multivariable-adjusted for `Monocyte-like` abundance and WES *RAS*-pathway mutations).

---

## Framework Architecture

```text
Bulk WGCNA Modules & Hubs (36 modules, 973 hubs, 6-gene model)
          │
          ▼  [Per-Cohort Streaming Engine: 1.1M cells on 64 GB RAM]
  ┌───────┴─────────────────────────────────────────────────────────────────┐
  │ 1. Cellular Attribution (24 BoneMarrowMap states) + Adjusted-R² Decomp. │
  │ 2. Three-Model Genetic Deconfounding (Unified-SD Bulk → Malig → LMM)    │
  │    + Adult-Only, Exclude-MPAL (n=170), Pure-AML (n=165) & LOCO Checks   │
  │ 3. Cohort-Centered 200-Perm 3-Tier Preservation (All → Malig → Pure LSC)│
  │ 4. Same-State Intra-Patient Clonal Contrasts & Cis-vs-Trans Dosage      │
  │ 5. Batch-Free De Novo LSC WGCNA (R²_cohort = 0.00) + Chr Cis-Audit      │
  │    + 501 AML-Expressed CollecTRI Master TFs & PROGENy Pathways          │
  │ 6. Matched Single-Cell Hub Filtering Ablation (2,000-Rep Bootstrap ΔC)  │
  │    + BeatAML 2.0 ELN 2022/2024 Therapy Stratification, Allo-SCT,        │
  │      Multivariable LRT & Mono/RAS-Adjusted Drug Sensitivity             │
  └─────────────────────────────────────────────────────────────────────────┘
```

---

## Quick Start: Reproduce All 13 Figures & Tables S1–S11 (< 60 Seconds)

All precomputed statistical source tables (`results/tables/*.csv`) and lightweight Kaplan–Meier objects (`data/processed/fig6_survival_objects.rds`, `data/processed/fig7_blood_advances_clinical.rds`) are included so reviewers and users can reproduce every publication figure and Excel supplementary table offline with zero external downloads:

```bash
git clone https://github.com/shuragc/AML-scWGCNA-Deconfounding.git
cd AML-scWGCNA-Deconfounding
Rscript run_reproduce_figures.R
```

This single command regenerates:
- **Main Figures (`results/figures/`):** `Fig1`–`Fig7` + `Visual_Abstract_Blood_Advances` (vector `.pdf` + 300-dpi `.png`)
- **Supplementary Figures (`results/figures/supplementary/`):** `FigS1`–`FigS5` (vector `.pdf` + 300-dpi `.png`)
- **Supplementary Workbooks (`results/tables/`):** `Supplementary_Tables_S1_to_S10.xlsx` (11 sheets) and `Supplementary_Tables_S1_to_S11_Blood_Advances.xlsx` (12 sheets, adding `S11_BeatAML2_Therapy_ELN22_24`)

Optional Word Supplementary Information generation (requires Python 3 + `python-docx`):
```bash
python scripts/12_build_supplementary_docx.py
```

---

## Full End-to-End Pipeline Reproduction (From Raw Public Data)

1. **Install dependencies:**
   ```bash
   Rscript scripts/00_setup_env.R --install
   ```
   Tested on **R 4.6.2 (x86_64, 64 GB RAM, 16–24 logical cores)**; exact package versions are archived in [`session_info.txt`](session_info.txt).

2. **Configure external dataset paths:**
   Download public datasets listed in [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md), then copy `.Renviron.example` to `.Renviron` and set the dataset paths (or place them under `data/external/`).

3. **Run the modular analysis pipeline sequentially:**

| Step | Script | Purpose | Main Outputs |
| :---: | :--- | :--- | :--- |
| 0 | `scripts/00_setup_env.R` | Audit/install CRAN, Bioconductor & GitHub packages | Environment check |
| 1 | `scripts/01_extract_clean_modules.R`<br>`scripts/01b_bulk_benchmark_eln2022_drug.R`<br>`scripts/01c_update_symbol_aliases.R` | Extract 2021 BeatAML/TCGA WGCNA modules, bridge ELN2022/13-state abundances & harmonize 2,621 legacy HGNC symbols | `data/bulk_modules/*`, `bulk_benchmark_*.csv` |
| 2 | `scripts/02_fetch_zenodo_manifest.R`<br>`scripts/02_audit_cohorts.R`<br>`scripts/02b`–`02g_*.R` | Audit Zenodo 18528442 integrity, harmonize Table S7 genotypes & losslessly rebuild truncated `vanGalen_2019` RDS from GEO GSE116256 | `data/metadata/*`, `zeng_*.csv` |
| 3 | `scripts/03_stream_process.R` | Per-cohort streaming engine: chunked `UCell` scoring, multi-level sparse pseudobulks & dual `hdWGCNA` metacells | `data/processed/{ucell_scores,pseudobulk,metacells}/`, `results/logs/stream_process_summary.csv` |
| 4 | `scripts/04_deconfound_lmm.R` | 24-state attribution, Adjusted-*R*² variance decomposition, unified four-class taxonomy & unified-SD 3-model genetic deconfounding | `fig2a_*.csv`, `fig2b_*.csv`, `fig2c_*.csv` |
| 5 | `scripts/05_preservation.R` | Cohort-centered 200-permutation 3-tier `WGCNA::modulePreservation` (`All-Cell` → `Malignant` → `Primitive LSC`) + `gold` calibration | `fig3_module_preservation_3tier.csv` |
| 6 | `scripts/06_clonal_tf_and_drug.R` | Pan-cohort intra-patient clonal tests, matched-HSPC *TP53* evolution LMM, batch-free de novo LSC WGCNA (`R²_cohort = 0.00`), true max Jaccard & chromosomal cis-audit (`LSC_salmon` chr7/5q decomposition) | `fig4a_*.csv`, `fig4c_RodriguezMeira_*.csv`, `fig5a_*.csv`, `fig6a/b_*.csv` |
| 7 | `scripts/06b_tf_progeny_and_cis_trans.R` | Same-cell-state matched clonal contrasts, `Wang_2024` strict intra-patient paired aneuploid tests (`n = 17`), cis-vs-trans dosage, 501 AML-expressed CollecTRI TFs & PROGENy pathways | `fig4b_*.csv`, `fig4c_*.csv`, `fig5b_*.csv` |
| 8 | `scripts/06c_fig6_survival_and_refinement.R` | 973-hub single-cell audit, Matched-7 MRD audit, 4-arm TCGA Elastic-Net ablation controls, 6-cohort + BeatAML-1.0-free GEO meta-analyses & 2,000-rep paired bootstrap ΔC | `fig6b/c/d_*.csv`, `data/processed/fig6_survival_objects.rds` |
| 9 | `scripts/08_reviewer_proofing_and_beataml2.R`<br>`scripts/08b_blood_advances_clinical_stratification.R` | Adult-only, Exclude-MPAL (`n = 170`), Pure-AML (`n = 165`) & LOCO sensitivity; MSigDB v2025.1 ORA; BeatAML 2.0 survival, PH/LRT, Mono/RAS-adjusted drug AUC, reconstructed **ELN 2022 & ELN 2024 Lower-Intensity** multivariable Cox, lower-intensity HMA / HMA+Ven / older-adult / Allo-SCT 90-day landmark & induction CR/CRi benchmarking | `figS1_*.csv`, `figS3_*.csv`, `figS4_*.csv`, `figS5_*.csv`, `fig7_beataml2_*.csv`, `data/processed/fig7_blood_advances_clinical.rds` |
| 10 | `scripts/07a_plot_figs1_2_4_5.R`<br>`scripts/07b_plot_figs3_6.R`<br>`scripts/07c_plot_fig7_and_visual_abstract.R`<br>`scripts/09_plot_supplementary_figs.R`<br>`scripts/10_export_supplementary_tables_xlsx.R`<br>`scripts/10b_export_blood_advances_supp_tables.R` | Generate all 7 Main Figures (`Fig. 1–7`), Visual Abstract, 5 Supplementary Figures (`Fig. S1–S5`) & formatted Excel workbooks (`Supplementary_Tables_S1_to_S10.xlsx`, `Supplementary_Tables_S1_to_S11_Blood_Advances.xlsx`) | `results/figures/*`, `Supplementary_Tables_S1_to_S10.xlsx`, `Supplementary_Tables_S1_to_S11_Blood_Advances.xlsx` |

---

## Repository Layout

```text
AML-scWGCNA-Deconfounding/
├── README.md
├── DATA_AVAILABILITY.md
├── LICENSE
├── CITATION.cff
├── .Renviron.example
├── .gitignore
├── session_info.txt
├── run_reproduce_figures.R
├── data/
│   ├── bulk_modules/          # Archived 2021 BeatAML/TCGA module & hub tables (HGNC-harmonized)
│   ├── metadata/              # Harmonized Zeng Table S7 genomics & reference weights
│   └── processed/             # Lightweight KM survival objects (fig6_survival_objects.rds, fig7_blood_advances_clinical.rds)
├── results/
│   ├── logs/                  # 14-cohort streaming QC & timing summary
│   ├── tables/                # All 62 statistical source CSVs + Supplementary_Tables_S1_to_S10.xlsx & S1_to_S11_Blood_Advances.xlsx
│   └── figures/               # Output directory populated by run_reproduce_figures.R
└── scripts/                   # Portable, zero-hardcoded-path R & Python pipeline scripts
```

---

## Reproducibility Notes & Random Seeds

- Fixed random seed (`2026`) is used across `WGCNA::modulePreservation` (200 permutations), TCGA 50×10-fold CV Elastic-Net ablation training, and 2,000-replicate cohort-stratified paired patient-level bootstrap ΔC resampling.
- `scripts/config.R` contains **zero** workstation-specific paths; all external directories are resolved relative to the repository root or via `.Renviron`.

## Citation & Archival Release

- **GitHub Release v1.1.0 (Complete Codebase + Blood Advances ELN 2022/2024 Upgrade):** [https://github.com/shuragc/AML-scWGCNA-Deconfounding/releases/tag/v1.1.0](https://github.com/shuragc/AML-scWGCNA-Deconfounding/releases/tag/v1.1.0)
- **Zenodo v1.1.0 Permanent Archive DOI:** [https://doi.org/10.5281/zenodo.25172873](https://doi.org/10.5281/zenodo.25172873)
- **Zenodo Concept DOI (resolves to latest version):** [https://doi.org/10.5281/zenodo.25037621](https://doi.org/10.5281/zenodo.25037621)

## License

This codebase is released under the **MIT License** (see [`LICENSE`](LICENSE)). Underlying public datasets remain governed by their respective original data-access terms and citations (see [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md)).
