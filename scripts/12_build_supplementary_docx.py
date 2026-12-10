"""
12_build_supplementary_docx.py
Builds manuscript/Supplementary_Information_Figs_S1_to_S5.docx with
Supplementary Table Index and all 5 high-resolution Path A Supplementary Figures + Legends.
"""
import os
import shutil
import tempfile
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls

PROJ_DIR  = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUPP_FDIR = os.path.join(PROJ_DIR, "results", "figures", "supplementary")
DOCX_OUT  = os.path.join(PROJ_DIR, "manuscript", "Supplementary_Information_Figs_S1_to_S5.docx")

def add_page_number(section):
    p = section.footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run()
    for xml in [
        r'<w:fldChar %s w:fldCharType="begin"/>' % nsdecls('w'),
        r'<w:instrText %s xml:space="preserve"> PAGE </w:instrText>' % nsdecls('w'),
        r'<w:fldChar %s w:fldCharType="separate"/>' % nsdecls('w'),
        r'<w:fldChar %s w:fldCharType="end"/>' % nsdecls('w'),
    ]:
        r._r.append(parse_xml(xml))

doc = Document()
for sec in doc.sections:
    sec.top_margin = Inches(0.85)
    sec.bottom_margin = Inches(0.85)
    sec.left_margin = Inches(0.9)
    sec.right_margin = Inches(0.9)
    add_page_number(sec)

p_t = doc.add_paragraph()
r = p_t.add_run("Supplementary Information")
r.bold = True; r.font.name = "Arial"; r.font.size = Pt(16); r.font.color.rgb = RGBColor(0x11, 0x18, 0x27)

p_s = doc.add_paragraph()
r2 = p_s.add_run("Single-cell deconstruction of bulk gene co-expression networks separates cell-intrinsic, differentiation-mediated, and microenvironmental programs in acute myeloid leukemia")
r2.italic = True; r2.font.name = "Times New Roman"; r2.font.size = Pt(12)

p_idx = doc.add_paragraph()
r3 = p_idx.add_run("Contents: Supplementary Figures S1–S5 (this document) and Supplementary Tables S1–S10 (provided separately in Supplementary_Tables_S1_to_S10.xlsx).")
r3.font.name = "Times New Roman"; r3.font.size = Pt(10.5)

supp_figs = [
    ("Supplementary Figure S1", "FigS1_adult_loco_and_eln2022.png",
     "Adult-only, exclude-MPAL/pure-AML, and leave-one-cohort-out (LOCO) robustness plus BeatAML ELN2022 benchmark. (A) Three-model deconfounding (Simulated Bulk -> Purified Malignant -> Cell-State-Adjusted LMM; unified Model 1 patient-level SD scale) restricted exclusively to adult diagnosis AML patients (132 unique adult patients) confirms amplification of NPM1->lightyellow (+1.52 SD, P=2.68e-11), persistence of NPM1->saddlebrown (-0.74 SD, P=2.25e-5), RUNX1->saddlebrown (+0.65 SD, nominal P=0.024), Complex->darkmagenta (+1.08 SD, P=4.95e-5), and del(17p)/TP53->TP53_hub352_composite (0% zero inflation; +0.61/+0.47 SD, P=0.0095/0.0020), alongside collapse of del(5q)->lightcyan, TP53->grey60, and Complex->darkgreen. (B) Exclude-MPAL (n=170) and strict Pure-AML (n=165, excluding 8 MPAL, 3 AEL, and 2 AMKL) sensitivity comparison showing invariance of all cell-state LMM betas relative to Full Diagnosis (n=178). (C) Leave-one-cohort-out LMM beta distribution across all 13 diagnosis cohorts confirming zero single-study distortion (100% LOCO P<0.05 for NPM1->lightyellow, NPM1->saddlebrown, Complex->darkmagenta, and TP53->TP53_hub352_composite; 92.3% for del(17p); 84.6% for RUNX1->saddlebrown). (D) Bulk BeatAML (n=421) module eigengene correlations with ELN2022 AML-MR, NPM1, RUNX1, and TP53."),
    ("Supplementary Figure S2", "FigS2_markers_aneuploidy_cis_loci.png",
     "Pan-cohort marker gene expression, strict intra-patient paired Wang 2024 aneuploid versus diploid contrast, and chromosomal arm localization. (A) Single-cell dotplot of canonical module marker genes (HOXA9, HOXA7, MEIS1, FAM30A, CD74, CIITA, HLA-DRA, CDK1, BIRC5) across 10 malignant states and 5 non-malignant lymphoid states (1.05M QC-pass cells). (B) Strict intra-patient paired Wilcoxon comparison of CNV-genotyped aneuploid versus co-resident diploid cells within the same patients in Wang 2024 (n=17 paired patients), confirming depletion of microenvironmental pink (0.52x, P=0.0056, FDR=0.030) and grey60 (0.54x, P=0.027) and erythroid lightcyan (0.68x, P=0.013), nominal saddlebrown elevation (1.26x, P=0.045), and non-significant changes for black (1.21x, P=0.678) and darkmagenta (1.07x, P=0.190), indicating that darkmagenta ISG induction is specific to complex karyotype/chromosomal instability rather than generic single-event aneuploidy. (C) Percentage of module genes residing on a single chromosome arm across the top 14 localized bulk modules; only yellowgreen (100% chr5q31), white (73.5% chr6p22), sienna3 (48.0% chrYq arm / 72.0% whole chrY), and saddlebrown (32.8% chr6p21 HLA-D) exceed 30%."),
    ("Supplementary Figure S3", "FigS3_denovo_LSC_enrichment_and_traits.png",
     "Functional pathway enrichment, driver landscape, and chromosomal cis-concentration audit of batch-free de novo primitive LSC modules. (A) MSigDB v2025.1 Hallmark and Reactome hypergeometric over-representation (all FDR < 0.05) across key de novo LSC modules constructed from 6,237 within-cohort centered pure HSC MPP + LMPP metacells (max R²_cohort = 0.0000, median R²_patient = 0.852), mapping NPM1-associated LSC_pink and LSC_red to TNF-alpha/NF-kB and Hypoxia/Inflammatory Response, LSC_cyan to anterior HOX activation, and LSC_midnightblue to IFN-gamma/alpha response. (B) Full 15-module batch-free de novo LSC eigengene association heatmap across 11 AML genetic and cytogenetic drivers (*FDR<0.05, **<0.01, ***<0.001; dot indicates nominal P<0.01; standardized SD betas), highlighting trans adverse-AML LSC_magenta (UP in TP53, Complex, del(7q), del(5q); DOWN in NPM1) and chr7-cis LSC_salmon. (C1) Single-chromosome concentration across all 15 de novo LSC modules proving that only LSC_salmon is cis-localized (46/55 = 83.6% chr7: 28 chr7q + 18 chr7p), whereas all other 14 modules are genome-wide trans (<=19%). (C2) Cohort-adjusted del(7q) PC1 regression across LSC_salmon gene subsets showing that OXPHOS enrichment vanishes completely once the 46 chr7 and 2 co-deleted chr5q genes are removed (0 OXPHOS terms remaining)."),
    ("Supplementary Figure S4", "FigS4_scdeconf11_and_longitudinal.png",
     "Single-cell verification of all 11 scDeconf-AML genes and exploratory longitudinal Diagnosis -> MRD -> Relapse audit. (A) Pan-cohort log2(CPM+1) heatmap across 24 BoneMarrowMap states comparing all 11 scDeconf-AML genes (above red dashed line; uniformly malignant-expressed) against the four dropped original 6-gene transcripts (below; exposing LOC105371592 dropout and NFKB2 microenvironmental bias). (B1) Paired Diagnosis -> Relapse trajectories (n=13 paired patients) showing nominal doubling of mitotic black at relapse (1.96x, Wilcoxon P=0.033, BH FDR=0.48) with stable lightyellow (0.99x) and cyan (1.18x). (B2) Exploratory matched-patient MRD audit contrasting Broad Myeloid-Lineage annotation across all 31 paired MRD patients, Broad annotation restricted to the exact same 7 clonally genotyped patients (Broad Matched Same-7), and Strict Clonal-Genotyped malignant cells (Same-7): lightyellow attenuates sharply in strictly genotyped residual blasts (0.43x->0.84x), while pink and lightcyan retain large fold-ratios with wide small-sample variance (n=7)."),
    ("Supplementary Figure S5", "FigS5_external_KMs_and_beataml2_prospective.png",
     "External Kaplan-Meier validations with number-at-risk tables, prospective BeatAML 2.0 multivariable/LRT and paired bootstrap benchmarking, and confounder-adjusted ex-vivo drug vulnerability. (A1-A4) Unbiased median-split Kaplan-Meier overall survival curves with aligned number-at-risk tables for locked 11-gene Elastic-Net scDeconf-AML in TCGA training (n=135) and external validation cohorts GSE37642 (n=136), GSE71014 (n=104), and GSE12417 (n=79). (B) Multivariable Cox forest plot in BeatAML 2.0 full unique cohort (n=437) and prospective held-out Waves 3-4 (n=152), demonstrating that scDeconf-AML independently improves survival prediction beyond Age + ELN (full BeatAML 2.0 delta C=+0.0074, LRT P=0.020; Waves 3-4 delta C=+0.0212, LRT P=0.011, PH zph P=0.27; 2,000-replicate paired bootstrap delta C vs Rejected-Confounded-EN +0.070 [P=0.0035] and vs Original 6-Gene +0.050 [P=0.043]) and dominates Unfiltered-Bulk973-EN (P=0.333), Original 6-Gene (P=0.958), and LSC17 (P=0.407). (C) Multivariable confounder decomposition of deduplicated patient-level BeatAML 2.0 drug AUC (n=223-372 complete patients with both van Galen Monocyte-like score and WES RAS-pathway mutation calls): MEK1/2 inhibitors (selumetinib adj P=1.26e-4, trametinib adj P=9.23e-5, CI-1040 adj P=5.58e-3), linifanib (adj P=1.73e-5), and bortezomib (adj P=7.72e-5) retain 58-90% independent sensitivity after adjusting for Monocyte-like differentiation and RAS mutations, whereas venetoclax resistance (83.3% explained, adj P=0.392) and panobinostat sensitivity (98.1% explained, adj P=0.953) are predominantly mediated by monocytic/RAS confounding.")
]

for title, fname, legend in supp_figs:
    doc.add_page_break()
    ph = doc.add_paragraph()
    rh = ph.add_run(title)
    rh.bold = True; rh.font.name = "Arial"; rh.font.size = Pt(12); rh.font.color.rgb = RGBColor(0x1E, 0x3A, 0x5F)
    pi = doc.add_paragraph()
    pi.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pi.add_run().add_picture(os.path.join(SUPP_FDIR, fname), width=Inches(6.5))
    pl = doc.add_paragraph()
    pl.paragraph_format.line_spacing = 1.25
    rl = pl.add_run(legend)
    rl.font.name = "Times New Roman"; rl.font.size = Pt(9.5)

os.makedirs(os.path.dirname(DOCX_OUT), exist_ok=True)
with tempfile.NamedTemporaryFile(suffix=".docx", delete=False) as tf:
    tmp_path = tf.name
doc.save(tmp_path)
shutil.copyfile(tmp_path, DOCX_OUT)
os.remove(tmp_path)
print(f"Saved Supplementary Information Word doc -> {DOCX_OUT} ({os.path.getsize(DOCX_OUT)/1024/1024:.2f} MB)")
