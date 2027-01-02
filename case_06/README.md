# Molecular adaptation to neoadjuvant immunotherapy in triple-negative breast cancer

**Independent Audit Brief · `CASE_06`** — **Verdict: Fragile / Substantially Overstated**

*Immune-pathway signals hold across external cohorts, but single-gene survival hits fail false-positive control and supporting-tissue shifts depend on tissue composition.*

- **Paper:** Denkert et al., Cell Reports Medicine (2024)
- **DOI:** [10.1016/j.xcrm.2024.101825](https://doi.org/10.1016/j.xcrm.2024.101825)
- **Full Text:** [PMC11604547](https://pmc.ncbi.nlm.nih.gov/articles/PMC11604547/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Single-gene survival** | `0/2,543 & 0/2,523` | 0 of 2,543 genes cleared false-positive control for drug-arm survival (best adjusted score 0.475) and 0 of 2,523 for drug-vs-placebo differences (0.297). |
| **Panel-wide shift** | `76% below 1.0` | 1,932 of 2,535 valid drug-arm genes had survival risk ratios below 1.0 (median 0.71 vs. 1.13 across 2,537 placebo genes), ahead of growth genes (0.80). |
| **Immune pathway** | `11/15 vs 2/15 rate` | Complete responses were 11/15 (73.3%) vs. 2/15 (13.3%) in one external group; separately, immune scores tracked survival in 326 people (91 deaths). |

> [!WARNING]
> **What did we find?**
>
> The study's broad immune-pathway biology held up across two separate external cohorts—complete-response groupings (11/15 vs. 2/15) in one cohort and immune-score survival (91 deaths among 326 people) in another—and the authors transparently noted exploratory unadjusted testing in their limitations. However, individual-gene survival claims do not survive standard false-positive adjustment across thousands of tests (0 of 2,543 genes for drug-arm survival and 0 of 2,523 for whether a gene's effect differed between drug and placebo), three-quarters of valid genes (1,932 of 2,535) shifted toward lower relapse risk (survival risk ratios below 1.0; median 0.71 vs. 1.13 across 2,537 placebo genes)—putting growth-related (proliferation) genes behind the panel median (0.80 vs. 0.71)—and supporting-tissue (stromal) changes faded after adjusting for a tumor-versus-supporting-tissue composition proxy.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the multiplicity checks, panel-baseline tests, and external cohorts.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Triple-negative breast cancer is an aggressive form of breast cancer that is increasingly treated with chemotherapy plus immunotherapy (such as durvalumab) before surgery to shrink the tumor. Doctors measure success both by **complete tumor disappearance at surgery** (a *complete response*) and by **long-term survival without distant relapse**.

In the GeparNuevo clinical trial, patients were randomly assigned to receive chemotherapy plus either durvalumab or a placebo. Researchers analyzed tumor gene activity to identify three biological themes—**immune activity**, **cell growth speed** (often called *proliferation*), and **supporting connective tissue** around the tumor (often called *stromal* tissue)—that might predict who responds best to immunotherapy.

Because GeparNuevo is a randomized trial with a placebo control arm, it is designed to look for **treatment-predictive** markers (who benefits specifically from adding immunotherapy), not just **prognostic** markers (who does better overall).

### What was measured and how

Due to clinical-trial legal restrictions, individual patient records from the 148-patient GeparNuevo trial could not be publicly released. Instead, our audit examined:

- **The official 2,549-gene GeparNuevo trial summary table**, containing per-gene response, survival, and before-versus-after treatment changes across both arms. (Our deterministic script recalculates gene-level counts and false-positive adjustments directly from this table; it does **not** rerun the paper's pathway-level gene-set enrichment analysis, or GSEA.)
- **Three external patient-level validation studies:** **55 patients** treated with pre-surgery immunotherapy (MEDI4736), **482 patients** treated with chemotherapy alone (BrighTNess), and **326 patients** (with **91 survival events**) followed for overall survival without immunotherapy (SCAN-B).

We also credit the authors' *Limitations* section for openly noting that many single-gene results were exploratory and unadjusted.

### Key concepts and numbers, explained

A few everyday definitions explain why broad immune signals held up while individual-gene and supporting-tissue claims were fragile:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Complete response at surgery** | No invasive cancer cells left in the breast or lymph nodes when the tumor is surgically removed after pre-surgery drug therapy. |
| **Relative event rate (hazard ratio)** | Compares how quickly relapse or death occurs per step up in a gene's activity: 1.0 means no link, below 1.0 means slower relapse (better outlook), and above 1.0 means faster relapse. |
| **0–1 pairwise ranking score (AUC)** | Measures how often a score ranks a responding patient above a non-responder on a 0 to 1 scale: 0.50 is chance (a coin flip), 1.00 is perfect separation, and values below 0.50 are possible (meaning the ranking leans in the opposite direction). |
| **High/low subgroup groupings (quadrants)** | Splitting patients into four boxes (high or low on two biological scores at once) to compare complete-response fractions—for example, high immune / low supporting tissue (11/15) vs. low immune / high supporting tissue (2/15). |
| **Multiple-testing control** | When you test 2,543 genes at once, roughly 127 genes look significant by luck at a 5% cutoff. False-discovery control filters out those random coincidences across each separate test family. |
| **Panel-wide median shift** | If 76.2% of valid drug-arm genes (1,932/2,535) already sit below relative event rate 1.0 (panel median 0.71 vs. 1.13 across 2,537 valid placebo genes), then a gene group with median 0.80 is weaker than a typical gene on the panel—even though 0.80 is below 1.0. |
| **Tissue-composition proxy** | A biopsy mixes cancer cells with surrounding supporting (stromal) tissue. As treatment kills cancer cells, the remaining sample holds a higher share of supporting tissue. A gene-level tissue-composition proxy estimates how much of the before-versus-after shift tracks that mix rather than true pathway activation. |

### What our audit found

We independently audited the 2,549-gene trial summary workbook and all three patient-level validation cohorts. Four findings stand out:

1. **Broad immune-pathway signals and external response groupings held up.** The exact trial nominal gene counts reproduced (while published GSEA pathway enrichment was kept distinct and not rerun). In the 55-patient external immunotherapy cohort (MEDI4736), the immune score achieved a **0.736** pairwise ranking score (on a 0 to 1 scale where 0.50 is chance). Patients with high immune and low supporting-tissue (stromal) scores achieved a **73.3% complete-response rate (11/15)** compared with **13.3% (2/15)** for low-immune / high-stromal patients, and **77.8% (14/18)** for high-immune / high-proliferation patients. In the 326-patient non-immunotherapy cohort (SCAN-B, **91 survival events**), the immune signature also strongly predicted better overall survival.
2. **Zero individual genes survived multiple-testing control for survival in either test family.** Although **181** genes crossed a raw 5% cutoff for distant-relapse-free survival in the durvalumab arm, **0 of 2,543** valid genes passed even a lenient 25% false-discovery threshold (lowest adjusted value 0.4745). Likewise, **180** genes crossed a raw 5% cutoff for the approximate drug-versus-placebo interaction, but **0 of 2,523** valid genes passed (lowest adjusted value 0.2972). The highlighted PD-L1 gene ranked #19 out of 2,543.
3. **Three-quarters of valid drug-arm genes leaned favorable.** In the durvalumab arm, **76.2% of valid genes (1,932 of 2,535)** had relative event rates (hazard ratios) below 1.0, with a panel **median of 0.71**—compared with a **median of 1.13** across **2,537 valid placebo genes**. Against that drug-arm panel median, growth-related (proliferation) genes actually had a weaker **median hazard ratio (0.80)** than the rest of the panel.
4. **Supporting-tissue (stromal) changes faded after tissue-composition proxy adjustment and depended on how two separate cohorts were modeled.** A gene-level tissue-composition proxy explained nearly a third (**31.5%**) of before-versus-after gene changes across arms; once that compositional proxy was removed, the supporting-tissue (stromal) shift disappeared. In the 55-patient external immunotherapy cohort, the inverse supporting-tissue pairwise ranking score was **0.615** (on a 0 to 1 scale, with uncertainty range 0.457–0.783 crossing 0.50 chance and values below 0.50 possible), and the supporting-tissue score was not statistically significant on its own (only after adjusting for immune and growth scores). Pooling the 55-patient immunotherapy cohort with the 482-patient chemotherapy cohort tests a non-randomized **cohort-by-stromal interaction** (comparing two different studies, not randomized treatment modification): that interaction was non-significant unadjusted and became significant only in a multivariable model.

> [!NOTE]
> **What should I take away?**
>
> The broad immune-pathway biology, external complete-response groupings (11/15 vs. 2/15, and 14/18), and non-immunotherapy survival (91 events among 326 patients) held up cleanly.
>
> However, individual-gene survival hits do not survive multiple-testing adjustment (0/2,543 for durvalumab survival and 0/2,523 for arm interaction), proliferation survival medians (0.80) sit behind the durvalumab panel median (0.71), and supporting-tissue (stromal) shifts are sensitive to tissue-composition proxy adjustment and non-randomized cohort modeling.
>
> Our verdict is **Fragile**. Pathway-level immune biology is solid, while single-gene and stromal claims remain exploratory.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Denkert et al.* (*Cell Reports Medicine*, 2024; PMC11604547), which investigates transcriptomic adaptation and immune, proliferation, and stromal signatures in the Phase II GeparNuevo randomized neoadjuvant durvalumab trial in triple-negative breast cancer (TNBC). *Scope disclosure:* due to GBG legal restrictions, GeparNuevo patient-level data (n = 148) are unstaged and audited via the official 2,549-gene trial summary workbook, whereas external validation cohorts MEDI4736 (N = 55), BrighTNess (N = 482), and non-IO SCAN-B (N = 326) audit patient-level RNA-seq. We credit the authors' *Limitations* section for transparently noting exploratory unadjusted p-values and cross-trial caveats.

### 1. Clinical and scientific question
Clinically, this study asks which baseline and on-treatment gene programs predict pathological complete response (pCR) and distant disease-free survival (DDFS) specifically under neoadjuvant durvalumab versus placebo, and whether supporting-tissue (stromal) and proliferation signatures add independent predictive value alongside immune infiltration.

### 2. What held up
- **Recalculated nominal gene counts and external immune-quadrant separation:** Exact GeparNuevo nominal gene counts (317 durvalumab pCR, 181 DDFS; 148 placebo pCR, 84 DDFS) reproduce cleanly from the summary workbook *(distinct from the paper's published GSEA pathway-level multiplicity framing, which our deterministic script does not rerun)*. In MEDI4736 (N = 55), the immune signature reaches a 0–1 pairwise ranking AUC of **0.736** (0.50 = chance), ImmHi/StrLo pCR reaches **73.3% (11/15)** vs. **13.3% (2/15)** for ImmLo/StrHi (ImmHi/ProHi **77.8%, 14/18**), and multivariable-adjusted stromal pCR is significant (**OR = 0.472, p = 0.030**).
- **Non-IO prognostic immune signal:** In SCAN-B (**91 OS events among 326** non-IO TNBC patients), the immune signature strongly predicts overall survival (**HR = 0.698, p = 3.8 × 10⁻⁴**), whereas proliferation (HR = 0.942, p = 0.552) and stromal (HR = 1.004, p = 0.969) scores are null.

### 3. What weakens the headline claim
- **Individual-gene DDFS and interaction collapse under BH-FDR (see Figure 2A):** Across 2,543 genes with valid durvalumab DDFS p-values, 181 nominal hits collapse to **0 of 2,543** at BH-FDR q < 0.25 (minimum **q = 0.4745**). Separately, summary-data Wald arm-by-gene interaction approximations (2,523 valid genes) yield 180 nominal p < 0.05 hits but **0 of 2,523** at q < 0.25 (minimum **q = 0.2972**); highlighted CD274 ranks #19/2,543 (durvalumab HR = 0.42, p = 0.0091, approx. interaction p = 0.047).
- **Panel-wide durvalumab HR shift undermines proliferation specificity (see Figure 1):** In the durvalumab arm, **76.2% (1,932/2,535)** of valid genes have HR < 1.0 (panel median **0.71** vs. **1.13** across **2,537** valid placebo genes). Proliferation genes have median HR = **0.80**—*above* (weaker than) the durvalumab panel median of 0.71 (unadjusted competitive Mann–Whitney p = **0.023**; note inter-gene correlation is not modeled in competitive tests).
- **GeoMx compartment-proxy sensitivity and cohort-by-stromal interaction dependence (see Figure 2B):** Regressing on-treatment A→B durvalumab-minus-placebo log2 changes on the GeoMx PanCK−/PanCK+ compartment-expression proxy yields gene-level **R² = 0.315** (p = 2.2 × 10⁻⁷⁹). After this gene-level proxy residualization (not patient-level cellularity adjustment), the non-immune stromal shift attenuates to **−0.017 (p = 0.407)**. In MEDI4736, univariate stromal pCR is non-significant (OR = **0.618, p = 0.103**; inverse-stromal 0–1 pairwise ranking AUC **0.615**, 95% CI [0.457, 0.783], crossing 0.50 chance with < 0.50 possible). Pooling MEDI4736 and BrighTNess tests a non-randomized **cohort-by-stromal interaction** (not a common stromal OR and not randomized treatment modification): the univariate interaction is non-significant (**OR = 0.745, p = 0.342**), turning significant only in a multivariable interaction model (**OR = 0.377, p = 0.0074**) amid a sharp cross-cohort Prolif–Stromal correlation shift (r = −0.045 in MEDI vs. −0.581 in BrighTNess).

### 4. Clinical and editorial implications
For clinicians, baseline immune infiltration remains a reproducible correlate of pCR and survival in TNBC, but individual-gene DDFS markers and stromal/proliferation adaptation claims from GeparNuevo are strictly exploratory and not ready for treatment selection. For editors, separating published GSEA pathway interpretation from unadjusted single-gene counts, keeping the 2,543 vs. 2,523 denominators distinct, and highlighting the panel-wide durvalumab HR median (0.71) prevents over-interpretation of proliferation hazard ratios.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) patient-level multivariable and interaction re-analysis of GeparNuevo (n = 148) adjusting for tumor cellularity, (2) prospective randomized IO vs. chemotherapy trials testing pre-locked immune/stromal/proliferation signatures with formal multiplicity control, and (3) patient-level spatial deconvolution of on-treatment biopsies.

### Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect

![Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect](./figures/fig1_layer1_plain_english.png)

*76.2% of valid durvalumab genes (1,932/2,535) have DDFS HR < 1.0 (panel median 0.71 vs. 1.13 across 2,537 valid placebo genes); proliferation genes (median 0.80) sit above the durvalumab panel median.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because core immune-pathway associations, MEDI4736 quadrant pCR rates (11/15 [73.3%] vs. 2/15 [13.3%]; 14/18 [77.8%]), multivariable stromal OR (0.472, p = 0.030), and SCAN-B immune survival (91 events in 326 patients, HR 0.698) reproduce cleanly—and the authors' *Limitations* section flags exploratory p-values. However, 0/2,543 individual genes pass durvalumab DDFS BH-FDR (0/2,523 for arm interaction), 76.2% (1,932/2,535) of durvalumab genes sit below HR 1.0 (placing proliferation median 0.80 above panel median 0.71 vs. placebo 1.13 across 2,537 valid genes), GeoMx proxy residualization attenuates stromal shifts to p = 0.407, and univariate stromal and cohort-by-stromal interaction models are non-significant.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the five independent verification checks reproduced offline by `case_06/reproduce_audit.py` (`audit_metrics.json`) against `tkarn/G9-HTG` (GeparNuevo 2,549-gene summary workbook plus patient-level `MEDI4736`, `BrighTNess`, and `SCAN-B` cohorts; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Tests

| Audit Check | Cohort / Scope | Audit Result | Control / Stress Test | Status |
| --- | --- | --- | --- | --- |
| **MEDI4736 & SCAN-B Immune** | MEDI4736 N = 55; SCAN-B 91/326 | ImmHi/StrLo **11/15 (73.3%)** vs **2/15 (13.3%)**; Imm AUC **0.736** | Non-IO `SCAN-B` Immune HR **0.698** (p = 3.8 × 10⁻⁴) | Holds |
| **GeparNuevo DDFS Multiplicity** | 2,543 DDFS; 2,523 interaction | Durva: 181 nom., **0 / 2,543** q < 0.25 (min **0.4745**) | Arm×gene int.: 180 nom., **0 / 2,523** q < 0.25 (min **0.2972**) | Fragile |
| **Panel-Wide Durva HR Shift** | 2,535 durva; 2,537 placebo HR | **76.2%** (1,932/2,535) durva HR < 1 (med **0.71** vs plac **1.13**) | Prolif med HR **0.80** > durva panel med **0.71** (p = 0.023) | Fragile |
| **GeoMx Compartment Proxy** | Gene-level PanCK−/PanCK+ proxy | Proxy R² = **0.315** (p = 2.2 × 10⁻⁷⁹) | Proxy-residual Stromal Δ = **−0.017** (p = **0.407**) | Proxy-Sens. |
| **Stromal pCR & Cohort×Stromal** | MEDI4736 & pooled non-rand. | MEDI univ OR **0.618** (p = 0.103); **MV OR 0.472 (p = 0.030)** | Pooled cohort×stromal univ OR **0.745** (p = 0.342); MV **0.377** (p = 0.0074) | Sensitive |

### 1. GeparNuevo Single-Gene DDFS Multiplicity & Interaction Approximations
- **Question answered:** Do individual-gene DDFS associations or arm-by-gene interactions in the 2,549-gene GeparNuevo summary workbook survive Benjamini–Hochberg false-discovery control?
- **What happened:** Recalculating directly from the summary workbook confirms **317** nominal p < 0.05 genes for durvalumab pCR, **181** for durvalumab DDFS, **148** for placebo pCR, and **84** for placebo DDFS *(distinct from the paper's published GSEA pathway-level interpretation, which our deterministic script does not rerun)*. Applying BH-FDR across all **2,543** genes with valid durvalumab DDFS p-values yields **0 of 2,543 genes at q < 0.25** (minimum **q = 0.4745**). Constructing summary-data Wald z-tests for arm-by-gene DDFS interaction (`(log HR_durva − log HR_plac) / sqrt(SE_d² + SE_p²)`) across **2,523** valid genes yields **180** nominal p < 0.05 genes but **0 of 2,523 at q < 0.25** (minimum **q = 0.2972**). Highlighted `CD274` (PD-L1) ranks **#19/2,543** (HR = 0.42, p = 0.0091, approx. interaction p = 0.0472).

### 2. Panel-Wide Durvalumab HR Shift vs. Proliferation Genes
- **Question answered:** Are proliferation genes unusually protective in the durvalumab arm, or does the entire HTG panel shift below HR = 1.0?
- **Functional explanation:** When an entire 2,535-gene panel shifts below HR = 1.0 in one trial arm (reflecting arm-level event structure or global tumor-burden/cellularity shifts), testing whether a gene set has HR < 1.0 against a null of 1.0 conflates pathway specificity with the panel-wide baseline.
- **What happened:** Across **2,535** valid durvalumab HR estimates, **1,932 (76.21%)** have durvalumab DDFS HR < 1.0, with panel median **0.71**—versus panel median **1.13** across **2,537** valid placebo HR estimates. Proliferation genes have median durvalumab HR = **0.80**—actually *higher* (less protective) than the durvalumab panel median of 0.71 (unadjusted competitive Mann–Whitney p = 0.02284; centered arm-difference shift −0.1589, p = 0.00249). *(Qualification: unadjusted competitive gene-level tests do not model inter-gene correlation.)*

### 3. GeoMx Compartment-Expression Proxy Residualization
- **Question answered:** How much of the on-treatment A→B (durvalumab minus placebo) log2 expression shift is explained by tumor-versus-stroma compartment abundance?
- **What happened:** Regressing gene-level A→B `(Durva − Plac)` log2 changes on the GeoMx `PanCK−/PanCK+` baseline compartment-expression difference yields **R² = 0.315** (p = 2.22 × 10⁻⁷⁹). After residualizing out this compartment proxy at the gene level, Immune (+0.0452) and Proliferation (−0.0471) retain direction, while the non-immune Stromal shift attenuates to **−0.0168** (p = 0.4068). *(Qualification: this is a gene-level compartment-expression proxy adjustment rather than patient-level cellularity modeling.)*

### 4. External Patient-Level Cohorts (`MEDI4736`, `BrighTNess`, `SCAN-B`)
- **Question answered:** Do the immune, proliferation, and stromal signatures replicate in external patient-level IO (`MEDI4736`, N = 55) and non-IO (`BrighTNess`, N = 482; `SCAN-B`, N = 326 with 91 OS events) cohorts?
- **What happened:** In `MEDI4736`, Immune achieves a 0–1 pairwise ranking AUC of **0.736** (0.50 = chance) and quadrant pCR rates separate sharply (`ImmHi/StrLo` **11/15 [73.3%]** vs. `ImmLo/StrHi` **2/15 [13.3%]**; `ImmHi/ProHi` **14/18 [77.8%]**). Inverse-stromal 0–1 pairwise ranking AUC is **0.6147** (95% bootstrap CI [0.457, 0.783], crossing 0.50 chance with < 0.50 possible); univariate stromal logistic regression is non-significant (OR = 0.6175, p = 0.1033), becoming significant only in the multivariable model with Immune and Proliferation (OR = 0.4721, p = 0.0295). Pooling `MEDI4736` and `BrighTNess` (N = 537) estimates a non-randomized **cohort-by-stromal interaction** (Figure 2B)—not a common stromal OR and not randomized treatment modification: the univariate interaction is non-significant (**OR = 0.7448, p = 0.3420**), while the multivariable interaction (**OR = 0.3767, p = 0.0074**) operates across a large cross-cohort shift in Prolif–Stromal correlation (r = −0.045 in `MEDI4736` vs. −0.581 in `BrighTNess`). In non-IO `SCAN-B` (**91 OS events among 326 patients**), Immune predicts OS (HR = 0.6979, p = 0.000379) while Proliferation (HR = 0.9415, p = 0.5515) and Stromal (HR = 1.0042, p = 0.9692) are null.

### Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification

![Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification](./figures/fig2_layer2_fdr_and_cohorts.png)

*Left: Durvalumab DDFS yields 181 nominal hits and 0/2,543 BH-FDR discoveries (q < 0.25, min q = 0.4745); approximate arm-by-gene interactions yield 180 nominal hits and 0/2,523 discoveries (min q = 0.2972). Right: Non-IO SCAN-B (91 events/326 patients) confirms immune OS (HR = 0.698, p = 3.8e-4) while proliferation and stromal scores are null; pooled univariate cohort-by-stromal interaction OR = 0.745 (p = 0.342) reflects cross-cohort differences rather than a common stromal OR or randomized treatment modification (multivariable interaction OR = 0.377, p = 0.0074).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_06/reproduce_audit.py` against `data/case_06/` (`tkarn/G9-HTG`; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (61 metrics) and `intermediate_results.json`. Published GSEA pathway enrichment from the manuscript is not rerun by this deterministic script.

### 1. Input Artifacts & Provenance
- **Manuscript:** Denkert et al., *Cell Reports Medicine* (2024), DOI `10.1016/j.xcrm.2024.101825`, PMCID `PMC11604547`.
- **Deposited repository:** https://github.com/tkarn/G9-HTG (Zenodo 13833943).
- **Staged files:** `G9_combined_results_all_genes_24JUL2023.xlsx`, `signature-immune-genes.csv`, `signature-proliferation-genes.csv`, `signature-stromal-genes.csv`, and `valid_datasets_HTG.RData` (`medi.htg.*`, `brtn.htg.*`, `scanb.htg.*`).

### 2. Model Specifications & Seeds
- **Summary-table multiplicity & interaction (`audit_geparnuevo_summary_and_fdr`):** BH-FDR (`statsmodels.stats.multitest.multipletests`) on 2,543 non-NA durvalumab DDFS p-values and 2,523 summary-data Wald interaction z-tests derived from log-HRs and CI-derived SEs (`(log hi − log lo) / (2 * 1.959964)`).
- **GeoMx proxy residualization (`audit_geomx_and_external_cohorts`):** OLS (`scipy.stats.linregress`) of `meanlog2Diff_AB_durva − meanlog2Diff_AB_plac` on `GeoMx PanCK-_PanCK+_A_mean_log2_difference`, followed by one-sample t-tests on pathway residuals.
- **External cohort models:** Within-cohort gene-wise z-scored signature averages (`ddof=1`), `statsmodels.api.Logit` for univariate and multivariable pCR models, `lifelines.CoxPHFitter` for `SCAN-B` OS, and 1,000-draw bootstrap (`np.random.default_rng(42)`) for `MEDI4736` stromal inverse-AUC 95% CI.

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_06
uv run --frozen python case_06/reproduce_audit.py
uv run --frozen python case_06/make_figures.py
```
- **Unstaged artifacts:** Patient-level GeparNuevo clinical and expression records (n = 148) are restricted under GBG legal agreements.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Endpoint / Scope | Role in Audit |
| --- | --- | --- | --- |
| GeparNuevo summary workbook | 2,549 genes (2,543 DDFS p; 2,535 durva HR; 2,537 plac HR; 2,523 int) | pCR OR & DDFS HR summary stats | BH-FDR multiplicity, arm×gene interaction, panel HR shift |
| GeoMx compartment proxy | 943 genes with PanCK−/PanCK+ & A→B diff | On-treatment log2 shift | Gene-level compartment proxy regression & residualization |
| `MEDI4736` external IO cohort | 55 patients (25 pCR; 11/15, 2/15, 14/18) | pCR (patient-level RNA-seq) | Quadrant pCR rates, Immune AUC, Stromal univ vs. MV Logit |
| `BrighTNess` external non-IO cohort | 482 patients (236 pCR) | pCR (patient-level RNA-seq) | Non-IO comparator & pooled cohort×stromal interaction (N = 537) |
| `SCAN-B` external non-IO cohort | 326 patients (91 OS events) | Overall survival (OS) | Non-IO prognostic Cox check for Immune, Prolif, Stromal |

### Table 3.2 · GeparNuevo Multiplicity, Panel Shift & GeoMx Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Nominal GeparNuevo hits (p < 0.05) | `g9_pcr_durva_n` / `g9_ddfs_durva_n` | 317 / 181 | Placebo: `g9_pcr_plac_n` = 148, `g9_ddfs_plac_n` = 84 |
| Durvalumab DDFS BH-FDR (q < 0.25) | `g9_ddfs_durva_q25_n` / `g9_ddfs_durva_min_q` | 0 / 0.4745 | 0 of 2,543 genes pass BH-FDR q < 0.25 |
| Arm×gene DDFS interaction (2,523 genes) | `g9_ddfs_int_p05_n` / `g9_ddfs_int_q25_n` / `g9_ddfs_int_min_q` | 180 / 0 / 0.2972 | Summary-data Wald approximation; 0 pass q < 0.25 |
| `CD274` (PD-L1) durvalumab DDFS | `cd274_rank` / `cd274_hr_durva` / `cd274_p_durva` | 19 / 0.42 / 0.009074 | Rank #19/2,543; `cd274_int_p` = 0.0472 |
| Panel-wide durvalumab HR < 1 shift | `g9_durva_hr_lt1_frac` / `g9_med_hr_durva` / `g9_med_hr_plac` / `g9_plac_hr_valid_n` | 0.7621 / 0.71 / 1.13 / 2,537 | 1,932 / 2,535 valid durva HR < 1 vs. 2,537 valid placebo HR; `g9_prolif_med_hr_durva` = 0.80 (`g9_prolif_comp_p` = 0.02284) |
| GeoMx compartment proxy & Stromal resid | `geomx_ab_dp_r2` / `geomx_adj_str_ni_dp` / `geomx_adj_str_ni_p` | 0.315 / −0.0168 / 0.4068 | `geomx_ab_dp_p` = 2.217 × 10⁻⁷⁹; Imm +0.0452, Pro −0.0471 |

### Table 3.3 · External Patient-Level Validation Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| `MEDI4736` (N = 55) Immune & quadrants | `medi_imm_auc` / `medi_pcr_immhi_strlo` / `medi_pcr_immlo_strhi` | 0.736 / 0.7333 (11/15) / 0.1333 (2/15) | `medi_pcr_immhi_prohi` = 0.7778 (14/18); `medi_str_inv_auc` = 0.6147 ([0.457, 0.783]) |
| `MEDI4736` Stromal univ vs. MV Logit | `medi_str_univ_or` (`medi_str_univ_p`) / `medi_str_mv_or` (`medi_str_mv_p`) | 0.6175 (0.1033) / 0.4721 (0.0295) | Significance requires adjusting for Immune & Proliferation |
| Pooled cohort×stromal interaction (N = 537) | `pool_univ_io_str_or` (`pool_univ_io_str_p`) / `pool_mv_io_str_or` (`pool_mv_io_str_p`) | 0.7448 (0.3420) / 0.3767 (0.0074) | Non-randomized cross-cohort interaction (not common stromal OR); `r_pro_str_medi` = −0.045 vs. `r_pro_str_brtn` = −0.581 |
| `SCAN-B` (N = 326, 91 OS events) non-IO Cox | `scanb_imm_hr` / `scanb_pro_hr` / `scanb_str_hr` | 0.6979 / 0.9415 / 1.0042 | p-values: Immune 0.000379, Prolif 0.5515, Stromal 0.9692 |
