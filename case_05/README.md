# Development and validation of a prognostic and predictive 32-gene signature for gastric cancer

**Independent Audit Brief · `CASE_05`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Cheong et al., Nature Communications (2022)
- **Published:** Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-28437-y](https://doi.org/10.1038/s41467-022-28437-y)
- **Full Text:** [PMC8828873](https://pmc.ncbi.nlm.nih.gov/articles/PMC8828873/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_05_audit_brief.pdf](./case_05_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_05
uv run python case_05/reproduce_audit.py
uv run python case_05/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Stratified Validation** | `HR 1.058 (N=955)` | p = 2.2e-7 across ACRG/Sohn/TCGA; within-TCGA NS (p=0.114 / 0.084) |
| **Table 1 MSI Error** | `p = 0.0014 vs 0.36` | Group 1 28.6% vs Group 4 2.7% MSI-H (OR 14.6, p=1.5e-4); unadjusted |
| **ACTA2 & 5-FU+Pt** | `SVM31 p = 0.942` | ACRG driven by ACTA2 (HR 1.52); G3 5-FU+Pt S2-3 p=0.087 (17/17 LOO NS) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Cheong et al.* (*Nature Communications*, 2022, `PMC8828873`, `hwanglab/Yonsei_gastric_cancer_32genes`), which defines a 32-gene molecular subtype and risk-score signature for gastric cancer prognosis and 5-FU/platinum chemotherapy benefit. *Scope disclosure:* Yonsei patient-level MSI/EBV/location/LVI covariates and the controlled-access EGA ICI cohort (`EGAD00001008091`, n = 90) are unstaged; all checks execute directly on the authors' staged Yonsei, ACRG, Sohn, and TCGA matrices.
>
> - **Layer 1 (Plain English):** Credits the genuine cohort-stratified prognostic signal (N = 955) while surfacing five concrete fragilities (Table 1 MSI p-value copy-paste error, single-gene `ACTA2` dominance, Group 3 5-FU+Pt fragility, Table 2 Group 2/3 swap, and `MOESM8` vs. repo TCGA score divergence).
> - **Layer 2 (Methodological Walkthrough):** Exact Cox, Fisher, leave-one-out, and barcode-matched TCGA verification table.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_05/reproduce_audit.py` (`audit_metrics.json`) on `hwanglab/Yonsei_gastric_cancer_32genes`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Cheong et al. (2022) proposed a 32-gene signature classifying gastric cancer into four molecular groups to predict survival and adjuvant 5-FU/platinum chemotherapy benefit. Auditing the authors' public GitHub/Zenodo matrices confirms the overall prognostic risk score across pooled validation cohorts while exposing five verified fragilities (see Figure 1). *(Scope disclosure: Yonsei patient-level MSI/EBV/location/LVI covariates and the controlled-access EGA immunotherapy cohort `EGAD00001008091` n = 90 are unstaged.)*

Five findings separate what holds from what is fragile:

1. **Core multi-cohort prognostic signal holds, though TCGA alone is non-significant:** Across N = 955 external validation patients, the continuous risk score predicts survival cleanly under cohort-stratified Cox regression (HR **1.058**, p = 2.2 × 10⁻⁷), and Yonsei Group 4 vs. 1 reproduces (HR **2.18**, p = 2.5 × 10⁻⁴). However, within TCGA alone the score is non-significant (repo p = 0.114; `MOESM8` p = 0.084), and barcode-matched `MOESM8` vs. repo TCGA risk scores correlate at only **r = 0.232**.
2. **Table 1 MSI p-value discrepancy (Pearson χ² on N = 177/567 tested):** Table 1 prints P = 0.36 for microsatellite instability (MSI) across subtypes, yet Pearson χ² testing on the printed 2×4 counts (N = 177 of 567 patients with MSI data) yields **p = 0.00135** (χ² = 15.63): Group 1 is **28.6% MSI-H** versus **2.7%** in Group 4 (Fisher OR = **14.6**, p = 1.5 × 10⁻⁴), leaving MSI-H unadjusted in chemotherapy models.
3. **Conditional incremental evidence for `ACTA2` in ACRG:** In ACRG, `ACTA2` alone shows HR/SD = **1.52**; conditional on `ACTA2`, the remaining 31-gene linear SVM (`SVM31`) adds negligible incremental prognostic signal (**HR = 1.007, p = 0.942**; in Sohn, `SVM31` HR = 1.214, p = 0.061).
4. **Group 3 5-FU+Pt benefit reproduces in the full adjusted model but is sensitive to restriction:** Both the full-covariate Group 3 model (**HR = 0.275, p = 0.0433**) and the pooled treatment-specific Group × 5-FU+Pt interaction (**df = 3, p = 0.0140**) reproduce. However, the omnibus 4-regimen interaction is borderline (**df = 9, p = 0.0684**), unadjusted Group 3 benefit is non-significant (p = **0.142**), restricting to Stage II–III yields baseline **HR = 0.354, p = 0.0866**, and all **17/17** single treated-patient leave-one-out deletions within that already non-significant restricted model (with fallback penalizer `1e-4`) remain p ≥ 0.05. Printed Table 2 also reverses Group 2 and Group 3 HRs (1.73 vs. 1.97) relative to our reconstructed model (pending verification of original group-label mapping).

### Figure 1 · Plain-English Summary: Prognostic Gradient Holds, Yet ACTA2 Alone Drives ACRG

![Figure 1 · Plain-English Summary: Prognostic Gradient Holds, Yet ACTA2 Alone Drives ACRG](./figures/fig1_layer1_plain_english.png)

*Stratified validation (N=955) and Yonsei Group 4 reproduce cleanly, but in ACRG single-gene ACTA2 drives survival (HR 1.517) while the remaining 31 genes collapse to HR=1.007 (p=0.942).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because the overall 32-gene prognostic gradient reproduces across cohort-stratified validation (N = 955, p = 2.2 × 10⁻⁷), whereas predictive 5-FU+Pt benefit in Group 3 fails unadjusted, Stage II–III, and 17/17 leave-one-out checks, ACRG survival is dominated by `ACTA2` alone (`SVM31` p = 0.942), Table 1 misreports MSI enrichment (P = 0.36 vs. exact p = 0.00135), and barcode-matched TCGA scores diverge (r = 0.232).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_05/reproduce_audit.py` (`audit_metrics.json`) on `hwanglab/Yonsei_gastric_cancer_32genes` (see Figure 2).

| Audit Check | Cohort / Artifact | Audit Result | Sensitivity / Discrepancy | Status |
| --- | --- | --- | --- | --- |
| **Cohort-Stratified Prognosis** | Validation N=955; Yonsei N=559 | Strat HR **1.0584** (p=2.2×10⁻⁷); G4 HR **2.18** | Table 2 G2/G3 HRs (**1.73 / 1.97**) swapped | Holds |
| **Table 1 MSI (Pearson χ²)** | N = 177 / 567 MSI-tested | Pearson χ² = **15.63**, **p = 0.00135** | Printed P = 0.36; G1 vs G4 **OR = 14.6** (p=1.5×10⁻⁴) | Discrepancy |
| **ACRG Conditional ACTA2** | ACRG (32-gene SVM) | `ACTA2` alone HR/SD = **1.517** | Remaining 31 genes (`SVM31`): HR **1.007** (p=**0.942**) | Fragile |
| **Group 3 5-FU+Pt Benefit** | Yonsei chemo (int p=0.014, omn 0.068) | Full adj **HR 0.275 (p=0.043)**; Unadj **p=0.142** | Stage II–III **p=0.087** (17/17 treated LOO p≥0.05) | Sensitive |
| **Barcode-Matched TCGA** | `MOESM8` vs. repo TCGA | Score correlation **r = 0.2317** | Within-TCGA NS: repo **p=0.114**, `MOESM8` **p=0.084** | Divergent |

### Figure 2 · MSI Misreporting, Group 3 Chemo Fragility & Barcode-Matched TCGA Divergence

![Figure 2 · MSI Misreporting, Group 3 Chemo Fragility & Barcode-Matched TCGA Divergence](./figures/fig2_layer2_msi_and_chemo.png)

*Left: Exact Table 1 MSI p=0.0014 contradicts printed P=0.36, while Group 3 5-FU+Pt fails unadjusted (p=0.142) and Stage II–III (p=0.087; 17/17 LOO NS). Right: Barcode-matched MOESM8 vs repo TCGA risk scores correlate at only r=0.232.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_05/reproduce_audit.py` (`audit_metrics.json`) using `hwanglab/Yonsei_gastric_cancer_32genes` in `data/case_05/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_05/reproduce_audit.py` → `audit_metrics.json`)
- **Prognosis & Table 2:** Stratified external validation (N = 955) HR = 1.0584 (p = 2.17 × 10⁻⁷; pooled HR = 1.0613); Yonsei multivariable Cox (N = 559) G2 HR = 1.7257, G3 HR = 1.9683, G4 HR = 2.1818; within-TCGA repo HR = 1.0283 (p = 0.1139), `MOESM8` HR = 1.0453 (p = 0.0837), barcode-matched `MOESM8` vs. repo TCGA r = 0.2317.
- **MSI, `ACTA2` & Chemotherapy:** Table 1 MSI χ² = 15.6286 (p = 0.001351), G1 vs. G4 Fisher OR = 14.600; ICI G1+3 vs. G2+4 Fisher OR = 7.713 (χ² p = 0.001071); ACRG `ACTA2` HR/SD = 1.5171 vs. joint `SVM31` HR = 1.0070 (p = 0.9415); Group 3 5-FU+Pt full HR = 0.2748 (p = 0.0433), unadjusted p = 0.1421, Stage II–III HR = 0.3536 (p = 0.0866), `g3_s23_loo_ns = 17` / 17; Group 1 Stage II–III 5-FU+Pt HR = 5.4449 (p = 0.0305); omnibus LRT df=9 p = 0.0684, 5-FU+Pt df=3 p = 0.0140.
