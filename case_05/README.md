# Development and validation of a prognostic and predictive 32-gene signature for gastric cancer

**Independent Audit Brief · `CASE_05`** — **Verdict: Fragile / Substantially Overstated**

*Overall multi-cohort survival prognosis reproduces, but chemotherapy-benefit sensitivity, single-gene overlap, and table errors make the clinical claims fragile.*

- **Paper:** Cheong et al., Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-28437-y](https://doi.org/10.1038/s41467-022-28437-y)
- **Full Text:** [PMC8828873](https://pmc.ncbi.nlm.nih.gov/articles/PMC8828873/)
- **Audit Date:** 2027-01-01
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
| **Survival prognosis** | `955 patients` | Across three external studies (425 observed deaths), the pooled risk score tracked survival, though one cohort alone was non-significant. |
| **Table 1 genetic trait** | `29% vs 3%` | The paper printed no group difference, yet its own counts show 28.6% vs 2.7% prevalence (odds ratio 14.6) across 177 tested patients. |
| **31 genes + ACTA2** | `No added signal` | In one 300-patient study, the remaining 31 genes showed no clear added survival association after accounting for ACTA2. |

> [!WARNING]
> **What did we find?**
>
> The 32-gene stomach-cancer risk score genuinely separated overall survival across 955 external validation patients (425 observed deaths). However, five concrete problems weaken the paper's broader claims: Table 1 prints a non-significant test value that contradicts its own counts for a key genetic tumor trait (28.6% vs 2.7% prevalence, odds ratio 14.6); in one 300-patient validation study, the reconstructed score using the remaining 31 genes showed no clear additional association with survival after accounting for ACTA2; Group 3 chemotherapy benefit disappears when unadjusted or restricted to Stage II–III patients; Table 2 swaps two group hazard ratios; and two public versions of the largest external cohort's risk scores correlate weakly (0.23).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the survival, single-gene, chemotherapy, and table checks.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Patients with stomach (gastric) cancer often receive surgery followed by chemotherapy, typically using 5-FU combined with platinum drugs. Yet patients with the same cancer stage can have very different outcomes—some live for many years while others relapse quickly, and not everyone benefits from the same chemotherapy.

The authors built a **32-gene tumor signature** that sorts gastric cancers into four molecular groups (Groups 1 through 4) and computes a continuous risk score. They advanced two distinct claims: that the signature is **prognostic** (predicts a patient's overall survival outlook regardless of treatment) and **treatment-predictive** (identifies Group 3 patients who specifically benefit from 5-FU plus platinum chemotherapy). Keeping **prognosis** separate from **treatment benefit** is essential: knowing who has a better or worse overall outlook does not by itself establish that a specific chemotherapy drug helps one subgroup more than another.

### What was measured and how

In survival studies, patients are followed over time after surgery until either death is observed (**observed events**) or follow-up ends while the patient is still alive (**censored** observations—meaning we know they survived at least that long, even though their later outcome is unobserved). Survival models use both observed deaths and censored follow-up times together.

We audited the authors' public gene-expression and clinical survival files covering:

- **559 Korean surgical patients** (Yonsei cohort; **264 observed deaths**, 295 censored) with complete clinical and survival records, including **458 patients** with documented chemotherapy regimens (201 observed deaths) and **128 Group 3 patients** (66 deaths; **118** in Stage II–III with 62 deaths).
- **955 external validation patients** pooled across three independent studies—**ACRG** (300 patients, 152 deaths), **Sohn** (266 patients, 117 deaths), and **TCGA** (389 patients, 156 deaths)—totaling **425 observed deaths** and **530 censored** patients.
- **Published summary tables** for microsatellite instability testing (**177 of 567** Yonsei patients) and immunotherapy response (90 patients; raw immunotherapy sequencing files are privacy-restricted).

*Scope note:* Individual patient labels for microsatellite instability, Epstein–Barr virus, and tumor location in the Yonsei cohort were not released in the public files, so we could not add those missing covariates directly into the chemotherapy models.

### Key concepts and numbers, explained

A few everyday definitions explain what held up and where the evidence broke down:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Prognosis vs. treatment benefit** | Prognosis describes overall survival outlook over time regardless of therapy. Treatment benefit asks whether a specific drug (such as 5-FU plus platinum) actually improves survival more in one patient group than another. |
| **Follow-up, deaths, and censoring** | Patients are tracked after surgery; some die during follow-up (observed events) while others are still alive when follow-up ends (censored). Survival models account for both. |
| **Hazard ratio (HR)** | A relative rate comparing how quickly deaths occur over time. An HR of 1.0 means no difference; below 1.0 suggests lower death rates; above 1.0 suggests higher death rates. HRs depend on the unit being compared (group vs. group, per standard deviation, or per score point). |
| **Prevalence vs. odds ratio** | Prevalence is the percentage of patients with a trait (28.6% vs 2.7% is roughly a 10.6-fold prevalence ratio). An odds ratio compares the odds of having the trait in two groups (here 14.6), which is larger than the prevalence ratio when the trait is common in one group. |
| **Microsatellite instability (MSI-high)** | A genetic tumor trait linked to better natural survival and different responses to 5-FU chemotherapy. If one molecular group has far more MSI-high tumors, leaving it out can distort chemotherapy comparisons. |
| **Score agreement between files** | Comparing two public spreadsheets from the same study that list risk scores for the exact same patients. Ideally they should match closely (correlation near 1.0); a correlation of 0.23 signals a major discrepancy. |

### What our audit found

Our independent reanalysis confirmed the broad survival gradient but surfaced five concrete fragilities:

1. **Overall survival prognosis reproduced across 955 validation patients (425 observed deaths)—except within the largest cohort (TCGA) alone.** Accounting for baseline survival differences across the three external studies (ACRG, Sohn, and TCGA), the 32-gene risk score strongly tracked survival, and Group 4 patients clearly fared worse than Group 1 in Yonsei. Inside the 389-patient TCGA cohort alone, however, the risk score did not reach statistical significance—and matching individual patient IDs between the supplementary spreadsheet and the code repository revealed that the two sets of TCGA risk scores correlated at only **0.23**.
2. **Table 1 printed the wrong test result for a crucial genetic trait.** Table 1 prints no difference across the four groups for microsatellite instability (printed value 0.36). Recalculating the exact test on the paper's own printed counts (177 tested patients) shows a stark imbalance: **28.6%** of Group 1 tumors were MSI-high compared with **2.7%** of Group 4—an odds ratio of **14.6** (about a 10.6-fold difference in prevalence). Because MSI-high status was not adjusted for in the chemotherapy models, this unnoted imbalance matters clinically.
3. **In one 300-patient study, the remaining 31 genes added no clear survival association beyond ACTA2.** Inside the 32-gene panel, one smooth-muscle gene (`ACTA2`) strongly tracked survival on its own. In the 300-patient ACRG study, the reconstructed score using the remaining **31 genes** showed no clear additional association with survival after accounting for `ACTA2` (hazard ratio **1.007**).
4. **Chemotherapy benefit in Group 3 was sensitive to how the analysis was run.** While the adjusted all-stage Group 3 benefit for 5-FU plus platinum and the targeted interaction test reproduced, the unadjusted comparison was not statistically significant, the broader four-regimen interaction test was borderline, and restricting to Stage II–III patients (where post-surgery chemotherapy is standard) was no longer statistically clear—with **all 17 of 17** single-patient deletions of treated patients remaining non-significant.
5. **Table 2 swapped two group numbers.** Reconstructing the Yonsei multivariable survival table produced hazard ratios of **1.73** for Group 2 and **1.97** for Group 3—reversed compared with the printed table.

> [!NOTE]
> **What should I take away?**
>
> The 32-gene signature tracks overall survival prognosis across pooled gastric cancer validation cohorts (955 patients, 425 observed deaths).
>
> However, the claim that all 32 genes are needed and that Group 3 patients reliably gain a treatment benefit from 5-FU plus platinum chemotherapy is fragile: in one 300-patient study, the remaining 31 genes showed no clear added survival association after accounting for ACTA2; Stage II–III and unadjusted Group 3 chemotherapy checks fall short of significance; Table 1 misreports a major genetic imbalance (28.6% vs 2.7% prevalence, odds ratio 14.6); and two public TCGA risk-score files disagree.
>
> Our verdict is **Fragile**. The signature is not yet established as a reliable chemotherapy decision tool.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Cheong et al.* (*Nature Communications*, 2022), which proposes a 32-gene transcriptomic signature classifying gastric cancer into four molecular groups for overall survival prognosis and adjuvant 5-FU/platinum chemotherapy prediction. *Scope disclosure:* Yonsei patient-level MSI, EBV, tumor-location, and lymphovascular-invasion covariates and the controlled-access immunotherapy cohort (n = 90) are unstaged; all audits execute directly on the authors' staged Yonsei, ACRG, Sohn, TCGA, and supplementary validation tables.

### 1. Clinical and scientific question
Clinically, the study advances two distinct claims: **(a) prognostic risk stratification** across resected gastric cancer cohorts via a 32-gene linear SVM score, and **(b) treatment-predictive selection** of Group 3 patients for adjuvant 5-FU plus platinum chemotherapy (and Groups 1/3 for immune checkpoint blockade). Demonstrating clinical utility requires separating overall prognosis from true treatment benefit, showing that the 32-gene panel adds value beyond single stromal markers, addressing MSI-H confounding, and confirming robust chemotherapy-by-group interaction in the target Stage II–III adjuvant population.

### 2. What held up
- **Multi-cohort prognostic gradient across N = 955 validation patients (425 observed events; see Figure 1):** Cohort-stratified Cox regression across ACRG (n = 300), Sohn (n = 266), and TCGA (n = 389) confirms a continuous survival gradient (**HR 1.0584** per risk-score unit, p = **2.17 × 10⁻⁷**; pooled HR 1.0613). In Yonsei multivariable Cox regression (N = 559, 264 events), Group 4 vs. Group 1 reproduces cleanly (**HR 2.18**), and the deposited ComBat-normalized LIBSVM model reproduces exact **sorted-vector** predictions (sorted r = 1.000, max sorted diff 3.39 × 10⁻¹²; patient-level row identity cannot be verified because the deposited prediction matrix omits sample IDs).
- **Full-covariate Group 3 benefit and targeted interaction:** In all-stage adjusted Yonsei models, Group 3 5-FU+Pt benefit (**HR 0.2748**, p = **0.0433**) and the targeted Group × 5-FU+Pt likelihood-ratio interaction (**df = 3**, p = **0.0140**) reproduce, as does the published immunotherapy response enrichment count table (Groups 1+3 vs. 2+4 Fisher OR = 7.71, χ² p = 0.0011).

### 3. What weakens the headline claim
- **Table 1 MSI p-value misreporting (see Figure 2):** Table 1 prints P = 0.36 for microsatellite instability across groups, whereas Pearson χ² testing on the printed 2×4 counts (N = 177 of 567 tested) gives **χ² = 15.63, p = 0.001351**: Group 1 shows **28.6% MSI-H prevalence** vs. **2.7%** in Group 4 (roughly a 10.6-fold prevalence ratio; Fisher **OR = 14.6**, p = 1.5 × 10⁻⁴). Because MSI-H is a known prognostic and 5-FU-predictive confounder omitted from Yonsei chemotherapy models, this misreported imbalance is clinically material.
- **Conditional ACTA2 check in ACRG:** In the 300-patient ACRG study, single-gene ACTA2 alone yields HR per SD = **1.5171**, while the reconstructed score using the remaining 31 genes showed no clear additional association with survival after accounting for ACTA2 (**HR = 1.007, p = 0.9415**).
- **Sensitivity of Group 3 5-FU+Pt treatment-benefit claim:** The omnibus 4-regimen interaction is borderline (**df = 9, p = 0.0684**), unadjusted Group 3 5-FU+Pt vs. None is non-significant (**p = 0.1421**), and restricting to the clinically standard Stage II–III adjuvant setting attenuates the effect to **HR 0.3536 (p = 0.0866)**—with all **17/17** treated-patient leave-one-out deletions remaining non-significant (p ≥ 0.05). Conversely, Group 1 Stage II–III patients show elevated hazard under 5-FU+Pt (HR = 5.44, p = 0.0305).
- **TCGA non-significance, supplementary-table divergence, and Table 2 swap:** Within TCGA alone (n = 389), the risk score is non-significant in both the authors' deposited analysis dataset (p = **0.1139**) and the published supplementary risk-score file (p = **0.0837**), and barcode-matched supplementary vs. deposited TCGA risk scores correlate at only **r = 0.2317**. Additionally, printed Table 2 reverses Group 2 and Group 3 HRs (**1.73** vs. **1.97**) relative to the reconstructed multivariable Cox fit.

### 4. Clinical and editorial implications
For clinicians, the 32-gene panel tracks prognosis across pooled cohorts but should **not** be used to guide adjuvant 5-FU+Pt selection: the Group 3 benefit is non-significant in Stage II–III and unadjusted analyses, and MSI-H status is unevenly distributed across groups yet unadjusted. For editors, the paper warrants an erratum correcting the Table 1 MSI p-value (0.0014 vs. printed 0.36), clarifying the Table 2 Group 2/3 HR swap, and reconciling the divergent supplementary vs. deposited TCGA risk scores.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) re-estimating Group × chemotherapy interactions in a prospective or MSI-adjusted Stage II–III cohort, (2) benchmarking the full 32-gene panel against parsimonious ACTA2/stromal markers across all external cohorts, and (3) publishing an audited, barcode-indexed reconciliation of the supplementary vs. deposited TCGA scoring pipeline.

### Figure 1 · Survival Associations Separated by Scale: Group Contrasts, Per-SD ACRG Markers, and Per-Unit Validation

![Figure 1 · Survival Associations Separated by Scale: Group Contrasts, Per-SD ACRG Markers, and Per-Unit Validation](./figures/fig1_layer1_plain_english.png)

*Each panel uses its own hazard-ratio scale with dashed null HR = 1.0: (A) Yonsei molecular group contrasts (N = 559, 264 deaths); (B) ACRG per-SD markers (n = 300), where ACTA2 alone is HR 1.517 while the remaining 31 genes conditional on ACTA2 show HR 1.007 (p = 0.942); (C) External risk score per unit (stratified N = 955, 425 deaths vs. TCGA alone, p = 0.114).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because the overall 32-gene prognostic gradient reproduces across cohort-stratified validation (N = 955, 425 events, HR 1.0584, p = 2.17 × 10⁻⁷) and full-covariate Group 3 5-FU+Pt reproduces (HR = 0.2748, p = 0.0433). However, Table 1 misreports MSI enrichment (28.6% vs. 2.7% prevalence, OR = 14.6, p = 0.001351 vs. printed 0.36), the remaining 31 genes show no clear added survival association beyond `ACTA2` in ACRG (`SVM31` HR = 1.007, p = 0.9415), Stage II–III and unadjusted Group 3 chemo checks fail significance, Table 2 swaps Group 2/3 HRs, and barcode-matched TCGA scores correlate at only r = 0.2317.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the five independent verification checks reproduced offline by `case_05/reproduce_audit.py` (`audit_metrics.json`) against `hwanglab/Yonsei_gastric_cancer_32genes` and `MOESM8` (see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Tests

| Audit Check | Cohort / Artifact | Audit Result | Sensitivity / Discrepancy | Status |
| --- | --- | --- | --- | --- |
| **Cohort-Stratified Prognosis** | Validation N = 955 (425 events); Yonsei N = 559 | Strat HR **1.0584**/unit (p = 2.17 × 10⁻⁷); G4 HR **2.18** | Table 2 G2/G3 HRs (**1.73 / 1.97**) swapped | Holds |
| **Table 1 MSI (Pearson χ²)** | N = 177 / 567 MSI-tested | Pearson χ² = **15.63**, **p = 0.001351** | Printed P = 0.36; G1 28.6% vs G4 2.7% (**OR = 14.6**) | Discrepancy |
| **ACRG Conditional ACTA2** | ACRG (32-gene SVM, n = 300) | `ACTA2` alone HR/SD = **1.5171** | Remaining 31 genes (`SVM31`): HR **1.007** (p = **0.9415**) | Fragile |
| **Group 3 5-FU+Pt Benefit** | Yonsei chemo (int p = 0.014, omn 0.068) | Full adj **HR 0.2748 (p = 0.0433)**; Unadj **p = 0.1421** | Stage II–III **HR 0.3536 (p = 0.0866)** (17/17 LOO p ≥ 0.05) | Sensitive |
| **Barcode-Matched TCGA** | `MOESM8` vs. repo TCGA | Score correlation **r = 0.2317** | Within-TCGA NS: repo **p = 0.1139**, `MOESM8` **p = 0.0837** | Divergent |

### 1. External Prognostic Validation, Sorted LIBSVM Agreement & TCGA File Divergence
- **Question answered:** Does the 32-gene continuous risk score predict overall survival after accounting for baseline hazard differences across ACRG, Sohn, and TCGA, and do the repository and `MOESM8` TCGA risk scores agree?
- **What happened:** Across N = 955 validation patients with positive OS time (**425 observed deaths**, 530 censored: ACRG 300, Sohn 266, TCGA 389), stratifying the Cox baseline hazard by cohort yields **HR = 1.0584** per risk-score unit (p = **2.168 × 10⁻⁷**; pooled unstratified HR = 1.0613). Recomputing the linear LIBSVM hyperplane directly on `Combat_data_All.mat` reproduces the **sorted** distribution of the deposited `PredVal` vector to machine precision (sorted r = 1.000000, max sorted diff **3.39 × 10⁻¹²**); because `Combat_data_All.mat` lacks patient IDs, this confirms sorted-value agreement rather than patient-level row identity. Sample-correlation checks confirm Yonsei and Sohn are non-overlapping cohorts (median max r = **0.6825** cross-cohort vs. **0.7252** within-Yonsei). Within TCGA alone, Cox OS is non-significant using either repository scores (HR = **1.0283**, p = **0.1139**) or `MOESM8` scores (HR = **1.0453**, p = **0.0837**), and merging on exact TCGA patient barcodes reveals a correlation of only **r = 0.2317** between the two files.

### 2. Table 1 MSI Discrepancy & Table 2 Multivariable Cox Swap
- **Question answered:** Do the published Table 1 MSI p-value and Table 2 Yonsei multivariable Cox hazard ratios match the underlying counts and data?
- **What happened:** Applying Pearson χ² to the printed 2×4 MSI table (10, 7, 2, 2 MSI-H vs. 25, 43, 15, 73 MSS/MSI-L; N = 177) gives **χ² = 15.6286, p = 0.001351** (contradicting printed P = 0.36). Group 1 MSI-H prevalence is **28.6%** (10/35) versus **2.7%** (2/75) in Group 4—a ~10.6-fold prevalence ratio corresponding to Fisher **OR = 14.600** (p = 1.5 × 10⁻⁴). In Yonsei multivariable Cox regression (N = 559, 264 events, adjusted for Age > 60, Stage, LaurenType, and Perineural Invasion), reconstructed HRs are Group 2 = **1.7257**, Group 3 = **1.9683**, and Group 4 = **2.1818**—reversing the printed Group 2 and Group 3 values.

### 3. Conditional `ACTA2` vs. Remaining 31-Gene Score in ACRG (n = 300)
- **Question answered:** Does the reconstructed score from the remaining 31 genes provide incremental prognostic association beyond `ACTA2` in ACRG?
- **Functional explanation:** We fit a leakage-free linear SVM (C = 1.0) on within-cohort standardized Yonsei Group 4 vs. Group 1 tumors using the remaining 31 genes (`SVM31`, excluding `ACTA2`), then entered standardized `ACTA2` and `SVM31` jointly into an ACRG Cox model (both scaled per SD for direct comparison).
- **What happened:** `ACTA2` alone yields **HR per SD = 1.5171**, whereas in the joint model in this 300-patient study, the reconstructed score using the remaining 31 genes (`SVM31`) showed no clear additional association with survival after accounting for `ACTA2` (**HR = 1.0070**, p = **0.9415**).

### 4. Adjuvant 5-FU + Platinum Chemotherapy Interaction & Stage II–III Sensitivity
- **Question answered:** How robust is the claimed Group 3 adjuvant 5-FU+Pt treatment benefit across interaction specifications, covariate removal, and Stage II–III restriction?
- **What happened:** Across N = 458 Yonsei patients with complete regimen and clinical covariates (201 events), the targeted Group × 5-FU+Pt likelihood-ratio test reproduces (**df = 3, p = 0.0140**), whereas the omnibus 4-regimen interaction test is borderline (**df = 9, p = 0.0684**). Within Group 3 (N = 128, 66 events), full-covariate adjusted 5-FU+Pt benefit reproduces (**HR = 0.2748, p = 0.0433**), but unadjusted 5-FU+Pt vs. None is non-significant (**p = 0.1421**). Restricting to Stage II–III (N = 118, 62 events, including 17 patients receiving 5-FU+Pt) attenuates the adjusted effect to **HR = 0.3536 (p = 0.0866)**, and all **17/17** leave-one-out deletions of treated patients remain p ≥ 0.05 (with fallback penalizer 10⁻⁴). In Stage II–III Group 1, 5-FU+Pt shows elevated hazard (**HR = 5.4449, p = 0.0305**).

### Figure 2 · MSI Misreporting, Group 3 Chemo Sensitivity & Barcode-Matched TCGA Divergence

![Figure 2 · MSI Misreporting, Group 3 Chemo Sensitivity & Barcode-Matched TCGA Divergence](./figures/fig2_layer2_msi_and_chemo.png)

*Left: Exact Table 1 MSI p = 0.0014 contradicts printed P = 0.36, while Group 3 5-FU+Pt loses significance unadjusted (p = 0.142) and in Stage II–III (p = 0.087; 17/17 LOO p ≥ 0.05). Right: Barcode-matched MOESM8 vs. repo TCGA risk scores correlate at only r = 0.232.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_05/reproduce_audit.py` against `data/case_05/` (`hwanglab/Yonsei_gastric_cancer_32genes` + `MOESM8`; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (35 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Cheong et al., *Nature Communications* (2022), DOI `10.1038/s41467-022-28437-y`, PMCID `PMC8828873`.
- **Deposited repository:** https://github.com/hwanglab/Yonsei_gastric_cancer_32genes (Zenodo 5779446).
- **Staged files:** `data_Yonsei_5Fu_comparison.R`, `data_Yonsei.mat`, `data_ACRG.mat`, `data_Shon_etal.mat`, `Combat_data_All.mat`, `RiskscoreSVMPred_..._predSVMres.mat`, `RiskScore_trn_Yonsei_tstALL_RiskScores.txt`, `Yonsei_4_groupInfo.txt`, and `9_41467_2022_28437_MOESM8_ESM.xlsx.bioc.json`.

### 2. Model Specifications & Deterministic Settings
- **Cox proportional hazards (`_fit_cox_safe`):** `lifelines.CoxPHFitter` with penalizer schedule `[0.0, 0.01, 0.1]` (unpenalized primary fit for main models; `init_pen=1e-4` for Group 3 Stage II–III leave-one-out checks). Cohort-stratified external validation uses `strata=['cohort']`.
- **Leakage-free `ACTA2` vs. `SVM31` benchmark:** Within-cohort sample-SD z-scoring (`ddof=1`), `SVC(kernel='linear', C=1.0)` trained on Yonsei Group 4 (`red`) vs. Group 1 (`black`), scored on ACRG (n = 300) and entered jointly with standardized `ACTA2` in Cox regression.
- **Sorted prediction parity note:** `combat_all_sorted_predval_r` and `combat_all_sorted_predval_max_diff` compare sorted LIBSVM decision values against sorted `PredVal` because `Combat_data_All.mat` omits patient identifiers; this verifies sorted-value agreement rather than row-aligned patient-level identity.
- **Contingency & interaction tests:** `scipy.stats.chi2_contingency` (Pearson χ² on 2×4 table), `scipy.stats.fisher_exact`, and 2×log-likelihood-ratio χ² tests (df = 3 targeted 5-FU+Pt; df = 9 omnibus 4-regimen).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_05
uv run --frozen python case_05/reproduce_audit.py
uv run --frozen python case_05/make_figures.py
```
- **Unstaged artifacts:** Yonsei patient-level MSI, EBV, tumor location, and LVI covariates, and controlled-access EGA immunotherapy cohort (`EGAD00001008091`, n = 90; audited from published Fig. 4 counts).

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Events / Subgroups | Role in Audit |
| --- | --- | --- | --- |
| Table 1 MSI-tested Yonsei subset | 177 of 567 patients | 21 MSI-H, 156 MSS/MSI-L | Pearson χ² and Group 1 vs. 4 Fisher exact recalculation |
| Yonsei Table 2 multivariable Cox | 559 patients | 264 observed deaths, 295 censored | Multivariable Cox verification (G2/G3 swap check) |
| External validation pooled | 955 patients (ACRG 300, Sohn 266, TCGA 389) | 425 observed deaths, 530 censored | Cohort-stratified Cox, within-TCGA check, `MOESM8` barcode match |
| Yonsei adjuvant chemotherapy | 458 pooled; 128 Group 3; 118 Stage II–III G3 | 201 / 66 / 62 events; 17 Stage II–III G3 5-FU+Pt | Targeted/omnibus LRTs, unadjusted & Stage II–III LOO checks |
| Fig. 4 ICI response (published counts) | 90 patients | 23 responders, 67 non-responders | 2×4 χ² and Groups 1+3 vs. 2+4 Fisher exact recalculation |

### Table 3.2 · Prognosis, Table 1/2 & `ACTA2` Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| External validation stratified Cox | `ext_rs_strat_hr` / `ext_rs_strat_p` | 1.0584 / 2.168 × 10⁻⁷ | `ext_rs_n` = 955 (425 deaths); `ext_rs_pooled_hr` = 1.0613 |
| Yonsei Table 2 reconstructed HRs | `table2_g2_hr` / `table2_g3_hr` / `table2_g4_hr` | 1.7257 / 1.9683 / 2.1818 | `table2_n` = 559; G2 and G3 swapped vs. printed Table 2 |
| Table 1 MSI recalculation | `table1_msi_chi2` / `table1_msi_p` / `table1_msi_g1_vs_g4_or` | 15.6286 / 0.001351 / 14.6 | G1 28.6% vs. G4 2.7% prevalence; contradicts printed P = 0.36 |
| ACRG `ACTA2` vs. joint `SVM31` | `acrg_acta2_hr_sd` / `acrg_joint_svm31_hr` / `acrg_joint_svm31_p` | 1.5171 / 1.0070 / 0.9415 | Remaining 31 genes show no clear added signal beyond `ACTA2` |
| Within-TCGA & `MOESM8` divergence | `tcga_repo_p` / `tcga_moesm8_p` / `moesm8_vs_repo_tcga_r` | 0.1139 / 0.0837 / 0.2317 | `tcga_repo_hr` = 1.0283, `tcga_moesm8_hr` = 1.0453 |
| ComBat LIBSVM sorted agreement & non-overlap | `combat_all_sorted_predval_r` / `yonsei_sohn_med_max_r` | 1.000000 / 0.6825 | Sorted agreement (max diff 3.389 × 10⁻¹²); `within_yonsei_med_max_r` = 0.7252 |

### Table 3.3 · Chemotherapy Interaction & ICI Table Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Group × Regimen interaction LRTs | `lrt_fup_df3_p` / `lrt_all_df9_p` | 0.0140 / 0.0684 | Targeted 5-FU+Pt (df = 3) vs. omnibus 4-regimen (df = 9) |
| Group 3 5-FU+Pt full vs. unadjusted | `g3_fup_full_hr` / `g3_fup_full_p` / `g3_fup_unadj_p` | 0.2748 / 0.0433 / 0.1421 | Full adjusted reproduces; unadjusted is non-significant |
| Group 3 Stage II–III & LOO checks | `g3_fup_s23_hr` / `g3_fup_s23_p` / `g3_s23_loo_ns` | 0.3536 / 0.0866 / 17 | All 17/17 treated-patient LOO deletions remain p ≥ 0.05 |
| Group 1 Stage II–III 5-FU+Pt | `g1_fup_s23_hr` / `g1_fup_s23_p` | 5.4449 / 0.0305 | Elevated hazard under 5-FU+Pt in Stage II–III Group 1 |
| Fig. 4 ICI response counts (n = 90) | `ici_chi2_p` / `ici_fisher_or` | 0.001071 / 7.713 | Reproduces published Groups 1+3 vs. 2+4 response enrichment |
