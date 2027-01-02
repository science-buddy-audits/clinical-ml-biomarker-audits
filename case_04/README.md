# Metabolomic machine learning predictor for diagnosis and prognosis of gastric cancer

**Independent Audit Brief · `CASE_04`** — **Mixed Evidence — Prognostic Validation Invalidated**

*The external diagnostic test reproduces, but the reported survival prediction was not independently validated because test-patient outcomes were used to pick markers.*

- **Paper:** Chen et al., Nature Communications (2024)
- **DOI:** [10.1038/s41467-024-46043-y](https://doi.org/10.1038/s41467-024-46043-y)
- **Full Text:** [PMC10891053](https://pmc.ncbi.nlm.nih.gov/articles/PMC10891053/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_04_audit_brief.pdf](./case_04_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_04
uv run python case_04/reproduce_audit.py
uv run python case_04/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Diagnosis (external)** | `0.92 ranking score` | Reproduced on 95 external people (63 cancer, 32 controls) and flagged 52 of 59 cancer patients with complete standard markers vs. 34 of 59. |
| **Survival validation** | `Test outcomes used` | The survival workflow chose its 28 markers using the 60 test patients' outcomes; performance in new patients remains unknown. |
| **Random-noise check** | `0.69 vs 0.49 score` | Choosing 28 markers with test outcomes made pure random noise look predictive across 10 of 10 simulated trials. |

> [!CAUTION]
> **What did we find?**
>
> This gastric cancer study reported two blood-metabolite models: a 10-metabolite diagnostic test to detect cancer, and a 28-metabolite survival test to predict patient prognosis. Our audit found split results: the external diagnostic test reproduced on 95 external people (63 with cancer, 32 controls) and flagged more cancers than three standard markers among 59 cancer patients with complete measurements. By contrast, the reported survival prediction was not independently validated because the researchers used the test patients' outcomes when choosing the markers. Performance in new patients remains unknown.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the diagnostic checks, code audit, and survival stress tests.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, paired trials, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Stomach (gastric) cancer is often caught late because early symptoms are vague and standard blood markers miss many cases. Researchers measured small chemical breakdown products—called **metabolites**—in blood plasma to build two separate computer models:

1. **A diagnostic test (10 metabolites):** To distinguish people who currently have gastric cancer from people who do not.
2. **A prognostic survival test (28 metabolites):** To predict which gastric cancer patients are at higher risk of dying sooner after diagnosis.

Because diagnosis (detecting existing disease) and prognosis (predicting future survival) are separate clinical tasks built from separate patient cohorts and analysis files, we audited each task on its own merits.

### What was measured and how

The public repository released blood-metabolite tables and analysis files for both models:

- **Diagnosis datasets:** An internal study of **426 people** (284 training and 142 reserved for internal testing) plus an independent **external group of 95 people** (63 with gastric cancer and 32 non-cancer controls), along with standard clinical blood markers for **59 of the 63 external cancer patients** who had complete measurements.
- **Prognosis dataset:** **181 gastric cancer patients** (34 deaths total), split into **121 training patients** (24 deaths) and **60 patients reserved for the final test** (10 deaths) across 147 measured blood metabolites.

*Scope note:* Clinical covariates for the survival cohort and the authors' older 2019 software environment were not included, so we inspected the survival analysis file line-by-line, rescored the saved predictions, and ran approximate stress tests using a clean survival-forest reimplementation.

### Key concepts and numbers, explained

A few everyday definitions clarify why one half of the paper held up while the other half did not:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Metabolite** | A small chemical molecule produced during normal digestion or tumor metabolism—such as sugars, amino acids, or organic acids—that can be measured in blood. |
| **Diagnostic vs. prognostic** | A diagnostic test asks whether someone has cancer right now; a prognostic test asks how long a diagnosed patient is likely to survive. |
| **Ranking score / concordance (0 to 1)** | How reliably a score puts higher-risk people ahead of lower-risk people in pairwise comparisons (cancer above non-cancer, or earlier death above longer survival). The scale runs from **0 to 1**: **0.50** is chance, **1.00** is perfect, and values **below 0.50** are possible when rankings point the wrong way. |
| **Test-set marker-selection leak** | Using the actual survival outcomes of people reserved for the final test to decide which 28 markers to keep, then grading the model on those exact same people. It is like peeking at the answer key to choose which questions count. |
| **Pure-noise stress test** | Replacing real blood measurements with random numbers that have zero link to survival. Any honest test should score near 0.50; if a procedure scores near 0.70 on pure noise, the evaluation procedure itself is flawed. |
| **Bootstrap percentiles vs. 95% CI** | A bootstrap percentile interval shows the middle spread of resampled scores (not a guaranteed 95% coverage band). Both author analysis files took the 5th–95th percentiles (90% spread) and printed them as a "95% CI". |

### What our audit found

Our audit produced a clear **mixed-evidence** picture—strong external reproduction for diagnosis, but an invalid test-set leak for the survival validation:

1. **External gastric cancer diagnosis reproduced.** On the **95 external people** (63 cancer, 32 controls), the saved 10-metabolite scores reproduced a **0.920 ranking score**, flagging 56 of 63 cancers above 0.5 (or 57 of 63 at or above 0.5 due to 1 tied case) and clearing 24 of 32 controls. Refitting the fixed 10-metabolite panel without the imbalanced first lab batch (without repeating full marker selection) still achieved **0.912–0.925**. Among the **59 external cancer patients** with complete standard blood-marker panels, the 10-metabolite test flagged **52 of 59 (88.1%)** versus **34 of 59 (57.6%)** for the three conventional markers combined. *(Caveat: in reconstructed resampling across 20 training sets, all 142 internal test patients overlapped with training, so only the external 95-person check is independent.)*
2. **The reported survival prediction was not independently validated.** Line-by-line inspection of the survival analysis file confirmed that the researchers measured marker importance directly on the **60 people reserved for the final test** (10 deaths), sorted markers by those test outcomes, picked the top 28, and graded the final model on those exact same 60 people (yielding saved concordance **0.826** and binary outcome ranking **0.832**). Because test outcomes were used to choose markers, performance in new patients remains unknown.
3. **Approximate stress tests confirmed large score inflation—even on pure noise.** Using a reimplemented survival forest across **20 stratified splits** of the 181 patients (23 training / 11 test deaths per split), test-informed top-28 selection averaged **0.673** versus **0.571** for training-only selection (higher in **18 of 20 splits**). Across **10 pure-noise trials** (24 training / 10 test deaths), test-informed selection averaged **0.692** versus **0.487** (higher in **10 of 10 trials**). Because the two arms also differ in ranking sample size and prediction construction, these are approximate stress tests showing how strongly test-outcome selection inflates scores.
4. **Both analysis files mislabeled 90% bootstrap intervals as 95% intervals.** Both took the 5th-to-95th bootstrap percentiles (90% spread) and printed them under a "95% CI" label.

> [!CAUTION]
> **What should I take away?**
>
> This paper has two very different halves. The 10-metabolite diagnostic blood test reproduced on 95 external people and flagged more cancers than three conventional tumor markers among 59 patients with complete measurements.
>
> By contrast, the reported survival prediction was not independently validated because the researchers used the test patients' outcomes when choosing the markers. Performance in new patients remains unknown.
>
> Our verdict is **Mixed Evidence — Prognostic Validation Invalidated**.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Chen et al.* (*Nature Communications*, 2024; PMC10891053), which reports two plasma-metabolomics models for gastric cancer: a **10-metabolite diagnostic classifier (10-DM)** and a **28-metabolite survival model (28-PM)** with reported test concordance 0.83. *Scope disclosure:* Cohort 3 clinical covariates and the authors' legacy 2019 software runtime were not deposited; prognostic checks therefore combine static code inspection, rescoring of saved predictions, and approximate stress tests using a clean survival-forest reimplementation alongside alternative survival models.

### 1. Clinical and scientific question
The study makes two main claims: **(a)** a 10-metabolite plasma panel diagnoses gastric cancer and outperforms conventional serum tumor markers (CA19-9, CA72-4, CEA), and **(b)** a 28-metabolite survival model stratifies gastric cancer prognosis (reported C-index 0.83). Because these two tasks rely on separate cohorts and analysis workflows, each requires independent verification.

### 2. What held up (External Diagnosis — 10-DM)
- **External Cohort 2 discrimination reproduces (see Figure 2):** Rescoring saved external Cohort 2 predictions (**95 people**: 63 cancer, 32 controls) reproduces **AUROC 0.920** (nominal 95% bootstrap percentile interval [0.862, 0.973], Mann–Whitney p = 2.6 × 10⁻¹¹; 56/63 cancers flagged above 0.5 and 57/63 at or above 0.5 due to 1 tied case; 24/32 controls cleared). Fixed-panel retraining excluding the imbalanced first lab batch (205 training people, without repeating upstream feature selection) maintains **AUROC 0.912** to **0.925**.
- **Higher sensitivity than conventional markers on external complete cases:** Among the **59 external cancer patients** with complete CA19-9, CA72-4, and CEA measurements (63/63 score concordance overall), 10-DM flags **52/59 (88.1%)** versus **34/59 (57.6%)** for the 3-marker panel combined (21 vs. 3 discordant, exact McNemar p = **0.00028**).
- **Internal diagnostic caveat:** In reconstructed resampling across 20 training sets from the 426-person discovery cohort, all **142/142** internal test patients appeared in training—so internal test discrimination (**0.967**) is not independently validated, and only the 95-person external set provides an independent diagnostic check.

### 3. What invalidates the reported survival validation (28-PM)
- **Test-outcome feature selection invalidates independent validation (see Figure 1):** Static inspection of the survival workflow confirms that marker importance was computed directly on the **60 patients reserved for the final test** (10 deaths), sorted by test outcomes, swept across panel sizes on test data, truncated to the top 28, and scored on those same 60 patients. Saved risk scores reproduce Harrell concordance **0.826** and binary outcome AUROC **0.832** (cutoff 2.1, log-rank p = 0.00020). Because test outcomes guided marker selection, the reported survival validation is not independent, and performance in new patients remains unknown.
- **Approximate paired stress tests confirm large optimism on real data and pure noise:** Across 20 stratified Cohort 3 splits (181 patients, 34 deaths; 23 training / 11 test deaths per split), test-informed top-28 selection raises survival-forest concordance from **0.571** (training-only selection) to **0.673** (+0.102 mean gain, higher in **18/20 splits**; alternative clean survival models score **0.521–0.620**). On 10 pure-noise trials (24 training / 10 test deaths), test-informed top-28 selection scores **0.692** versus **0.487** (higher in **10/10 trials**). Because the compared arms also differ in ranking sample size (121 vs. 60) and prediction construction, these are approximate stress tests rather than a pure isolation of outcome access.
- **Bootstrap interval mislabeling:** Both published workflows compute 5th–95th percentile intervals (90% spread) and label them "95% CI".

### 4. Clinical and editorial implications
For clinicians, the 28-PM survival risk score should **not** be used for patient risk stratification until independently validated, whereas the 10-DM diagnostic panel warrants prospective multi-center validation (noting that external discrimination alone does not establish clinical utility). For editors, we recommend an editorial **correction of the 28-PM prognostic validation claim** (clarifying that test outcomes were used during marker selection and that independent testing is required) alongside correction of the 90%/95% interval labeling.

### 5. What evidence would resolve the uncertainty
Resolving the prognostic claim requires rebuilding the survival model with strictly training-only marker selection and validating it in a genuinely unseen external survival cohort adjusted for clinical stage and treatment covariates. For 10-DM, prospective validation with pre-locked thresholds and batch-robust calibration is needed.

### Figure 1 · Saved Prognostic Scores vs. Approximate Stress Tests

![Figure 1 · Saved Prognostic Scores vs. Approximate Stress Tests](./figures/fig1_layer1_plain_english.png)

*Top (above dashed divider): Rescored saved risk predictions from the authors' test-selected 28-marker survival model (n=60, 10 deaths; C=0.826). Middle & bottom (restricted axis 0.30–1.00; full concordance scale 0–1, 0.50 = chance): Approximate paired survival-forest stress tests (differing in ranking sample size and prediction construction), where test-informed selection raises mean C-index by +0.102 on 20 Cohort 3 splits (0.673 vs 0.571; 18/20 higher) and by +0.206 on 10 pure-noise trials (0.692 vs 0.487).*

> [!CAUTION]
> **Why the Badge Is 'Mixed Evidence — Prognostic Validation Invalidated'**
>
> The reported 28-PM survival validation is **Invalidated** because test-patient outcomes were used to select the 28 markers—leaving true prognostic performance in new patients unknown. At the same time, external Cohort 2 diagnostic discrimination (10-DM, AUROC 0.920 on 95 people; 52/59 vs. 34/59 sensitivity) reproduces cleanly. Accordingly, this brief recommends a targeted correction of the survival validation claim and independent testing rather than retraction.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the diagnostic provenance checks, static notebook audit, and approximate paired `FastRSF` stress tests reproduced offline by `case_04/reproduce_audit.py` (`audit_metrics.json`, `intermediate_results.json`; see Figure 2).

### Table 2.1 · Summary of Mixed-Evidence Audit Checks

| Check / Analysis Type | Cohort / Artifact | Audit Result | Matched / Provenance Note | Status |
| --- | --- | --- | --- | --- |
| **External 10-DM (Saved)** | Cohort 2 (n = 95; 63 GC, 32 NGC; Fig. 3g) | AUROC **0.9201**; Sens 56/63 (>0.5), 57/63 (≥0.5, 1 tie); Spec 24/32 | No-B1 fixed-panel RF (N = 205): **0.9122** (nb) / **0.9246** (mat); 95% pct [0.862, 0.973] | Reproduces |
| **Diagnostic Provenance** | `discovery_set.xlsx` (N = 426) & `run.ipynb` | **142/142** Test 1 IDs in 20 reconstructed training resamples; LASSO α = 0.005 vs 0.01 | All 4 upstream exclusions verified; internal 0.967 not independent | Caveat |
| **Ext. Complete-Case 3-Bio** | Cohort 2 GC (`id_ex`, N = 59/63; Supp. Fig. 4b) | 10-DM **52/59** (88.1%) vs 3-Bio **34/59** (57.6%) | Discordant 21 vs 3; exact McNemar **p = 0.00028** (63/63 concordant) | Reproduces |
| **28-PM Saved & Code Audit** | `RSF_final.ipynb` & `risk_score.xlsx` (n = 60, 10 deaths; Fig. 4b) | Saved **C = 0.8261** (binary AUC **0.832**); cells 5–10 select on `(Xtest, ytest)` | Youden **2.1027** (Cut 2.1: TP = 9, FN = 1, FP = 15, TN = 35; log-rank p = 0.00020) | Invalidated |
| **Approx. FastRSF Stress** | Cohort 3 (20 splits, 23/11 deaths) & Gaussian (10 trials, 24/10 deaths) | Real: Test **0.6733** vs OOB **0.5711** (+0.1022, **18/20** splits) | Noise: Test **0.6923** vs OOB **0.4867** (**10/10** trials; all-147 **0.4994**) | Optimism |
| **Bootstrap CI Bug** | `run.ipynb` & `RSF_final.ipynb` | Binary-AUROC 90% pct [0.697, 0.951] labeled `'95%CI'` | 95% pct [0.658, 0.963] (applies to binary AUROC, not Harrell C; selection-biased) | Code Bug |

### 1. External 10-DM Diagnostic Verification, Fixed-Panel Refit & Ablation
- **Question answered:** Does the 10-metabolite diagnostic classifier generalize to independent external Cohort 2 (N = 95: 63 GC, 32 NGC) without Batch 1 confounding, and does it outperform conventional serum markers on external-only complete cases?
- **Saved scores & batch-free fixed-panel refit:** Rescoring `model_prediction_results_for_external_test.xlsx` yields **AUROC 0.920139** (Mann–Whitney p = 2.60 × 10⁻¹¹; author displayed 5th–95th percentile [0.868, 0.965]; audit seed = 10 bootstrap 90% percentiles [0.872, 0.964], 95% percentiles [0.862, 0.973]; sensitivity 56/63 at >0.5 vs. 57/63 at ≥0.5 due to 1 tied case; specificity 24/32). Because Cohort 1 shows strong batch-by-case imbalance (χ² = 106.49, p = 7.51 × 10⁻²⁴), we retrained a 200-tree Random Forest strictly on Batch 2+3 (N = 205) using the fixed 10 named metabolites (verifying all 4 upstream poor-peak-shape exclusions, without repeating upstream feature selection), yielding **AUROC 0.9122** (notebook order) and **0.9246** (matrix order). Training-ranked ablation drops external AUROC to **0.8442 / 0.8395** without `Succinate_neg-079` and **0.8361 / 0.8544** without the top 3 metabolites.
- **External complete-case 3-biomarker test & internal provenance caveat:** Matching `Biomarker_clinical.xlsx` to external Cohort 2 (63/63 score concordance; **59/63** cancer patients with complete CA19-9/CA72-4/CEA), `10-DM` achieves **88.1% (52/59)** sensitivity versus **57.6% (34/59)** for the 3-marker panel (21 vs. 3 discordant, exact McNemar p = **0.000277**). In `run.ipynb`, LASSO uses alpha = 0.005 versus 0.01 reported in the paper with nonsequential execution counters; moreover, in reconstructed resampling across 20 training sets from pooled `discovery_set.xlsx` (N = 426), all **142/142** internal Test 1 IDs appear in training, so internal Test 1 AUROC (**0.9672**) is not independently validated.

### 2. Static Code Audit of `RSF_final.ipynb` (Six-Step Leakage Chain)
- **Question answered:** How was the reported 0.83 prognostic test concordance generated?
- **What was found:** Static inspection of `GC_prognosis_model/RSF_final.ipynb` (zero-based cells 5–10 / one-based cells 6–11) confirms: (1) cell 5 fits permutation importance on held-out `(Xtest, ytest)`, (2) cell 6 sorts features by those test importances, (3) cell 7 sweeps feature counts 1–147 on `Xtest_sel`, (4) cell 8 selects the top 28, and (5) cells 9–10 refit and score on `Xtest_sel, ytest`. Rescoring `risk_score.xlsx` (n = 60, 10 deaths) reproduces Harrell concordance **0.826087** and separate binary survival-status AUROC **0.8320**, with cutoff 2.1 (TP = 9, FN = 1, FP = 15, TN = 35; log-rank p = 0.000202) matching the test-set Youden optimum (**2.1027**).

### 3. Approximate Paired `FastRSF` Optimism Stress Tests (Real Data & Pure Noise)
- **Question answered:** How much concordance inflation does test-outcome top-28 selection produce on Cohort 3 and on pure zero-signal Gaussian noise?
- **Functional explanation and qualification:** Keeping saved predictions strictly separate from new experiments, we built a deterministic log-rank `FastRSF` reimplementation and ran paired comparisons across **20 stratified splits** of Cohort 3 (N = 181 unique patients, 34 deaths; 121 train / 23 deaths, 60 test / 11 deaths) and **10 pure Gaussian noise trials** (original 121/60 split with 24 train / 10 test deaths). On Cohort 3, test-informed top-28 selection averages **0.6733** vs. **0.5711** for training-OOB top-28 selection (paired mean gain **+0.1022**, median **+0.0993**, higher in **18/20 splits**; alternative clean benchmarks: all-147 `FastRSF` **0.5407**, Ridge Cox **0.5205**, L1 Cox **0.6199**). On pure Gaussian noise, test-informed top-28 selection averages **0.6923** (range 0.586–0.822) vs. **0.486749** for training-OOB top-28 (higher in **10/10 trials**; all-147 noise **0.4994**). *Qualification:* Because training-OOB (n = 121) and test-informed (n = 60) arms also differ in ranking sample size and OOB vs. direct prediction construction, this paired contrast is an approximate optimism stress test rather than a pure isolation of outcome access alone.

### 4. Bootstrap Percentile Interval Mislabeling (`run.ipynb` & `RSF_final.ipynb`)
- **What happened:** Both author notebooks index `0.05 * len(sorted_scores)` and `0.95 * len(sorted_scores)` (a 90% bootstrap percentile interval, not a guaranteed 95% coverage band) while printing `'95%CI'`. For `risk_score.xlsx`, the binary-status AUROC 90% percentile interval is [0.697, 0.951] versus 95% percentiles [0.658, 0.963]—which applies strictly to binary survival-status AUROC rather than Harrell concordance and does not correct test-selection bias.

### Figure 2 · External Diagnostic Results vs. Prognostic Models

![Figure 2 · External Diagnostic Results vs. Prognostic Models](./figures/fig2_layer2_dual_pillar_comparison.png)

*Left (0–1 scale, AUROC separated from sensitivity): External Cohort 2 saved 10-DM AUROC (0.920, n=95), Batch-1-excluded fixed-panel refits (0.912 notebook order, 0.925 matrix order, without repeating feature selection), and complete-case sensitivity (52/59 = 0.881 vs 34/59 = 0.576, exact McNemar p=0.00028). Right (restricted axis 0.40–1.00; full scale 0–1): Saved 28-PM score (0.826) separated from approximate stress tests and alternative refits (0.520–0.620).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_04/reproduce_audit.py` against commit-pinned `Yangzi-Chen2023/GC_NC-Res` (`20b818cdc1d3`) in `data/case_04/` and written to `audit_metrics.json` and `intermediate_results.json` (see Figure 3).

### 1. Input Artifacts & Provenance
- **Manuscript:** Chen et al., *Nature Communications* (2024), DOI `10.1038/s41467-024-46043-y`, PMCID `PMC10891053`.
- **Deposited repository:** https://github.com/Yangzi-Chen2023/GC_NC-Res (commit `20b818cdc1d3`).
- **Diagnostic inputs:** `Xtrain.xlsx`, `ytrain.xlsx`, `Xtest.xlsx`, `ytest.xlsx`, `Xexternal_test.xlsx`, `yexternal_test.xlsx`, `discovery_set.xlsx`, `model_prediction_results_for_test.xlsx`, `model_prediction_results_for_external_test.xlsx`, `Biomarker_clinical.xlsx`, and `run.ipynb`.
- **Prognostic inputs:** `Xtrain.xlsx`, `ytrain.xlsx`, `Xtest.xlsx`, `ytest.xlsx`, `risk_score.xlsx`, `prognosis_feature_importances.xlsx`, and `RSF_final.ipynb`.

### 2. Model Specifications, Paired Trials & Fallback Tracking
- **Diagnostic fixed-panel refit (`evaluate_diagnostic_panel_refit`):** `RandomForestClassifier(n_estimators=200, random_state=0)` trained on Batch 2+3 (N = 205) using the fixed 10 named metabolites (`PANEL_10DM_NOTEBOOK_ORDER`, without repeating upstream feature selection), confirming all 4 excluded poor-peak-shape candidates (`Glycerate-2P_Glycerate-3P_neg-006`, `Citraconic acid_neg-025`, `Pyridoxine_pos-137`, `Argininosuccinic acid_pos-039`).
- **Approximate paired prognostic stress tests (`run_matched_prognostic_experiments`):** Deterministic log-rank `FastRSF(n_estimators=60, min_split=10, min_leaf=15)` evaluated across 20 stratified Cohort 3 splits (N = 181, 34 deaths; 121 train / 23 deaths, 60 test / 11 deaths) and 10 Gaussian null trials (121/60, 24 train / 10 test deaths). Alternative Cox models with in-fold preprocessing and training-only feature selection use `lifelines.CoxPHFitter` with deduplicated fallback tracking (`prog_ridge_penalties_used = [10.0]`, `prog_lasso_penalties_used = [0.1]`).
- **Bootstrap percentile intervals (`bootstrap_auc_intervals`):** `seed = 10`, `n_boot = 1000` (1000/1000 accepted two-class draws), recording both 5th–95th (90%) and 2.5th–97.5th (95%) percentiles on binary AUROC (distinct from Harrell concordance).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_04
uv run --frozen python case_04/reproduce_audit.py
uv run --frozen python case_04/make_figures.py
```
- **Unstaged artifacts:** Cohort 3 clinical covariates and legacy `scikit-survival` v0.17.1 (`Python` v3.7.4) runtime.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Events / Class Split | Role in Audit |
| --- | --- | --- | --- |
| Diagnostic Cohort 1 (`discovery_set.xlsx`) | 426 participants (284 train, 142 Test 1) | Batch × GC χ² = 106.49 (p = 7.51 × 10⁻²⁴) | Reconstructed 20-resample overlap check (142/142 Test 1 IDs in training) |
| Diagnostic Batch 2+3 refit | 205 training participants | 10 named metabolites (no Batch 1) | Batch-free fixed-panel RF refit & training-ranked ablation |
| External Cohort 2 (`Xexternal_test.xlsx`) | 95 participants (59 complete 3-Bio GC) | 63 GC, 32 NGC | Saved-prediction rescoring & complete-case McNemar test |
| Prognostic Cohort 3 (`Xtrain`/`Xtest`) | 181 unique patients (121 train, 60 test) | 34 deaths (24 train, 10 test orig.; 23/11 splits) | Saved `risk_score.xlsx` rescoring & 20-split paired `FastRSF` |
| Gaussian null simulation | 10 trials × 181 synthetic rows × 147 features | 24 train / 10 test events per trial | Approximate zero-signal demonstration of test-selection optimism |

### Table 3.2 · Diagnostic Pillar Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| External Cohort 2 saved 10-DM AUROC | `diag_ext2_auc` / `diag_ext2_mwu_p` | 0.920139 / 2.60 × 10⁻¹¹ | N = 95; 95% bootstrap pct [0.862466, 0.973214] (90% [0.872308, 0.964218]) |
| External Cohort 2 sensitivity & specificity | `diag_ext2_sens_gt05` / `diag_ext2_sens_ge05` / `diag_ext2_spec` | 0.8889 / 0.9048 / 0.7500 | 56/63 (>0.5), 57/63 (≥0.5, 1 tie), 24/32 NGC (≤0.5) |
| Batch-1-excluded fixed-panel RF refit | `diag_nob1_ext2_auc_nb_order` / `diag_nob1_ext2_auc_mat_order` | 0.912202 / 0.924603 | `diag_nob1_train_n` = 205; fixed 10-DM without re-selecting features |
| Training-ranked metabolite ablation | `diag_ablation_drop1_nb_auc` / `diag_ablation_drop3_nb_auc` | 0.844246 / 0.836062 | Matrix order: 0.839534 (drop 1) / 0.854415 (drop 3) |
| External complete-case 10-DM vs. 3-Bio | `c4_oos_10dm_sens` / `c4_oos_3bio_sens` / `c4_mcnemar_p` | 0.8814 / 0.5763 / 0.000277 | 52/59 vs. 34/59 (discordant 21 vs. 3; `c4_ext_bio_concordance_n` = 63) |
| Internal Test 1 overlap caveat | `diag_test1_auc` / `diag_test1_in_first20_resamples_n` | 0.9672 / 142 | All 142/142 Test 1 IDs in 20 reconstructed training resamples |

### Table 3.3 · Prognostic Pillar & Approximate Stress-Test Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Saved `risk_score.xlsx` Harrell C & AUC | `prog_repro_c` / `prog_repro_auc` / `prog_repro_logrank_p` | 0.826087 / 0.8320 / 0.000202 | n = 60, 10 deaths; `prog_youden_threshold` = 2.102676 (TP 9, FN 1, FP 15, TN 35) |
| Binary-AUROC 90% vs. 95% bootstrap pct | `prog_90ci` / `prog_95ci` | [0.697, 0.951] / [0.658, 0.963] | `rsf_leakage_chain_confirmed` = true; binary AUROC only (not Harrell C) |
| Approx. Cohort 3 `FastRSF` (20 splits) | `prog_leaky_real_c` vs. `prog_lf_rsf_oob28_c` | 0.6733 vs. 0.5711 | 23/11 deaths; `prog_real_paired_mean_diff` = +0.1022 (`prog_real_test_beats_oob_n` = 18/20) |
| Alternative Cohort 3 models (in-fold preprocessing) | `prog_lf_rsf147_c` / `prog_lf_ridge_c` / `prog_lf_lasso_c` | 0.5407 / 0.5205 / 0.6199 | 20-split mean C-indices without test-outcome feature selection |
| Approx. Gaussian null (10 trials) | `prog_noise_leaky28_c` vs. `prog_noise_oob28_c` | 0.6923 vs. 0.486749 | 24/10 deaths; range [0.585921, 0.821946]; `prog_noise_test_beats_oob_n` = 10/10; `prog_noise_rsf147_c` = 0.4994 |

### Figure 3 · Split-by-Split and Trial-by-Trial Concordance Shifts

![Figure 3 · Split-by-Split and Trial-by-Trial Concordance Shifts](./figures/fig3_layer3_paired_trials.png)

*Restricted y-axis 0.25–0.95 (full concordance scale 0–1; 0.50 = chance). Left: Paired Cohort 3 stratified 121/60 splits (20 splits; 23 train / 11 test deaths each; training-OOB mean 0.571 vs test-informed mean 0.673, median paired gain +0.099, higher in 18/20 splits). Right: Paired pure-noise Gaussian N(0,1) trials (10 trials; 24 train / 10 test deaths each; training-OOB mean 0.487 vs test-informed mean 0.692, higher in 10/10 trials).*
