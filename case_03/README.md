# A framework for clinical cancer subtyping from nucleosome profiling of cell-free DNA

**Independent Audit Brief · `CASE_03`** — **Verdict: Headline Conclusion Holds**

*All core audited liquid-biopsy subtyping and cancer-detection claims hold up across independent stress tests.*

- **Paper:** Doebley et al., Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-35076-w](https://doi.org/10.1038/s41467-022-35076-w)
- **Full Text:** [PMC9719521](https://pmc.ncbi.nlm.nih.gov/articles/PMC9719521/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_03_audit_brief.pdf](./case_03_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_03
uv run python case_03/reproduce_audit.py
uv run python case_03/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Bias correction** | `93%–97% improved` | Sequencing-bias correction improved two separate error metrics across 377 transcription-factor profiles (351/377 in breast cancer, 365/377 in healthy donors). |
| **Breast subtyping** | `0.90–0.92 score` | On a 0–1 ranking scale (0.50 = chance, 1.00 = perfect), hormone-receptor subtyping held up in clean internal checks and balanced external validation. |
| **Cancer detection** | `0.86–0.94 score` | Low-coverage blood-test ranking scores reproduced in the multi-cancer cohort (0.941, 423 people) and lung-cancer validation (0.856, 431 people). |

> [!TIP]
> **What did we find?**
>
> All core claims we audited in this liquid-biopsy study held up under independent stress tests. Throughout this brief, discrimination is reported as a **ranking score** on a **0 to 1 scale**, where **0.50 is chance (coin-flip guessing)**, values **below 0.50** are possible (worse than chance), and **1.00 is perfect** separation. The authors' sequencing-bias correction improved measurement consistency across nearly all **377 transcription-factor profiles**, hormone-receptor breast cancer subtyping remained strong after moving scaling inside folds and removing a single-class external subgroup, and low-coverage cancer detection reproduced cleanly—with documented caveats below the 5% tumor-DNA cutoff and under cross-study transfer.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the leakage checks, external validation splits, and transfer controls.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

When cancer cells break down, they release tiny fragments of DNA into the bloodstream. Doctors call this "cell-free DNA," and analyzing it from a blood draw is known as a liquid biopsy.

In breast cancer, knowing whether a tumor is estrogen-receptor positive or negative helps doctors choose hormone therapy—normally requiring an invasive tissue biopsy. The researchers behind this study created a software method called **Griffin** to read subtle DNA packaging patterns around transcription-factor binding profiles, correct a common lab sequencing distortion, and predict both **whether a patient has cancer** and **which breast cancer subtype they have** from a blood sample.

### What was measured and how

Inside cells, DNA wraps around tiny protein spools called nucleosomes. Active transcription-factor binding profiles sit unwrapped and leave recognizable coverage dips in how blood DNA fragments align. However, sequencing machines naturally read some chemical letter combinations (rich in G and C) more efficiently than others, blurring those profiles. Griffin estimates and corrects that fragment-length bias before feeding the summary profiles into a classification model.

Our audit examined the commit-pinned profile matrices and saved validation outputs released by the authors across four datasets:

- **377 transcription-factor profiles** tested for sequencing-bias reduction on two distinct metrics: regression error (RMSE) in metastatic breast cancer and scatter (MAD) in healthy blood donors.
- **254 discovery blood-sample rows from 139 metastatic breast cancer patients:** models trained on all passing rows of training patients and were scored on the first passing sample per held-out patient across 10 repeats of 5-fold cross-validation.
- **71 external breast cancer validation patients** split at the authors' 5% tumor-DNA cutoff: **36 patients** at or above 5% (with overlapping **22-patient** balanced and **15-patient** independent subsets) and **35 patients** below 5%.
- **Low-coverage cancer-detection blood studies:** **423 people** in DELFI internal cross-validation, **287 people** in LUCAS training, and **431 people** (46 cancer cases, 385 controls) in LUCAS validation.

*Scope note:* Raw patient sequencing files are privacy-protected and not public, and a separate prostate-cancer subtyping section of the paper was not included in this audit.

### Key concepts and numbers, explained

A few everyday definitions explain what we checked and why the results held up:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Ranking score / AUROC (0 to 1)** | How often the test gives a higher score to a positive case than to a negative case. Runs from **0 to 1**: **0.50** is chance (a coin flip), values **below 0.50** are possible (worse than chance), **0.90+** indicates strong separation, and **1.00** is perfect. |
| **Cell-free DNA (liquid biopsy)** | Short pieces of DNA floating in blood plasma, coming from both normal cells and—when cancer is present—tumor cells. |
| **Tumor fraction** | The percentage of a patient's blood DNA that came from the tumor. The authors restrict subtyping to samples at or above a 5% cutoff. |
| **Transcription-factor profile** | An averaged DNA-fragment coverage pattern across thousands of binding sites for one gene-regulating protein—not a single DNA location. |
| **Sequencing bias correction** | Lab machines read DNA segments with certain letter compositions unevenly. Correcting this bias by fragment length reduces technical noise so biological patterns stand out. |
| **Data leakage check** | Testing whether fitting a preprocessing step globally or duplicating patients across inner tuning folds inflates the ranking score. |
| **Single-class cohort check** | If an external test combines clinics and one clinic only sent positive cases, the model could pick up clinic differences. Removing that clinic checks whether the signal remains. |

### What our audit found

We ran independent stress tests on the authors' public profile matrices and saved predictions. All four audited pillars held up:

1. **Sequencing-bias correction improved almost every transcription-factor profile.** Correcting fragment-length GC bias lowered regression error in **93.1% of the 377 profiles (351 of 377)** in breast cancer patients and lowered a separate scatter metric (MAD) in **96.8% (365 of 377)** in healthy donors.
2. **Breast cancer subtyping changed minimally under scaling and bootstrap checks.** Across the **254 rows from 139 patients**, moving feature scaling inside each training fold changed the ranking score by only **−0.0003** (**0.9013** vs. **0.9016** global). In 40 patient bootstraps, replacing duplicate-row inner tuning with patient-grouped inner folds changed the mean score by **−0.0015** (**0.8834** vs. **0.8849**).
3. **External validation remained strong after removing a single-class clinic.** Among **36 external patients** at or above 5% tumor DNA, the pooled ranking score was **0.956**, which included a 14-patient clinic with only hormone-receptor-positive cases. Excluding that clinic left **22 balanced patients** and still yielded **0.917** (and **0.821** in the overlapping **15-patient** independent subset). Below the 5% cutoff (**35 patients**), the score fell to **0.394** (worse than chance), supporting caution below the study's cutoff.
4. **Cancer detection reproduced cleanly within studies, with lower cross-study transfer.** Bias correction raised DELFI internal 5×5 validation (**423 people**) by **+0.100** (from **0.841** uncorrected to **0.941** corrected). Training on LUCAS (**287 people**) and testing on LUCAS validation (**431 people**, 46 cancer cases) reached **0.856**—matching the authors' saved predictions (**0.8558**). Training on DELFI and testing directly on LUCAS (**287 people**) dropped to **0.693**, where both training and test cohorts change and batch differences are a possible explanation.

> [!NOTE]
> **What should I take away?**
>
> Griffin's core audited claims—correcting sequencing bias across 377 transcription-factor profiles, subtyping breast cancer above the 5% tumor-DNA cutoff, and detecting cancer in DELFI and LUCAS—all held up under independent stress tests.
>
> Important caveats remain: below the 5% tumor-DNA cutoff the ranking score falls to 0.394 (supporting caution without establishing a biological minimum), cross-study transfer drops to 0.693, and prostate-cancer subtyping was not audited here.
>
> Our verdict is **Holds** (qualified to the audited breast-cancer and cancer-detection matrices).

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Doebley et al.* (*Nature Communications*, 2022; PMC9719521), which introduces Griffin, a fragment-length GC-bias correction and nucleosome-profiling framework for cell-free DNA (cfDNA) cancer detection and breast cancer estrogen-receptor (ER) subtyping. *Scope disclosure:* this audit operates on commit-pinned upstream nucleosome feature matrices and saved prediction tables from the authors' public repository (exact table inventory in Layers 2–3); raw cfDNA BAM files are controlled-access (dbGaP/EGA), castration-resistant prostate cancer (CRPC) subtyping was not re-executed here, and external breast-cancer validation rescores saved predictions.

### 1. Clinical and scientific question
Clinically, this study asks whether ultra-low-pass whole-genome sequencing of plasma cfDNA can reliably **(a)** reduce fragment-length GC sequencing bias across 377 transcription-factor profiles, **(b)** classify ER+ versus ER− metastatic breast cancer (MBC) non-invasively at or above a 5% tumor-fraction (TF) cutoff, and **(c)** distinguish cancer patients from healthy controls.

### 2. What held up
- **Broad GC-bias reduction across 377 transcription-factor profiles:** Griffin's fragment-length GC correction reduces two distinct variability measures—inter-sample regression RMSE in **351 of 377 profiles (93.1%)** in MBC (two-sided Wilcoxon p = 1.0 × 10⁻⁵⁸) and median absolute deviation (MAD) in **365 of 377 profiles (96.8%)** in healthy donors (p = 6.3 × 10⁻⁶²).
- **Stable MBC ER subtyping in discovery (254 rows from 139 patients; see Figure 1):** In 10×5-fold patient-grouped CV (training on all passing rows of training patients and scoring first passing samples of test patients), moving feature scaling inside folds shifts AUROC by **−0.0003** (**0.9013** vs. **0.9016** global; saved discovery summary = **0.8994**). Separately, across 40 patient bootstraps, replacing duplicate-row inner CV with patient-grouped inner tuning shifts mean out-of-bag AUROC by **−0.0015** (**0.8834** vs. **0.8849**).
- **Balanced external MBC validation at TF ≥ 0.05:** Rescoring external predictions at TF ≥ 0.05 yields pooled AUROC **0.956** (n = 36). Removing the single-class Bujak cohort (14 ER+, 0 ER−) preserves **AUROC 0.917** in the overlapping balanced cohort (n = 22) and **0.821** in the overlapping independent subset (n = 15).
- **Cancer detection reproduces within studies:** In 5×5-fold internal CV on DELFI (**n = 423**), GC correction improves AUROC by **+0.100** (**0.941** vs. **0.841** uncorrected; saved summary = **0.946**). Training on LUCAS (**n = 287**) and refitting onto LUCAS validation (**n = 431**, 46 cancer cases) yields **AUROC 0.8558**, matching direct rescoring of the authors' saved 1–2× LUCAS validation predictions (**0.855844**).

### 3. Documented qualifications and scope boundaries
- **Performance below the 5% tumor-fraction cutoff:** Below TF = 0.05 (**n = 35**), external ER subtyping AUROC falls to **0.394**. This supports caution below the study's cutoff without establishing a confirmed biological minimum.
- **Regional coverage vs. central nucleosome dip:** In feature ablation, ±1 kb regional mean coverage alone achieves AUROC **0.902**—matching the full 12-feature model—whereas ±30 bp central coverage alone achieves **0.833**, indicating that broader open-chromatin coverage carries substantial predictive weight alongside the central dip.
- **Cross-cohort transfer and small ER-loss subgroup:** Training on DELFI (**n = 423**) and evaluating on LUCAS (**n = 287**) yields **AUROC 0.693** versus **0.856** for LUCAS-to-validation; because both training and test cohorts change, batch effects are a possible explanation rather than an established causal mechanism. In the small ER-loss subgroup (**9 ER-loss cases**), binary Fisher comparisons against **41 retained-positive** (p = 0.043) and **40 persistently negative** (p = 3.7 × 10⁻⁴) cases are separate from continuous ranking across **50 known primary-positive pairs** (AUROC **0.721**) and **56 expanded primary-positive cases** (**0.745**).

### 4. Clinical and editorial implications
For clinicians, Griffin provides a well-supported computational foundation for cfDNA ER subtyping in metastatic breast cancer at TF ≥ 5%, though clinical deployment would require prospective assay-level validation and calibration across centers. For editors, the commit-pinned matrices and saved predictions enabled thorough independent verification of all audited pillars, earning a qualified **Holds** verdict.

### 5. What evidence would extend verification
Full end-to-end verification beyond the audited scope would require: (1) auditing the unstaged CRPC subtyping matrices, (2) reproducing feature extraction directly from controlled-access raw cfDNA BAM files, and (3) prospective multi-center evaluation testing domain-adaptation strategies for cross-cohort cancer detection.

### Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests

![Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests](./figures/fig1_layer1_plain_english.png)

*Core Griffin ranking scores (0–1 scale; 0.50 = chance) replicate across in-fold scaled MBC discovery CV (0.901, n=139), balanced external validation without Bujak (0.917, n=22), DELFI GC-corrected 5×5 CV (0.941, n=423), and LUCAS validation refit (0.856, n=431 with 46 cases; saved S8 predictions = 0.8558).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> We assign a qualified **Holds** verdict because every core audited claim—GC-bias reduction across 377 transcription-factor profiles (93.1% RMSE / 96.8% MAD, p < 10⁻⁵⁸), in-fold scaled MBC discovery ER subtyping (AUROC 0.9013), balanced external validation without single-class Bujak (AUROC 0.9174, n = 22), and DELFI/LUCAS cancer detection (0.9411 / 0.8558)—survived independent stress tests, with caveats clearly bounded.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the five independent verification checks reproduced offline by `case_03/reproduce_audit.py` (`audit_metrics.json`) against commit-pinned matrices and supplementary tables (`S3`, `S5`, `S6`, `S8`, `S13`, `S14`) in `adoebley/Griffin_analyses` (see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Adversarial Controls

| Claim / Stress Test | Cohort / Scope | Audit Result | Adversarial Control | Status |
| --- | --- | --- | --- | --- |
| **GC Improvement (377 TF Profiles)** | 377 TF profiles (`S3` MBC & `S5` Healthy) | **93.1%** (351/377) RMSE; **96.8%** (365/377) MAD | Two-sided Wilcoxon p = **1.0 × 10⁻⁵⁸** / **6.3 × 10⁻⁶²** | Holds |
| **MBC ER Subtyping Sensitivity** | 254 rows / 139 patients (`S13`) | In-fold CV **0.9013** (global 0.9016, Δ = −0.0003) | 40-draw boot: Grp **0.8834** vs Dup 0.8849 (Δ = −0.0015) | Holds |
| **External Validation (`S14` Saved)** | Overlapping TF ≥ 0.05 (36 / 22 / 15); TF < 0.05 (35) | Pooled **0.9564** → No-Bujak **0.9174** | Indep. (n = 15) **0.8214**; TF < 0.05 (n = 35) **0.3939** | Holds |
| **DELFI CV & LUCAS Validation** | DELFI n=423; LUCAS train n=287, val n=431 (46 cases) | DELFI GC **0.9411** (uncorr **0.8409**) | LUCAS refit **0.8558** (`S8` saved **0.8558**); DELFI→LUCAS (n=287) **0.6931** | Holds |
| **Feature Ablation & ER-Loss** | ±1 kb vs central; 9 loss vs 41 +/+, 40 −/− | Mean-only **0.9021** vs central **0.8330** | Fisher p = 0.043 / 3.7 × 10⁻⁴; AUROC **0.7209** (n=50) / **0.7447** (n=56) | Caveat |

### 1. Fragment-Length GC Bias Correction Across 377 Transcription-Factor Profiles
- **Question answered:** Does Griffin's fragment-length GC correction systematically reduce technical variance across 377 transcription-factor binding-site (TFBS) profiles?
- **Data used and result:** Using `S3_MBC_TFBS_GC_correction.tsv` (377 TF profiles in MBC) and `S5_HD_MAD_scores.tsv` (377 TF profiles in healthy donors), paired two-sided Wilcoxon signed-rank tests (automatic method selection in `scipy.stats.wilcoxon`) confirm lower regression RMSE in **351/377 profiles (93.10%)** (p = **1.04 × 10⁻⁵⁸**) and lower healthy-donor MAD in **365/377 profiles (96.82%)** (p = **6.28 × 10⁻⁶²**). These two percentages evaluate different variability metrics in different cohorts.

### 2. MBC ER Subtyping Scaling & Bootstrap Sensitivity (254 Rows from 139 Patients)
- **Question answered:** How sensitive is the MBC ER+ vs. ER− discovery AUROC (~0.90) to global feature scaling and patient duplication inside bootstrap inner cross-validation?
- **What changed and why it matters:** The discovery matrix contains **254 passing sample rows from 139 unique patients**. In 10 repeats of 5-fold patient-grouped stratified CV (`LogisticRegression(class_weight='balanced', C=0.1)`), models train on all passing rows of training patients and evaluate on the first passing sample per test patient. Moving `StandardScaler` strictly inside each training fold shifts AUROC by **−0.0003** (**0.9013** in-fold vs. **0.9016** global; `S13` saved summary = **0.8994**, published bootstrap median = **0.8915**). Disabling GC correction lowers in-fold CV AUROC by **−0.0239** to **0.8774**.
- **Patient-grouped inner-CV bootstrap test (40 draws):** Separately, across 40 paired patient bootstraps tuning `C` across `[1e-4 .. 100]`, we contrasted naive `StratifiedKFold(5)` on duplicated bootstrap rows against a grouped workflow that deduplicates patients, applies `StandardScaler` on the unique training patients *before* inner tuning, tunes `C` via unweighted `GroupKFold(5)`, and applies bootstrap multiplicity `sample_weight` to the **final fit only**. This shifts mean out-of-bag AUROC by **−0.0015** (**0.8834** grouped vs. **0.8849** duplicate). Because scaling occurs before inner tuning and tuning is unweighted, this check bounds duplication optimism without claiming complete elimination of all possible leakage.
- **Feature-group ablation:** Restricting the 12-feature model to the 4 ±1 kb `mean_coverage` features yields AUROC **0.9021**, whereas restricting to the 4 ±30 bp `central_coverage` features yields **0.8330** (Δ = −0.0691), showing that ±1 kb regional accessibility carries substantial classification signal alongside the central nucleosome dip.

### 3. External MBC Validation & ER-Loss Subgroup (`S14` and `S13` Saved Predictions)
- **Question answered:** Does external validation survive removal of the single-class Bujak cohort (14 ER+, 0 ER−), and how does performance behave below 5% tumor fraction?
- **What happened:** Filtering `S14_MBC_validation_subtyping.tsv` to first unique samples per patient at TF ≥ 0.05 yields pooled AUROC **0.9564** (**n = 36**). Within this overlapping validation set, excluding Bujak leaves **n = 22** balanced external patients and preserves **AUROC 0.9174** (Δ = −0.0390), and the overlapping standalone `Independent_MBC_cohort` (**n = 15**) achieves **0.8214**. Below the 5% cutoff (TF < 0.05, **n = 35**), AUROC drops to **0.3939**, supporting caution below the study's eligibility cutoff without establishing a confirmed biological minimum.
- **ER-loss binary tests vs. ranking analyses (`S13`, TF ≥ 0.10):** Binary Fisher's exact tests compare predicted ER+ rates for the **9 ER-loss cases** (primary ER+, metastasis ER−) against **41 retained-positive cases** (ER+/+, p = **0.0432**) and **40 persistently negative cases** (ER−/−, p = **3.66 × 10⁻⁴**). Separately, continuous ranking of `median_probability_ER+` among primary-ER+ patients yields AUROC **0.7209** across **50 known primary-positive pairs** (9 loss + 41 retained-positive) and **0.7447** across **56 expanded primary-positive cases** (including 6 imputed/unknown-metastasis labels).

### 4. Cancer Detection: DELFI Internal CV, LUCAS Validation Refit vs. `S8`, and Cross-Cohort Transfer
- **Question answered:** Does GC correction boost cancer detection from 1–2× WGS cfDNA, and how do within-study and cross-study evaluations compare?
- **What happened:** Using 30,000-site TFBS profiles with in-fold `StandardScaler`, 80%-variance `PCA`, and L2 `LogisticRegression(C=0.01)`, DELFI internal 5×5-fold CV (**n = 423**: 208 cancer, 215 healthy) achieves **AUROC 0.9411** with GC correction (matching saved `S6` **0.9463**) versus **0.8409** uncorrected (**+0.1002** GC gain). Refitting the model on LUCAS training (**n = 287**) and evaluating on LUCAS validation (**n = 431**, 46 cancer cases, 385 controls) yields **AUROC 0.8558** (`c4_lucas_val_auc`), independently agreeing with direct scoring of `S8_LUCAS_Validation_cohort_predictions.tsv` saved 1–2× WGS predictions (**0.855844**, `c4_lucas_s8_auc`). Training on DELFI (**n = 423**) and evaluating on LUCAS (**n = 287**) yields **0.6931**; because both the training and test cohorts differ from the LUCAS-to-validation comparison, inter-study batch effects are a possible explanation alongside cohort composition differences.

### Figure 2 · Scaling & Bootstrap Sensitivity, GC Correction Gain & Cross-Cohort Shift

![Figure 2 · Scaling & Bootstrap Sensitivity, GC Correction Gain & Cross-Cohort Shift](./figures/fig2_layer2_stress_tests.png)

*Left: Moving feature scaling inside folds shifts MBC discovery CV by −0.0003 (0.9016 → 0.9013), and replacing duplicate-row inner CV with GroupKFold(5) across 40 patient bootstraps shifts mean OOB AUROC by −0.0015 (0.8849 → 0.8834). Right: GC correction boosts DELFI 5×5 CV by +0.100 (0.841 → 0.941, n=423), LUCAS→Validation refit reaches 0.856 (n=431, 46 cases), and DELFI→LUCAS transfer scores 0.693 (n=287).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_03/reproduce_audit.py` against commit-pinned `adoebley/Griffin_analyses` tables in `data/case_03/` (SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (27 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Doebley et al., *Nature Communications* (2022), DOI `10.1038/s41467-022-35076-w`, PMCID `PMC9719521`.
- **Deposited repository:** https://github.com/adoebley/Griffin_analyses
- **Staged matrices & saved tables:** `S3_MBC_TFBS_GC_correction.tsv`, `S5_HD_MAD_scores.tsv`, `5e-4_qval_reformatted.txt`, `uncorrected_5e-4_qval_reformatted.txt`, `S13_MBC_subtyping.tsv`, `5e-4_qval.AUC_CI.txt`, `S14_MBC_validation_subtyping.tsv`, `S6_DELFI_cohort_predictions.tsv`, `S8_LUCAS_Validation_cohort_predictions.tsv`, `30000-sites_reformatted.txt`, `uncorrected_reformatted.txt`, `30000-sites_LUCAS_reformatted.txt`, and `30000-sites_validation_reformatted.txt`.

### 2. Model Specifications & Seeds
- **GC-bias paired tests (`evaluate_gc_bias_correction`):** `scipy.stats.wilcoxon(uncorr, gc)` (two-sided, automatic method selection) across 377 TF profiles in `S3` (MBC RMSE) and `S5` (healthy MAD).
- **MBC ER subtyping CV (`_eval_mbc_cv`):** `RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)` grouped by `patient_id` over 254 passing rows from 139 patients (training on all passing rows of training patients, evaluating `first_passing_sample == 1` in test folds), `StandardScaler` inside each fold, `LogisticRegression(class_weight='balanced', C=0.1, max_iter=500)`.
- **Paired bootstrap inner-CV check (`evaluate_mbc_discovery`):** 40 patient-level bootstraps (`RandomState(42)`) tuning `C` in `[1e-4 .. 100]`, contrasting `StratifiedKFold(5)` on duplicated rows against a grouped path that fits `StandardScaler` on unique sampled training patients before unweighted `GroupKFold(5)` tuning and applies `sample_weight` to the final `LogisticRegression` fit only.
- **DELFI / LUCAS cancer detection (`_eval_cd_cv`, `_eval_cd_xfer`, `S8` rescoring):** In-fold `StandardScaler` → `PCA(n_components=0.80, svd_solver='full')` → `LogisticRegression(class_weight='balanced', C=0.01, max_iter=500)`; 5×5-fold CV (`random_state=42`) on DELFI (n = 423); refit LUCAS (n = 287) → LUCAS Validation (n = 431, 46 cases) (`c4_lucas_val_auc`) alongside direct scoring of saved `S8` 1–2× WGS predictions (`c4_lucas_s8_auc` = 0.855844); and refit DELFI (n = 423) → LUCAS (n = 287) (`c4_delfi_to_lucas_auc`).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_03
uv run --frozen python case_03/reproduce_audit.py
uv run --frozen python case_03/make_figures.py
```
- **Unstaged artifacts:** Controlled-access raw cfDNA BAM sequencing files (dbGaP/EGA) and castration-resistant prostate cancer (CRPC) subtyping matrices.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Class Balance / Scope | Role in Audit |
| --- | --- | --- | --- |
| GC correction TFBS panels | 377 transcription-factor profiles | MBC RMSE (`S3`) & Healthy MAD (`S5`) | Two-sided Wilcoxon tests (separate metrics) |
| MBC discovery cohort | 254 passing rows / 139 patients | TF ≥ 0.05; 74 ER+, 65 ER− (first passing) | In-fold vs. global CV, 40-bootstrap check, feature ablation |
| S14 external validation (TF ≥ 0.05) | Overlapping: 36 pooled, 22 no-Bujak, 15 indep. | Bujak had 14 ER+, 0 ER−; no-Bujak 11/11 | Saved-prediction rescoring & single-class sensitivity |
| S14 external validation (TF < 0.05) | 35 patients | 24 ER+, 11 ER− (below study cutoff) | Supports caution below 5% cutoff (AUROC 0.3939) |
| DELFI & LUCAS cancer detection | DELFI 423; LUCAS train 287; LUCAS val 431 | DELFI 208/215; LUCAS val 46 cases / 385 ctrl | 5×5 DELFI CV, LUCAS→Val refit + S8, DELFI→LUCAS (n=287) |

### Table 3.2 · GC Correction & MBC Discovery/Validation Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| MBC TFBS GC RMSE improvement | `c1_rmse_imp_frac` / `c1_rmse_p` | 0.9310 / 1.04 × 10⁻⁵⁸ | 351 of 377 TF profiles improved (two-sided Wilcoxon) |
| Healthy donor GC MAD improvement | `c1_mad_imp_frac` / `c1_mad_p` | 0.9682 / 6.28 × 10⁻⁶² | 365 of 377 TF profiles improved (two-sided Wilcoxon) |
| MBC discovery in-fold vs. global CV | `c2_clean_cv_auc` / `c2_global_cv_auc` | 0.9013 / 0.9016 | Scaling Δ = −0.0003 (`c2_s13_auc` = 0.8994, `c2_boot_med_auc` = 0.8915) |
| MBC uncorrected & feature ablation | `c2_uncorr_cv_auc` / `c2_mean_only_auc` / `c2_cent_only_auc` | 0.8774 / 0.9021 / 0.8330 | GC gain +0.0239; ±1 kb mean coverage matches 12-feature CV |
| MBC 40-bootstrap dup vs. GroupKFold | `c2_boot_dup_auc` / `c2_boot_grp_auc` | 0.8849 / 0.8834 | Bootstrap Δ = −0.0015 (scaled before tuning; final-fit weights only) |
| S14 external validation (TF ≥ 0.05 & < 0.05) | `c3_val_auc_n36` → `c3_val_nobuj_auc_n22` | 0.9564 → 0.9174 | `c3_val_indep_auc_n15` = 0.8214; `c3_val_lowtf_auc_n35` = 0.3939 |

### Table 3.3 · Cancer Detection & ER-Loss Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| DELFI internal 5×5 CV (n = 423) | `c4_delfi_gc_cv_auc` / `c4_delfi_uncorr_cv_auc` | 0.9411 / 0.8409 | +0.1002 GC gain (`c4_delfi_s6_auc` = 0.9463) |
| LUCAS val refit (n = 431, 46 cases) & S8 saved | `c4_lucas_val_auc` / `c4_lucas_s8_auc` | 0.8558 / 0.855844 | Refit from LUCAS (n = 287) matches S8 saved 1–2× predictions |
| Cross-cohort DELFI → LUCAS (n = 287) | `c4_delfi_to_lucas_auc` | 0.6931 | Both train (DELFI) and test (LUCAS) change; batch shift possible |
| ER-loss Fisher (9 vs 41 +/+, 40 −/−) & ranking | `c5_erloss_auc_known` / `c5_erloss_auc_imp` | 0.7209 / 0.7447 | Ranking: 50 known / 56 expanded; Fisher `c5_erloss_p_pp` = 0.0432, `c5_erloss_p_mm` = 3.66 × 10⁻⁴ |
