# Metabolomic machine learning predictor for diagnosis and prognosis of gastric cancer

**Independent Audit Brief · `CASE_04`** — **Mixed Evidence — Prognostic Validation Invalidated**

- **Paper:** Chen et al., Nature Communications (2024)
- **Published:** Nature Communications (2024)
- **DOI:** [10.1038/s41467-024-46043-y](https://doi.org/10.1038/s41467-024-46043-y)
- **Full Text:** [PMC10891053](https://pmc.ncbi.nlm.nih.gov/articles/PMC10891053/)
- **Audit Date:** 2026-12-28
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
| **Matched FastRSF Gap** | `0.673 vs 0.571` | Test-informed vs OOB top-28 (+0.102; higher in 18/20 splits; saved 0.826) |
| **Matched Gaussian Null** | `0.692 vs 0.487` | Test-informed top-28 vs OOB top-28 on noise (all-147 noise 0.499) |
| **External 10-DM** | `AUROC = 0.920` | Saved Cohort 2 (n=95); fixed-panel no-B1 0.912–0.925; CC McNemar p=0.00028 |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Chen et al.* (*Nature Communications*, 2024, `PMC10891053`, `Yangzi-Chen2023/GC_NC-Res`), an unretracted study (223 citations) presenting two co-equal plasma-metabolomics models for gastric cancer: a **10-metabolite diagnostic model (`10-DM`)** and a **28-metabolite prognostic model (`28-PM`)**. *Scope disclosure:* Cohort 3 clinical covariates and the authors' legacy `scikit-survival` v.0.17.1 (`Python` v.3.7.4) runtime are unstaged; prognostic stress-tests use an approximate custom `FastRSF` reimplementation and alternative penalized Cox models alongside static inspection of `RSF_final.ipynb` and rescoring of saved predictions.
>
> - **Layer 1 (Plain English):** Separates reproducible external diagnostic discrimination (`10-DM`, Cohort 2 AUROC 0.920, Fig. 3g / Supplementary Fig. 3) from invalid prognostic validation (`28-PM`, Fig. 4b, where `RSF_final.ipynb` selects features on held-out test outcomes).
> - **Layer 2 (Methodological Walkthrough):** Diagnostic feature-selection provenance (`discovery_set.xlsx`), explicit external complete-case comparison (`N = 59 / 63`, Supplementary Fig. 4b), matched paired `FastRSF` real/Gaussian checks, and the 90%-mislabeled-as-95% bootstrap CI bug.
> - **Layer 3 (Technical & Traceability Proof):** Full claim-to-code provenance (`evidence.json`), paired trial rows and training-ranked diagnostic ablations (`intermediate_results.json`), and interactive walkthrough (`analysis.ipynb`) importing `case_04/reproduce_audit.py`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Chen et al. (2024) developed two co-equal plasma metabolomics models for gastric cancer: a 10-metabolite diagnostic classifier (`10-DM`, Fig. 3g and Supplementary Fig. 3) and a 28-metabolite Random Survival Forest (`28-PM`, Fig. 4b, reported test C-index 0.83). Auditing the authors' public GitHub repository (`Yangzi-Chen2023/GC_NC-Res`) yields **mixed evidence**: external diagnostic discrimination reproduces on Cohort 2 (though internal feature selection has resampling overlap and external discrimination does not by itself establish clinical utility), whereas **the co-equal `28-PM` prognostic validation is invalidated by test-set feature selection in `RSF_final.ipynb`** (see Figure 1). *(Scope disclosure: `scikit-survival` v.0.17.1 / `Python` v.3.7.4 and Cohort 3 clinical covariates are unstaged; prognostic stress-tests use a matched custom `FastRSF` approximation and alternative Cox models rather than an exact author-environment replay.)*

Four verified findings define the mixed-evidence outcome:

1. **External `10-DM` diagnostic discrimination reproduces, with provenance caveats (Fig. 3g, Supplementary Fig. 3 & 4b):** Saved predictions on external Cohort 2 (N = 95; 63 GC, 32 NGC) reproduce **AUROC 0.920** (author `run.ipynb` displays 5th–95th percentile `[0.868, 0.965]`; audit seed = 10 nominal 90% `[0.872, 0.964]`, nominal 95% `[0.862, 0.973]`; sensitivity 56/63 at >0.5, 57/63 at ≥0.5; specificity 24/32). Fixed-panel retraining without Batch 1 (N = 205, all 10 named metabolites, confirming all 4 poor-peak-shape exclusions) yields **AUROC 0.912** (notebook order) to **0.925** (matrix order), and training-ranked ablation drops AUROC to 0.844/0.840 without Succinate and 0.836/0.854 without the top 3. On external-only complete-case conventional biomarker panels (N = 59 / 63 GC), `10-DM` flags **52/59 (88.1%)** vs. **34/59 (57.6%)** for CA19-9/CA72-4/CEA (discordant 21 vs. 3, exact McNemar p = 0.00028). However, `discovery_set.xlsx` pools all 426 Cohort 1 participants so all 142/142 internal Test 1 patients appear in the union of the first 20 resampled training sets (internal AUROC 0.967 is not independently validated), and `run.ipynb` uses LASSO alpha = 0.005 vs. 0.01 in the paper with nonsequential counters.
2. **`RSF_final.ipynb` selects prognostic features directly on test outcomes:** Static inspection of `GC_prognosis_model/RSF_final.ipynb` (zero-based cells 5–10 / one-based cells 6–11) confirms cell 5 runs `perm.fit(Xtest, ytest)`, cell 6 sorts those test rankings, cell 7 sweeps feature counts on test data, cell 8 selects the top 28, and cells 9–10 refit and score on test data. Rescored separately, `risk_score.xlsx` (n = 60, 10 deaths) gives Harrell C = 0.8261 and binary survival-status AUROC = 0.832 (ignoring censoring), with cutoff 2.1 (TP = 9, FN = 1, FP = 15, TN = 35, log-rank p = 0.00020) consistent with test Youden optimum 2.1027. A notebook comment records a 147-feature score of 0.660458 (comment provenance only, alongside a stale 12-feature comment and nonsequential counters).
3. **Matched paired `FastRSF` comparisons approximate test-selection optimism (with OOB/sample-size qualification):** Kept strictly separate from saved predictions, comparing test-informed vs. training-OOB top-28 selection within custom `FastRSF` across 20 Cohort 3 splits (N = 181 unique patients, 34 deaths; each split 121 train / 23 deaths, 60 test / 11 deaths) raises mean C-index from **0.571** to **0.673** (paired gain **+0.102**, median **+0.099**, higher in **18/20 splits**; alternative leak-free models score 0.521–0.620). Because the training-OOB and test-informed arms also differ in ranking sample size (n = 121 vs. 60) and OOB vs. direct prediction construction, this paired contrast is an approximate optimism stress-test rather than a pure isolation of outcome access alone. On matched Gaussian noise (10 trials, original 24/10 death partition), test-informed top-28 selection scores **0.692** vs. **0.487** for training-OOB top-28 (all-147 noise: **0.499**).
4. **Bootstrap CIs mislabel 90% intervals as 95% CIs:** Both `run.ipynb` and `RSF_final.ipynb` compute 5th–95th percentiles and label them `'95%CI'`. For `risk_score.xlsx`, the binary-status AUROC interval is `[0.697, 0.951]` (90%) vs. `[0.658, 0.963]` (nominal 95%), which is an interval for binary AUROC rather than Harrell C-index and does not repair test-selection bias.

### Figure 1 · Plain-English Summary: Saved Author Predictions vs. Matched Feature-Selection Contrasts

![Figure 1 · Plain-English Summary: Saved Author Predictions vs. Matched Feature-Selection Contrasts](./figures/fig1_layer1_plain_english.png)

*Top (above dashed divider): Rescored saved risk_score.xlsx predictions from the authors' test-selected 28-PM RSF (n=60, 10 deaths; C=0.826). Bottom: Matched custom FastRSF dot-plot comparisons anchored at 0.50 (fixed k=28), where test-informed selection raises mean C-index over training-OOB selection by +0.102 on Cohort 3 (0.673 vs 0.571; higher in 18/20 splits) and by +0.206 on pure Gaussian noise (0.692 vs 0.487).*

> [!CAUTION]
> **Why the Badge Is 'Mixed Evidence — Prognostic Validation Invalidated'**
>
> The automated cluster classification is **Invalidated** on the co-equal `28-PM` prognostic pillar because `RSF_final.ipynb` performs feature selection directly on held-out test outcomes (zero-based cells 5–10 / one-based cells 6–11), invalidating the reported 0.83 test validation claim. At the same time, external Cohort 2 diagnostic discrimination (`10-DM`, AUROC 0.920) reproduces on saved scores and fixed-panel Batch 2+3 retraining (0.912–0.925), so this brief presents a strictly mixed-evidence assessment without issuing an editorial retraction recommendation.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced offline by `case_04/reproduce_audit.py` and interactively in `case_04/analysis.ipynb` (`audit_metrics.json`, `intermediate_results.json`, `evidence.json`; see Figure 2).

| Check / Analysis Type | Cohort / Artifact | Audit Result | Matched / Provenance Note | Status |
| --- | --- | --- | --- | --- |
| **External 10-DM (Saved)** | Cohort 2 (n=95; 63 GC, 32 NGC; Fig. 3g) | AUROC **0.9201**; Sens 56/63 (>0.5), 57/63 (≥0.5); Spec 24/32 | No-B1 RF (N=205): **0.9122** (nb) / **0.9246** (mat); Author CI `[0.868, 0.965]`, Audit 95% `[0.862, 0.973]` | Reproduces |
| **Diagnostic Provenance** | `discovery_set.xlsx` (N=426) & `run.ipynb` | **142/142** Test 1 IDs in first 20 resamples; LASSO α=0.005 vs 0.01 | All 4 upstream exclusions verified; internal 0.967 not independent | Caveat |
| **Ext. Complete-Case 3-Bio** | Cohort 2 GC (`id_ex`, N=59/63; Supp. Fig. 4b) | 10-DM **52/59** (88.1%) vs 3-Bio **34/59** (57.6%) | Discordant 21 vs 3; exact McNemar **p = 0.00028** (63/63 concordant) | Reproduces |
| **28-PM Saved & Code Audit** | `RSF_final.ipynb` & `risk_score.xlsx` (n=60, 10 deaths; Fig. 4b) | Saved **C = 0.8261** (separate binary AUC **0.832**); 0-based cells 5–10 select on `(Xtest, ytest)` | Youden **2.1027** (Cut 2.1: TP=9, FN=1, FP=15, TN=35; log-rank p=0.00020) | Invalidated |
| **Matched FastRSF (Approx.)** | Cohort 3 (N=181, 34 deaths; 20 splits: 23/11) & Gaussian (10 trials: 24/10) | Real: Test **0.673** vs OOB **0.571** (+0.102, **18/20** splits) | Gaussian: Test **0.692** vs OOB **0.487** (all-147 **0.499**) | Optimism |
| **Bootstrap CI Bug** | `run.ipynb` & `RSF_final.ipynb` | Prognostic binary-AUROC 90% CI `[0.697, 0.951]` labeled `'95%CI'` | Nominal 95% binary-AUROC CI `[0.658, 0.963]` (not Harrell C; still selection-biased) | Code Bug |

### Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Models

![Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Models](./figures/fig2_layer2_dual_pillar_comparison.png)

*Left (zero-based scale, AUROC separated from sensitivity): External Cohort 2 saved 10-DM AUROC (0.920), Batch-1-excluded fixed-panel refits (0.912 notebook order, 0.925 matrix order), and external complete-case sensitivity (52/59 = 0.881 vs 34/59 = 0.576, exact McNemar p=0.00028). Right (dot plot anchored at 0.50): Saved 28-PM score (0.826, above dashed divider) vs matched FastRSF and alternative leak-free models (0.520–0.620).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run --frozen python case_04/reproduce_audit.py` and interactively in `case_04/analysis.ipynb` (`audit_metrics.json`, `intermediate_results.json`, `evidence.json`, `claims_metadata.json`; see Figure 3) using commit-pinned `Yangzi-Chen2023/GC_NC-Res` (`20b818cdc1d3`) in `data/case_04/`.

### 1. Traceable Functions, Cohorts & Paired Trial Recovery (`reproduce_audit.py` ↔ `analysis.ipynb`)
- **Diagnostic Pillar (`audit_diagnostic_cohorts_and_saved_predictions`, `evaluate_diagnostic_panel_refit`, `run_diagnostic_ablation_sensitivity`):** Saved Test 1 AUROC = 0.9672 (not independently validated: 142/142 Test 1 IDs appear in the first 20 batch-stratified resamples of `discovery_set.xlsx`; `run.ipynb` uses LASSO `alpha=0.005` vs paper `0.01`, execution counters `[17, 13, 35, 15, 18, 36, 42, 52, 44, 45, 50]`). Saved Cohort 2 (N = 95) AUROC = 0.920139 (author displayed 5th–95th percentile `[0.868, 0.965]`; audit seed = 10 nominal 90% `[0.872308, 0.964218]`, nominal 95% `[0.862466, 0.973214]`, 1000/1000 draws; GC >0.5 = 56/63, ≥0.5 = 57/63; NGC ≤0.5 = 24/32). Named-column fixed-panel Batch 2+3 RF retraining (N = 205, 200 trees, seed = 0, verifying all 10 named metabolites against `run.ipynb` cell 8 output and confirming all 4 poor-peak-shape exclusions `Glycerate-2P_Glycerate-3P_neg-006`, `Citraconic acid_neg-025`, `Pyridoxine_pos-137`, `Argininosuccinic acid_pos-039`): external AUROC = 0.912202 (notebook order) and 0.924603 (matrix order); training-ranked ablation drops AUROC to 0.844246 / 0.839534 without `Succinate_neg-079` and 0.836062 / 0.854415 without the top 3. External-only complete-case 3-biomarker comparison (`id_ex`, 63/63 score concordance, N = 59/63 complete, 4 missing excluded): 10-DM 52/59 vs 3-Bio 34/59 (2x2 McNemar: both+ = 31, 10-DM-only = 21, 3-Bio-only = 3, both− = 4; exact binomial p = 0.000277).
- **Prognostic Pillar (`inspect_author_notebooks`, `rescore_saved_prognostic_predictions`, `run_matched_prognostic_experiments`):** `RSF_final.ipynb` (zero-based cells 5–10 / one-based cells 6–11; counters `[1..11, 13, 15, 19, 20, 21]`) runs `perm.fit(Xtest, ytest)` (cell 5), sorts test rankings (cell 6), sweeps feature counts on test data (cell 7), selects top 28 (cell 8), and refits/scores on test data (cells 9–10); notebook-comment 147-feature C = 0.660458 and stale 12-feature comment noted. Rescored separately, saved `risk_score.xlsx` (n = 60, 10 deaths) gives Harrell C = 0.826087, separate binary survival-status AUROC = 0.8320 (90% CI `[0.697115, 0.950617]`, nominal 95% CI `[0.657682, 0.962894]`), Youden optimum = 2.102676 (cutoff > 2.1: TP = 9, FN = 1, FP = 15, TN = 35, log-rank p = 0.000202). Matched custom `FastRSF` (fixed k = 28, 20 stratified Cohort 3 splits on N = 181 unique patients / 34 deaths, each split 121 train / 23 deaths and 60 test / 11 deaths; per-split paired rows, seeds, metabolite frequencies, and Cox warning/fallback statuses exported in `intermediate_results.json`): test-informed mean C = 0.6733 vs training-OOB mean C = 0.5711 (paired mean diff = +0.1022, median = +0.099311, test-informed higher in 18/20 splits); alternative leak-free models: RSF-147 = 0.5407, Ridge Cox = 0.5205, L1 Cox = 0.6199. Matched Gaussian simulation (10 trials, original 121/60 partition with 24/10 deaths): test-informed top-28 = 0.6923 vs training-OOB top-28 = 0.486749 (all-147 = 0.4994).
- **Tolerances:** Locked Python 3.11 `arm64` scalar tolerance `1e-6` (`1e-4` cross-platform).

### Figure 3 · Paired Split-by-Split & Trial-by-Trial Concordance Recovery

![Figure 3 · Paired Split-by-Split & Trial-by-Trial Concordance Recovery](./figures/fig3_layer3_paired_trials.png)

*Left: Paired Cohort 3 stratified 121/60 splits (20 splits; 23 train / 11 test deaths each; training-OOB mean 0.571 vs test-informed mean 0.673, median paired gain +0.099, higher in 18/20 splits). Right: Paired pure-noise Gaussian N(0,1) trials (10 trials; 24 train / 10 test deaths each; training-OOB mean 0.487 vs test-informed mean 0.692, higher in 10/10 trials). Legends placed above plot areas to avoid occluding data markers.*
