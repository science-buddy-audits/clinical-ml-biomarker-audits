# Metabolomic machine learning predictor for diagnosis and prognosis of gastric cancer

**Independent Audit Brief · `CASE_04`** — **Mixed Evidence — Prognostic Validation Invalidated**

- **Paper:** Chen et al., Nature Communications (2024)
- **Published:** Nature Communications (2024)
- **DOI:** [10.1038/s41467-024-46043-y](https://doi.org/10.1038/s41467-024-46043-y)
- **Full Text:** [PMC10891053](https://pmc.ncbi.nlm.nih.gov/articles/PMC10891053/)
- **Audit Date:** 2026-12-27
- **PDF Brief:** [case_04_audit_brief.pdf](./case_04_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`make_figures.py`](./make_figures.py) · [`explore.ipynb`](./explore.ipynb)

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
> This brief audits *Chen et al.* (*Nature Communications*, 2024, `PMC10891053`, `Yangzi-Chen2023/GC_NC-Res`), an unretracted study (223 citations) presenting two co-equal plasma-metabolomics models for gastric cancer: a **10-metabolite diagnostic model (`10-DM`)** and a **28-metabolite prognostic model (`28-PM`)**. *Scope disclosure:* Cohort 3 Table 1 clinical covariates and `scikit-survival` are unstaged; prognostic modeling uses an approximate custom `FastRSF` reimplementation and alternative penalized Cox models alongside static inspection of `RSF_final.ipynb` and rescoring of saved predictions.
>
> - **Layer 1 (Plain English):** Separates reproducible external diagnostic discrimination (`10-DM`, Cohort 2 AUROC 0.920, distinct from clinical utility) from invalid prognostic validation (`28-PM`, where `RSF_final.ipynb` selects features on held-out test outcomes).
> - **Layer 2 (Methodological Walkthrough):** Diagnostic feature-selection provenance (`discovery_set.xlsx`), explicit external complete-case comparison (`N = 59 / 63`), matched paired `FastRSF` real/Gaussian checks, and the 90%-mislabeled-as-95% bootstrap CI bug.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_04/reproduce_audit.py` (`audit_metrics.json`, `evidence.json`, `claims_metadata.json`) on `Yangzi-Chen2023/GC_NC-Res`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Chen et al. (2024) developed two co-equal plasma metabolomics models for gastric cancer: a 10-metabolite diagnostic classifier (`10-DM`) and a 28-metabolite Random Survival Forest (`28-PM`, reported test C-index 0.83). Auditing the authors' public GitHub repository (`Yangzi-Chen2023/GC_NC-Res`) yields **mixed evidence**: external diagnostic discrimination reproduces on Cohort 2 (though internal feature selection has resampling overlap and external discrimination does not by itself establish clinical utility), whereas **the co-equal `28-PM` prognostic validation is invalidated by test-set feature selection in `RSF_final.ipynb`** (see Figure 1). *(Scope disclosure: `scikit-survival` and Cohort 3 clinical covariates are unstaged; prognostic stress-tests use a matched custom `FastRSF` approximation and alternative Cox models rather than an exact author-environment replay.)*

Four verified findings define the mixed-evidence outcome:

1. **External `10-DM` diagnostic discrimination reproduces, with provenance caveats:** Saved predictions on external Cohort 2 (N = 95; 63 GC, 32 NGC) reproduce **AUROC 0.920** (sensitivity 56/63 at >0.5, 57/63 at ≥0.5; specificity 24/32), and fixed-panel retraining without Batch 1 (N = 205, 10 named metabolites) yields **AUROC 0.912** (notebook column order) to **0.925** (matrix column order). On external-only complete-case conventional biomarker panels (N = 59 / 63 GC), `10-DM` flags **52/59 (88.1%)** vs. **34/59 (57.6%)** for CA19-9/CA72-4/CEA (discordant 21 vs. 3, exact McNemar p = 0.00028). However, `discovery_set.xlsx` pools all 426 Cohort 1 participants so all 142 internal Test 1 patients appear in the union of the first 20 resampled training sets (internal AUROC 0.967 is therefore not independently validated), and `run.ipynb` uses LASSO alpha = 0.005 vs. 0.01 reported in the paper with nonsequential cell execution counters.
2. **`RSF_final.ipynb` selects prognostic features directly on test outcomes:** Static inspection of `GC_prognosis_model/RSF_final.ipynb` confirms Cell 5 runs `PermutationImportance` on held-out `(Xtest, ytest)`, Cell 6 sorts those test rankings, Cell 7 scores successive feature counts on test patients, Cell 8 selects the first 28, and Cells 9–10 refit and report C = 0.8261 (n = 60, 10 deaths). A notebook comment notes a 147-feature score of 0.660458 (notebook-comment evidence, not independently re-executed in `scikit-survival`; the notebook also contains a stale 12-feature comment and nonsequential execution counters). The cutoff 2.1 (TP = 9, FN = 1, FP = 15, TN = 35) is consistent with a test ROC Youden optimum of 2.1027.
3. **Matched paired `FastRSF` comparisons quantify test-selection optimism:** Comparing test-informed vs. training-OOB top-28 selection within the same custom `FastRSF` approximation (20 Cohort 3 splits, N = 181), test-informed selection raises C-index from **0.571** to **0.673** (paired gain **+0.102**, median **+0.099**, higher in **18/20 splits**; alternative leak-free models score 0.521–0.620). On matched Gaussian noise (10 trials, zero true signal), test-informed top-28 selection scores **0.692** vs. **0.487** for training-OOB top-28 (all-147 noise: **0.499**).
4. **Bootstrap CIs mislabel 90% intervals as 95% CIs:** Both `run.ipynb` and `RSF_final.ipynb` compute 5th–95th percentiles (`[0.697, 0.951]` for `risk_score.xlsx`) and label them `'95%CI'` (nominal 95% fixed-prediction interval: `[0.658, 0.963]`; percentile correction alone does not repair selection bias).

### Figure 1 · Plain-English Summary: Matched Test-Set vs. Training-Only Feature Selection

![Figure 1 · Plain-English Summary: Matched Test-Set vs. Training-Only Feature Selection](./figures/fig1_layer1_plain_english.png)

*In matched custom FastRSF comparisons (fixed k=28), test-informed selection raises C-index over training-OOB selection by +0.102 on Cohort 3 (0.673 vs 0.571; higher in 18/20 splits) and by +0.206 on Gaussian noise (0.692 vs 0.487). Saved risk_score.xlsx (n=60, 10 deaths) reproduces C=0.826.*

> [!CAUTION]
> **Why the Badge Is 'Mixed Evidence — Prognostic Validation Invalidated'**
>
> The automated cluster classification is **Invalidated** on the co-equal `28-PM` prognostic pillar because `RSF_final.ipynb` performs feature selection directly on held-out test outcomes (Cells 5–8), invalidating the reported 0.83 test validation claim. At the same time, external Cohort 2 diagnostic discrimination (`10-DM`, AUROC 0.920) reproduces on saved scores and fixed-panel Batch 2+3 retraining (0.912–0.925), so this brief presents a strictly mixed-evidence assessment without issuing an editorial retraction recommendation.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All computed metrics below are reproduced offline by `case_04/reproduce_audit.py` (`audit_metrics.json`; analysis types tagged in `claims_metadata.json`; see Figure 2).

| Check / Analysis Type | Cohort / Artifact | Audit Result | Matched / Provenance Note | Status |
| --- | --- | --- | --- | --- |
| **External 10-DM (Saved)** | Cohort 2 (n=95; 63 GC, 32 NGC) | AUROC **0.9201**; Sens 56/63 (>0.5), 57/63 (≥0.5); Spec 24/32 | Fixed-panel no-B1 RF (N=205): **0.9122** (nb) / **0.9246** (mat) | Reproduces |
| **Diagnostic Provenance** | `discovery_set.xlsx` (N=426) & `run.ipynb` | **142/142** Test 1 IDs in first 20 resamples; LASSO α=0.005 vs 0.01 | Nonsequential counters; internal 0.967 not independent | Caveat |
| **Ext. Complete-Case 3-Bio** | Cohort 2 GC (`id_ex`, N=59/63) | 10-DM **52/59** (88.1%) vs 3-Bio **34/59** (57.6%) | Discordant 21 vs 3; exact McNemar **p = 0.00028** (63/63 concordant) | Reproduces |
| **28-PM Saved & Code Audit** | `RSF_final.ipynb` & `risk_score.xlsx` (n=60, 10 deaths) | Saved **C = 0.8261** (AUC **0.832**); Cells 5–8 select on `(Xtest, ytest)` | Youden **2.1027** (Cut 2.1: TP=9, FN=1, FP=15, TN=35) | Invalidated |
| **Matched FastRSF (Approx.)** | Cohort 3 (N=181, 20 splits) & Gaussian (10 trials) | Real: Test **0.673** vs OOB **0.571** (+0.102, **18/20** splits) | Gaussian: Test **0.692** vs OOB **0.487** (all-147 **0.499**) | Optimism |
| **Bootstrap CI Bug** | `run.ipynb` & `RSF_final.ipynb` | 90% interval `[0.697, 0.951]` labeled `'95%CI'` | Nominal 95% fixed-pred CI `[0.658, 0.963]` (still selection-biased) | Code Bug |

### Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Leakage

![Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Leakage](./figures/fig2_layer2_dual_pillar_comparison.png)

*Left: External Cohort 2 saved 10-DM scores (AUROC 0.920), fixed-panel no-Batch1 retraining (AUROC 0.912 notebook order / 0.925 matrix order), and complete-case external sensitivity (52/59 vs 34/59, McNemar p=0.00028). Right: Saved 28-PM (0.826) vs matched FastRSF and alternative leak-free survival models (0.521–0.620).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_04/reproduce_audit.py` (`audit_metrics.json`, `evidence.json`, `claims_metadata.json`) using `Yangzi-Chen2023/GC_NC-Res` in `data/case_04/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_04/reproduce_audit.py` → `audit_metrics.json`)
- **Diagnostic Pillar (`saved_prediction_rescoring` & `alternative_specification`):** Saved Test 1 AUROC = 0.9672 (not independently validated: 142/142 Test 1 IDs appear in the first 20 batch-stratified resamples of `discovery_set.xlsx`; `run.ipynb` uses LASSO `alpha=0.005` vs paper `0.01`, execution counters `[17, 13, 35, 15, 18, 36, 42, 52, 44, 45, 50]`). Saved Cohort 2 (N = 95) AUROC = 0.920139 (GC >0.5 = 56/63, ≥0.5 = 57/63; NGC ≤0.5 = 24/32). Named-column fixed-panel Batch 2+3 RF retraining (N = 205, 200 trees, seed = 0, excluding `Argininosuccinic acid_pos-039` and `Glycerate-2P_Glycerate-3P_neg-006`): external AUROC = 0.912202 (notebook order) and 0.924603 (matrix order). External-only complete-case 3-biomarker comparison (`id_ex`, 63/63 score concordance, N = 59/63 complete): 10-DM 52/59 vs 3-Bio 34/59 (discordants 21 vs 3, exact McNemar p = 0.000277).
- **Prognostic Pillar (`static_code_inspection`, `saved_prediction_rescoring`, `approximate_reimplementation`, `simulation`):** `RSF_final.ipynb` (counters `[1..11, 13, 15, 19, 20, 21]`) runs `perm.fit(Xtest, ytest)` (Cell 5), sorts test rankings (Cell 6), sweeps feature counts on test data (Cell 7), selects top 28 (Cell 8), and refits (Cells 9–10); notebook-comment 147-feature C = 0.660458 and stale 12-feature comment noted. Saved `risk_score.xlsx` (n = 60, 10 deaths): C = 0.826087, AUROC = 0.8320, Youden optimum = 2.102676 (cutoff > 2.1: TP = 9, FN = 1, FP = 15, TN = 35). Matched custom `FastRSF` (fixed k = 28, 20 Cohort 3 splits, no overlapping-split t-tests): test-informed mean C = 0.6733 vs training-OOB mean C = 0.5711 (paired mean diff = +0.1022, median = +0.099311, test-informed higher in 18/20 splits); alternative leak-free models: RSF-147 = 0.5407, Ridge Cox = 0.5205 (penalties used recorded), L1 Cox = 0.6199. Matched Gaussian simulation (10 trials): test-informed top-28 = 0.6923 vs training-OOB top-28 = 0.486749 (all-147 = 0.4994). Trial-level arrays preserved in `audit_metrics.json`.
- **Bootstrap CIs:** Original 90% interval `[0.697115, 0.950617]` vs nominal 95% fixed-prediction interval `[0.657682, 0.962894]`.
