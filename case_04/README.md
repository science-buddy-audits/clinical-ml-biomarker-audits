# Metabolomic machine learning predictor for diagnosis and prognosis of gastric cancer

**Independent Audit Brief · `CASE_04`** — **Recommendation: Retraction / Major Correction**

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
| **28-PM Leak-Free C** | `0.826 → 0.571` | RSF_final.ipynb fits PermutationImportance on (Xtest, ytest); −0.255 drop |
| **Pure Noise (Leaky)** | `C = 0.692 vs 0.499` | Authors' test-set top-28 sweep on Gaussian noise beats leak-free real data |
| **10-DM Diagnostic** | `AUROC = 0.920` | Co-equal diagnostic pillar HOLDS on external Cohort 2 (no-b1 RF 0.946) |

> [!CAUTION]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Chen et al.* (*Nature Communications*, 2024, `PMC10891053`, `Yangzi-Chen2023/GC_NC-Res`), an unretracted study (223 citations) presenting two co-equal headline plasma-metabolomics models for gastric cancer: a **10-metabolite diagnostic model (`10-DM`)** and a **28-metabolite prognostic model (`28-PM`)**. *Scope disclosure:* Cohort 3 Table 1 clinical covariates and `scikit-survival` are unstaged; prognostic audit executes directly on the authors' staged Cohort 3 matrices (`N = 181`) and verbatim notebooks.
>
> - **Layer 1 (Plain English):** Credits that the `10-DM` diagnostic pillar genuinely holds (external AUROC 0.920) while documenting the verbatim `perm.fit(Xtest, ytest)` leakage in `RSF_final.ipynb` that invalidates the co-equal `28-PM` prognostic pillar.
> - **Layer 2 (Methodological Walkthrough):** Exact leak-free 20-split C-index collapse across 4 survival models, pure-noise proof, and the 90%-mislabeled-as-95% bootstrap CI bug in both notebooks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_04/reproduce_audit.py` (`audit_metrics.json`) on `Yangzi-Chen2023/GC_NC-Res`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Chen et al. (2024) built two co-equal plasma metabolomics machine-learning models for gastric cancer: a 10-metabolite diagnostic classifier (`10-DM`) to detect cancer and a 28-metabolite Random Survival Forest (`28-PM`, reported test C-index 0.83) to predict patient survival. Auditing the authors' public GitHub repository (`Yangzi-Chen2023/GC_NC-Res`) reveals a sharp split: **the diagnostic model holds up cleanly, but the co-equal prognostic model is invalidated by direct test-set data leakage verbatim in the authors' notebook** (see Figure 1). *(Scope disclosure: Cohort 3 Table 1 clinical covariates and `scikit-survival` are unstaged; all checks run directly on the authors' staged Cohort 1–3 matrices and published notebooks.)*

Four verified findings establish the dual-pillar result:

1. **What genuinely holds — the `10-DM` diagnostic pillar:** On the external validation cohort (Cohort 2), `10-DM` reproduces strong out-of-sample discrimination (**AUROC 0.920**; sensitivity 88.9%–90.5%, specificity 75.0%), reaches **AUROC 0.946** even after excluding Batch 1 and retraining from scratch, and beats standard clinical biomarkers (CA19-9/CA72-4/CEA) on strictly held-out samples (sensitivity **86.0% vs. 50.0%**, McNemar p = 4.4 × 10⁻⁸).
2. **Smoking-gun test-set leakage invalidates `28-PM`:** In `GC_prognosis_model/RSF_final.ipynb`, the full 147-metabolite survival forest gets a modest test C-index (0.660). Cell 5 then runs `PermutationImportance` **directly on the held-out test set** (`perm.fit(Xtest, ytest)`), Cells 7–8 sweep `i = 1..147` on `Xtest, ytest` to pick the peak test C-index (`k = 28`), and the high/low-risk cutoff (`2.1`) is also chosen on the test set.
3. **Under leak-free evaluation, `28-PM` collapses—and pure noise beats real data:** Across 20 leak-free splits on Cohort 3 (N = 181), mean test C-index drops by **0.255** from the reproduced **0.826** down to **0.571** for leak-free top-28 RSF (**0.541** for 147-metabolite RSF, **0.521** for Ridge Cox, **0.620** for L1 Cox). Running the authors' exact `perm.fit(Xtest, ytest)` top-28 pipeline on **pure random Gaussian noise** achieves a mean test C-index of **0.692** (versus **0.499** leak-free)—proving the headline 0.83 C-index is an artifact of test-set snooping.
4. **Both notebooks mislabel 90% bootstrap intervals as 95% CIs:** The `CI()` helper in both `run.ipynb` and `RSF_final.ipynb` computes 5th–95th percentiles (a 90% interval, e.g., 0.697–0.951) and prints it as `'95%CI'` (true 95% CI: 0.658–0.963).

### Figure 1 · Plain-English Summary: Pure Gaussian Noise Beats Leak-Free 28-PM

![Figure 1 · Plain-English Summary: Pure Gaussian Noise Beats Leak-Free 28-PM](./figures/fig1_layer1_plain_english.png)

*Running RSF_final.ipynb's perm.fit(Xtest, ytest) top-28 selection on pure Gaussian noise scores C=0.692, outperforming every leak-free 20-split survival model on real Cohort 3 data (OOB-28 RSF C=0.571; RSF-147 C=0.541).*

> [!CAUTION]
> **Why the Verdict Is 'Invalidated' (Co-Equal Pillar Breakdown)**
>
> The automated pipeline verdict is **Invalidated** because one of the paper's two co-equal headline pillars—the `28-PM` prognostic survival model (reported C-index 0.83)—is directly produced by verbatim `perm.fit(Xtest, ytest)` and `i = 1..147` test-set feature selection in `RSF_final.ipynb`, collapsing to 0.571 leak-free while pure noise scores 0.692. Importantly, the co-equal `10-DM` diagnostic pillar **holds** (external AUROC 0.920) and is not invalidated.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_04/reproduce_audit.py` (`audit_metrics.json`) directly on `Yangzi-Chen2023/GC_NC-Res` (Cohort 1–3 `.xlsx` matrices and notebooks; see Figure 2).

| Model / Check | Design / Cohort | Audit Result | Leak-Free / Null Benchmark | Status |
| --- | --- | --- | --- | --- |
| **10-DM Diagnostic (Pillar 1)** | External Cohort 2 + OOS Bio. | AUROC **0.9201**; no-B1 RF **0.9457** | OOS Sens **86.0% vs 50.0%** (McNemar p=4.4×10⁻⁸) | Holds |
| **28-PM Prognostic (Pillar 2)** | Cohort 3 (N=181) `RSF_final` | Repro leaked **C = 0.8261** (AUC **0.832**) | Leak-free 20-split OOB-28 RSF **C = 0.5711** | Invalidated |
| **Alternative Leak-Free Models** | Cohort 3 (N=181, 20 splits) | RSF-147 **0.5407**; Ridge Cox **0.5205** | L1-penalized Cox **0.6199** (all far below 0.83) | Invalidated |
| **Pure-Noise Leakage Proof** | Gaussian noise + `perm(Xtest)` | Leaky top-28 on noise **C = 0.6923** | Leak-free RSF-147 on noise **C = 0.4994** | Smoking Gun |
| **Bootstrap CI Mislabeling** | `run.ipynb` & `RSF_final.ipynb` | 5th–95th pct (**90% CI**) printed as 95% | Prog 90% [0.697, 0.951] vs true 95% [0.658, 0.963] | Code Bug |

### Figure 2 · Dual-Pillar Verdict: 10-DM Diagnostic Holds While 28-PM Prognostic Collapses

![Figure 2 · Dual-Pillar Verdict: 10-DM Diagnostic Holds While 28-PM Prognostic Collapses](./figures/fig2_layer2_dual_pillar_comparison.png)

*Left: Co-equal 10-DM diagnostic model holds cleanly on external Cohort 2 (AUROC 0.920; no-Batch1 RF 0.946; OOS sensitivity 86% vs 50%). Right: Co-equal 28-PM collapses from leaked 0.826 to 0.521–0.620 across all leak-free survival models.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_04/reproduce_audit.py` (`audit_metrics.json`) using `Yangzi-Chen2023/GC_NC-Res` in `data/case_04/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_04/reproduce_audit.py` → `audit_metrics.json`)
- **10-DM Diagnostic Pillar (Holds):** Test Cohort 1 AUROC = 0.9672; External Cohort 2 AUROC = 0.9201 (sensitivity 0.8889 / 0.9048, specificity 0.7500); batch1-excluded retrained RF external AUROC = 0.9457; strictly held-out sensitivity vs. CA19-9/CA72-4/CEA = 0.8600 vs. 0.5000 (McNemar p = 4.41 × 10⁻⁸; 97 pooled training samples in original comparison; Cohort 1 batch χ² = 106.49, p = 7.51 × 10⁻²⁴, 45 diff metabolites).
- **28-PM Prognostic Pillar (Invalidated):** `rsf_test_perm_leak = True` (`RSF_final.ipynb` Cell 5 `perm.fit(Xtest, ytest)`, Cells 7–8 `i = 1..147` test-set sweep); reproduced `risk_score.xlsx` C-index = 0.8261, AUROC = 0.8320; 20-split leak-free Cohort 3 (N = 181) mean C-index: OOB top-28 RSF = 0.5711 (Cloud Run container: 0.5679), 147-metabolite RSF = 0.5407, Ridge Cox = 0.5205, L1 Cox = 0.6199; 10-trial pure-noise leaky `perm(Xtest)` top-28 mean C-index = 0.6923 (Cloud Run container: 0.7222) vs. leak-free RSF-147 = 0.4994.
- **CI Bug:** `ci90_as_95_diag = True`, `ci90_as_95_rsf = True`; prognostic 90% CI `[0.6971, 0.9506]` vs. true 95% CI `[0.6577, 0.9629]`.
