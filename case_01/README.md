# Network-based machine learning approach to predict immunotherapy response in cancer patients

**Independent Audit Brief · `CASE_01`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Kong et al., Nature Communications (2022)
- **Published:** Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-31535-6](https://doi.org/10.1038/s41467-022-31535-6)
- **Full Text:** [PMC9240063](https://pmc.ncbi.nlm.nih.gov/articles/PMC9240063/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_01_audit_brief.pdf](./case_01_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_01
uv run python case_01/reproduce_audit.py
uv run python case_01/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Kim PD1-NetBio AUC** | `0.806 / 0.818` | Outer-fold tuned 0.806 (p=4.9e-4); fixed C=0.1 0.818 beats RandK (80 draws, p=0.012) |
| **Nadeau–Bengio MC CV** | `55 → 21 / 10 Wins` | Of 72 comparative pairs: 76.4% naive → 29.2% NB-corrected (13.9% BH-FDR) |
| **vs. T_exhaust_Pos** | `ΔAUC +0.025 (NS)` | Bootstrap p = 0.778; McNemar p = 1.000; 1D LOOCV sign-flip artifact |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Kong et al.* (*Nature Communications*, 2022, `PMC9240063`, `SBIlab/NetBio`), which proposes PPI network-propagated pathway features (`NetBio`) to predict immune checkpoint inhibitor (ICI) response. *Scope disclosure:* primary expression/ssGSEA matrices are staged only for the Kim et al. gastric cohort (N = 45), while 4-cohort within-study checks audit the authors' saved CV result tables and cross-study melanoma/TCGA cohorts are unstaged.
>
> - **Layer 1 (Plain English):** Credits genuine Kim PD1-NetBio reproducibility and PPI-guided gain over random Reactome subsets while explaining three key fragilities (uncorrected Monte Carlo CV t-tests, non-significant gain over `T_exhaust_Pos`, and a 1D balanced-LOOCV sign-flip artifact).
> - **Layer 2 (Methodological Walkthrough):** Exact Nadeau–Bengio CV corrections, bootstrap comparisons, and 1D LOOCV null simulation.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_01/reproduce_audit.py` (`audit_metrics.json`) on `SBIlab/NetBio`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Kong et al. (2022) reported that selecting biological pathways near immunotherapy drug targets in a protein interaction network (`NetBio`) consistently outperforms standard biomarkers across cancer cohorts. Auditing the authors' public `SBIlab/NetBio` repository on the staged Kim gastric cancer cohort (45 patients) and saved 4-cohort cross-validation tables confirms part of the signal while exposing three methodological fragilities (see Figure 1). *(Scope note: primary expression matrices are staged only for Kim N = 45; 4-cohort within-study checks audit saved CV tables, and cross-study melanoma/TCGA matrices are unstaged.)*

Four findings define the scope of fragility (retaining **Fragile** specifically for comparative superiority claims):

1. **What genuinely holds on Kim (N = 45):** Re-running the end-to-end Kim PD1-NetBio pipeline with outer-fold feature scaling (`StandardScaler` fitted on each outer LOOCV training fold prior to inner `GridSearchCV`, protecting the held-out outer test sample without refitting scaling inside inner folds) reproduces strong classification (AUROC **0.806**, accuracy **84.4%**, Fisher p = 4.9 × 10⁻⁴). Separately, under fixed-C (`C = 0.1`, AUROC **0.818**) NetBio beats both all-Reactome pathways (+0.098 AUROC, bootstrap p = 0.040) and size-matched random pathway sets (empirical p = 0.012 across 80 draws with add-one correction).
2. **Monte Carlo cross-validation wins shrink after overlap correction (72 comparative pairs):** Across 72 cohort-by-baseline comparisons (each summarizing repeated 80/20 splits, not 72 individual splits), naive independent t-tests favor NetBio in 55/72 (76.4%). Assuming matched pairing by study, iteration, and patient membership, applying the Nadeau–Bengio variance correction reduces significant wins from **55/72 (76.4%) to 21/72 (29.2%)** nominally and **10/72 (13.9%)** after Benjamini–Hochberg FDR control.
3. **No statistically significant gain over an existing exhaustion signature:** Under fixed-C (`C = 0.1`) on Kim (N = 45), NetBio (AUROC 0.818) exceeds `T_exhaust_Pos` (AUROC 0.793) by +0.025 (bootstrap p = 0.778; McNemar p = 1.000).
4. **1D balanced-LOOCV sign-flip behavior (Kim PD-L1 vs. Liu PD-1):** Leaving one sample out in a class-balanced 1-feature logistic regression shifts training class means opposite the held-out label—producing a minimum LOOCV AUROC of **0.003** (accuracy 3.4%) across 30 pure-noise simulation trials. Separately, Kim PD-L1 raw AUROC (0.470) drops to 0.061 under 1D LOOCV, while Liu PD-1 LOOCV yields 6.7% accuracy with tightly clustered probabilities (0.474–0.511, SD = 0.0054).

### Figure 1 · Plain-English Summary: Overlap-Corrected CV Cuts NetBio Wins From 76% to 14%

![Figure 1 · Plain-English Summary: Overlap-Corrected CV Cuts NetBio Wins From 76% to 14%](./figures/fig1_layer1_plain_english.png)

*Correcting the overlapping 80/20 Monte Carlo CV t-tests via Nadeau–Bengio cuts NetBio wins from 55/72 (76.4%) to 21/72 (29.2%) nominally and 10/72 (13.9%) after BH-FDR.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The study verdict is **Fragile** because the Kim PD1-NetBio pipeline reproduces cleanly with outer-fold scaling (tuned AUROC 0.806) and fixed-C (C=0.1, AUROC 0.818) beats random pathways (empirical p = 0.012 across 80 draws with add-one correction), while the broader claims of consistent superiority over conventional biomarkers collapse under Nadeau–Bengio CV correction (29.2% nominal / 13.9% FDR), show no significant edge over `T_exhaust_Pos` at fixed C=0.1 (p = 0.778), and misattribute a 1D balanced-LOOCV sign-flip artifact (pure-noise min 0.003 across 30 trials) to biological inverse prediction.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_01/reproduce_audit.py` (`audit_metrics.json`) on `SBIlab/NetBio` (Kim N = 45 primary matrices + saved 72-comparison CV tables; see Figure 2).

| Check / Benchmark | Cohort / Scope | Audit Result | Control / Stress Test | Status |
| --- | --- | --- | --- | --- |
| **Kim PD1-NetBio Outer-Fold** | Kim gastric (N=45, K=292) | Tuned **0.8056** (Acc **84.4%**, p=4.9×10⁻⁴) | Fixed C=0.1 (**0.8182**) beats All-Reactome (p=0.040) & RandK (80 draws, p=0.012) | Holds |
| **Monte Carlo CV (72 Pairs)** | 4-cohort saved 80/20 splits | Naive **55/72 (76.4%)** → NB **21/72 (29.2%)** | BH-FDR corrected: **10/72 (13.9%)** | Fragile |
| **NetBio vs. T_exhaust_Pos** | Kim gastric (N=45, C=0.1) | 0.8182 vs. 0.7929 (**Δ = +0.0253**) | Bootstrap p = **0.778**; McNemar p = **1.000** | NS |
| **1D Balanced-LOOCV Artifact** | Kim PD-L1 & pure noise | Raw PD-L1 **0.470** → LOOCV **0.061** | Pure Gaussian noise min over 30 trials = **0.003** | Artifact |

### Figure 2 · Kim Fixed-C (0.1) Comparisons vs. T_exhaust_Pos & 1D Balanced-LOOCV Sign-Flip Proof

![Figure 2 · Kim Fixed-C (0.1) Comparisons vs. T_exhaust_Pos & 1D Balanced-LOOCV Sign-Flip Proof](./figures/fig2_layer2_kim_and_loocv_artifact.png)

*Left (fixed C=0.1): Kim PD1-NetBio (0.818) beats All-Reactome (0.720, boot p=0.040) and size-matched random pathways (0.721, empirical p=0.012 across 80 draws with add-one correction) but does not significantly beat T_exhaust_Pos (0.793, boot p=0.778); dashed line shows separately evaluated outer-fold-scaled tuned NetBio (0.806). Right: Balanced 1D LOOCV collapses uninformative PD-L1 (0.470 → 0.061) and pure noise (minimum 0.003 observed across 30 trials).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_01/reproduce_audit.py` (`audit_metrics.json`) using `SBIlab/NetBio` in `data/case_01/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_01/reproduce_audit.py` → `audit_metrics.json`)
- **Kim End-to-End (N = 45, K = 292 pathways):** In-fold scaling AUROC = 0.8056 (Acc = 0.8444, F1 = 0.6667, Fisher p = 4.91 × 10⁻⁴); whole-cohort scaling = 0.8207; `C = 0.1` NetBio = 0.8182 vs. All-Reactome = 0.7197 (Δ = +0.0985, boot p = 0.040), `T_exhaust_Pos` = 0.7929 (Δ = +0.0253, boot p = 0.7775, McNemar p = 1.000), size-matched random K = 0.7213 (empirical p = 0.0123).
- **Saved 4-Cohort CV Tables (72 comparisons):** LOOCV wins = 71/72 (98.6%); Monte Carlo 80/20 naive wins = 55/72 (76.4%, 2 worse); Nadeau–Bengio variance-corrected wins = 21/72 (29.2%, 0 worse); BH-FDR significant wins = 10/72 (13.9%).
- **1D Balanced-LOOCV Sign-Flip Proof:** Kim PD-L1 raw AUROC = 0.4697 (Pearson p = 0.3961) → LOOCV AUROC = 0.0606 (Acc = 31.1%); Liu PD-1 LOOCV Acc = 6.7% (probs 0.474–0.511, SD = 0.0054); pure noise simulation min over 30 trials LOOCV AUROC = 0.0031 (Acc = 3.4%).
