# A framework for clinical cancer subtyping from nucleosome profiling of cell-free DNA

**Independent Audit Brief · `CASE_03`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Doebley et al., Nature Communications (2022)
- **Published:** Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-35076-w](https://doi.org/10.1038/s41467-022-35076-w)
- **Full Text:** [PMC9719521](https://pmc.ncbi.nlm.nih.gov/articles/PMC9719521/)
- **Audit Date:** 2026-12-28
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
| **TFs Improved by GC** | `93.1% / 96.8%` | Of 377 TFs: 351/377 MBC RMSE & 365/377 healthy MAD improved (p < 1e-58) |
| **MBC ER Subtyping** | `0.901 / 0.917` | Leak-free discovery CV (n=139) & TF≥0.05 ext. val. no-Bujak (n=22) |
| **DELFI / LUCAS Detect** | `0.941 / 0.856` | GC-corrected CV (+0.100 vs uncorr.); DELFI→LUCAS shift = 0.693 |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Doebley et al.* (*Nature Communications*, 2022, `PMC9719521`, `adoebley/Griffin_analyses`), which introduces `Griffin` for cell-free DNA (cfDNA) nucleosome profiling and cancer subtyping. *Scope disclosure:* this audit operates on commit-pinned upstream nucleosome feature matrices from `adoebley/Griffin_analyses` (raw cfDNA BAM sequencing files are controlled-access dbGaP/EGA; CRPC subtyping claims were not re-executed here, and S14/S8 checks are saved-prediction rescoring analyses).
>
> - **Layer 1 (Plain English):** Confirms that Griffin's core claims—fragment-length GC bias reduction, leak-free breast-cancer ER subtyping, balanced external validation, and DELFI/LUCAS cancer detection—all hold across 3 adversarial challenge rounds.
> - **Layer 2 (Methodological Walkthrough):** Exact leakage stress tests (in-fold scaling, patient-grouped bootstrap, single-class Bujak exclusion) and minor caveats (`±1 kb` window dominance, cross-cohort batch shift, small ER-loss n = 9).
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_03/reproduce_audit.py` (`audit_metrics.json`) on `adoebley/Griffin_analyses`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Doebley et al. (2022) developed Griffin, a liquid-biopsy framework that corrects GC-content sequencing bias in cell-free DNA nucleosome footprints to subtype breast cancer (ER+ vs. ER−) and detect cancer from low-coverage blood sequencing. Auditing the authors' commit-pinned nucleosome feature matrices across three full adversarial challenge rounds confirms that every core empirical claim holds (see Figure 1). *(Scope disclosure: this audit operates on commit-pinned upstream nucleosome feature matrices from `adoebley/Griffin_analyses`; raw cfDNA BAM files are controlled-access dbGaP/EGA, CRPC subtyping is untested here, and S14/S8 checks rescore saved predictions.)*

Four independent stress tests verify the paper's main conclusions (retaining a **qualified Holds** verdict):

1. **Fragment-length GC correction improves nearly all transcription factors:** Across 377 transcription factors, Griffin's GC correction lowers inter-sample regression RMSE in **93.1% of TFs (351/377)** in metastatic breast cancer (p = 1.0 × 10⁻⁵⁸) and lowers median absolute deviation in **96.8% of TFs (365/377)** in healthy donors (p = 6.3 × 10⁻⁶²).
2. **Breast cancer ER subtyping is robust to scaling and bootstrap leakage:** Fixing global feature scaling and patient-duplication in inner-CV bootstraps shifts discovery AUROC by less than 0.001 (**0.901** leak-free vs. 0.902 global; patient-grouped bootstrap **0.883** vs. 0.885 duplicate).
3. **External validation holds on TF ≥ 0.05 samples even without the single-class Bujak cohort:** Pooled external validation on tumor fraction ≥ 0.05 samples (S14 saved predictions, n = 36, AUROC 0.956) included the single-class Bujak cohort (14 ER+, 0 ER−). Removing Bujak reduces coverage confounding while preserving **AUROC = 0.917** on the balanced TF ≥ 0.05 validation set (n = 22) and **0.821** on the independent subset (n = 15); below the authors' acknowledged TF ≥ 0.05 eligibility threshold (n = 35), AUROC is **0.394**.
4. **Cancer detection reproduces cleanly with transparent caveats:** GC-corrected DELFI CV achieves **AUROC = 0.941** (+0.100 over uncorrected 0.841) and LUCAS validation (S8 saved predictions) achieves **0.856**. Caveats include ±1 kb mean-coverage dominance (0.902 vs. 0.833 central-dip only), cross-cohort DELFI→LUCAS batch shift (0.693), small ER-loss n = 9 (AUC 0.721), and untested CRPC scope.

### Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests

![Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests](./figures/fig1_layer1_plain_english.png)

*Core Griffin claims replicate across leak-free MBC ER subtyping (0.901), balanced external validation without Bujak (0.917), DELFI GC-corrected detection (0.941), and LUCAS validation (0.856).*

> [!NOTE]
> **Why the Verdict Is 'Holds'**
>
> The automated pipeline verdict is **Holds** because every core claim of Griffin—GC bias reduction (93.1%/96.8%, p < 10⁻⁵⁸), leak-free MBC discovery ER subtyping (AUROC 0.901), balanced external validation after stripping single-class Bujak (AUROC 0.917), and DELFI/LUCAS cancer detection (0.941/0.856)—survived three rounds of adversarial leakage and confounding stress tests.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_03/reproduce_audit.py` (`audit_metrics.json`) on commit-pinned `adoebley/Griffin_analyses` matrices (see Figure 2).

| Claim / Stress Test | Cohort / Scope | Audit Result | Adversarial Control | Status |
| --- | --- | --- | --- | --- |
| **GC Improvement (% of TFs)** | 377 TFs (MBC & Healthy) | **93.1%** (351/377) RMSE; **96.8%** (365/377) MAD | Wilcoxon p = **1.0×10⁻⁵⁸** / **6.3×10⁻⁶²** | Holds |
| **Leak-Free MBC ER Subtyping** | MBC discovery (n=139) | Clean in-fold CV **0.9013** (S13: 0.8994) | Global 0.9016 (<0.001 Δ); Grp boot **0.8834** | Holds |
| **External Validation (S14 Saved)** | TF≥0.05 (n=36→22); TF<0.05 (n=35) | Pooled **0.9564** → No-Bujak **0.9174** | Indep. (n=15) **0.8214**; TF<0.05 (n=35) **0.3939** | Holds |
| **DELFI CV & LUCAS (S8 Saved)** | 1–2× ULP-WGS cohorts | DELFI GC **0.9411** (uncorr **0.8409**) | LUCAS val **0.8558**; DELFI→LUCAS shift **0.6931** | Holds |
| **Feature Ablation & ER-Loss** | ±1 kb vs central; ER-loss n=9 | Mean-only **0.9021** vs central **0.8330** | ER-loss AUC **0.7209** (p=0.043 vs +/+, 3.7×10⁻⁴ vs −/−) | Caveat |

### Figure 2 · In-Fold Leakage Stability, GC Correction Gain & Cross-Cohort Batch Shift

![Figure 2 · In-Fold Leakage Stability, GC Correction Gain & Cross-Cohort Batch Shift](./figures/fig2_layer2_stress_tests.png)

*Left: Fixing global scaling and inner-CV bootstrap duplication changes MBC discovery AUC by <0.001 (0.9013). Right: GC correction boosts DELFI detection by +0.100 (0.841 → 0.941), while DELFI→LUCAS cross-cohort transfer drops to 0.693.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_03/reproduce_audit.py` (`audit_metrics.json`) using commit-pinned `adoebley/Griffin_analyses` in `data/case_03/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_03/reproduce_audit.py` → `audit_metrics.json`)
- **GC Bias Reduction:** MBC RMSE improved in 93.1% of 377 TFs (p = 1.04 × 10⁻⁵⁸); Healthy donor MAD improved in 96.8% of 377 TFs (p = 6.28 × 10⁻⁶²).
- **MBC Discovery & External Validation:** S13 reported = 0.8994; global scaling CV = 0.9016; clean in-fold CV = 0.9013; uncorrected = 0.8774; mean-only (`±1 kb`) = 0.9021; central-dip only = 0.8330; duplicate bootstrap = 0.8849 vs. patient-grouped bootstrap = 0.8834 (median 0.8915). External validation: pooled (n = 36) = 0.9564, no-Bujak balanced (n = 22) = 0.9174, independent (n = 15) = 0.8214, low-TF (<5%, n = 35) = 0.3939.
- **Cancer Detection & ER-Loss:** DELFI GC CV = 0.9411 (S6 = 0.9463, uncorrected = 0.8409); LUCAS validation = 0.8558; cross-cohort DELFI→LUCAS = 0.6931; ER-loss (n = 9) AUC = 0.7209 (imputed 0.7447; p = 0.0432 vs. ER+/+, p = 3.66 × 10⁻⁴ vs. ER−/−).
