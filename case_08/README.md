# Immune cell topography predicts response to PD-1 blockade in cutaneous T cell lymphoma

**Independent Audit Brief · `CASE_08`** — **Verdict: Headline Conclusion Holds**

- **Paper:** Phillips et al., Nature Communications (2021)
- **Published:** Nature Communications (2021)
- **DOI:** [10.1038/s41467-021-26974-6](https://doi.org/10.1038/s41467-021-26974-6)
- **Full Text:** [PMC8602403](https://pmc.ncbi.nlm.nih.gov/articles/PMC8602403/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_08_audit_brief.pdf](./case_08_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_08
uv run python case_08/reproduce_audit.py
uv run python case_08/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Vectra Patient AUROC** | `0.9388` | MWU p=0.0041 (N=14: 7 R vs 7 NR); LMM p=0.0051 |
| **Skew-Robust AUROC** | `0.9592` | Patient median & log-mean (MWU p=0.0023); 14/14 LOPO |
| **CODEX CD4+ vs CD8+** | `0.9167 / 0.2857` | All-CD4+ p=0.0152 (N=12); CD8+ control null p=0.2343 |

> [!TIP]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Phillips et al.* (*Nature Communications*, 2021, `PMC8602403`), which introduces the `SpatialScore` (distance ratio of CD4+ T cells to nearest tumor cell vs. nearest Treg) to predict pembrolizumab response in cutaneous T cell lymphoma (CTCL, CITN-10 trial, `N=14`). *Reopening note:* `case_08` was initially abstained when publisher supplementary workbooks appeared automated-access restricted; it was reopened post-registration after verifying direct HTTPS access to unmodified Supplementary Data 3–5 (`MOESM5`–`MOESM7`) via the official PMC Open Data archive (`PMC8602403.1`).
>
> - **Layer 1 (Plain English):** Confirms that pre-treatment SpatialScore strongly separates responders from non-responders across both Vectra mIHC (`AUROC = 0.9388`, `p = 0.0041`) and CODEX all-CD4+ T cells (`AUROC = 0.9167`, `p = 0.0152`), while CD8+ T cells are non-predictive (`p = 0.2343`).
> - **Layer 2 (Methodological Walkthrough):** Exact cohort reconciliation (`MOESM5` vs. `MOESM6`/`MOESM7`, 0 label conflicts), patient-level non-parametric and random-intercept LMM checks, skew-robust median/log-mean sensitivity (`AUROC = 0.9592`), and strict LOO-CV cutoff optimism (`13/14` in-sample vs. `11/14` LOO-CV).
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_08/reproduce_audit.py` (`audit_metrics.json`) on SHA-256 verified PMC Open Data workbooks `MOESM5`–`MOESM7`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Phillips et al. (2021) profiled 70 tumor tissue microarray (TMA) regions from 14 advanced CTCL patients (7 responders, 7 non-responders) treated with pembrolizumab in the CITN-10 phase II trial, proposing the SpatialScore—whether PD-1+ CD4+ T cells sit closer to tumor cells (lower score, effector state) or closer to immunosuppressive Tregs (higher score, suppressed state)—as a predictive biomarker. Reopening the study with official PMC Open Data workbooks (`MOESM5`–`MOESM7`) confirms that the core pre-treatment predictive signal holds robustly at the patient level (see Figure 1).

Four independent checks support a **qualified Holds** verdict:

1. **Vectra mIHC validation reproduces the headline separation exactly:** Across 1,385 pre-treatment PD-1+ CD4+ T cells from all 14 patients, per-cell means (`0.3496` R vs. `0.7643` NR) and per-patient means (`0.3145` R vs. `1.5227` NR) match the paper's reported values (`0.35`/`0.76` and `0.31`/`1.52`), yielding patient-level **AUROC = 0.9388** (95% bootstrap CI `[0.7500, 1.0000]`, Mann-Whitney U **p = 0.0041**, random-intercept LMM **p = 0.0051**).
2. **Signal strengthens under skew-robust patient summaries:** Because distance ratios have right-tail outliers, replacing arithmetic means with per-patient **medians** or **log-means** improves discrimination to **AUROC = 0.9592** (**p = 0.0023**). Equal-weight spot averaging preserves **AUROC = 0.9388** (**p = 0.0041**), and restricting to the 62 RNA-seq-matched spots still yields **AUROC = 0.8980** (**p = 0.0111**).
3. **CODEX discovery and CD8+ specificity hold:** In CODEX (`MOESM6`, 116,451 scored cells, 66 spots), pre-treatment all-CD4+ T cells (`N = 12` patients) achieve **AUROC = 0.9167** (MWU **p = 0.0152**, LMM **p = 0.00025**), while CD8+ T cells (**AUROC = 0.2857**, **p = 0.2343**) and PD-1+ CD8+ T cells (**p = 0.6623**) show no predictive signal.
4. **Key qualifications:** Cohort size is small (`N = 14` patients, wide AUROC CI), Vectra mIHC was stained on serial sections of the same 14-patient TMA rather than an independent external cohort, strict LOO-CV refitting of the Youden cutoff drops accuracy from **13/14 (92.9%)** at the in-sample `0.7908` cutoff to **11/14 (78.6%)**, and sparse CODEX PD-1+ CD4+ cells (`144` cells across `10` patients: `4 R`, `6 NR`) are significant by LMM (`p = 0.0033`) but underpowered in patient MWU (`p = 0.1143`).

### Figure 1 · Plain-English Summary: Pre-Treatment SpatialScore Strongly Stratifies Response in Both Vectra and CODEX CD4+ Cells

![Figure 1 · Plain-English Summary: Pre-Treatment SpatialScore Strongly Stratifies Response in Both Vectra and CODEX CD4+ Cells](./figures/fig1_layer1_plain_english.png)

*Patient-level pre-treatment AUROC for Vectra PD-1+ CD4+ (mean 0.939, median 0.959), CODEX all-CD4+ (0.917), sparse CODEX PD-1+ CD4+ (0.833, n=10), and negative-control CODEX CD8+ (0.286, p=0.234).*

> [!NOTE]
> **Why the Verdict Is 'Holds' (Qualified)**
>
> The study receives a **qualified Holds** verdict because its central spatial biomarker claim—lower pre-treatment CD4+ SpatialScore in pembrolizumab responders—reproduces numerically and holds across strict patient-level non-parametric tests, random-intercept LMMs, skew-robust medians/log-means, 14/14 leave-one-patient-out splits, and CD8+ negative controls, while clearly disclosing the `N = 14` serial-section TMA scope and modest LOO-CV cutoff optimism.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced from official PMC Open Data workbooks (`MOESM5`–`MOESM7`) by `case_08/reproduce_audit.py` without restricting imaging spots to RNA-seq-linked cores (see Figures 2–3).

| Claim / Stress Test | Cohort / Scope | Audit Result | Patient-Level Check | Status |
| --- | --- | --- | --- | --- |
| **Cohort Reconciliation** | MOESM5/6/7 (14 pts: 7 R, 7 NR) | 66 CODEX & 67 Vectra spots | 63/66 & 62/67 RNA-seq matched; **0 label conflicts** | Verified |
| **Vectra Pre-Treatment (Fig. 4j, 4l)** | 1,385 cells; 14 patients | Mean **0.3145** vs **1.5227** | AUROC **0.9388** (MWU p=**0.0041**, LMM p=**0.0051**) | Holds |
| **Skew-Robust Median / Log-Mean** | 14 patients (Vectra) | AUROC **0.9592** (both) | MWU p = **0.0023**; spot-avg AUROC **0.9388** | Holds |
| **LOPO & Cell Subsampling** | 14 drops; 100 draws (50%/75%) | **14/14** LOPO p < 0.05 | Max MWU p=**0.0082**; 98%/100% subsamples p<0.05 | Holds |
| **LOO-CV Cutoff Optimism** | 14 patients (Youden refit) | In-sample **13/14** (92.9%) | Strict LOO-CV **11/14** (78.6%) | Caveat |
| **CODEX CD4+ vs CD8+ Control** | 12 pts CD4+ / 13 pts CD8+ | CD4+ AUROC **0.9167** (p=0.0152) | CD8+ control **0.2857** (p=0.2343); PD1+CD4+ LMM p=0.0033 | Holds |

### Figure 2 · Estimator & Spot-Linkage Robustness vs. In-Sample Cutoff Optimism

![Figure 2 · Estimator & Spot-Linkage Robustness vs. In-Sample Cutoff Optimism](./figures/fig2_layer2_sensitivity_and_cutoff.png)

*A: Vectra patient-level AUROC holds across mean (0.9388), median (0.9592), log-mean (0.9592), spot-averaged (0.9388), and RNA-seq-matched spots (0.8980). B: Refitting the Youden cutoff in strict LOO-CV lowers accuracy from 13/14 (92.9%) to 11/14 (78.6%).*

## Layer 3 · Technical & Reproducibility Proof

All analyses execute deterministically (`seed=42`) from SHA-256 verified PMC Open Data workbooks `41467_2021_26974_MOESM5_ESM.xlsx`, `MOESM6_ESM.xlsx`, and `MOESM7_ESM.xlsx` via `uv run --frozen python download_data.py --case case_08` and `uv run --frozen python verify_publication.py --case case_08 --with-data`.

Key technical notes:

- **No patient-level records exported:** Public outputs (`audit_metrics.json`, `intermediate_results.json`, `evidence.json`, `analysis.ipynb`, and figures) contain only cohort-level aggregates and provenance.
- **Patient-level independence preserved:** All inferential sensitivity checks evaluate patient-level summaries (two-sided Mann-Whitney U, 2,000-draw patient-level bootstrap 95% CI, 14-fold leave-one-patient-out, and random-intercept patient LMMs) rather than treating repeated cells as independent samples.
- **Imaging-only spots preserved:** MOESM5 is specifically an RNA-seq linkage key (64 spots); the 3 CODEX-only and 5 Vectra-only imaging spots have zero label conflicts and are retained in the primary imaging analysis, with RNA-seq-matched restriction (`AUROC = 0.8980, p = 0.0111`) reported separately as `S4_VECTRA_RNASEQ_MATCHED_SPOTS`.

### Figure 3 · Patient-Level Leave-One-Out and Cell-Subsampling Stability

![Figure 3 · Patient-Level Leave-One-Out and Cell-Subsampling Stability](./figures/fig3_layer3_robustness_rates.png)

*All 14/14 leave-one-patient-out splits remain p < 0.05 under both patient-level Mann-Whitney U (max p=0.0082) and patient-random-effect LMM, and 98% (50% cells) to 100% (75% cells) of 100 cell subsamples remain significant at the strict patient level.*
