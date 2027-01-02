# Immune cell topography predicts response to PD-1 blockade in cutaneous T cell lymphoma

**Independent Audit Brief · `CASE_08`** — **Verdict: Headline Conclusion Holds**

*A score comparing two cellular distances separated responders from non-responders across both imaging platforms, bounded by the 14-patient trial size.*

- **Paper:** Phillips et al., Nature Communications (2021)
- **DOI:** [10.1038/s41467-021-26974-6](https://doi.org/10.1038/s41467-021-26974-6)
- **Full Text:** [PMC8602403](https://pmc.ncbi.nlm.nih.gov/articles/PMC8602403/)
- **Audit Date:** 2027-01-01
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
| **Patient separation** | `0.94 of 1.00` | On a 0–1 ranking scale (0.50 = coin flip), the two-distance score separated 7 responders from 7 non-responders at the patient level. |
| **Single-patient drops** | `14 of 14 held` | Dropping any single patient kept the significance check below p = 0.05, and patient medians raised the ranking score to 0.96. |
| **Second platform** | `0.92 vs. 0.29` | A second imaging platform on the same cohort reached 0.92 for helper T cells; a comparison cell type was not significant (0.29; specificity not directly tested). |

> [!TIP]
> **What did we find?**
>
> In this 14-patient skin-lymphoma immunotherapy trial, researchers scored each biopsy by comparing two cellular distances: how close helper immune cells sit to tumor cells versus to suppressive immune cells. On a 0–1 ranking scale (0.50 = chance, 1.00 = perfect), this pre-treatment score separated treated responders from non-responders at the patient level (0.94) across two imaging platforms on sections from the same cohort, strengthened under patient medians (0.96), and stayed significant across all 14 single-patient deletion checks. A comparison immune-cell type was not significant (0.29), though no direct contrast test establishes specificity or absence of signal. Response association among treated patients does not demonstrate treatment benefit over an alternative therapy, and external validation beyond 14 patients is needed.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the patient-level, sensitivity, threshold, and comparison-cell checks.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Cutaneous T cell lymphoma is a rare skin cancer of immune cells. Some patients respond to pembrolizumab (an immunotherapy lifting the PD-1 brake), while others do not. Researchers measured **where cells sit relative to one another** via a two-distance ratio called **SpatialScore**: each CD4+ helper T cell's distance to the nearest tumor cell divided by its distance to the nearest suppressive regulatory T cell (Treg). Lower scores mean the helper T cell sits closer to tumor cells.

### What was measured and how

Biopsies came from **14 treated patients** (7 responders, 7 non-responders) in the CITN-10 phase II trial. Keeping **cells and spots** separate from **patients** avoids treating 1,385 cells from 14 people as 1,385 independent people. We audited three PMC Open Data workbooks: **Vectra** (1,385 pre-treatment PD-1+ CD4+ cells across 67 spots, 14 patients), **CODEX** on the same cohort (116,451 scored cells across 66 spots; 698 pre-treatment CD4+ cells in 12 patients; 1,571 CD8+ cells in 13 patients), and a **64-spot RNA-seq key** (zero label conflicts).

### Key concepts and numbers, explained

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **SpatialScore (distance ratio)** | Distance from a helper T cell to the nearest tumor cell divided by its distance to the nearest suppressive Treg. Lower values are associated with response among treated patients. |
| **Cells vs. spots vs. patients** | Each patient supplies multiple spots and many cells; patient-level summaries and mixed models account for this grouping. |
| **Ranking score (0 to 1)** | How often a non-responder has a higher score than a responder: 0.50 is coin-flip guessing, 0.94–0.96 is strong separation, and 1.00 is perfect. |
| **Median vs. average** | Checking the middle value (median) or log-average tests sensitivity to extreme distance ratios. |
| **Deletion checks vs. predictions** | Dropping one patient at a time and re-testing group separation (14/14 stayed significant) is distinct from predicting each held-out patient's yes/no label (11/14 right). |
| **Two threshold rules (13/14 vs. 11/14)** | Patient 12's observed mean (0.7908) gets 13/14 right; leave-one-out midpoint balanced-accuracy selection gets 11/14 right. Different rules cannot isolate optimism alone. |
| **Comparison cell type (CD8+)** | The same score on CD8+ T cells gave a non-significant 0.29. Without a direct contrast test, this does not establish CD4+ specificity or absence of CD8+ signal. |

### What our audit found

1. **Patient-level separation reproduced cleanly.** Across all 14 Vectra patients, per-patient averages matched the paper (**0.31** responders vs. **1.52** non-responders), giving a statistically significant **0.94 ranking score** that also held under mixed-effects modeling.
2. **Alternative summaries and deletion checks held up.** Patient **medians** and **log-averages** reached **0.96**, equal spot averaging stayed **0.94**, RNA-seq-matched spots gave **0.90**, and all **14 of 14** single-patient deletion checks stayed statistically significant (distinct from held-out classification).
3. **Second-platform CODEX replicated CD4+ separation.** On sections from the same cohort, pre-treatment CODEX CD4+ T cells (12 patients, 698 cells) reached a statistically significant **0.92 ranking score**. Comparison CD8+ T cells (13 patients, 1,571 cells) were not statistically significant (**0.29**), though without a direct contrast test this does not establish CD4+ specificity or absence of predictive information.
4. **Key limits remain.** Fourteen treated patients is a small single-trial cohort with wide uncertainty intervals (0.75–1.00); both platforms used sections from the same tissue array; response association among treated patients does not demonstrate treatment benefit over an alternative therapy; and different threshold rules yielded **13/14 (93%)** versus **11/14 (79%)**.

> [!NOTE]
> **What should I take away?**
>
> The pre-treatment two-distance score separated treated responders from non-responders across patient-level, median, spot-averaged, and single-patient deletion checks on both platforms from the same 14-patient cohort. Because the trial has only 14 treated patients, response association does not establish treatment benefit, and held-out classification was 11 of 14 (79%), independent external validation is required before clinical use. Our verdict is **Holds** (qualified to the 14-patient CITN-10 scope).

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Phillips et al.* (*Nature Communications*, 2021; PMC8602403), which introduces the SpatialScore (distance ratio of CD4+ T cells to nearest tumor cell vs. nearest Treg) to predict pembrolizumab response in cutaneous T cell lymphoma (CTCL; CITN-10 phase II trial, N = 14). *Reopening note:* this case was initially abstained when publisher supplementary workbooks appeared automated-access restricted; it was reopened post-registration after verifying direct HTTPS access to unmodified Supplementary Data 3–5 via the official PMC Open Data archive.

### 1. Clinical and scientific question
Clinically, this study asks whether pre-treatment immune-cell topography (SpatialScore) in skin tumor biopsies is associated with clinical response among patients treated with PD-1 blockade (pembrolizumab) in advanced CTCL, and whether the association holds at the **patient level** rather than relying solely on cell-level tests across tissue microarray (TMA) spots. Because all 14 patients received pembrolizumab without an untreated or alternative-therapy control arm, response association among treated patients does not identify treatment benefit versus an alternative therapy.

### 2. What held up
- **Exact reproduction and patient-level significance in Vectra mIHC (see Figure 1):** Across 1,385 pre-treatment PD-1+ CD4+ T cells from all 14 patients (7 responders, 7 non-responders; 67 TMA spots, 0 label conflicts among the 62 spots matching the 64-spot RNA-seq key), per-cell means (**0.350** R vs. **0.764** NR) and per-patient means (**0.315** R vs. **1.523** NR) match the paper (0.35/0.76 and 0.31/1.52), yielding patient-level **AUROC 0.939** (0.938776; 95% bootstrap CI [0.750, 1.000], two-sided Mann–Whitney U **p = 0.0041**, random-intercept patient LMM **p = 0.0051**).
- **Skew-robust aggregation, deletion checks, and cell subsampling:** Replacing arithmetic means with per-patient **medians** or **log-means** raises AUROC to **0.959** (p = **0.0023**). Equal-weight spot averaging preserves **AUROC 0.939** (p = 0.0041), restricting to the 62 RNA-seq-matched spots retains **AUROC 0.898** (p = 0.0111), **14/14** leave-one-patient-out deletion significance checks remain p < 0.05 (max MWU p = 0.0082, min AUROC 0.929; distinct from held-out classification), and **98%–100%** of 100 random cell subsamples (50%–75% of cells) remain significant at the patient level (though these checks do not rule out all forms of dependence or outlier influence).
- **CODEX platform replication and CD8+ comparison:** In CODEX on sections from the same patient cohort (116,451 scored cells, 66 spots, 0 conflicts among 63 matched spots), pre-treatment all-CD4+ T cells (N = 12 patients, 698 cells) achieve patient-level **AUROC 0.917** (0.916667; MWU **p = 0.0152**, LMM **p = 0.00025**). Comparison CD8+ T cells (N = 13 patients, 1,571 cells, **AUROC 0.286**, p = **0.234**) and PD-1+ CD8+ T cells (**AUROC 0.400**, p = **0.662**) are not statistically significant; however, without a direct contrast test, these non-significant results do not establish CD4+ specificity or prove the absence of predictive information in CD8+ cells.

### 3. Documented qualifications and scope boundaries
- **Small cohort, serial-section design & non-comparative trial:** With N = 14 treated patients (7 R vs. 7 NR), bootstrap AUROC confidence intervals are wide ([0.750, 1.000]); Vectra mIHC was stained on serial sections of the same 14-patient TMA rather than an independent external cohort; and response association among treated patients does not demonstrate treatment benefit over another therapy.
- **Different threshold procedures (13/14 vs. 11/14):** Applying Patient 12's observed mean (0.790768) across all 14 patients classifies **13/14 (92.9%)** correctly, whereas selecting training-midpoint cutoffs by balanced accuracy inside each leave-one-out split classifies **11/14 (78.6%)** held-out patients correctly. Because these two procedures use different selection rules, the two-patient difference cannot isolate optimism from identical fitting procedures.
- **Sparse CODEX PD-1+ CD4+ subset:** Pre-treatment CODEX PD-1+ CD4+ T cells (144 cells across 10 patients: 4 R, 6 NR) give patient AUROC **0.833**, cell-level random-intercept LMM **p = 0.0033**, and patient-level Mann–Whitney U **p = 0.114** (different summaries with limited patient-level power).

### 4. Clinical and editorial implications
For clinicians, SpatialScore is a reproducible discovery-stage response correlate in CITN-10, though clinical adoption requires external validation in an independent multi-center CTCL cohort with a pre-locked threshold and comparative trial designs to assess treatment benefit. For editors, the availability of unmodified cell-level supplementary tables via PMC Open Data enabled full independent patient-level verification, earning a qualified **Holds** verdict.

### 5. What evidence would extend verification
Advancing SpatialScore from a verified discovery correlate to clinical utility requires prospective validation in an independent CTCL anti-PD-1 cohort (larger than N = 14) using a frozen assay protocol, a pre-specified decision threshold, and direct contrast testing for cell-type specificity.

### Figure 1 · Pre-Treatment SpatialScore Patient-Level Discrimination Across Vectra and CODEX

![Figure 1 · Pre-Treatment SpatialScore Patient-Level Discrimination Across Vectra and CODEX](./figures/fig1_layer1_plain_english.png)

*Patient-level pre-treatment AUROC for Vectra PD-1+ CD4+ (mean 0.939, median 0.959, N=14), CODEX all-CD4+ (0.917, N=12), sparse CODEX PD-1+ CD4+ (0.833, N=10), and comparison CODEX CD8+ (0.286, p=0.234, N=13; non-significant without direct contrast testing for specificity).*

> [!NOTE]
> **Why the Verdict Is 'Holds' (Qualified)**
>
> We assign a **qualified Holds** verdict because the central pre-treatment CD4+ SpatialScore association with response among treated patients reproduces numerically and survives patient-level non-parametric tests (AUROC 0.939, p = 0.0041), random-intercept LMMs, skew-robust medians/log-means (0.959), and 14/14 leave-one-patient-out deletion checks across both platforms on the same cohort, while disclosing the N = 14 serial-section TMA scope, non-demonstration of treatment benefit, unestablished CD4+ specificity (no direct contrast test), and different threshold rules (13/14 vs. 11/14).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the cohort reconciliation, patient-level sensitivity checks, cutoff optimism test, and CODEX controls reproduced offline by `case_08/reproduce_audit.py` (`audit_metrics.json`) from official PMC Open Data workbooks `MOESM5`–`MOESM7` (see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Patient-Level Sensitivity Tests

| Claim / Stress Test | Cohort / Scope | Audit Result | Patient-Level Check | Status |
| --- | --- | --- | --- | --- |
| **Cohort Reconciliation** | MOESM5/6/7 (14 pts: 7 R, 7 NR) | 66 CODEX & 67 Vectra spots | 63/66 & 62/67 RNA-seq matched; **0 label conflicts** | Verified |
| **Vectra Pre-Treatment (Fig. 4j, 4l)** | 1,385 cells; 14 patients | Mean **0.3145** vs **1.5227** | AUROC **0.9388** (MWU p = **0.0041**, LMM p = **0.0051**) | Holds |
| **Skew-Robust Median / Log-Mean** | 14 patients (Vectra) | AUROC **0.9592** (both) | MWU p = **0.0023**; spot-avg AUROC **0.9388** | Holds |
| **LOPO Deletion & Subsampling** | 14 deletion checks; 100 draws | **14/14** LOPO p < 0.05 | Max MWU p = **0.0082**; 98%/100% subsamples p < 0.05 (distinct from classification) | Holds |
| **Threshold Rule Comparison** | 14 patients (2 different rules) | Pt-12 mean (0.7908): **13/14** | LOO midpoint balanced-acc.: **11/14** (78.6%); rules differ | Caveat |
| **CODEX CD4+ vs CD8+ Check** | 12 pts CD4+ / 13 pts CD8+ | CD4+ AUROC **0.9167** (p = 0.0152) | CD8+ **0.2857** (p = 0.2343, NS; no direct contrast test) | Holds |

### 1. Cross-Workbook Cohort Reconciliation (`MOESM5`, `MOESM6`, `MOESM7`)
- **Question answered:** Do patient IDs, TMA spot IDs, and responder/non-responder group labels reconcile cleanly across the RNA-seq key (`MOESM5`, 64 spots), CODEX table (`MOESM6`, 116,451 scored cells across 66 spots), and Vectra table (`MOESM7`, 2,957 scored cells across 67 spots)?
- **What happened:** Every overlapping spot matches with **0 label conflicts** (`moesm6_codex_label_conflicts = 0`, `moesm7_vectra_label_conflicts = 0`). The 3 CODEX-only and 5 Vectra-only imaging spots absent from the RNA-seq linkage key are retained in primary imaging analyses, and restricting Vectra strictly to the 62 RNA-seq-matched spots is evaluated as an explicit sensitivity check (**AUROC 0.8980**, MWU p = **0.0111**).

### 2. Patient-Level Aggregation & Skew-Robust Sensitivity Checks (Vectra)
- **Question answered:** Does Vectra pre-treatment separation survive patient-level inference without treating 1,385 cells as independent observations, and how sensitive is it to extreme right-tail distance ratios?
- **Functional explanation:** Distance ratios are right-skewed because a cell sitting very close to a Treg produces a large denominator-driven ratio. Testing per-patient **medians**, **geometric (log-)means**, and **equal-weight spot averages** alongside **random-intercept patient mixed models (LMM)** assesses sensitivity to cell-level dependence and extreme values, though robustness across these checks does not rule out all forms of dependence or outlier effects.
- **What happened:** Arithmetic per-patient means yield **AUROC 0.9388** (95% patient bootstrap CI [0.7500, 1.0000], two-sided MWU **p = 0.004079**; pre-treatment LMM **p = 0.005137**; 4-group LMM **p = 0.008559**). Switching to per-patient medians or log-means *increases* AUROC to **0.9592** (MWU **p = 0.002331**), and equal-weight spot averaging preserves exact **AUROC 0.9388** (p = 0.004079).

### 3. Leave-One-Patient-Out Deletion Checks, Cell Subsampling & Threshold Procedures
- **Question answered:** How stable are patient-level significance tests under single-patient deletion and cell subsampling, and how do two different binary classification threshold rules perform across the 14 patients?
- **What happened:** Across all 14 leave-one-patient-out (`LOPO`) deletion significance checks, **14/14** remain p < 0.05 under both patient MWU (max p = **0.008159**, min AUROC **0.9286**) and random-intercept LMM. Randomly subsampling 50% or 75% of cells (100 iterations) retains patient-level MWU p < 0.05 in **98%** and **100%** of draws, respectively. These 14 deletion significance checks are distinct from 14 held-out binary classifications: applying Patient 12's observed mean (0.790768) across all 14 patients classifies **13/14 (92.9%)** correctly, whereas selecting training-midpoint thresholds by balanced accuracy inside each leave-one-out split classifies **11/14 (78.6%)** held-out patients correctly. Because these two procedures use different threshold-selection rules, the two-case difference cannot isolate optimism from identical fitting procedures.

### 4. CODEX Platform Verification & CD8+ Negative-Control Comparison
- **Question answered:** Does the SpatialScore replicate on CODEX sections from the same cohort, and what is observed in the authors' CD8+ comparison?
- **What happened:** Pre-treatment CODEX all-CD4+ T cells (698 cells across 12 patients: 6 R, 6 NR) achieve patient-level **AUROC 0.9167** (MWU **p = 0.015152**, LMM **p = 0.000249**). The sparser CODEX PD-1+ CD4+ subset (144 cells across 10 patients: 4 R, 6 NR) gives patient AUROC **0.8333**, cell-level LMM **p = 0.003290**, and patient-level MWU **p = 0.114286** (different summaries with limited patient-level power). Comparison CODEX CD8+ T cells (1,571 cells, 13 patients) yield **AUROC 0.2857** (p = **0.234266**) and PD-1+ CD8+ cells yield **AUROC 0.4000** (p = **0.662338**). Because no direct contrast test compares CD4+ against CD8+ discrimination, these non-significant CD8+ results do not establish CD4+ specificity or prove the absence of predictive information in CD8+ cells.

### Figure 2 · Estimator & Spot-Linkage Sensitivity vs. Binary Threshold Procedures

![Figure 2 · Estimator & Spot-Linkage Sensitivity vs. Binary Threshold Procedures](./figures/fig2_layer2_sensitivity_and_cutoff.png)

*A: Vectra patient-level AUROC across mean (0.9388), median (0.9592), log-mean (0.9592), spot-averaged (0.9388), and RNA-seq-matched spots (0.8980). B: Applying Patient 12's observed mean (0.7908) classifies 13/14 (92.9%), whereas LOO training-midpoint balanced-accuracy selection classifies 11/14 (78.6%); because the rules differ, the 2-case gap cannot isolate optimism alone.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline (`seed = 42`) by `uv run --frozen python case_08/reproduce_audit.py` against SHA-256 verified PMC Open Data workbooks (`MOESM5`–`MOESM7`) in `data/case_08/` and written to `audit_metrics.json` (66 metrics) and `intermediate_results.json` (see Figure 3).

### 1. Input Artifacts & Provenance
- **Manuscript:** Phillips et al., *Nature Communications* (2021), DOI `10.1038/s41467-021-26974-6`, PMCID `PMC8602403`.
- **Official PMC Open Data source:** `PMC8602403.1` Supplementary Data 3–5 (`41467_2021_26974_MOESM5_ESM.xlsx`, `MOESM6_ESM.xlsx`, `MOESM7_ESM.xlsx`).
- **Privacy & redistribution policy:** Public outputs (`audit_metrics.json`, `intermediate_results.json`, figures) contain cohort-level aggregates and provenance only; no individual patient rows are exported.

### 2. Model Specifications & Seeds
- **Patient-level non-parametric inference:** Two-sided `scipy.stats.mannwhitneyu` and `sklearn.metrics.roc_auc_score` on per-patient mean, median, log-mean (`log(clip(x, 1e-9))`), spot-averaged, and RNA-seq-matched summaries; 2,000-draw patient-level bootstrap (`np.random.default_rng(42)`) for 95% AUROC CI.
- **Mixed-effects modeling:** REML random-intercept patient LMM (`statsmodels.formula.api.mixedlm('SpatialScore_num ~ C(Groups)', ..., groups=Patients)`).
- **Stability & cutoff validation:** 14-fold LOPO (both MWU and LMM), 100-iteration cell subsampling at 50% and 75% (`default_rng(42)`), and 14-fold LOO-CV balanced-accuracy midpoint cutoff refitting.

### 3. Reproducible Commands & Scope Boundary
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_08
uv run --frozen python case_08/reproduce_audit.py
uv run --frozen python case_08/make_figures.py
```
- **Scope boundary:** Single-trial CITN-10 CTCL cohort (N = 14 patients); Vectra mIHC was profiled on serial sections of the same TMA rather than an independent external hospital cohort.

### Table 3.1 · Cohort Accounting and Cross-Workbook Reconciliation

| Platform / Subset | Source Workbook | Unit & Count | Reconciliation & Role |
| --- | --- | --- | --- |
| RNA-seq spot linkage key | `MOESM5_ESM.xlsx` | 14 patients (7 R, 7 NR); 64 spots | Label-consistency reference key |
| Vectra mIHC (all / pre-treatment) | `MOESM7_ESM.xlsx` | 2,957 total / 1,385 pre-tx cells; 67 spots; 14 pts | 62 RNA-seq matched + 5 imaging-only; 0 label conflicts |
| CODEX all-CD4+ (pre-treatment) | `MOESM6_ESM.xlsx` | 698 pre-tx cells (116,451 total); 66 spots; 12 pts | 63 RNA-seq matched + 3 imaging-only; 0 label conflicts |
| CODEX PD-1+ CD4+ (pre-treatment) | `MOESM6_ESM.xlsx` | 144 pre-tx cells; 10 pts (4 R, 6 NR) | Sparse subset LMM vs. patient MWU power check |
| CODEX CD8+ negative control | `MOESM6_ESM.xlsx` | 1,571 pre-tx cells; 13 pts | Negative-control specificity check |

### Table 3.2 · Vectra Pre-Treatment & Robustness Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Vectra per-patient pre-tx means (R vs. NR) | `vectra_patient_mean_r_pre` / `vectra_patient_mean_nr_pre` | 0.314545 / 1.522704 | Per-cell means: 0.349572 R vs. 0.764329 NR (`vectra_pre_n_cells` = 1,385) |
| Vectra patient AUROC & LMM | `vectra_patient_auroc` / `vectra_patient_mwu_p` / `vectra_lmm_pre_p` | 0.938776 / 0.004079 / 0.005137 | 95% bootstrap CI [0.750000, 1.000000]; 4-group LMM p = 0.008559 |
| Skew-robust median & log-mean | `vectra_patient_median_auroc` / `vectra_patient_logmean_auroc` | 0.959184 / 0.959184 | Both two-sided MWU p = 0.002331 |
| Spot-averaged & RNA-seq-matched | `vectra_spot_avg_auroc` / `vectra_rnaseq_matched_auroc` | 0.938776 / 0.897959 | MWU p = 0.004079 (spot-avg) and 0.011072 (62 RNA-seq spots) |
| LOPO & cell subsampling stability | `vectra_lopo_mwu_sig_of_14` / `vectra_subsample50_patient_sig_rate` / `vectra_subsample75_patient_sig_rate` | 14 / 0.98 / 1.00 | Max LOPO MWU p = 0.008159; min LOPO AUROC = 0.928571; LMM 14/14 |
| Threshold procedures (Pt-12 mean vs. LOO midpoint) | `vectra_insample_cutoff_acc` → `vectra_loocv_cutoff_acc` | 0.928571 → 0.785714 | 13/14 via observed Pt-12 mean (0.790768) vs. 11/14 via LOO training-midpoint balanced-acc. rule |

### Table 3.3 · CODEX Discovery & Negative-Control Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| CODEX all-CD4+ (N = 12 pts) | `codex_all_cd4_patient_auroc` / `codex_all_cd4_patient_mwu_p` / `codex_all_cd4_lmm_p` | 0.916667 / 0.015152 / 0.000249 | 698 pre-tx cells; cell means 0.349782 R vs. 0.686806 NR |
| CODEX PD-1+ CD4+ (N = 10 pts) | `codex_pd1_cd4_patient_auroc` / `codex_pd1_cd4_patient_mwu_p` / `codex_pd1_cd4_lmm_p` | 0.833333 / 0.114286 / 0.003290 | 144 sparse pre-tx cells (4 R, 6 NR); LMM sig, MWU underpowered |
| CODEX CD8+ comparison | `codex_cd8_patient_auroc` / `codex_cd8_patient_mwu_p` | 0.285714 / 0.234266 | 1,571 pre-tx cells (13 pts); `codex_pd1_cd8_patient_auroc` = 0.4000 (p = 0.662338); NS, no direct contrast test |

### Figure 3 · Patient-Level Deletion Checks and Cell-Subsampling Stability

![Figure 3 · Patient-Level Deletion Checks and Cell-Subsampling Stability](./figures/fig3_layer3_robustness_rates.png)

*All 14/14 leave-one-patient-out deletion significance checks remain p < 0.05 under patient-level Mann-Whitney U (max p=0.0082) and random-intercept LMM, and 98% (50% cells) to 100% (75% cells) of 100 cell subsamples remain significant at the patient level (distinct from held-out classification).*
