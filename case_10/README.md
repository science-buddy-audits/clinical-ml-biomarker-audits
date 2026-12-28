# TimiGP: Inferring cell-cell interactions and prognostic associations in the tumor immune microenvironment through gene pairs

**Independent Audit Brief · `CASE_10`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Li et al., Cell Reports Medicine (2023)
- **Published:** Cell Reports Medicine (2023)
- **DOI:** [10.1016/j.xcrm.2023.101121](https://doi.org/10.1016/j.xcrm.2023.101121)
- **Full Text:** [PMC10394258](https://pmc.ncbi.nlm.nih.gov/articles/PMC10394258/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_10_audit_brief.pdf](./case_10_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_10
uv run python case_10/reproduce_audit.py
uv run python case_10/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **TCGA-SKCM Repro** | `54 / 54 Edges` | 110,215 pairs, 2,773/2,773 marker pairs; top-50 pairs 100% TSS stable |
| **Null Control Artifact** | `Out=0, In=2 (−3.57)` | Real housekeeping & survival-selected null genes placed in unfavorable layer |
| **Normalization & Rank** | `17/54 (31.5%) Edges` | GMNorm=FALSE drops 68.5% of edges; MDSC #3/28 favorable, NK #28/28 |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*Cell Reports Medicine*, 2023, `PMC10394258`, `CSkylarL/TimiGP`), which introduces `TimiGP` to infer tumor immune microenvironment (TIME) cell-cell interaction hierarchies from gene-pair ratios. *Scope disclosure:* this audit executes on the staged discovery cohort `TCGA_SKCM06` (N = 357 valid survival / 144 deaths), all 6 package marker sets, and published Table S5 (`6_mmc6.xlsx`), while raw `.rda` expression matrices for the 5 external GEO cohorts, 2 Zenodo ICI cohorts, and 22 pan-cancer TCGA cohorts are unstaged.
>
> - **Layer 1 (Plain English):** Credits exact numerical reproduction of the primary `TCGA_SKCM06` Cox pipeline while explaining three methodological fragilities (housekeeping/null gene misclassification, paradoxical Charoentong favorable rankings, and `GMNorm=FALSE` sensitivity).
> - **Layer 2 (Methodological Walkthrough):** Exact Breslow (142 edges) and published Table S5 (141 edges) rankings, null-control perturbation test, and total-immune Cox adjustment.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_10/reproduce_audit.py` (`audit_metrics.json`) on `CSkylarL/TimiGP`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Li et al. (2023) introduced TimiGP, a gene-pair ratio framework that infers directed cell-cell interaction networks and ranks immune cell types from favorable to unfavorable in cancer survival. Auditing the authors' public `CSkylarL/TimiGP` package reproduces the primary melanoma Cox pipeline identically—while revealing that the gene-pair ranking math misclassifies inert housekeeping and survival-null genes as 'unfavorable' immune cells (see Figure 1). *(Scope disclosure: this audit executes on staged discovery `TCGA_SKCM06` N = 357 / 144 deaths, all 6 package marker sets, and published Table S5 `6_mmc6.xlsx`; raw `.rda` matrices for 5 external GEO, 2 Zenodo ICI, and 22 pan-cancer TCGA cohorts are unstaged.)*

Four verified findings separate exact computational reproduction from methodological fragility:

1. **Primary `TCGA_SKCM06` Cox pipeline reproduces identically:** Across 110,215 Bindea2013 gene pairs (N = 357, 144 deaths), exact Cox PH Wald testing reproduces **2,773 / 2,773** significant marker pairs and **54 / 54** significant cell-cell edges; the tested top-50 pairs remain 100% stable under TCGA Tissue Source Site stratification (50/50 p < 0.001), and favorability tracks univariate gene survival z-scores (**r = −0.835**) as well as total-immune-adjusted survival z-scores (**r = −0.772**, separate correlation analysis).
2. **Relative-favorability artifact on housekeeping and survival-selected null genes:** Adding 30 real housekeeping genes or 30 non-Bindea genes selected for minimal observed univariate survival association places both control sets into the bottom 'unfavorable' layer (**Out = 0, In = 2**, relative favorability diff = **−3.57**)—demonstrating that TimiGP's ratio direction encodes *relative* favorability against protective immune genes rather than absolute pro-tumor biology.
3. **Paradoxical Charoentong rankings (published Table S5 141 edges vs. Breslow 142 edges):** Parsing the authors' exact published Table S5 (**141 edges**) yields immunosuppressive `MDSC` **#3 / 28** (+12.06) and `Treg` **#5 / 28** (+6.38) as favorable while ranking cytotoxic `CD56dim NK` dead last (**#28 / 28**, −11.35); our independent Breslow reproduction (**142 edges**) closely matches (`MDSC` #3 +12.68, `Treg` #5 +6.34, `CD56dim NK` #28 −11.27), and in-degree correlates with marker-set size (**r = 0.585**, p = 0.0042).
4. **Normalization pair-universe shift (`GMNorm = FALSE`) & pairwise `X+Y` Cox check:** While STAR Methods Eq. 1 prescribes `GMNorm = TRUE`, disabling cohort normalization (`GMNorm = FALSE`) shrinks the eligible pair universe passing prevalence filtering from **110,215 to 51,420 pairs** and recovers only **17 / 54 (31.5%)** of reference edges (23 total edges). Separately, in pairwise two-cell Cox models (`X + Y`, without total-immune adjustment), only **5 / 46 (10.9%)** immune-immune edges retain an adverse significant `Y` coefficient (HR_Y > 1, p < 0.05).

### Figure 1 · Plain-English Summary: Housekeeping & Null Controls Are Flagged 'Unfavorable'

![Figure 1 · Plain-English Summary: Housekeeping & Null Controls Are Flagged 'Unfavorable'](./figures/fig1_layer1_plain_english.png)

*In TCGA_SKCM06 (N=357), TimiGP places 30 real housekeeping and 30 survival-selected null genes into the unfavorable layer (diff −3.57, Out=0, In=2); Breslow (142 edges) and published Table S5 (141 edges) both rank MDSC #3 and Treg #5 favorable over CD56dim NK #28.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because the primary `TCGA_SKCM06` Cox pipeline reproduces identically (2,773/2,773 pairs, 54/54 edges) and tracks total-immune-adjusted survival (r = −0.772), whereas negative-control housekeeping and survival-null genes are misclassified into the 'unfavorable' layer (`Out=0, In=2`), marker-set size confounds in-degree (r = 0.585), Charoentong ranks MDSC #3 / Treg #5 favorable over CD56dim NK #28, and `GMNorm=FALSE` drops edge recovery to 31.5%.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_10/reproduce_audit.py` (`audit_metrics.json`) on `CSkylarL/TimiGP` (`TCGA_SKCM06`, N = 357; see Figure 2).

| Audit Check | Scope / Perturbation | Audit Result | Control / Interpretation | Status |
| --- | --- | --- | --- | --- |
| **Bindea2013 Exact Cox Repro** | TCGA_SKCM06 (N=357, 144 d) | **2,773 / 2,773** pairs; **54 / 54** edges | Top-50 TSS-stratified 100%; total-imm r = **−0.772** | Holds |
| **Housekeeping & Null Controls** | +30 HK & +30 survival-selected null | Both placed in unfavorable layer (**Out=0, In=2**) | Relative favorability diff = **−3.57** (not absolute effect) | Artifact |
| **Charoentong Cell Rankings** | Table S5 (141) vs Breslow (142) | S5: `MDSC` **#3 (+12.06)**, `Treg` **#5 (+6.38)**, `NK` **#28 (−11.35)** | Breslow (142): +12.68 / +6.34 / −11.27; marker r=**0.585** | Paradox |
| **Normalization & Pairwise X+Y** | `GMNorm=FALSE` (51,420 pairs) & `X+Y` | Only **17 / 54 (31.5%)** ref edges recovered | Pairwise `X+Y` adverse sig `Y` (HR>1, p<0.05): **5 / 46 (10.9%)** | Sensitive |

### Figure 2 · Exact Cox Repro vs. Normalization Sensitivity & Marker-Size Confounding

![Figure 2 · Exact Cox Repro vs. Normalization Sensitivity & Marker-Size Confounding](./figures/fig2_layer2_robustness_and_norm.png)

*Left: Primary Bindea2013 edges (54/54) and top-50 TSS stratification (100%) hold, while GMNorm=FALSE (51,420 eligible pairs) recovers 31.5% (17/54) and pairwise X+Y Cox retains adverse significant Y in 10.9% (5/46). Right: Total-immune-adjusted survival correlation (|r|=0.772) vs marker-set size confounding (r=0.585).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_10/reproduce_audit.py` (`audit_metrics.json`) using `CSkylarL/TimiGP` in `data/case_10/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_10/reproduce_audit.py` → `audit_metrics.json`)
- **Primary Reproduction (`TCGA_SKCM06`, N = 357, 144 events):** 110,215 Bindea2013 pairs, 2,773/2,773 significant marker pairs, 54/54 significant edges (`tss_prop_p_lt_001 = 1.0` across the tested top-50 pairs); separate correlation analyses: univariate gene Cox z-scores r = −0.8353 (p = 1.32 × 10⁻⁶) and total-immune-adjusted z-scores r = −0.7723 (p = 2.54 × 10⁻⁵).
- **Negative Controls & Charoentong:** 30 real housekeeping genes (`hk_real_in = 2, diff = −3.5714`) and 30 survival-selected null genes (`null30_in = 2, diff = −3.5714`) both fall into the unfavorable layer; marker-count vs. in-degree r = 0.5852 (p = 0.0042). Published Table S5 executable parser (**141 edges**): `MDSC` #3/28 (+12.0567), `Treg` #5/28 (+6.3830), `CD56dim NK` #28/28 (−11.3475); separate Breslow reproduction (**142 edges**): `MDSC` #3 (+12.68), `Treg` #5 (+6.34), `CD56dim NK` #28 (−11.27).
- **Normalization & Pairwise `X+Y` Cox:** `GMNorm = FALSE` shrinks eligible pairs from 110,215 to 51,420 (828 sig MP, 23 edges) and recovers 17/54 (31.5%) reference edges (`r_gmnorm_true_false_diff = 0.5527, p = 0.0076`); pairwise `X+Y` Cox models (not total-immune-adjusted) yield adverse significant `Y` (HR_Y > 1, p < 0.05) in 5/46 (10.9%) immune-immune edges.
