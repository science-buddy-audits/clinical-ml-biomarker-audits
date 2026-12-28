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
| **Relative-Rank Controls** | `Out=0, In=2 (−3.57%)` | Joint 2-control fit (solo: −5.36% HK, −3.64% low-\|z\|); relative ranking limit |
| **Sensitivity & Rank** | `17/54 (31.5%) Edges` | GMNorm=FALSE sensitivity; Table S5 MDSC #3/28, NK #28/28; X+Y 5/46 |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Li et al.* (*Cell Reports Medicine*, 2023, `PMC10394258`, `CSkylarL/TimiGP`), which introduces `TimiGP` to infer tumor immune microenvironment (TIME) cell-cell interaction hierarchies from gene-pair ratios. *Scope disclosure:* this audit executes on the staged discovery cohort `TCGA_SKCM06` (N = 357 valid survival / 144 deaths), all 6 package marker sets, and published Table S5 (`6_mmc6.xlsx`), while raw `.rda` expression matrices for the 5 external GEO cohorts, 2 Zenodo ICI cohorts, and 22 pan-cancer TCGA cohorts are unstaged.
>
> - **Layer 1 (Plain English):** Credits exact numerical reproduction of the primary `TCGA_SKCM06` Cox pipeline while explaining three interpretive sensitivities (relative-ranking behavior on housekeeping and same-cohort low-marginal-association gene sets, biologically counterintuitive Charoentong rankings, and `GMNorm=FALSE` alternative-specification sensitivity).
> - **Layer 2 (Methodological Walkthrough):** Exact Breslow (142 edges) and published Table S5 (141 edges) rankings, null-control perturbation test, and total-immune Cox adjustment.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_10/reproduce_audit.py` (`audit_metrics.json`) on `CSkylarL/TimiGP`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Li et al. (2023) introduced TimiGP, a gene-pair ratio framework that infers directed cell-cell interaction networks and ranks immune cell types in relative favorability terms. Auditing the authors' public `CSkylarL/TimiGP` package reproduces the primary melanoma Cox pipeline identically—while illustrating the limits of interpreting relative network direction as independent evidence of adverse biological activity or normalization-free single-sample inference (see Figure 1). *(Scope disclosure: this audit executes on staged discovery `TCGA_SKCM06` N = 357 / 144 deaths, all 6 package marker sets, and published Table S5 `6_mmc6.xlsx`; raw `.rda` matrices for 5 external GEO, 2 Zenodo ICI, and 22 pan-cancer TCGA cohorts are unstaged.)*

Four verified findings separate exact computational reproduction from interpretive sensitivity:

1. **Primary `TCGA_SKCM06` Cox pipeline reproduces identically:** Across 110,215 Bindea2013 gene pairs (N = 357, 144 deaths), exact Cox PH Wald testing reproduces **2,773 / 2,773** significant marker pairs and **54 / 54** significant cell-cell edges; the tested top-50 pairs remain 100% stable under TCGA Tissue Source Site stratification (50/50 p < 0.001), and favorability tracks univariate gene survival z-scores (**r = −0.835**) as well as total-immune-adjusted survival z-scores (**r = −0.772**, separate correlation analysis).
2. **Relative-ranking behavior on housekeeping and low-marginal-association control gene sets:** Housekeeping genes (30 candidates) and a low-marginal-association control set (30 non-Bindea genes with the smallest `|z|` univariate Cox score selected from a 500-gene sampled candidate pool within the same `TCGA_SKCM06` cohort, `seed=42`) receive unfavorable relative rankings (**Out = 0, In = 2**, Diff = **−3.57%** each in a joint 2-control fit of 56 edges; separate solo fits yield **−5.36%** [Out=0, In=3, 56 edges] for housekeeping and **−3.64%** [Out=0, In=2, 55 edges] for the 30 low-`|z|` genes). Because TimiGP defines favorability in relative terms, this illustrates the limits of interpreting network direction as independent evidence of adverse biological activity rather than establishing a ground-truth classification error.
3. **Biologically counterintuitive Charoentong rankings (published Table S5 141 edges vs. Breslow 142 edges):** Parsing the authors' exact published Table S5 (**141 edges**) yields interpretation-sensitive relative rankings in which `MDSC` (**#3 / 28**, +12.06%) and `Treg` (**#5 / 28**, +6.38%) rank favorably while `CD56dim NK` ranks **#28 / 28** (−11.35%); our independent Breslow reproduction (**142 edges**) closely matches (`MDSC` #3 +12.68%, `Treg` #5 +6.34%, `CD56dim NK` #28 −11.27%), and in-degree correlates with marker-set size (**r = 0.585**, p = 0.0042).
4. **Alternative-specification normalization sensitivity (`GMNorm = FALSE`) & pairwise `X+Y` Cox check:** The original paper prescribes cohort-level gene-wise median normalization (`GMNorm = TRUE`), while also framing gene-pair ratios as avoiding complicated normalization in individual samples. As an alternative-specification sensitivity, disabling `GMNorm` (`GMNorm = FALSE`) alters the eligible pair universe passing prevalence filtering (**110,215 to 51,420 pairs**) and recovers **17 / 54 (31.5%)** of reference edges (23 total edges). Separately, in pairwise two-cell Cox models (`X + Y`, without total-immune adjustment), **5 / 46 (10.9%)** immune-immune edges retain an independently adverse `Y` coefficient (HR_Y > 1, p < 0.05).

### Figure 1 · Plain-English Summary: Relative Rankings on Housekeeping, Low-|z| Controls & Charoentong

![Figure 1 · Plain-English Summary: Relative Rankings on Housekeeping, Low-|z| Controls & Charoentong](./figures/fig1_layer1_plain_english.png)

*In TCGA_SKCM06 (N=357), housekeeping and same-cohort low-marginal-association (30 minimal-|z| of 500) control sets receive unfavorable relative rankings in a joint 2-control fit (−3.57% each, Out=0, In=2; solo fits: −5.36% and −3.64%); Breslow (142 edges) and published Table S5 (141 edges) both show counterintuitive MDSC #3 and Treg #5 vs CD56dim NK #28 relative ranks.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The study verdict is **Fragile** (scoped specifically to biological-role and normalization-free interpretation): the primary `TCGA_SKCM06` Cox pipeline reproduces identically (2,773/2,773 pairs, 54/54 edges) and tracks total-immune-adjusted survival (r = −0.772), while housekeeping and same-cohort low-marginal-association control sets receive unfavorable relative rankings (Out=0, In=2), only 5/46 pairwise `X+Y` targets show independently adverse `Y`, marker-set size correlates with in-degree (r = 0.585), Table S5 shows counterintuitive MDSC/Treg vs. CD56dim NK rankings, and `GMNorm=FALSE` recovers 17/54 (31.5%) reference edges.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_10/reproduce_audit.py` (`audit_metrics.json`) on `CSkylarL/TimiGP` (`TCGA_SKCM06`, N = 357; see Figure 2).

| Audit Check | Scope / Perturbation | Audit Result | Control / Interpretation | Status |
| --- | --- | --- | --- | --- |
| **Bindea2013 Exact Cox Repro** | TCGA_SKCM06 (N=357, 144 d) | **2,773 / 2,773** pairs; **54 / 54** edges | Top-50 TSS-stratified 100%; total-imm r = **−0.772** | Holds |
| **Housekeeping & Low-\|z\| Controls** | +30 HK & +30 same-cohort low-\|z\| (of 500) | Joint: **Out=0, In=2 (−3.57%)** each | Solo: HK **−5.36%** (56 edges), low-\|z\| **−3.64%** (55 edges) | Relative |
| **Charoentong Cell Rankings** | Table S5 (141) vs Breslow (142) | S5: `MDSC` **#3 (+12.06%)**, `Treg` **#5 (+6.38%)**, `NK` **#28 (−11.35%)** | Breslow (142): +12.68 / +6.34 / −11.27; marker r=**0.585** | Counterintuitive |
| **Normalization & Pairwise X+Y** | `GMNorm=FALSE` (51,420 pairs) & `X+Y` | Only **17 / 54 (31.5%)** ref edges recovered | Pairwise `X+Y` adverse sig `Y` (HR>1, p<0.05): **5 / 46 (10.9%)** | Sensitive |

### Figure 2 · Exact Cox Repro vs. Normalization Sensitivity & Marker-Size Confounding

![Figure 2 · Exact Cox Repro vs. Normalization Sensitivity & Marker-Size Confounding](./figures/fig2_layer2_robustness_and_norm.png)

*Left: Primary Bindea2013 edges (54/54) and top-50 TSS stratification (100%) hold, while GMNorm=FALSE (51,420 eligible pairs) recovers 31.5% (17/54) and pairwise X+Y Cox retains adverse significant Y in 10.9% (5/46). Right: Total-immune-adjusted survival correlation (|r|=0.772) vs marker-set size confounding (r=0.585).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_10/reproduce_audit.py` (`audit_metrics.json`) using `CSkylarL/TimiGP` in `data/case_10/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_10/reproduce_audit.py` → `audit_metrics.json`)
- **Primary Reproduction (`TCGA_SKCM06`, N = 357, 144 events):** 110,215 Bindea2013 pairs, 2,773/2,773 significant marker pairs, 54/54 significant edges (`tss_prop_p_lt_001 = 1.0` across the tested top-50 pairs); separate correlation analyses: univariate gene Cox z-scores r = −0.8353 (p = 1.32 × 10⁻⁶) and total-immune-adjusted z-scores r = −0.7723 (p = 2.54 × 10⁻⁵).
- **Relative-Ranking Controls & Charoentong:** In a joint 2-control fit (56 edges), 30 housekeeping candidates (`hk_real_in = 2, diff = −3.5714%`) and 30 same-cohort low-marginal-association genes (minimal `|z|` from a 500-gene sampled pool, `seed=42`; `null30_in = 2, diff = −3.5714%`) both receive unfavorable relative rankings (separate solo fits: housekeeping `−5.3571%` [Out=0, In=3, 56 edges], low-`|z|` `−3.6364%` [Out=0, In=2, 55 edges]); marker-count vs. in-degree r = 0.5852 (p = 0.0042). Published Table S5 executable parser (**141 edges**): `MDSC` #3/28 (+12.0567%), `Treg` #5/28 (+6.3830%), `CD56dim NK` #28/28 (−11.3475%); separate Breslow reproduction (**142 edges**): `MDSC` #3 (+12.68%), `Treg` #5 (+6.34%), `CD56dim NK` #28 (−11.27%).
- **Normalization & Pairwise `X+Y` Cox:** `GMNorm = FALSE` shrinks eligible pairs from 110,215 to 51,420 (828 sig MP, 23 edges) and recovers 17/54 (31.5%) reference edges (`r_gmnorm_true_false_diff = 0.5527, p = 0.0076`); pairwise `X+Y` Cox models (not total-immune-adjusted) yield adverse significant `Y` (HR_Y > 1, p < 0.05) in 5/46 (10.9%) immune-immune edges.
