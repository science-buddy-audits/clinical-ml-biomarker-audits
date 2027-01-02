# TimiGP: Inferring cell-cell interactions and prognostic associations in the tumor immune microenvironment through gene pairs

**Independent Audit Brief · `CASE_10`** — **Verdict: Fragile / Substantially Overstated**

*An independent re-run matches all 54 published melanoma cell links, but biological-role and rescaling-free claims depend on relative rankings and comparing each gene with its typical level across patients.*

- **Paper:** Li et al., Cell Reports Medicine (2023)
- **DOI:** [10.1016/j.xcrm.2023.101121](https://doi.org/10.1016/j.xcrm.2023.101121)
- **Full Text:** [PMC10394258](https://pmc.ncbi.nlm.nih.gov/articles/PMC10394258/)
- **Audit Date:** 2027-01-01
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
| **Published links matched** | `54 of 54 links` | An independent survival re-run matched all 2,773 significant gene pairs and 54 directed cell links in 357 melanoma patients (144 deaths). |
| **Control gene sets** | `Ranked unfavorable` | Adding housekeeping or low-association genes gave both control sets unfavorable relative scores (−3.57% each jointly), showing relative-rank limits. |
| **Without rescaling** | `17 of 54 (31.5%)` | Skipping the step that compares each gene with its typical level across patients halved eligible gene pairs and kept only 17 of 54 reference links among 23 selected. |

> [!WARNING]
> **What did we find?**
>
> An independent survival re-run of the primary melanoma gene-pair pipeline matched the exact published sets of significant results (2,773 of 2,773 gene pairs and 54 of 54 directed cell links across 357 patients followed for survival with 144 deaths), and all 50 tested top gene pairs stayed significant after grouping by hospital collection site. However, our audit shows that TimiGP's directed arrows compare how gene activity tracks patient survival **relative** to other genes rather than directly measuring immune cells harming or helping one another: adding everyday housekeeping genes or low-association control genes assigns both sets unfavorable scores (−3.57% each jointly), the published 28-cell immune network ranks immune-suppressing cells (myeloid-derived suppressor cells #3 and regulatory T cells #5) above cancer-killing natural killer cells (#28), and skipping the step that compares each gene with its typical level across all patients keeps only 17 of 54 reference links among 23 selected.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the control-gene perturbations, published immune-network checks, and normalization tests.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Tumors contain a mix of cancer cells and many types of immune cells—some that help attack cancer and some that dampen the immune response. Researchers built a software method called **TimiGP** that compares pairs of genes inside each tumor sample (checking whether Gene A has higher activity than Gene B) and draws arrows between cell types based on how those gene-pair comparisons track patient survival. The goal is to rank which cell types look "favorable" versus "unfavorable" for survival.

The authors also suggested that comparing pairs of genes within each patient could help avoid complex cross-sample rescaling.

### What was measured and how

We independently audited the staged metastatic melanoma discovery dataset and marker gene lists bundled in the authors' public `TimiGP` package:

- **357 metastatic melanoma patients with survival follow-up** (**144 observed deaths**), evaluating **110,215** eligible gene pairs across **21 immune-cell categories plus a Tumor category** (**22 categories total**) from the Bindea2013 marker library.
- **Published 28-cell immune network** (**141** published directed links across **28** immune cell types from the Charoentong2017 marker library, compared with **142** links in our independent refit).
- **Two control gene sets** added to test how the relative ranking behaves on non-immune genes: **30 common housekeeping genes** (everyday cell-maintenance genes) and **30 non-immune genes** chosen from 500 candidates in this cohort for having the weakest individual links to survival.

*Scope note:* Raw expression files for the 5 external GEO cohorts, 2 immunotherapy cohorts, and 22 other cancer types were not bundled in the staged package, so our audit covers the primary melanoma discovery cohort and the authors' published 28-cell immune network.

### Key concepts and numbers, explained

A few everyday definitions explain why the significant-set counts matched yet the biological interpretation is fragile:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Survival follow-up** | Tracking how long patients live after diagnosis and whether a death is recorded during the study (here, 357 patients with 144 observed deaths). Longer survival means better outcomes. |
| **Inferring cell activity from gene signals** | Estimating immune-cell presence from bulk tumor RNA measurements of marker genes. Because bulk tissue mixes all cells together, gene signals are an indirect proxy rather than direct observation of living cells interacting. |
| **Directed arrow (gene-pair link)** | An arrow from cell group A to cell group B means that when A's marker genes are higher than B's marker genes in a tumor, patients tend to live longer. It compares how gene activity tracks survival—it does not prove A physically inhibits B. |
| **Relative favorability score** | Counting how often a cell group sits on the "better survival" side of an arrow (outgoing) minus how often it sits on the "worse survival" side (incoming). Because it is purely relative, a neutral or weak-signal gene group looks "unfavorable" whenever compared against strongly protective immune genes. |
| **Housekeeping and low-association controls** | Everyday cell-maintenance genes (like `ACTB` and `GAPDH`) and 30 non-immune genes selected from 500 candidates in this cohort for minimal individual survival association. Neither set is proven biologically inactive, but testing how the method ranks them shows whether an incoming arrow reflects relative comparison rather than active harm. |
| **Cohort median centering** | Shifting every gene across all 357 patients so its typical (median) level is zero before comparing Gene A against Gene B. This requires a whole cohort of patients, not just a single patient. |
| **Marker-list size effect** | Cell groups defined by longer lists of marker genes enter more gene pairs, which can give them more incoming arrows simply because they have more markers. |

### What our audit found

Our independent audit confirmed exact overlap of the significant gene-pair and cell-link sets while revealing three interpretive sensitivities:

1. **An independent survival re-run matched the published significant sets.** Across 110,215 eligible gene pairs in 357 melanoma patients (144 deaths), our independent Breslow survival implementation matched all **2,773 of 2,773** significant gene pairs and all **54 of 54** significant directed cell links (this checks exact set overlap rather than testing whether every individual model coefficient and p-value matched). All **50 of the top 50** saved gene pairs stayed strongly significant after stratifying by hospital collection site, and across all 22 marker categories (21 immune categories plus Tumor) the favorability scores tracked individual survival strength even after adjusting for overall immune gene activity.
2. **Housekeeping and low-association control genes received unfavorable scores.** When we added 30 housekeeping genes and 30 same-cohort low-association genes into the Bindea2013 analysis, both control sets received **0 outgoing arrows and 2 incoming arrows (−3.57% each)** in a joint fit (and **−5.36%** / **−3.64%** when added alone). Because the method ranks gene groups *relative* to one another, less-protective gene sets automatically look "unfavorable" next to protective immune genes. Consistently, after excluding the **8** links that point to Tumor, only **5 of the remaining 46 (10.9%)** immune-to-immune links showed a nominally significant positive hazard coefficient for the target cell in a two-score survival model—a conditional association after selection rather than proof of active harm.
3. **The authors' published 28-cell immune network shows counterintuitive rankings.** Parsing the published 28-cell immune network (**141** published links; **142** in our independent refit) ranks classically immune-suppressing cell groups—**myeloid-derived suppressor cells (#3 of 28, +12.1%)** and **regulatory T cells (#5 of 28, +6.4%)**—near the top as "favorable," while ranking cancer-killing **natural killer cells (CD56dim) dead last (#28 of 28, −11.3%)**. Across the 22 Bindea2013 categories, the number of incoming arrows also correlated with how many marker genes a category had (**correlation +0.59**).
4. **Turning off cohort median centering changed more than two-thirds of the network.** Although gene-pair comparisons are often framed as avoiding cross-sample rescaling for individual patients, turning off cohort-wide median centering cut eligible pairs from **110,215 to 51,420** and kept only **17 of 54 (31.5%)** reference links among **23** selected links.

> [!NOTE]
> **What should I take away?**
>
> An independent re-run of TimiGP matched all 2,773 published significant gene pairs and 54 directed links in melanoma and tracked overall immune survival gradients.
>
> However, interpreting its arrows as proof of harmful cell-cell interactions or as rescaling-free single-patient analysis is fragile: housekeeping and low-association control genes receive unfavorable scores, immune-suppressing cell groups rank near the top of the published 28-cell network, and turning off cohort median centering keeps only 17 of 54 reference links.
>
> Our verdict is **Fragile** (scoped specifically to biological-role and rescaling-free interpretation).

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Li et al.* (*Cell Reports Medicine*, 2023; PMC10394258), which introduces TimiGP, a gene-pair comparison framework for inferring directed tumor immune microenvironment (TIME) cell-cell links and relative cell favorability from bulk tumor RNA-seq. *Scope disclosure:* this audit executes on the staged TCGA metastatic melanoma discovery cohort (N = 357 patients with valid survival follow-up, 144 deaths), all 6 bundled marker libraries, and the authors' published 28-cell Charoentong2017 immune network; raw expression matrices for 5 external GEO cohorts, 2 Zenodo immunotherapy cohorts, and 22 pan-cancer TCGA cohorts are unstaged.

### 1. Clinical and scientific question
Translationally, this study asks whether comparing within-sample gene-pair ordering in bulk tumor RNA-seq can **(a)** infer directed biological cell-cell interaction hierarchies (X → Y) and favorable vs. unfavorable immune roles, and **(b)** operate without complex cohort-level rescaling.

### 2. What held up
- **Exact significant-set overlap in the primary melanoma pipeline (see Figure 2):** Across **110,215** eligible Bindea2013 gene pairs in the staged TCGA melanoma cohort (N = 357, 144 deaths), an independent Breslow Cox Wald implementation matches **2,773 / 2,773** significant marker pairs and **54 / 54** significant directed cell links against saved package outputs (exact set overlap; individual coefficients and p-values were not equality-tested across every pair). Under collection-site stratification (pooling small sites), all **50 / 50** tested top saved pairs remain p < 0.001. Across all **22** marker categories (**21 immune categories plus Tumor**), favorability scores track univariate gene survival z-scores (**Spearman r = −0.8353**, p = 1.3 × 10⁻⁶) and total-immune-adjusted survival z-scores (**r = −0.7723**, p = 2.5 × 10⁻⁵).

### 3. What weakens the biological-role and rescaling-free interpretation
- **Relative-ranking behavior on control gene sets (see Figure 1):** Injecting 30 housekeeping genes and 30 same-cohort low-association genes (selected for minimal univariate survival association from 500 sampled non-Bindea genes) into Bindea2013 assigns both control sets unfavorable relative scores (**Out = 0, In = 2, Diff = −3.5714%** each in a joint 2-control fit of 56 links; solo fits yield **−5.3571%** for housekeeping and **−3.6364%** for the low-association control). Neither control set is proven biologically inert, but because TimiGP scores categories purely in *relative* terms, non-protective gene sets accumulate incoming arrows whenever paired with protective immune markers—limiting interpretation of arrow direction as evidence of adverse biological activity.
- **Two-score Cox models & marker-size correlation:** Eight of the 54 links target Tumor, leaving **46** immune–immune links; in pairwise two-score Cox models (X + Y), only **5 / 46 (10.9%)** show a nominally significant positive target coefficient (HR_Y > 1, p < 0.05), a conditional association after selection rather than proof of independent harm. Across the 22 marker categories, in-degree correlates positively with marker-set size (**r = +0.5852**, p = **0.0042**).
- **Biologically counterintuitive 28-cell immune rankings:** Both the authors' published Charoentong2017 network (**141 links**) and our independent Breslow refit (**142 links**) rank canonically immunosuppressive myeloid-derived suppressor cells (**MDSC, #3/28**, +12.06% published / +12.68% refit) and regulatory T cells (**Treg, #5/28**, +6.38% / +6.34%) favorably while ranking cytotoxic **CD56dim NK** cells last (**#28/28**, −11.35% / −11.27%).
- **Cohort-centering dependence (see Figure 2):** Although gene-pair ratios are motivated as avoiding complex single-sample normalization, disabling cohort-level gene-wise median centering shrinks eligible pairs from **110,215 to 51,420** and retains only **17 / 54 (31.5%)** of reference links among **23** selected links (Spearman rank correlation **r = 0.5527**).

### 4. Clinical and editorial implications
For clinicians and biologists, TimiGP is a reproducible relative-ranking summary of cohort-level immune survival gradients, but its directed arrows should **not** be read as causal cell-cell inhibition or independent evidence that target cells (Y) are biologically harmful—nor does the standard workflow operate without cohort-wide median centering. For editors, clarifying that the default setting requires cohort-level median centering and that favorability is strictly relative prevents biological over-interpretation.

### 5. What evidence would resolve the uncertainty
Strengthening mechanistic claims requires orthogonal single-cell or spatial-transcriptomic validation of inferred X → Y interactions, marker-size-matched permutation controls, and explicit single-sample calibration benchmarks without cohort median centering.

### Figure 1 · Plain-English Summary: Relative Rankings for Control Gene Sets and Immune Cells

![Figure 1 · Plain-English Summary: Relative Rankings for Control Gene Sets and Immune Cells](./figures/fig1_layer1_plain_english.png)

*In the staged TCGA melanoma cohort (N = 357, 144 deaths), housekeeping and same-cohort low-association (30 of 500 sampled) control gene sets receive unfavorable relative scores in a joint 2-control fit (−3.57% each, 0 outgoing, 2 incoming links; solo fits: −5.36% and −3.64%). Both our refitted 28-cell immune network (142 links, plotted) and the published network (141 links) rank immunosuppressive MDSC (#3) and Treg (#5) above cytotoxic CD56dim NK cells (#28).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** (scoped specifically to biological-role and rescaling-free interpretation): an independent Breslow re-run matches all 2,773/2,773 significant pairs and 54/54 directed links in the staged TCGA melanoma cohort and tracks total-immune-adjusted survival (r = −0.7723). However, housekeeping and low-association control sets receive unfavorable relative scores (Out = 0, In = 2, −3.5714% jointly), only 5/46 immune–immune links have a nominally significant positive target coefficient in two-score models, marker-set size correlates with in-degree (r = +0.5852), the published 141-link 28-cell network ranks MDSC and Treg above CD56dim NK, and disabling cohort median centering keeps only 17/54 reference links among 23 selected.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the independent Breslow Cox set-overlap check, control-gene perturbations, Table S5 parser, and median-centering sensitivity checks executed offline by `case_10/reproduce_audit.py` (`audit_metrics.json`) on `CSkylarL/TimiGP` (`TCGA_SKCM06`, N = 357; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Interpretive Sensitivity Tests

| Audit Check | Scope / Perturbation | Audit Result | Control / Interpretation | Status |
| --- | --- | --- | --- | --- |
| **Bindea2013 Set-Overlap Re-Run** | `TCGA_SKCM06` (N = 357, 144 d) | **2,773 / 2,773** pairs; **54 / 54** links | Top-50 TSS-stratified 100%; 22-cat total-imm r = **−0.7723** | Holds |
| **Housekeeping & Low-\|z\| Controls** | +30 HK & +30 same-cohort low-\|z\| (of 500) | Joint: **Out = 0, In = 2 (−3.5714%)** each | Solo: HK **−5.3571%** (56 links), low-\|z\| **−3.6364%** (55 links) | Relative |
| **Charoentong Cell Rankings** | Table S5 (141) vs Breslow refit (142) | S5: `MDSC` **#3 (+12.06%)**, `Treg` **#5 (+6.38%)**, `NK` **#28 (−11.35%)** | Refit (142): +12.68 / +6.34 / −11.27; 22-cat marker r = **+0.5852** | Counterintuitive |
| **Median Centering & Two-Score Cox** | `GMNorm = FALSE` (51,420 pairs) & `X + Y` | **17 / 54 (31.5%)** ref links survive among **23** | Two-score `X+Y` nominal pos `Y` (HR > 1, p < 0.05): **5 / 46 (10.9%)** | Sensitive |

### 1. Independent `TCGA_SKCM06` Breslow Set-Overlap Check, Top-50 TSS Stratification & 22-Category Correlations
- **Question answered:** Does an independent Breslow Cox + hypergeometric enrichment implementation recover the exact significant pair and directed-link sets saved in the package, and do the top 50 saved pairs survive hospital Tissue Source Site (`TSS`) stratification?
- **What happened:** Filtering `SKCM06info` to positive survival times (N = 357, 144 deaths) and running vectorized Breslow Cox Wald testing across all **110,215** eligible Bindea2013 pairs (10% prevalence filter, `GMNorm = TRUE`, BH-FDR < 0.05) matches **2,773/2,773** significant marker pairs and **54/54** significant directed links with 100% set overlap against saved package outputs (note: this compares significant sets rather than equality-testing every individual coefficient, p-value, or upstream step). Stratifying the **top 50 saved pairs** by TCGA `TSS` (pooling small sites with <15 samples) retains **50/50 (100%)** at p < 0.001. Across all **22** Bindea2013 marker categories (**21 immune categories plus Tumor**), favorability `Diff` correlates strongly with univariate gene Cox z-scores (**r = −0.8353**, p = 1.32 × 10⁻⁶) and total-immune-adjusted cell Cox z-scores (**r = −0.7723**, p = 2.54 × 10⁻⁵; the total-immune proxy averages standardized expression scores excluding Tumor).

### 2. Control Gene-Set Perturbations & Two-Score Conditional Models
- **Question answered:** What happens when 30 housekeeping genes and 30 same-cohort minimal-`|z|` genes (selected from 500 sampled non-Bindea expressed genes in `TCGA_SKCM06`, `seed = 42`) are added to Bindea2013?
- **Functional explanation:** Neither housekeeping genes nor outcome-selected low-`|z|` genes are proven biologically inert, but whenever a strongly protective immune category `X` (HR < 1) is paired against a weaker-association control `Y` (HR ≈ 1), the ordering `X > Y` still tracks better survival, creating a directed link `X → Y` that lowers `Y`'s relative favorability score (`Out − In`).
- **What happened:** In a joint 2-control fit (56 links), both `Housekeeping_Real` and `Null_RealGenes_30` receive **Out = 0, In = 2 (Diff = −3.5714%)**. In separate single-control fits, `Housekeeping_Real` receives **Out = 0, In = 3 (Diff = −5.3571%, 56 links)** and `Null_RealGenes_30` receives **Out = 0, In = 2 (Diff = −3.6364%, 55 links)**. Of the 54 reference links, **8 target Tumor**, leaving **46** immune–immune links; in two-score `X + Y` Cox models across those 46 immune links, only **5/46 (10.87%)** show a nominally significant positive target coefficient (HR_Y > 1, p < 0.05), representing conditional association after selection rather than proof of independent biological harm.

### 3. Charoentong2017 Published Table S5 (141 Links) vs. Breslow Refit (142 Links) & Marker-Size Effect
- **Question answered:** Do the Charoentong2017 rankings yield biologically expected ordering of immunosuppressive vs. cytotoxic cells, and does marker-set size influence in-degree?
- **What happened:** Parsing the published Table S5 (`6_mmc6`, **141 links**) places `MDSC` at **#3/28 (+12.06%)**, `Treg` at **#5/28 (+6.38%)**, and `CD56dim NK` at **#28/28 (−11.35%)**; our independent Breslow refit (**142 links**) closely aligns (`MDSC` #3 +12.68%, `Treg` #5 +6.34%, `CD56dim NK` #28 −11.27%). Across all **22** Bindea2013 categories (21 immune + Tumor), marker-gene count correlates positively with incoming link count (**Spearman r = +0.5852**, p = **0.0042**).

### 4. Alternative-Specification Median-Centering Sensitivity (`GMNorm = FALSE`)
- **Question answered:** How strongly does TimiGP depend on cohort-level gene-wise median centering (`GMNorm = TRUE`)?
- **What happened:** Setting `GMNorm = FALSE` compares raw `log10(TPM + 1)` expression directly. Because genes expressed at very different baseline magnitudes rarely cross each other across patients, the 10% prevalence filter cuts eligible pairs from **110,215 to 51,420** (828 significant pairs, **23** selected links), retaining only **17/54 (31.5%)** of the reference links among the 23 selected (favorability Spearman **r = 0.5527**, p = **0.0076**).

### Figure 2 · Breslow Set-Overlap Check vs. Median-Centering Sensitivity & Marker-Size Confounding

![Figure 2 · Breslow Set-Overlap Check vs. Median-Centering Sensitivity & Marker-Size Confounding](./figures/fig2_layer2_robustness_and_norm.png)

*Left: Independent Breslow set overlap matches 54/54 Bindea2013 links and 50/50 top-50 TSS-stratified pairs, while GMNorm=FALSE (51,420 eligible pairs) retains 17/54 (31.5%) reference links among 23 selected, and two-score X+Y Cox models show nominally significant positive target coefficients in 5/46 (10.9%) immune–immune links. Right: Across all 22 categories (21 immune + Tumor), total-immune-adjusted survival correlation (|r| = 0.772) vs. marker-set size correlation (r = +0.585).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_10/reproduce_audit.py` against `data/case_10/` (`CSkylarL/TimiGP` + `6_mmc6` Table S5; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (45 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Li et al., *Cell Reports Medicine* (2023), DOI `10.1016/j.xcrm.2023.101121`, PMCID `PMC10394258`.
- **Deposited repository:** https://github.com/CSkylarL/TimiGP
- **Staged files:** `SKCM06info.rda`, `SKCM06rna.rda`, `CellType_Bindea2013_cancer.rda` (21 immune categories + `Tumor` = 22 categories), `Bindea2013c_COX_MP_SKCM06.rda`, `Bindea2013c_enrich.rda`, `CellType_Charoentong2017_Bindea2013_Xu2018_Immune.rda`, and `6_mmc6` (published Table S5 BioC JSON).

### 2. Model Specifications & Seeds
- **Independent Breslow Cox + enrichment (`run_exact_wald_timigp`):** Vectorized Newton–Raphson Cox PH Wald test (Breslow ties, `max_iter=8`), 50% non-zero gene filter, `log10(x + 1)` transform, optional cohort median centering (`gmnorm=True/False`), 10% pair prevalence filter, BH-FDR < 0.05, and hypergeometric cell-pair enrichment (BH-FDR < 0.05). Set-overlap check compares resulting significant pair and link sets against saved `.rda` objects (not an equality test of every coefficient or p-value).
- **Control gene sets (`evaluate_null_controls_and_charoentong`):** 30 canonical housekeeping genes (`HOUSEKEEPING_CANDIDATES`) and 30 minimal-`|z|` non-Bindea genes selected from 500 sampled expressed genes within `TCGA_SKCM06` (`np.random.default_rng(42)`), evaluated both jointly (56 links) and in separate solo fits (56 and 55 links).
- **Secondary Cox checks:** `lifelines.CoxPHFitter` (penalizer fallback `[0.0, 0.01, 0.1]`) for TCGA `TSS` stratification on the top 50 saved pairs (pooling small sites with <15 samples), total-immune-adjusted cell z-scores (total-immune proxy averages standardized scores across the 21 immune categories excluding `Tumor`; correlations computed over all 22 categories), and two-score `X + Y` Cox models across the 46 immune–immune links (excluding the 8 links targeting `Tumor`).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_10
uv run --frozen python case_10/reproduce_audit.py
uv run --frozen python case_10/make_figures.py
```
- **Unstaged artifacts:** Raw `.rda` expression matrices for 5 external GEO cohorts, 2 Zenodo ICI cohorts, and 22 pan-cancer TCGA cohorts.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Events / Subsets | Role in Audit |
| --- | --- | --- | --- |
| `TCGA_SKCM06` discovery | 357 patients (110,215 Bindea pairs; 21 immune + Tumor = 22 cats) | 144 deaths | Independent Breslow set-overlap check, control perturbations, `GMNorm = FALSE` sensitivity |
| Top-50 saved Bindea2013 pairs | 50 marker pairs | TSS strata (small sites <15 pooled) | Hospital tissue-source-site stratification stability |
| Bindea2013 immune–immune links | 46 links (`Y != Tumor`; 8 of 54 target `Tumor`) | Two-score `X + Y` Cox | Conditional nominal positive target `Y` check (HR_Y > 1, p < 0.05) |
| Charoentong2017 Table S5 vs. refit | 141 Table S5 / 142 Breslow refit links | 28 immune cell types | Published Table S5 parser vs. independent Breslow refit |

### Table 3.2 · Primary Set-Overlap & Control-Set Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Bindea2013 significant-set overlap | `bindea_sig_mp` (`bindea_ref_mp_overlap`) / `bindea_sig_edges` (`bindea_ref_edge_overlap`) | 2,773 (2,773) / 54 (54) | 100% set overlap across `bindea_pairs` = 110,215 (`n_samples` = 357, `n_events` = 144) |
| Top-50 TSS stratification & 22-cat z correlations | `tss_prop_p_lt_001` / `r_univariate_gene_z_diff` / `r_total_imm_adj_z_diff` | 1.0 / −0.8353 / −0.7723 | p = 1.32 × 10⁻⁶ (univariate) and 2.54 × 10⁻⁵ (total-immune-adjusted; 21 immune + Tumor) |
| Joint 2-control fit (56 links) | `hk_real_in` (`hk_real_diff`) / `null30_in` (`null30_diff`) | 2 (−3.5714%) / 2 (−3.5714%) | Both control sets receive Out = 0, In = 2 |
| Solo single-control fits | `hk_solo_diff` (`hk_solo_edges`, `hk_solo_in`) / `null30_solo_diff` (`null30_solo_edges`, `null30_solo_in`) | −5.3571% (56, 3) / −3.6364% (55, 2) | Unfavorable relative ranks persist when injected individually |
| Marker-count vs. in-degree (22 categories) | `r_marker_count_indegree` / `p_marker_count_indegree` | +0.5852 / 0.004226 | Larger marker sets accumulate more incoming links |

### Table 3.3 · Charoentong Table S5, Median-Centering & Two-Score Cox Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Published Table S5 (141 links) | `table_s5_mdsc_rank` (`table_s5_mdsc_diff`) / `table_s5_treg_diff` / `table_s5_cd56dim_nk_diff` | #3 (+12.06%) / #5 (+6.38%) / #28 (−11.35%) | Exact parser on `6_mmc6` (`table_s5_edges` = 141) |
| Breslow Charoentong refit (142 links) | `charoentong_mdsc_rank` (`charoentong_mdsc_diff`) / `charoentong_treg_diff` / `charoentong_cd56dim_nk_diff` | #3 (+12.68%) / +6.34% / −11.27% | `charoentong_sig_edges` = 142; closely aligns with Table S5 |
| `GMNorm = FALSE` sensitivity | `gmnorm_false_pairs` / `gmnorm_false_edges` / `gmnorm_false_ref54_overlap` | 51,420 / 23 / 17 | 17/54 (31.5%) ref links survive among 23 (`gmnorm_false_sig_mp` = 828; `r` = 0.5527, `p` = 0.007635) |
| Two-score `X + Y` immune–immune Cox | `joint_cox_imm_sig` / `joint_cox_imm_total` / `joint_cox_imm_prop` | 5 / 46 / 0.1087 | 5/46 (10.9%) show nominally significant positive `Y` (HR_Y > 1, p < 0.05; 8 links target Tumor) |
