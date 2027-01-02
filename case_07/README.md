# Multi-omics analysis identifies therapeutic vulnerabilities in triple-negative breast cancer subtypes

**Independent Audit Brief · `CASE_07`** — **Verdict: Fragile / Substantially Overstated**

*One breast-cancer subtype is genuinely immune-poor and lab drug tests switch an immune-visibility gene on, but large vulnerability screens fail false-alarm checks and three public files contain verified errors.*

- **Paper:** Lehmann et al., Nature Communications (2021)
- **DOI:** [10.1038/s41467-021-26502-6](https://doi.org/10.1038/s41467-021-26502-6)
- **Full Text:** [PMC8560912](https://pmc.ncbi.nlm.nih.gov/articles/PMC8560912/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_07
uv run python case_07/reproduce_audit.py
uv run python case_07/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Core tumor & lab finding** | `49/54 immune-poor` | One tumor subtype was strongly immune-poor, and all 9 lab drug tests turned an immune-visibility gene back on. |
| **Large target screens** | `0 hits at 5% filter` | Zero subtype-specific targets survived a standard 5% false-alarm filter across gene-disabling and mouse-tumor screens. |
| **Public code & data bugs** | `3 verified errors` | A survival script doubled patient rows, two protein-binding files swapped labels, and a summary table duplicated a gene column. |

> [!WARNING]
> **What did we find?**
>
> The paper's core biological observations held up in our checked inputs: one triple-negative breast cancer subtype is strongly depleted of immune cells (49 of 54 tumors vs. 55 of 129 in other subtypes), and three gene-switch-blocking drugs consistently raised activity of an immune-visibility gene across all 9 tests in pure dish-grown cancer cells (though gene activity alone does not prove restored immune attack). However, the broader claims of subtype-specific drug and gene targets do not survive standard 5% false-alarm filtering, bulk biopsy differences shrink and lose statistical significance after accounting for the immune-cell share of each biopsy, and three concrete code and file errors affect the public survival, protein-binding, and gene-table files.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the screen permutation checks, immune-cell adjustments, and bug proofs.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Triple-negative breast cancer is not a single uniform disease. Doctors and scientists group these tumors into four distinct **tumor subtypes** based on which genes are active inside them. One of these subtypes (called the **M subtype**) tends to contain very few immune cells.

In this widely cited study, the authors combined patient tumor measurements, large gene-disabling screens, and laboratory drug experiments to ask two questions: **(1)** whether each tumor subtype has its own unique weak spots for targeted drugs, and **(2)** whether drugs that turn silenced genes back on can increase immune-visibility gene activity in the immune-poor M subtype.

### What was measured and how

We independently re-ran the checks on the public datasets and analysis scripts staged from the authors' repository (wet-lab experiments, mouse immune studies, and controlled-access external cohorts were not publicly staged and lie outside this audit):

- **Patient tumor records:** Immune-cell classification in **183 tumors**, DNA loss records for an immune-related gene in **167 tumors**, and **time to worsening** (how long patients went before cancer returned or worsened) in **178 patients** with complete clinical records (**31 worsening events**).
- **Bulk biopsy gene activity:** Measurements of **gene activity** (how strongly genes are turned on or off) in **27 whole-tumor biopsies**, which mix cancer cells with nearby immune cells.
- **Laboratory models & target screens:** Two gene-disabling screens in dish-grown cancer cell lines (**14 lines** in one screen and **32 lines** in a second), drug tests in **9 mouse-grown patient tumor models**, and **9 pure cell-line drug tests** (3 cell lines treated with 3 drugs each), plus accompanying protein-binding and gene-activity summary files.

### Key concepts and numbers, explained

A few everyday concepts explain why the core tumor and dish-grown cell findings held up while the broad target lists and three public files did not:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Tumor subtypes** | Biologically distinct groups within the same cancer type. Different subtypes have different patterns of active genes and may respond differently to treatment. |
| **Tumor vs. immune-cell mixture** | A whole-tumor biopsy mixes cancer cells together with nearby immune cells. If a biopsy has fewer immune cells, immune-related genes can look lower overall even if the cancer cells themselves did not change as much. |
| **Gene activity & immune visibility** | Gene activity measures how strongly a cell turns specific genes on or off. Immune-visibility genes act like surface signposts that help immune cells spot cancer cells—though higher gene activity in a dish does not by itself prove restored immune attack. |
| **Laboratory models** | Cancer cells grown in plastic dishes (pure cancer cells, with no immune cells mixed in) or small pieces of patient tumors grown in mice to test drugs outside the patient. |
| **Time to worsening** | How long a patient goes after treatment before the cancer returns or worsens. Comparing subtypes accurately requires counting each patient once and defining a clear comparison group. |
| **False-alarm filtering & label shuffling** | When testing thousands of genes or drugs at once, many look promising by chance. Standard 5% false-alarm filtering screens out coincidences; shuffling subtype labels 50 times checks how many unadjusted hits appear by chance in the 14-line screen. |

### What our audit found

Our audit separated solid core biology from fragile large-scale target lists and three public file errors:

1. **Immune-poor biology and pure cell-line drug activation held up.** Among **183** patient tumors, **49 of 54 (90.7%)** in the M subtype were immune-poor compared with **55 of 129 (42.6%)** in other subtypes, and DNA loss of a key immune-signpost helper gene appeared in **14 of 46 (30.4%)** M-subtype tumors vs. **4 of 121 (3.3%)** others (**167** total). In pure dish-grown cancer cells (free of immune-cell mixing), all **9 of 9** drug-by-line tests raised activity of a key immune-visibility gene (more than 11-fold on average)—though gene activity alone cannot prove restored immunity.
2. **Large target screens yielded zero hits under a standard 5% false-alarm filter.** In the **14-line** gene-disabling screen, **2,245** unadjusted hits were fewer than the **3,235.7** average across **50 random label shuffles** (only this 14-line screen was shuffled), with **0** hits passing a 10% filter. In the **32-line** screen, **3,346** unadjusted hits left **3** at 10% and **0** at 5%, and the **9** mouse-grown tumor models yielded **0** drug hits at 5%. Zero discoveries at 5% mean the screens lack statistical support for subtype targets, though they do not prove every signal is pure noise.
3. **Bulk biopsy differences shrank and became uncertain after accounting for immune-cell mixtures.** In **27** whole-tumor biopsies, M-subtype tumors initially appeared lower in immune-visibility gene activity, but after adjusting for a 9-gene measure of immune-cell abundance, the estimated gaps shrank and no longer met standard statistical significance—showing attenuation and uncertainty rather than proving the effect is zero or purely an artifact.
4. **Three verified errors affect the public scripts and files.** First, the time-to-worsening script stacked all **178** patients twice into **356** rows to compare each subtype against a combined group containing copies of the same patients; removing the duplication and switching to a clean one-subtype-versus-all-others comparison changed one subtype's risk score from **1.87** to **2.30**. Second, two protein-binding data files had **100% swapped** internal treatment labels. Third, a published gene-activity table copied one immune-visibility gene's column identically into its neighbor (**100% identical**).

> [!NOTE]
> **What should I take away?**
>
> The M subtype of triple-negative breast cancer is genuinely immune-poor (49/54 tumors), and the tested drugs reliably switch on an immune-visibility gene inside pure dish-grown cancer cells (9/9 tests)—though gene activity alone does not demonstrate restored immune attack.
>
> However, the paper's broad lists of subtype-specific gene and drug targets yield zero hits at a standard 5% false-alarm threshold, bulk biopsy differences attenuate and lose statistical significance after immune-cell adjustment, and three public files contain verified errors.
>
> Our verdict is **Fragile**. The core cell-line gene activation and immune-poor tumor biology hold, while the broad target screens and affected public files need correction.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Lehmann et al.* (*Nature Communications*, 2021; PMC8560912), a widely cited multi-omic study mapping therapeutic vulnerabilities across four triple-negative breast cancer (TNBC) subtypes (BL1, BL2, M [mesenchymal], LAR). *Scope disclosure:* wet-lab assays, 4T1 mouse experiments (Fig. 6g–l), and controlled-access METABRIC/MET500/raw GDC HM450 and ATAC datasets are unstaged; all checks execute directly on the checked public TCGA, GISTIC2, CPTAC bulk RNA-seq, DepMap CRISPR/RNAi, PDTX xenograft, and cell-line files staged from `TransBioInfoLab/TNBC_analysis`.

### 1. Clinical and scientific question
Clinically and translationally, the paper asks **(a)** whether mesenchymal (M) TNBC tumors exhibit an immune-cold phenotype linked to epigenetic (PRC2/EZH2) MHC-I silencing that is reversible by PRC2 inhibitors, and **(b)** whether DepMap gene-dependency (CRISPR/RNAi) and patient-derived tumor xenograft (PDTX) drug screens identify robust subtype-specific therapeutic vulnerabilities across the four TNBC subtypes.

### 2. What held up
- **Robust mesenchymal immune-cold biology and B2M deletions:** In TCGA TNBC, mesenchymal tumors are strongly immune-cold (**49/54 = 90.7%** TIME ID+MR vs. **55/129 = 42.6%** non-M across **183** tumors; Fisher p = **4.0 × 10⁻¹⁰**; xCell ImmuneScore r = **−0.638**, p = **2.6 × 10⁻²²**), with enriched GISTIC2 B2M deletions (**14/46 = 30.4%** vs. **4/121 = 3.3%** across **167** tumors; Fisher p = **3.6 × 10⁻⁶**).
- **Cell-intrinsic PRC2-inhibitor transcriptional induction (see Figure 2B):** Across all **9/9** nominal drug-by-line contrasts (3 mesenchymal cell lines: BT549, CAL120, CAL51 × 3 PRC2 inhibitors: TAZ, CPI-1205, MAK-683), `HLA-B` is significantly upregulated (mean log2FC **+3.5703**, all 9 contrasts two-sided t-test p < 0.05; minimum 20 μM viability 53.9%–65.3%). Separately, among differentially expressed genes selected at **adjusted p < 0.05 and |logFC| > 1.5**, the share upregulated is **1,434/1,528 (93.9%)** in BT549, **1,070/1,188 (90.1%)** in CAL120, and **1,420/1,468 (96.7%)** in CAL51. *Caveat:* cell-line gene expression alone cannot demonstrate restored anti-tumor immunity.

### 3. What weakens the headline claim
- **DepMap and PDTX subtype-vulnerability screens fail multiplicity control (see Figure 1):** Using within-subtype Benjamini–Hochberg (BH) adjustment followed by union across the four subtypes, the **14-line** DepMap CRISPR scan yields **2,245** nominal p < 0.05 hits—fewer than the **3,235.7** (**3,236**) mean over **50** random label shuffles (**only CRISPR underwent the 50-shuffle comparison**)—and **0 hits at BH-FDR < 0.10** (hence 0 at 5%). Across **32** DepMap RNAi lines, **3,346** nominal hits yield **3 hits at 10% FDR** and **0 at 5% FDR**, and **9** PDTX xenograft models yield **0 drug-subtype hits at 5% FDR**. Zero 5% discoveries show that the screens lack FDR-controlled support, though they do not establish noise dominance.
- **Bulk CPTAC MHC-I associations attenuate and lose significance after immune-cell proxy adjustment (see Figure 2A):** In **27** bulk CPTAC TNBC RNA-seq tumors (9 M-subtype), adding a 9-gene leukocyte-infiltration proxy attenuates binary-M `HLA-A` from β = **−0.6597** to **−0.2181** (adjusted p = **0.5096**, displayed as **0.510**) and `TAP1` from **−1.2381** to **−0.6707** (adjusted p = **0.0765**), while continuous-M regressions for `HLA-A`, `B2M`, `TAP2`, and `NLRC5` shift from unadjusted p ≤ **0.0075** to adjusted p ≥ **0.1533** (**0.153**). Attenuation and lost significance in 27 bulk tumors create substantial uncertainty but do not prove confounding or eliminate tumor-intrinsic expression differences.
- **Three verified repository code and artifact defects:** (1) On **178** complete TCGA survival patients (**31** PFI events), the author script concatenates the cohort twice (**356 rows**) to compare each subtype against an overlapping "TNBC all" reference—yielding BL2 hazard ratio (HR) = **1.866** (p = 0.1102) versus **2.296** (p = **0.0522**, displayed as **0.052**) in a deduplicated **178-row** one-versus-rest BL2 model; because switching from duplicated aggregate-reference to one-versus-rest changes **both the contrast and row duplication**, the HR shift should not be attributed solely to duplication. (2) Two `CAL51` ChIP-seq peak BED files have **100%** swapped internal treatment labels (`DMSO` vs. `TAZ`). (3) The published HLA heatmap table duplicates `HLA-B` identically into `HLA-C` (**100%** match).

### 4. Clinical and editorial implications
For translational researchers, PRC2 inhibition for `HLA-B` transcriptional induction in mesenchymal TNBC cell lines retains solid cell-intrinsic support (without proving restored immunity from expression alone), whereas the DepMap/PDTX subtype-vulnerability catalogs should **not** be treated as FDR-validated target lists. For editors, the repository warrants an erratum correcting the 356-row duplicated Cox script, swapped `CAL51` ChIP-seq peak IDs, and duplicated `HLA-B`/`HLA-C` heatmap column.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) larger powered TNBC cell-line/PDTX cohorts with formal FDR control before claiming subtype-specific vulnerabilities, (2) single-cell or spatially resolved tumor-intrinsic MHC-I profiling in patient biopsies alongside functional immune-killing validation, and (3) corrected repository files with verified ChIP-seq peak provenance.

### Figure 1 · Subtype Vulnerability Screens: 0 Hits Pass BH-FDR < 0.05 (CRISPR Below 50-Shuffle Mean)

![Figure 1 · Subtype Vulnerability Screens: 0 Hits Pass BH-FDR < 0.05 (CRISPR Below 50-Shuffle Mean)](./figures/fig1_layer1_plain_english.png)

*Across 14 DepMap CRISPR lines, 2,245 nominal p<0.05 hits (within-subtype tests, union across 4 subtypes) fall below the 50-shuffle mean (3,235.7; only CRISPR was shuffled) with 0 hits at BH-FDR < 0.10. Across 32 RNAi lines (3,346 nominal; 3 at 10% FDR) and 9 PDTX models, combined BH-FDR < 0.05 hits equal 0 (explicitly summing CRISPR, RNAi, and PDTX). Zero 5% discoveries show lack of FDR-controlled support rather than proving noise dominance.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because core mesenchymal immune-cold phenotypes (49/54 = 90.7% vs. 55/129; 183 tumors), B2M deletions (14/46 vs. 4/121; 167 tumors), and cell-intrinsic PRC2-inhibitor HLA-B induction (9/9 contrasts, mean log2FC +3.5703) genuinely hold. However, DepMap CRISPR/RNAi and PDTX vulnerability screens yield 0 BH-FDR < 0.05 hits, bulk CPTAC MHC-I associations attenuate and lose significance after 9-gene leukocyte-proxy adjustment (HLA-A p = 0.5096; cont-M p ≥ 0.1533), and three repository code/data defects affect survival, ChIP-seq, and heatmap files.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the five independent verification checks reproduced offline by `case_07/reproduce_audit.py` (`audit_metrics.json`) against checked public files from `TransBioInfoLab/TNBC_analysis` (see Figures 1 and 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Tests

| Audit Check | Dataset / Denominator | Audit Result | Control / Bug Detail | Status |
| --- | --- | --- | --- | --- |
| **M Immune-Cold & B2M Deletions** | TIME (N = 183); GISTIC2 (N = 167) | Cold **49/54 (90.7%)** vs **55/129**; B2M **14/46** vs **4/121** | xCell r = **−0.6381** (p = 2.6 × 10⁻²²); B2M p = 3.6 × 10⁻⁶ | Holds |
| **PRC2i Cell-Line Induction** | 3 lines × 3 drugs (**9/9** `HLA-B`); DE rule | `HLA-B` mean **+3.5703** (9/9 p < 0.05) | Selected DE up: BT549 1,434/1,528, CAL120 1,070/1,188, CAL51 1,420/1,468 | Holds* |
| **DepMap CRISPR & RNAi Screens** | 14 CRISPR lines; 32 RNAi lines | CRISPR **2,245** raw → **0** FDR < 0.10; RNAi **3,346** → **3** (< 0.10), **0** (< 0.05) | 50-shuffle null (CRISPR only) mean = **3,235.7**; within-subtype BH union | No 5% Hits |
| **PDTX Drug Screen** | 9 xenograft models × drugs | **0** drug-subtype hits at BH-FDR < 0.05 | Within-subtype BH across drugs; no 50-shuffle run | No 5% Hits |
| **CPTAC Bulk MHC-I RNA-seq** | 27 bulk tumors (9 M-subtype) | `HLA-A` β **−0.6597 → −0.2181** (p = **0.5096**) | `TAP1` **−1.2381 → −0.6707** (p = **0.0765**); cont-M p ≥ **0.1533** | Attenuated |
| **Repo Code & Artifact Defects** | 178 PFI patients (31 events); BEDs; heatmap | 356-row BL2 HR **1.866** vs 178-row 1-vs-rest **2.296** (p = **0.0522**) | `CAL51` BED swap (**1.0**); `HLA-B==HLA-C` (**1.0**) | Code Bugs |

### 1. Mesenchymal Immune-Cold Biology, GISTIC2 Deletions & Cell-Line PRC2 Induction
- **Question answered:** Do the foundational mesenchymal immune-cold phenotype, B2M deletions, and cell-intrinsic PRC2-inhibitor transcriptional responses reproduce cleanly from the staged matrices?
- **What happened:** In TCGA TNBC (**183** tumors with `TIME_CLASS`), **49/54 (90.74%)** of `M` tumors fall into immune-depleted/margin-restricted (`ID`/`MR`) classes vs. **55/129 (42.6%)** of non-M tumors (Fisher exact p = 4.00 × 10⁻¹⁰), and the continuous `M` centroid correlates negatively with `xCell_ImmuneScore` (r = −0.6381, p = 2.57 × 10⁻²²). In GISTIC2 (**167** tumors), `B2M` deletions (< −0.7) occur in **14/46 (30.43%)** of `M` tumors vs. **4/121 (3.3%)** of non-M tumors (Fisher p = 3.56 × 10⁻⁶).
- **Separating `HLA-B` contrasts from Figure 2B's selected-gene percentages:** In pure `BT549`, `CAL120`, and `CAL51` cell lines treated with `TAZ`, `CPI-1205`, and `MAK-683`, **9/9** nominal drug-by-line contrasts significantly upregulate `HLA-B` (mean log2FC **+3.5703**, all two-sided t-test p < 0.05; minimum 20 μM viability 53.9%–65.3%). Separately, applying the differential-expression selection rule **adjusted p < 0.05 and |logFC| > 1.5** (plotted in Figure 2B) shows upregulated shares of **1,434/1,528 (93.85%)** in `BT549`, **1,070/1,188 (90.07%)** in `CAL120`, and **1,420/1,468 (96.73%)** in `CAL51`. *Holds* with scope note: cell-line gene expression alone cannot demonstrate restored anti-tumor immunity.

### 2. DepMap CRISPR/RNAi & PDTX Multiplicity and Permutation Null Audit
- **Question answered:** Do the reported subtype-specific gene dependencies (DepMap) and drug sensitivities (PDTX) survive Benjamini–Hochberg (BH) FDR control, and how does the CRISPR screen compare against random label shuffles?
- **Procedure & results:** For each gene screen, two-sided Pearson correlation t-tests are run against the four TNBC centroids (`BL1`, `BL2`, `M`, `LAR`), BH adjustment is applied **within each subtype**, and gene hits are counted as the **union across the four subtypes**. Across **14** DepMap CRISPR TNBC lines, **2,245** genes reach nominal p < 0.05, compared with a mean of **3,235.7** across **50** random shuffles of the 14 line labels (**only CRISPR underwent the 50-shuffle comparison**), and **0 genes** pass BH-FDR < 0.10 (hence 0 at 5%). Across **32** DepMap RNAi lines, **3,346** nominal hits leave **3** at 10% FDR and **0** at 5% FDR. Across **9** PDTX xenograft models, within-subtype BH adjustment of logit-AUC drug regressions yields **0 hits** at 5% FDR. Zero 5% discoveries show that the screens lack FDR-controlled support, though they do not establish that the underlying data are dominated by noise.

### 3. CPTAC Bulk RNA-seq Immune-Cell Proxy Adjustment (n = 27)
- **Question answered:** How sensitive are bulk CPTAC MHC-I expression associations in mesenchymal tumors to adjusting for immune-cell abundance?
- **Functional explanation:** Because leukocytes express abundant MHC-I transcripts, bulk RNA-seq mixes cancer-cell and immune-cell expression. Adding a 9-gene leukocyte-infiltration proxy (`PTPRC`, `CD3E`, `CD3D`, `CD2`, `CD8A`, `CD19`, `CD14`, `MS4A1`, `CD68`) into OLS regressions tests sensitivity to tissue composition.
- **What happened:** In **27** bulk CPTAC tumors (9 M-subtype), adding the 9-gene proxy attenuates binary-M `HLA-A` from β = **−0.6597** to **−0.2181** (adjusted p = **0.5096**) and `TAP1` from **−1.2381** to **−0.6707** (adjusted p = **0.0765**). For the continuous `M` centroid, all four core genes (`HLA-A`, `B2M`, `TAP2`, `NLRC5`) move from unadjusted p ≤ **0.0075** to adjusted p ≥ **0.1533**. This attenuation and loss of statistical significance in 27 bulk tumors introduces uncertainty but does not prove confounding or eliminate tumor-intrinsic expression differences.

### 4. Three Verified Repository Code & Artifact Defects
- **Duplicated 356-row vs. deduplicated 178-row Cox model:** On **178** complete TCGA PFI patients (**31** events), the author survival script concatenates the cohort with a duplicate copy labeled `'TNBC all'` (**356 rows**), yielding BL2 HR = **1.866** (p = 0.1102; BL1 HR 0.811, TIME SR HR 0.587). Fitting a deduplicated **178-row** one-versus-rest BL2 model yields HR = **2.296** (p = **0.0522**). Because the two models differ in **both the contrast** (aggregate `'TNBC all'` reference vs. one-versus-rest) **and row duplication**, the full HR change should not be attributed to duplication alone. Separately, TMB 10-year PFI truncation (`tmb_over10y_events` = 0) reproduces `tmb_all_p` = 0.0083 and `tmb_bl1_p` = 0.0211.
- **Swapped `CAL51` ChIP-seq BED labels & duplicated heatmap column:** Every peak ID (100%) in `CAL51_H3K27_DMSOvTAZ_peaks.filtered.bed` contains `'TAZvDMSO'` and vice versa (`cal51_chip_swap_d2t` = 1.0, `cal51_chip_swap_t2d` = 1.0), and in `NLRC5_HLA_heat.csv`, `HLA-B` and `HLA-C` are 100% identical (`heatmap_hlab_eq_hlac` = 1.0).

### Figure 2 · CPTAC Leukocyte-Proxy Attenuation vs. Cell-Line PRC2i Gene Upregulation

![Figure 2 · CPTAC Leukocyte-Proxy Attenuation vs. Cell-Line PRC2i Gene Upregulation](./figures/fig2_layer2_cptac_and_prc2.png)

*Left: In 27 bulk CPTAC tumors, adding a 9-gene leukocyte proxy attenuates binary-M HLA-A (−0.6597 to −0.2181, p=0.5096) and TAP1 (−1.2381 to −0.6707, p=0.0765); attenuation and lost significance do not prove confounding. Right: Among cell-line DE genes selected at adj. p<0.05 and |logFC|>1.5, upregulated shares are BT549 1,434/1,528 (93.9%), CAL120 1,070/1,188 (90.1%), and CAL51 1,420/1,468 (96.7%); separately, 9/9 nominal HLA-B drug-by-line contrasts increase (mean log2FC +3.5703), though expression alone does not prove restored immunity.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_07/reproduce_audit.py` against `data/case_07/` (`TransBioInfoLab/TNBC_analysis`; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (40 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Lehmann et al., *Nature Communications* (2021), DOI `10.1038/s41467-021-26502-6`, PMCID `PMC8560912`.
- **Deposited repository:** https://github.com/TransBioInfoLab/TNBC_analysis (Zenodo 5517463).
- **Staged files:** `Table_S2_TNBCsubtype clinical information and signatures.xlsx`, `GISTIC/*all_data_by_genes*`, `DE_anno_{CAL51,CAL120,BT549}.csv`, `{TAZ,CPI,MAK}_drug.csv`, `M_centroid_RNAseq_testing.csv.gz`, `CPTAC prospective revised.xlsx`, `TNBCtype_screen_V2.csv`, `depmap_RNAi_TNBC.csv`, `sgRNA_gene_effect_TNBC.csv`, `PDTX/{DrugResponsesAUCModels,PDTX_models_result}.csv`, `NLRC5_HLA_heat.csv`, and `CAL51_H3K27_{DMSOvTAZ,TAZvDMSO}_peaks.filtered.bed`.

### 2. Model Specifications & Seeds
- **DepMap scan (`_depmap_scan`):** Exact Pearson correlation two-sided t-tests across all 4 subtype centroids (`BL1`, `BL2`, `M`, `LAR`) with within-subtype BH-FDR adjustment and union across subtypes; 50-permutation null (`np.random.default_rng(42)`) is run on CRISPR only (14 lines).
- **CPTAC leukocyte-proxy adjustment:** `statsmodels.api.OLS` regressing `HLA-A`, `B2M`, `TAP1`, `TAP2`, `NLRC5` on binary or continuous `M` plus the mean expression of 9 canonical leukocyte markers (`PTPRC`, `CD3E`, `CD3D`, `CD2`, `CD8A`, `CD19`, `CD14`, `MS4A1`, `CD68`).
- **Survival models:** `lifelines.CoxPHFitter(penalizer=0.0)` contrasting the 356-row duplicated aggregate-reference (`'TNBC all'`) table against the 178-row deduplicated one-versus-rest BL2 model adjusted for `Age` and `Stage_num` (changing both contrast and duplication).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_07
uv run --frozen python case_07/reproduce_audit.py
uv run --frozen python case_07/make_figures.py
```
- **Unstaged artifacts:** Wet-lab assays, 4T1 mouse experiments (Fig. 6g–l), and controlled-access METABRIC, MET500, and raw GDC HM450/ATAC datasets.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Unit & Count | Subgroups / Endpoints | Role in Audit |
| --- | --- | --- | --- |
| TCGA TNBC `TIME_CLASS` | 183 tumors (54 M; 129 non-M) | Immune-cold (`ID`+`MR`): 49/54 vs 55/129 | Immune-cold Fisher test & xCell Pearson r |
| TCGA GISTIC2 `B2M` CNV | 167 tumors (46 M; 121 non-M) | `B2M` deletion (< −0.7): 14/46 vs 4/121 | Subtyped copy-number deletion Fisher test |
| TCGA TNBC PFI survival | 178 complete patients (31 events) | 4 subtypes (`BL1`, `BL2`, `M`, `LAR`) | 356-row duplicated aggregate-ref vs 178-row 1-vs-rest BL2 Cox |
| CPTAC bulk RNA-seq | 27 TNBC tumors (9 M-subtype) | Binary & continuous `M` + 9-gene leukocyte proxy | Unadjusted vs. leukocyte-proxy-adjusted MHC-I OLS |
| DepMap CRISPR & RNAi screens | 14 CRISPR lines; 32 RNAi lines | Within-subtype BH union; 50-perm null (CRISPR only) | Multiplicity & permutation-null audit |
| PDTX drug screen | 9 xenograft models × drugs | Logit-AUC regression × 4 subtypes (within-subtype BH) | BH-FDR < 0.05 drug-sensitivity audit |
| PRC2 cell-line experiments | 9 contrasts (3 lines × 3 drugs) | `BT549`, `CAL120`, `CAL51` × `TAZ`, `CPI`, `MAK` | Nominal `HLA-B` log2FC; DE up % (adj. p < 0.05, \|logFC\| > 1.5); BED/heatmap |

### Table 3.2 · Verified Biology & Multiplicity Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Mesenchymal immune-cold & xCell | `time_m_cold_prop` / `tcga_xcell_r` | 0.9074 / −0.6381 | 49/54 vs 55/129 (183); `time_p` = 4.00 × 10⁻¹⁰; `tcga_xcell_p` = 2.57 × 10⁻²² |
| GISTIC2 `B2M` deletion in M | `gistic_b2m_m_prop` / `gistic_b2m_p` | 0.3043 / 3.56 × 10⁻⁶ | 14/46 vs 4/121 (167 tumors); enriched `B2M` deletions in M |
| PRC2i `HLA-B` induction & DE up % | `prc2_hlab_mean_log2fc` / `prc2_hlab_sig_9` | 3.5703 / 9 | 9/9 nominal `HLA-B` p < 0.05; selected DE up: BT549 1,434/1,528 (0.9385), CAL120 1,070/1,188 (0.9007), CAL51 1,420/1,468 (0.9673) |
| DepMap CRISPR raw vs. perm & FDR | `depmap_crispr_raw` / `depmap_crispr_perm50_mean` / `depmap_crispr_fdr10` | 2,245 / 3,235.7 / 0 | 14 lines; 50-shuffle null (CRISPR only); 0 pass within-subtype BH union < 0.10 |
| DepMap RNAi & PDTX FDR | `depmap_rnai_raw` / `depmap_rnai_fdr10` / `depmap_rnai_fdr05` / `pdtx_fdr05` | 3,346 / 3 / 0 / 0 | 32 RNAi lines & 9 PDTX models; 0 hits at BH-FDR < 0.05 |

### Table 3.3 · CPTAC Leukocyte-Proxy Adjustment & Repository Defect Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| CPTAC binary-M `HLA-A` adjustment | `cptac_hlaa_unadj_beta` → `cptac_hlaa_adj_beta` (`cptac_hlaa_adj_p`) | −0.6597 → −0.2181 (0.5096) | Attenuates and loses significance after 9-gene leukocyte proxy (n = 27) |
| CPTAC binary-M `TAP1` & cont-M panel | `cptac_tap1_adj_p` / `cptac_cont_m_unadj_max_p` → `cptac_cont_m_adj_min_p` | 0.0765 / 0.0075 → 0.1533 | `cptac_tap1_unadj_beta` = −1.2381 → −0.6707 (attenuation, not proof of zero effect) |
| Duplicated vs. deduplicated BL2 Cox | `cox_dup_bl2_hr` vs. `cox_prop_bl2_hr` (`cox_prop_bl2_p`) | 1.866 vs. 2.296 (0.0522) | 178 patients (31 events): 356-row `'TNBC all'` ref vs 178-row 1-vs-rest (changes contrast + duplication) |
| ChIP BED swap & heatmap duplication | `cal51_chip_swap_d2t` / `cal51_chip_swap_t2d` / `heatmap_hlab_eq_hlac` | 1.0 / 1.0 / 1.0 | 100% BED peak-ID swap; 100% `HLA-B` == `HLA-C` column match |
| TMB 10-year PFI check | `tmb_all_p` / `tmb_bl1_p` / `tmb_over10y_events` | 0.008321 / 0.021123 / 0 | Zero PFI events after 10 years |
