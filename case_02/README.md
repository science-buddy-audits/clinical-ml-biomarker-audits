# A prognostic neural epigenetic signature in high-grade glioma

**Independent Audit Brief · `CASE_02`** — **Verdict: Fragile / Substantially Overstated**

*Public files omit the 363-patient discovery cohort and living-patient survival follow-up; staged mutation, proteomics, and single-profile cell-type checks remain uncertain.*

- **Paper:** Drexler et al., Nature Medicine (2024)
- **DOI:** [10.1038/s41591-024-02969-w](https://doi.org/10.1038/s41591-024-02969-w)
- **Full Text:** [PMC11186787](https://pmc.ncbi.nlm.nih.gov/articles/PMC11186787/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_02_audit_brief.pdf](./case_02_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_02
uv run python case_02/reproduce_audit.py
uv run python case_02/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Survival follow-up** | `84 of 121 usable` | Public table has 84 deaths, 36 living patients lacking follow-up, and 1 missing status/duration; continuous linear HR is 1.00 (CI 0.70–1.43). |
| **Mutations & proteins** | `0 of 11 genes` | 0/11 adjusted mutation tests detected differences; proteomics has 28 rows (22 RTKI/II overlap OR 42; 27 in 19-module WGCNA). |
| **Single-profile check** | `29% → 6% neurons` | On the repository's 1 example tumor profile, estimated neuron share dropped 4.9× with a tumor-aware reference. |

> [!WARNING]
> **What did we find?**
>
> In the public files for this brain-tumor study, a binary high-versus-low neural cutoff still separated survival among 84 deceased validation patients after adjusting for age and sex. However, the public repository omits the main 363-patient discovery cohort and provides only 121 validation rows (84 observed deaths, 36 living patients lacking follow-up times, and 1 row missing vital status and duration) rather than the paper's 187-patient cohort. Within those 84 deceased cases, the continuous neural score provided no clear evidence of a linear trend (with a wide uncertainty interval), 0 of 11 adjusted mutation tests detected differences, the small proteomics study overlapped existing tumor subtypes, and a single-profile cell-type check shifted nearly fivefold depending on the reference library.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the survival models, mutation checks, and reference sensitivity tests.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Glioblastoma is an aggressive form of brain cancer with limited treatment options. Doctors and scientists have noticed that some glioblastomas interact closely with surrounding nerve cells (neurons), potentially helping tumors grow faster.

The authors of this study created a chemical-tag score—called a "neural epigenetic signature"—measured from tumor DNA. They proposed that tumors with a "high-neural" score carry a worse survival outlook, have distinct gene mutations, produce different nerve-related proteins, and contain more neuron-like signals.

Note that this is a **prognostic** marker question: it asks whether a tumor's score predicts how long patients survive overall, not whether a specific drug works better in one group.

### What was measured and how

The researchers measured chemical tags attached to DNA (called DNA methylation) across thousands of spots on the genome to calculate a neural score for each tumor, and then split patients into "high-neural" and "low-neural" groups.

Crucially, **not all patient data from the paper were included in the public repository** we audited:

- **Missing from the public files:** The main 363-patient discovery cohort, a separate 72-patient pediatric/midline glioma cohort, and the full 187-patient TCGA validation survival cohort. Instead, the public validation table has **121 rows**: **84 observed deaths** with positive survival times, **36 living patients** lacking usable follow-up times, and **1 row with missing vital status and duration**.
- **Available to audit:** Those 121 validation rows (yielding an 84-patient deceased-only survival check, and 76 complete cases for full subtype adjustment), mutation records for 11 cancer genes, a small protein study with **28 metadata rows** (**22** in the RTKI/RTKII subtype overlap check and **27** in the 19-module protein-network check), and **1 example tumor profile** used to test how sensitive neuron-fraction estimates are to the reference library.

### Key concepts and numbers, explained

A few everyday definitions explain why our audit found the public evidence incomplete and uncertain:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **DNA methylation** | Tiny chemical tags placed on DNA that help switch genes on or off. Different cell types—such as neurons versus tumor cells—carry distinct tag patterns. |
| **Survival follow-up & censoring** | In a survival study, some patients are still alive when the study ends. Recording how long they were followed ("censoring") is essential; dropping living patients leaves only deceased cases and can distort survival estimates. |
| **Cutoff vs. continuous score** | Splitting a continuous score into just "high" and "low" can look different from testing the score step-by-step across its full range, especially when a small sample leaves wide uncertainty. |
| **Hazard ratio (HR)** | A relative rate comparing how quickly deaths occur in one group versus another over time. An HR of 1.0 means no difference; an HR of 1.8 means an 80% higher instantaneous death rate (it is not a direct percentage difference in who survives). |
| **Multiple-testing adjustment** | When testing many genes or protein groups at once, adjusting for the number of tests helps separate real findings from chance coincidences. |
| **Subtype overlap** | If almost all "high-neural" tumors in a small study already belong to one known tumor subtype and "low-neural" tumors belong to another, it is hard to tell whether protein differences reflect the new score or the known subtype. |
| **Cell-type deconvolution** | A mathematical recipe that estimates what percentage of a mixed tumor sample comes from neurons versus other cells by comparing it to a reference library. Changing the reference library can sharply change the answer. |

### What our audit found

Using every dataset present in the public repository, we checked the survival validation, gene mutations, protein clusters, and single-profile neuron-fraction calculation. Four findings stand out:

1. **Public survival validation is incomplete and leaves substantial uncertainty.** Because 36 living patients lack usable follow-up times and 1 row lacks vital status and duration, the paper's 187-person analysis cannot be reconstructed here; we could only evaluate **84 deceased patients**. In those 84 patients, unadjusted median survival was **8.35 vs. 12.39 months** (a borderline unadjusted difference), while the age- and sex-adjusted binary split reached statistical significance (HR 1.80). Adding known tumor subtypes and diagnosis year also reduced the sample to **76 complete cases** and weakened the estimate below standard significance (HR 1.53). Testing the **continuous neural score** step-by-step gave a flat point estimate (**HR 1.00** per 10% increase) with a wide uncertainty range (**0.70 to 1.43**), which provides no clear evidence of a linear trend in these 84 deceased cases without ruling out an association.
2. **0 of 11 adjusted mutation tests detected differences.** Across all 11 major brain-tumor genes in the public validation mutation file, none passed multiple-testing adjustment between high- and low-neural tumors.
3. **The small protein study overlapped known tumor subtypes and weakened after multiple-testing adjustment.** Among 28 protein metadata rows (with 19.5% missing protein values), 22 RTKI/RTKII tumors lined up strongly with high- versus low-neural labels (odds ratio 42). Across the **27 samples** in the saved 19-module protein-network tables, the highlighted nerve-related module (`MEblue`) did not survive multiple-testing adjustment, though another module (`MEbrown`) did.
4. **A single-profile neuron-fraction check shifted nearly fivefold with a brain-tumor reference.** On the repository's **1 example tumor profile**, a general whole-body reference estimated **28.7% neurons**, whereas a glioblastoma-aware reference estimated **5.8%** (a 4.9-fold drop). Because only one profile is staged, this is a single-profile reference-sensitivity check rather than a patient-population estimate.

> [!NOTE]
> **What should I take away?**
>
> In the public validation files, a binary high-versus-low neural split still associated with shorter survival among 84 deceased glioblastoma patients after adjusting for age and sex.
>
> However, the main 363-patient discovery dataset is unstaged, the 121-row validation table omits follow-up for 36 living patients plus 1 row with missing status/duration, the continuous linear estimate in 84 decedents has wide uncertainty (0.70–1.43), 0 of 11 adjusted mutation tests detected differences, the small proteomics study overlapped RTKI/II subtypes (22 samples) with MEblue failing 19-module FDR (27 samples), and the single-profile neuron estimate shifted 4.9× across references.
>
> Our verdict is **Fragile**. Independent prognostic and mechanistic robustness cannot be established from the public artifacts without complete right-censored follow-up and subtype-controlled analyses.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Drexler et al.* (*Nature Medicine*, 2024; PMC11186787), which proposes a DNA-methylation "neural epigenetic signature" for prognostic stratification and biological characterization of high-grade glioma. *Scope disclosure:* the primary clinical discovery cohort (n = 363 GSE240704 methylation and survival data), the H3K27-altered DMG cohort (n = 72), and the full published N = 187 TCGA-GBM survival cohort are not staged in the public repository. The staged TCGA CSV contains **121 rows**: **84 observed deaths** with positive durations, **36 living patients** lacking usable follow-up, and **1 row with missing vital status and duration**; TCGA survival checks therefore evaluate a deceased-only N = 84 proxy (and N = 76 complete cases for full subtype adjustment).

### 1. Clinical and scientific question
Clinically, this study proposes a **prognostic** epigenetic biomarker separating high-grade gliomas into "high-neural" and "low-neural" groups with distinct survival, somatic mutation profiles, synaptic proteomic modules, and inferred neuronal content. For clinical adoption, a prognostic signature must add independent survival information beyond standard molecular subtypes and remain robust across continuous scoring, multiple-testing control, and reference assumptions.

### 2. What held up
- **Binary age/sex-adjusted survival separation in the deceased TCGA proxy:** Within the 84 deceased TCGA-GBM patients with positive survival durations, the binary high- versus low-neural cutoff reproduces a statistically significant age- and sex-adjusted survival association (**HR 1.8009**, p = **0.011928**; proportional-hazards minimum p = 0.4064), and a centered squared neural-score term in an IDH-wildtype model reaches nominal significance (**exp(β) = 1.5363**, p = **0.017901**).
- **Negative-direction WGCNA brown module:** Among the 19 WGCNA proteomics modules (n = 27 from saved correlation/p-value tables), the negatively correlated MEbrown module (r = −0.5596) survives Benjamini–Hochberg FDR control (**q = 0.04574**).

### 3. What weakens the headline claim
- **Incomplete TCGA survival data and uncertain continuous/subtype-adjusted estimates (see Figure 1):** Because 36 living patients lack usable follow-up and 1 row has missing vital status and duration, the published N = 187 survival analysis cannot be reconstructed here. Within the N = 84 deceased-only proxy, unadjusted medians are **8.345 vs. 12.386 months** (log-rank **p = 0.077156**; unadjusted binary Cox HR = 1.4952, p = 0.078240). Adding full DNA-methylation subclass and diagnosis year both adjusts for covariates and drops the sample to **N = 76** complete cases, attenuating the binary estimate to **HR 1.5334** (**p = 0.090201**; adjustment alone does not explain the attenuation). Replacing the binary cutoff with a **continuous linear neural score** per +0.10 unit (N = 84) yields **HR 1.0004** (approximate 95% CI **0.70–1.43**, **p = 0.998188**)—providing no clear linear evidence in these selected decedents, though the wide interval cannot rule out an association.
- **0 of 11 adjusted TCGA somatic mutation tests detected differences (see Figure 2):** Across all 11 tested driver genes, none pass Benjamini–Hochberg FDR control (PIK3CA OR = **0.58**, p = 0.404, q = 0.810; TP53 OR = **2.22**, p = 0.146, q = 0.529).
- **FFPE proteomics (28 metadata rows) overlaps RTKI/II (22 samples) and MEblue fails 19-module FDR (27 samples):** Across the 28-row proteomics cohort (19.5% missing protein-matrix entries), neural group status closely tracks RTKI versus RTKII methylation subclasses across **22 RTK samples** (**OR = 42.0**, p = **0.001492**—indicating strong collinearity rather than proven causal confounding). In the saved 19-module WGCNA tables (**n = 27**), the highlighted synaptic module MEblue (r = 0.4194, nominal p = 0.029419) fails Benjamini–Hochberg FDR (**q = 0.27948**).
- **4.9-fold single-profile reference sensitivity in neuron deconvolution:** On the repository's single example glioblastoma methylation profile, non-negative least-squares neuron fraction falls from **28.7%** (0.2866) under the pan-tissue Moss atlas to **5.8%** (0.0584) under a brain- and GBM-aware reference—a single-profile reference-sensitivity check that cannot be generalized to a patient population.

### 4. Clinical and editorial implications
For clinicians, the public repository does not yet establish that the neural epigenetic score provides robust prognostic value independent of established glioblastoma methylation subclasses (RTKI, RTKII, Mesenchymal-like). For editors and reviewers, depositing complete right-censored follow-up times for living TCGA patients and the primary n = 363 discovery clinical table is essential for independent survival verification, and secondary proteomic/deconvolution claims should be qualified for subtype collinearity, multiplicity, and reference sensitivity.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) releasing complete right-censored survival follow-up for the full N = 187 TCGA cohort and the n = 363 discovery cohort (GSE240704) to audit continuous and nonlinear risk models with full censoring, (2) subtype-adjusted multivariable survival models in external cohorts, and (3) cohort-wide deconvolution comparisons using GBM-aware references alongside larger, subtype-balanced proteomics cohorts.

### Figure 1 · Plain-English Summary: Staged TCGA Survival Estimates by Model and Sample Size

![Figure 1 · Plain-English Summary: Staged TCGA Survival Estimates by Model and Sample Size](./figures/fig1_layer1_plain_english.png)

*In the staged TCGA-GBM deceased-only proxy (84 observed deaths of 121 rows; 36 living lack follow-up and 1 lacks vital status/duration), binary age/sex-adjusted HR=1.8009 (N=84, p=0.0119) attenuates under full methylation+year adjustment as the sample drops to N=76 (HR=1.5334, p=0.0902), and the continuous linear score yields HR=1.0004 per +0.10 unit (N=84, approx. 95% CI 0.70–1.43, p=0.9982; no clear linear evidence, without ruling out an association).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because the primary n = 363 discovery cohort is unstaged and the deceased-TCGA binary age/sex-adjusted Cox signal reproduces (HR 1.80, p = 0.012, N = 84), along with a nominally significant centered squared term in IDH-WT cases (p = 0.0179). However, public TCGA files omit right-censored follow-up for 36 living patients (plus 1 row missing status/duration), the continuous linear estimate shows no clear trend with wide uncertainty (HR 1.0004, CI 0.70–1.43, p = 0.998), full methylation-subclass adjustment (N = 76) attenuates to p = 0.090, 0/11 adjusted mutation tests detect differences, proteomics overlaps RTKI/RTKII (OR 42.0 in n = 22; MEblue q = 0.279 in n = 27), and single-profile neuron deconvolution drops 4.9× across references.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the four independent verification checks reproduced offline by `case_02/reproduce_audit.py` (`audit_metrics.json`) against `imsb-uke/epigenetic-neural-glioblastoma` (exact repository audit plus deceased-only N = 84 / N = 76 TCGA survival proxy; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Tests

| Audit Check | Staged Cohort / Artifact | Audit Result | Sensitivity / Adjustment | Status |
| --- | --- | --- | --- | --- |
| **TCGA-GBM Survival (Insufficient FU)** | Paper 187; staged 121 (84 dead, 36 alive, 1 missing) | Unadj med **8.345 vs 12.386 mo** (LR **0.077**); Age+Sex **1.80** (N=84, p=0.012) | Full meth+year (**N = 76**) HR **1.53** (**p = 0.090**); Quad IDH-WT **p = 0.0179** | Insufficient |
| **TCGA Continuous Neural Score** | N = 84 deceased (per +0.10 unit) | Adj HR = **1.0004** (95% CI **0.70–1.43**, p = **0.998**) | No clear linear evidence (wide CI); IDH-WT centered squared term 1.5363 (p = 0.0179) | Uncertain |
| **TCGA Somatic Mutations** | 11 driver genes (staged TCGA) | **0 / 11** adjusted tests detected differences | `PIK3CA` OR **0.58** (q = 0.81); `TP53` OR **2.22** (q = 0.53) | Null |
| **FFPE Proteomics & WGCNA** | 28 metadata; 22 RTKI/II; 27 WGCNA (19 modules) | RTKI/II overlap **OR = 42.0** (n = 22, p = **0.0015**) | `MEblue` r = 0.419 (n = 27, BH q = **0.279**); `MEbrown` q = **0.046** | Collinear |
| **NNLS Single-Profile Check** | 1 example GBM beta profile | Moss atlas: **0.2866** (**28.7%**) | Brain/GBM-aware ref: **0.0584** (**5.8%**, 4.9× drop) | Sensitive |

### 1. Staged TCGA-GBM Survival Audit and Censoring Gap
- **Question answered:** Does the neural epigenetic signature robustly predict overall survival in the staged TCGA-GBM table across binary, continuous, nonlinear, and methylation-subclass-adjusted Cox models?
- **Data used and scope boundary:** While the manuscript reports TCGA-GBM survival on N = 187, the deposited `Allgroups_noDupIDs.csv` contains **121 rows**: **84 observed deaths** with positive `days to death`, **36 living patients** lacking usable follow-up (`NaN`), and **1 row with missing vital status and duration** (not classified as a confirmed non-event). Because right-censored follow-up times are absent for living patients, the paper's 187-person analysis cannot be reconstructed here; all Cox models below evaluate the **N = 84 deceased-only proxy** (dropping to **N = 76** complete cases with methylation-cluster labels).
- **What changed and what happened:**
  1. *Unadjusted binary cutoff (high vs. low, N = 84):* Unadjusted median overall survival is **8.345 months** (high-neural) vs. **12.386 months** (low-neural), yielding borderline log-rank **p = 0.077156** and unadjusted Cox HR = **1.4952** (p = **0.078240**). Within the Classical (`CL`) transcriptome subgroup, log-rank separation reaches p = **0.000949**.
  2. *Age and sex adjustment (N = 84):* Binary Cox HR increases to **1.8009** (**p = 0.011928**; proportional-hazards minimum rank test p = **0.4064**).
  3. *Full methylation-subclass + diagnosis-year adjustment (N = 76):* Adding `Mesenchymal-like`, `LGm6-GBM`, and diagnosis year also drops the sample from 84 to **76 complete cases**, reducing the binary HR to **1.5334** and attenuating significance to **p = 0.090201**—so both covariate adjustment and sample loss contribute to the attenuation.
  4. *Continuous linear vs. centered quadratic neural score:* Replacing the binary cutoff with the continuous neural signature score (per +0.10 unit, adjusted for age and sex, N = 84) yields **HR = 1.0004** (approximate 95% CI **0.70–1.43** [0.700–1.431], **p = 0.998188**)—supplying no clear evidence of a linear trend among selected decedents, without ruling out an association. Testing a centered squared term (`((ns - mean(ns)) * 10)^2`) in an IDH-wildtype model yields an exponentiated coefficient of **1.5363** (**p = 0.017901**), which applies to the centered squared term rather than a constant score increment.

### 2. TCGA Somatic Mutation Multiplicity Audit (11 Driver Genes)
- **Question answered:** Do high- and low-neural glioblastomas differ significantly in somatic mutation frequencies across the 11 staged driver genes (`PTEN`, `EGFR`, `RB1`, `TP53`, `NF1`, `PIK3R1`, `ATRX`, `PIK3CA`, `TERT`, `CIC`, `FUBP1`)?
- **What happened:** Two-sided Fisher exact tests on valid mutation calls in `maf_matched.csv` followed by Benjamini–Hochberg FDR control yield **0 of 11** adjusted mutation tests detecting differences. Specifically, `PIK3CA` shows OR = **0.5758** (p = 0.4036, q = **0.8101**) and `TP53` shows OR = **2.2167** (p = 0.1460, q = **0.5289**).

### 3. FFPE Proteomics Subtype Collinearity & WGCNA Multiplicity
- **Question answered:** Are the reported synaptic proteomic differences in the FFPE tumor cohort independent of established methylation subclasses and robust to multiple-testing correction?
- **What happened:** Across the non-empty protein matrix in `Mar23_AG_Rickleffs_GBM_Report.xlsx`, **19.46%** of entries are missing. Keeping the three proteomics denominators distinct: `metadata.csv` has **28 metadata rows**; cross-tabulating neural group status against `RTKI` and `RTKII` methylation subtypes across the **22 RTKI/II samples** yields **OR = 42.0** (Fisher exact **p = 0.001492**), indicating strong collinearity rather than proven causal confounding; and applying Benjamini–Hochberg FDR across all **19 WGCNA modules** using saved `moduleTraitCor.csv` and `moduleTraitPvalue.csv` tables (**n = 27** samples) leaves `MEbrown` significant (r = −0.5596, **q = 0.04574**) while the highlighted synaptic module `MEblue` (r = +0.4194, nominal p = **0.029419**) fails FDR control (**q = 0.27948**).

### 4. CpG Overlap and Single-Profile NNLS Deconvolution Sensitivity
- **Question answered:** How heavily does the epigenetic neural classifier overlap with the pan-tissue Moss reference CpGs, and how sensitive is non-negative least-squares (`NNLS`) neuron-fraction estimation to swapping in a glioblastoma-aware reference?
- **Functional explanation before notation:** Methylation deconvolution solves for non-negative cell-type weights that best reconstruct a tumor's methylation profile as a mixture of reference cell signatures. If the reference library omits tumor cells, tumor-specific methylation patterns can be misassigned to whichever reference cell type looks closest—such as cortical neurons.
- **What happened:** Among differentially methylated CpGs (`diff_CpG_all.csv`), **79 CpGs** overlap the Moss atlas (**4.253×** enrichment over background), accounting for **7.93%** of total L1 weight in the deposited `logregCV_allCpG.pkl` classifier. On the repository's single example GBM beta profile (`betas.csv`), `NNLS` estimates **28.66%** cortical neurons using `moss.csv`, dropping **4.9×** to **5.84%** neurons using `signature_withGBM.csv`. Because only one example profile is staged, this is strictly a single-profile reference-sensitivity check and does not generalize to a patient population.

### Figure 2 · Single-Profile NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity

![Figure 2 · Single-Profile NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity](./figures/fig2_layer2_confounding_and_deconv.png)

*Left: On 1 example GBM profile, neuron deconvolution drops 4.9× (28.66% → 5.84%) under a GBM-aware reference (single-profile sensitivity check). Right: 0/11 adjusted TCGA mutation tests detect differences, and across 19 WGCNA modules (n=27 saved tables; 28 metadata rows, 22 RTKI/II overlap OR=42.0), MEblue fails BH-FDR (q=0.27948) while MEbrown passes (q=0.04574).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_02/reproduce_audit.py` against `data/case_02/` (`imsb-uke/epigenetic-neural-glioblastoma`; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (37 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Drexler et al., *Nature Medicine* (2024), DOI `10.1038/s41591-024-02969-w`, PMCID `PMC11186787`.
- **Deposited repository:** https://github.com/imsb-uke/epigenetic-neural-glioblastoma
- **Staged files:** `TCGA/Allgroups_noDupIDs.csv`, `TCGA/maf_matched.csv`, `WGCNA_proteomics/processed/metadata.csv`, `Mar23_AG_Rickleffs_GBM_Report.xlsx`, `moduleTraitCor.csv`, `moduleTraitPvalue.csv`, `signatures/moss.csv`, `signature_withGBM.csv`, `signature_withoutGBM.csv`, `diff_CpG_all.csv`, `cpg_dmpfinder_all.csv`, `features.csv`, `logregCV_allCpG.pkl`, and `example_neural_classification/betas.csv`.

### 2. Model Specifications & Deterministic Methods
- **Cox proportional hazards (`audit_tcga_survival`):** `lifelines.CoxPHFitter(penalizer=0.0)` (all 7 models converged unpenalized) on `dtd > 0` observed deaths (N = 84 of 121 staged rows; 36 alive lacking usable follow-up; 1 row missing vital status and duration; complete-case full methylation model N = 76). Proportional-hazards check via `proportional_hazard_test(..., time_transform='rank')`. Continuous score scaled per +0.10 (`ns10 = ns * 10`); quadratic IDH-WT term centered as `ns10c2 = ((ns - mean(ns)) * 10)^2` (exponentiated coefficient applies to the centered squared term).
- **Mutation & proteomics checks (`audit_mutations_and_proteomics`):** Two-sided `scipy.stats.fisher_exact` across 11 driver genes with `statsmodels.stats.multitest.multipletests(..., method='fdr_bh')`; `RTKI` vs. `RTKII` Fisher exact test on **n = 22** RTK samples within **28** proteomics metadata rows; BH-FDR across **19** WGCNA modules on saved `moduleTraitPvalue.csv['high']` (**n = 27**).
- **Deconvolution & CpG overlap (`evaluate_deconvolution_and_dmp_overlap`):** Enrichment fold of `diff_CpG_all` vs. `moss.csv` over `cpg_dmpfinder_all`; L1 share of `logregCV_allCpG.pkl` coefficients on Moss CpGs; `scipy.optimize.nnls` normalized to unit sum on overlapping finite CpGs (single-profile sensitivity check).

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_02
uv run --frozen python case_02/reproduce_audit.py
uv run --frozen python case_02/make_figures.py
```
- **Unstaged artifacts:** Primary n = 363 discovery cohort (`GSE240704` IDATs and clinical survival table), n = 72 H3K27-altered DMG cohort, and right-censored follow-up times for 36 living TCGA-GBM patients (plus 1 row missing vital status and duration; paper cites N = 187).

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Artifact | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| TCGA-GBM staged table | `Allgroups_noDupIDs.csv` | 121 rows (paper cites 187) | 84 observed deaths (`dtd > 0`), 36 living lacking follow-up, 1 missing vital status/duration |
| TCGA-GBM deceased survival proxy | `Allgroups_noDupIDs.csv` | 84 deceased (76 full-meth complete cases) | Unadjusted, age+sex (N=84), full-meth+year (N=76), continuous (N=84), and IDH-WT quadratic Cox |
| TCGA somatic mutations | `maf_matched.csv` | 11 driver genes | Two-sided Fisher exact tests + BH-FDR (0/11 detected differences) |
| FFPE proteomics & WGCNA | `metadata.csv`, `moduleTrait*.csv` | 28 metadata rows; 22 RTKI/II; 27 WGCNA (19 modules) | Missingness, `RTKI/RTKII` overlap OR (n=22), BH-FDR on saved WGCNA tables (n=27) |
| Example GBM methylation profile | `betas.csv` | 1 single tumor profile | Single-profile NNLS neuron-fraction reference sensitivity check |

### Table 3.2 · Staged TCGA-GBM Survival Proxy Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Staged TCGA cohort counts | `tcga_staged_n` / `tcga_deceased_n` / `tcga_alive_no_followup_n` | 121 / 84 / 36 (+ 1 missing) | 84 deaths, 36 living lacking usable follow-up, 1 missing vital status/duration |
| Unadjusted median OS (Low vs. High) | `tcga_medOS_low_mo` / `tcga_medOS_high_mo` | 12.386 / 8.345 mo | N = 84 deceased proxy; `tcga_logrank_p` = 0.077156 (`tcga_cl_logrank_p` = 0.000949) |
| Unadjusted binary Cox | `tcga_unadj_bin_hr` / `tcga_unadj_bin_p` | 1.4952 / 0.078240 | N = 84 deceased proxy |
| Age + sex adjusted binary Cox | `tcga_adj_age_sex_bin_hr` / `tcga_adj_age_sex_bin_p` | 1.8009 / 0.011928 | N = 84; PH rank test minimum `tcga_ph_min_p` = 0.4064 |
| Full methylation-subclass + year Cox | `tcga_adj_full_meth_bin_hr` / `tcga_adj_full_meth_bin_p` | 1.5334 / 0.090201 | Complete-case N = 76 (sample also drops from 84 to 76) |
| Continuous linear score (per +0.10) | `tcga_cont10_adj_hr` / `tcga_cont10_adj_p` | 1.0004 / 0.998188 | N = 84 age+sex adjusted (approx. 95% CI 0.70–1.43); no clear linear evidence, does not rule out link |
| Quadratic IDH-WT neural term | `tcga_quad_idhwt_hr` / `tcga_quad_idhwt_p` | 1.5363 / 0.017901 | Exponentiated coefficient for centered squared term in IDH-WT model (not constant increment) |

### Table 3.3 · Mutations, Proteomics/WGCNA & Deconvolution Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| TCGA `PIK3CA` mutation enrichment | `tcga_pik3ca_or` / `tcga_pik3ca_p` / `tcga_pik3ca_q` | 0.5758 / 0.403558 / 0.810078 | 0/11 adjusted mutation tests detected differences (BH-FDR < 0.05) |
| TCGA `TP53` mutation enrichment | `tcga_tp53_or` / `tcga_tp53_p` / `tcga_tp53_q` | 2.2167 / 0.146009 / 0.528933 | Non-significant before and after BH-FDR |
| FFPE proteomics missingness & RTK OR | `proteomics_missing_prop` / `proteomics_rtk_or` / `proteomics_rtk_p` | 0.1946 / 42.0 / 0.001492 | 28 metadata rows (19.5% missing); `RTKI/RTKII` Fisher test on n = 22 samples |
| WGCNA `MEblue` (synaptic module) | `wgcna_meblue_r` / `wgcna_meblue_p` / `wgcna_meblue_q` | 0.4194 / 0.029419 / 0.279480 | Fails BH-FDR across 19 modules on saved tables (n = 27) |
| WGCNA `MEbrown` module | `wgcna_mebrown_r` / `wgcna_mebrown_q` | -0.5596 / 0.045740 | Survives BH-FDR < 0.05 across 19 modules (n = 27) |
| DMP vs. Moss overlap & L1 weight | `dmp_moss_overlap_n` / `dmp_moss_fold` / `logreg_moss_l1_share` | 79 / 4.253 / 0.0793 | 4.25× enrichment of Moss CpGs; 7.93% of classifier L1 weight |
| Single-profile NNLS neuron fraction | `nnls_moss_neuron` → `nnls_withGBM_neuron` | 0.2866 → 0.0584 | Single-profile reference sensitivity (28.66% → 5.84% on `betas.csv`) |
