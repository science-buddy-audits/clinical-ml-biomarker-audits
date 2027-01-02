# Combined tumor and immune signals from genomes or transcriptomes predict outcomes of checkpoint inhibition in melanoma

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

*The DNA marker and reused RNA survival formula hold, but the published RNA response check re-fits weights on the validation cohort.*

- **Paper:** Freeman et al., Cell Reports Medicine (2022)
- **DOI:** [10.1016/j.xcrm.2021.100500](https://doi.org/10.1016/j.xcrm.2021.100500)
- **Full Text:** [PMC8861826](https://pmc.ncbi.nlm.nih.gov/articles/PMC8861826/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_09_audit_brief.pdf](./case_09_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_09
uv run python case_09/reproduce_audit.py
uv run python case_09/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **DNA marker** | `Held (187 cases)` | High tumor DNA mutations plus high T-cell levels predicted survival even after accounting for study center and sequencing depth. |
| **Reused RNA response** | `0.61 → 0.58 rank` | Reusing the discovery formula unchanged (0–1 ranking score; 0.50 = chance) gave 0.58 on 180 patients, missing the chance-guard threshold. |
| **Two genes vs one** | `0.58 vs 0.61 alone` | MAP4K1 alone ranked responders at 0.605 vs 0.577 for the reused pair (difference not significant), while negative TBX3 alone was 0.509. |

> [!WARNING]
> **What did we find?**
>
> The DNA marker combining high tumor mutation count with high T-cell infiltration held up cleanly in treated melanoma patients and in untreated melanoma controls, and learning a two-gene RNA formula (MAP4K1 + TBX3) on 154 discovery patients and reusing that same formula unchanged—called a locked model—still ranked overall survival in 180 validation patients. However, the authors' validation analysis re-estimated fresh formula weights directly on the 180 validation patients instead of reusing the discovery formula. On a 0-to-1 ranking score (where 0.50 is coin-flip guessing), reusing the discovery formula unchanged gave 0.58 for tumor response (versus 0.61 when refit), which did not clear the statistical threshold guarding against chance, while MAP4K1 alone scored 0.61 (a non-significant difference).
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the locked-weight transfer, single-gene ablation, and DNA controls.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Checkpoint-blockade immunotherapy has transformed advanced melanoma care, yet many patients still do not respond. Doctors have long noticed two helpful clues: tumors with many DNA mutations (making them easier for immune cells to spot) and tumors already infiltrated by T cells.

The authors tested whether **combining** a tumor signal and an immune signal predicts immunotherapy outcomes better than either alone—using two separate approaches:

1. **A DNA-based test:** Combining high tumor mutation count with high DNA-measured T-cell burden.
2. **A two-gene RNA test (`MAP4K1` + `TBX3`):** Combining one immune-cell gene (`MAP4K1`) and one tumor-intrinsic gene (`TBX3`) to predict both survival and tumor shrinkage.

### What was measured and how

We independently audited every public DNA and RNA dataset in the authors' Zenodo archive:

- **Primary DNA cohort:** **187 melanoma patients** (excluding 2 cell-line samples from 189 total) treated with checkpoint blockade, plus **191 of 193 eligible Stage III–IV TCGA melanoma patients** (2 missing survival records) not treated with checkpoint blockade (to check whether the DNA marker also tracks general survival).
- **Primary RNA discovery cohort:** **154 melanoma patients** used to learn the two-gene `MAP4K1 + TBX3` scoring formula.
- **Secondary RNA validation cohort:** **180 independent melanoma patients** treated with checkpoint blockade (86 deaths during follow-up and 87 responders), tested for both overall survival and treatment response.

### Key concepts and numbers, explained

A few everyday definitions explain why the DNA half held up while the RNA response validation was fragile:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Tumor mutation count (TMB)** | How many DNA changes a tumor carries. More mutations generally create more abnormal protein flags for the immune system to recognize. |
| **Reusing a learned formula (locked) vs. refitting** | True external validation learns a scoring formula on the first patient group and reuses that exact formula unchanged (locked) on new patients. Re-fitting fresh weights on the new group only checks whether the same genes correlate—not whether the locked formula transfers. |
| **Ranking score (0 to 1)** | How often a score ranks a true responder above a non-responder, or ranks longer survivors above shorter survivors (runs from 0 to 1). 0.50 is coin-flip guessing; values below 0.50 are worse than guessing; 0.58–0.61 is modest separation. |
| **Hazard ratio, follow-up & censoring** | A hazard ratio compares the rate of death over follow-up time between two groups while accounting for incomplete observation (censoring, when patients are still alive at last contact). It is a ratio of death rates over time—not a simple relative risk. |
| **General survival vs. treatment benefit** | Because no patients were randomly assigned to go untreated, these observational cohorts cannot prove a randomized treatment-benefit contrast. Seeing a survival link in 191 untreated TCGA melanoma patients shows a general prognostic signal. |
| **Study-center, depth & chance-guard checks** | Accounting for study center and DNA sequencing depth tests whether lab differences explain the result. Statistical significance is a threshold guarding against chance; because the authors tested 3 RNA models, they used a stricter bar (roughly one-third the usual cutoff). |

### What our audit found

We independently re-ran the DNA analyses and compared the authors' in-sample refitting against reusing the learned discovery formula unchanged on the 180 secondary RNA patients. Four findings stand out:

1. **The DNA combination (`TMBhigh + TCBhigh`) held up cleanly.** In the 187 melanoma patients, patients **outside** the double-high group had more than double the rate of death over follow-up compared with double-high patients (**hazard ratio 2.28**), while **double-high** patients had more than twice the odds of tumor response compared with others (**odds ratio 2.19**). For **survival only**, the higher death rate for other patients versus double-high held after accounting for DNA sequencing depth and study center (**hazard ratio 2.21**), after removing 17 samples with zero T-cell reads (**2.26** across 170 patients), and in **191 of 193** untreated TCGA melanoma patients (**1.76**)—showing a general survival signal without a randomized untreated control arm.
2. **Reusing the learned two-gene RNA formula still ranked overall survival.** Learning the `MAP4K1 + TBX3` formula on the 154 discovery patients and reusing it unchanged (locked) on the 180 validation patients preserved overall survival ranking (**0.623** locked vs. **0.627** refit).
3. **The authors' validation analysis refit weights on the validation set, and the locked response score missed significance.** Re-estimating fresh weights directly on the 180 validation patients gave a response ranking score of **0.609** (which cleared the in-sample chance threshold). Reusing the discovery formula unchanged gave **0.577**, which did not pass the standard two-sided chance threshold or the authors' stricter 3-model threshold. Those separate tests against coin-flip guessing (0.50) do not directly test the drop from 0.609 to 0.577.
4. **Single-gene checks did not confirm added response value from `TBX3`.** On the 180 validation patients, `MAP4K1` alone scored **0.605**—numerically higher than the locked two-gene pair (**0.577**), though the paired comparison was not statistically significant and does not establish equivalence. Reversed (negative) `TBX3` alone scored **0.509** (no detectable separation above chance). A secondary candidate gene (`AGER`) also weakened to non-significance in validation.

> [!NOTE]
> **What should I take away?**
>
> The DNA marker combining high tumor mutation count and high T-cell levels held up across survival sensitivity checks, and reusing the learned `MAP4K1 + TBX3` RNA formula unchanged still ranked overall survival.
>
> However, the published RNA response check refit fresh weights on the validation cohort; reusing the discovery formula unchanged yielded a modest 0.577 ranking score that missed significance, and single-gene checks did not confirm an added response gain over `MAP4K1` alone.
>
> Our verdict is **Fragile**. The DNA and survival signals are solid, while the locked two-gene RNA response claim is not validated.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Freeman et al.* (*Cell Reports Medicine*, 2022; PMC8861826), which proposes combining tumor and immune signals from whole-exome DNA (TMBhigh + TCBhigh) or bulk RNA-seq (MAP4K1 + TBX3) to predict melanoma checkpoint-blockade (CPB) survival and clinical response.

### 1. Clinical and scientific question
Clinically, this study asks whether integrating a tumor-intrinsic signal with an immune-infiltration signal improves prediction of both **overall survival (OS)** and **objective response** to immune checkpoint blockade in melanoma, and whether a two-gene RNA signature (MAP4K1 + TBX3) validates out-of-sample in an independent n = 180 cohort.

### 2. What held up
- **DNA TMBhigh + TCBhigh survival and response (n = 187; see Figure 2):** On the primary non-cell-line WES cohort (accounting for follow-up time and censoring, without a randomized untreated control arm), patients **outside** TMBhigh + TCBhigh exhibit higher death hazard (**OS HR = 2.28**, other vs. double-high, log-rank p = **3.6 × 10⁻⁴**), whereas **double-high** patients show higher CPB response odds (**OR = 2.19**, double-high vs. other, Fisher p = **0.028**). For **survival only** (other vs. double-high), results remain consistent after adjusting for aligned sequencing depth and cohort strata (**HR = 2.21**, p = **0.0011**), after excluding 17 zero-TCR-read samples (**HR = 2.26**, N = 170), and in non-CPB TCGA Stage III–IV melanoma (**HR = 1.76**, log-rank p = **0.025**, N = 191 of 193 eligible)—documenting a general prognostic baseline rather than a randomized treatment-benefit contrast.
- **Locked-weight MAP4K1 + TBX3 overall survival (n = 180, 86 deaths):** Freezing the discovery-cohort (n = 154) Cox coefficients and applying them directly to the secondary cohort preserves OS concordance (**C = 0.623**, accompanying Cox score-covariate Wald test p = **2.1 × 10⁻⁵**; vs. in-sample refit **C = 0.627**, refit likelihood-ratio test p = **6.2 × 10⁻⁵**; these p-values test Cox model terms rather than C itself).

### 3. What weakens the headline claim
- **In-sample validation refitting in the published validation script (see Figure 1):** Helper functions in the Figure 4 analysis script refit fresh Cox and logistic regression weights directly on the n = 180 secondary validation cohort (87 responders), yielding in-sample refit response **AUROC 0.609** (in-sample two-sided Mann–Whitney vs. chance p = 0.0121)—testing in-sample gene-pair association rather than locked out-of-sample prediction.
- **Locked-weight validation response misses significance and Bonferroni thresholds:** Applying locked discovery logistic-regression weights to the n = 180 cohort yields CPB response **AUROC 0.577**, which is non-significant under two-sided Mann–Whitney testing against chance (**p = 0.0764**) and misses the paper's 3-model Bonferroni threshold (0.0167) even under a derived one-sided test (p = 0.0382, Bonferroni adjusted p ≈ 0.115). Note that these separate Mann–Whitney tests against 0.50 do not formally test the AUROC drop from 0.609 to 0.577.
- **Unconfirmed incremental response gain over single-gene MAP4K1 and AGER attenuation:** On the secondary cohort, single-gene MAP4K1 alone achieves **AUROC 0.605**—numerically higher than the locked two-gene pair (**0.577**), though the paired DeLong test (**p = 0.489**) is non-significant and does not establish equivalence or inferiority. **Negative** TBX3 (`-TBX3`) alone shows no detectable separation above chance (**AUROC 0.509**, two-sided MW p = **0.839**). In the secondary MAP4K1 + AGER Cox refit, AGER attenuates to non-significance (**β = +0.098**, p = **0.420**).

### 4. Clinical and editorial implications
For clinicians, DNA TMB + TCB and immune-cluster/MAP4K1 expression capture reproducible survival biology (including a general prognostic component in non-CPB TCGA melanoma, without a randomized treatment-benefit contrast), but the locked two-gene MAP4K1 + TBX3 RNA model does **not** achieve validated out-of-sample checkpoint-blockade response prediction. For editors, validation figures claiming out-of-sample transfer should freeze discovery weights rather than refitting coefficients on the validation cohort.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires locked-weight evaluation of MAP4K1 + TBX3 against single-gene MAP4K1 and standard cytolytic/T-cell signatures in an independent prospective melanoma CPB cohort—ideally with randomized or controlled comparators to separate general survival prognosis from treatment-specific response benefit.

### Figure 1 · Plain-English Summary: Locked Validation Response Score vs. Refit and Single Genes

![Figure 1 · Plain-English Summary: Locked Validation Response Score vs. Refit and Single Genes](./figures/fig1_layer1_plain_english.png)

*Reusing the discovery formula unchanged on n=180 patients yields MAP4K1+TBX3 response AUROC 0.577 (2-sided MW vs. chance p=0.076; derived 1-sided Bonferroni p_adj=0.115) versus 0.609 for in-sample refitting (MW p=0.012; separate MW tests against 0.50 do not test the drop). MAP4K1 alone scores 0.605 (DeLong vs. locked p=0.489, does not establish equivalence); negative TBX3 (-TBX3) alone scores 0.509 (MW p=0.839).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because DNA TMBhigh + TCBhigh survival (other vs. double-high HR 2.28, log-rank p = 3.6 × 10⁻⁴; survival-only depth/cohort-adjusted HR 2.21) and response (double-high vs. other OR 2.19, Fisher p = 0.028), as well as locked-weight MAP4K1 + TBX3 overall survival (C = 0.623, Cox score-covariate Wald p = 2.1 × 10⁻⁵), genuinely hold. However, the Figure 4 validation script refits regression weights in-sample on the n = 180 validation cohort; locking discovery weights yields response AUROC 0.577 (two-sided MW p = 0.076, derived one-sided Bonferroni p ≈ 0.115) vs. 0.609 refit and 0.605 for MAP4K1 alone (DeLong p = 0.489, NS).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the DNA robustness checks, `Figure4.Rmd` locked-vs-refit transfer audit, and single-gene ablations reproduced offline by `case_09/reproduce_audit.py` (`audit_metrics.json`) on Zenodo 5528497 (`CPB_melanoma_code`; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Locked-Transfer Controls

| Audit Check | Cohort / Script | Audit Result | Locked / Ablation Control | Status |
| --- | --- | --- | --- | --- |
| **DNA TMBhigh + TCBhigh** | Primary WES (n = 187) | OS **HR 2.281** (other vs. hi, lr p = 3.6 × 10⁻⁴); **OR 2.185** (hi vs. other) | OS-only: depth+coh **HR 2.205**; nonzero TCR **2.260** (170); TCGA **1.757** (191/193) | Holds |
| **RNA MAP4K1+TBX3 OS** | Secondary cohort (n = 180) | Refit **C = 0.6268** (refit LRT p = 6.2 × 10⁻⁵) | Locked **C = 0.6228** (Cox score Wald p = 2.1 × 10⁻⁵; tests Cox term, not C) | Holds |
| **RNA MAP4K1+TBX3 Response** | `Figure4.Rmd` defs L1208/1319, calls L1418/1424 | In-sample refit **AUROC 0.6085** (in-sample MW p = 0.0121) | Locked **AUROC 0.5766** (2-sided MW **p = 0.0764**; 1-sided **p_adj ≈ 0.1146**) | Fragile |
| **Single-Gene Ablations** | Secondary cohort (n = 180) | `MAP4K1` alone **AUROC 0.6054** (DeLong vs. locked p = 0.489, NS) | `-TBX3` alone **AUROC 0.5088** (MW p = 0.839); `AGER` β = +0.098 (p = 0.420) | Inconclusive |

### 1. DNA `TMBhigh + TCBhigh` Survival, Depth/Cohort Control & TCGA Baseline
- **Question answered:** Does the DNA `TMBhigh + TCBhigh` survival association (over follow-up with censoring) and response association survive adjustment for sequencing depth, cohort stratification, zero-TCR exclusions, and comparison against non-CPB melanoma?
- **What happened:** On the n = 187 non-cell-line WES cohort (TMB alone n = 189: OS HR = 1.5621, log-rank p = 0.0154), death hazard comparing **other patients vs. double-high** is **OS HR = 2.2806** (log-rank p = **0.000364**), whereas CPB response odds comparing **double-high vs. other patients** is **OR = 2.1852** (two-sided Fisher p = **0.028354**). For **survival only** (other vs. double-high), adding `log10(aligned reads)` and cohort stratification yields **HR = 2.2054** (p = **0.001121**), excluding the **17** zero-TCR-read samples (N = 170) yields **HR = 2.2597**, and non-CPB TCGA Stage III–IV melanoma (N = 191 of 193 eligible; 2 missing OS/event) yields **HR = 1.7568** (log-rank p = **0.024903**)—documenting a general prognostic survival baseline in observational data without a randomized treatment-benefit contrast.

### 2. Locked Discovery Weights vs. In-Sample Refitting in `Figure4.Rmd`
- **Question answered:** What happens when the discovery-cohort (n = 154) `MAP4K1 + TBX3` coefficients are frozen and applied untouched to the secondary validation cohort (n = 180), instead of refitting new coefficients on n = 180?
- **Functional explanation:** Refitting `coxph` or `glm` inside the validation cohort (as in `Figure4.Rmd` helper definitions at lines 1208/1319, called at lines 1418/1424) re-optimizes the gene weights to fit the validation outcomes—testing in-sample association rather than out-of-sample model transfer.
- **What happened:** For **overall survival** (86 deaths), locked discovery weights preserve concordance (**C = 0.6228**, accompanying single-covariate Cox score Wald test p = **2.1 × 10⁻⁵** vs. refit **C = 0.6268**, refit likelihood-ratio test p = **6.2 × 10⁻⁵**; both p-values test Cox model terms rather than C itself; secondary immune cluster HR = 0.5585, p = 0.0496). For **CPB response** (87 responders), freezing discovery weights yields **AUROC = 0.5766** (two-sided Mann–Whitney vs. chance **p = 0.076410**; derived one-sided p = 0.0382, Bonferroni across 3 tested models p_adj ≈ **0.1146** > 0.05) versus in-sample refit **AUROC = 0.6085** (in-sample two-sided MW p = **0.012058**). These separate MW tests against chance (0.50) do not directly test the AUROC drop.

### 3. Single-Gene `MAP4K1`/`-TBX3` Ablations & Secondary `AGER` Attenuation
- **Question answered:** Does adding `TBX3` improve secondary-cohort response discrimination beyond `MAP4K1` alone, and does `AGER` retain its effect in the secondary cohort?
- **What happened:** Scoring the n = 180 secondary cohort with `MAP4K1` alone achieves **AUROC = 0.6054**—numerically exceeding the locked two-gene pair (**0.5766**), though the paired two-sided DeLong test (**p = 0.488705**, NS) does not establish equivalence or statistically significant superiority. Meanwhile, **negative** `TBX3` (`-TBX3`) alone yields **AUROC = 0.5088** (two-sided MW vs. chance p = **0.838947**), showing no detectable separation above chance, and in the secondary `MAP4K1 + AGER` Cox refit, `AGER` attenuates to **β = +0.0983** (p = **0.419972**, non-significant, direction preserved rather than sign-reversed).

### Figure 2 · DNA TMB+TCB Survival Replication & Secondary Cohort OS vs. Response Lock-In

![Figure 2 · DNA TMB+TCB Survival Replication & Secondary Cohort OS vs. Response Lock-In](./figures/fig2_layer2_dna_and_survival.png)

*Left (survival only, other vs. double-high): DNA TMBhigh+TCBhigh OS HR holds across primary (2.28, n=187), nonzero-TCR (2.26, n=170), depth/cohort-adjusted (2.21), and non-CPB TCGA stage III–IV (1.76, n=191 of 193). Right: Locked MAP4K1+TBX3 preserves OS concordance (C=0.623, Cox score-covariate Wald p=2.1e-5 vs. refit C=0.627, LRT p=6.2e-5; tests of Cox terms, not C) while response AUROC is 0.577 locked vs. 0.609 refit.*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_09/reproduce_audit.py` against `data/case_09/` (`CPB_melanoma_code` + Zenodo 5528497; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (30 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Freeman et al., *Cell Reports Medicine* (2022), DOI `10.1016/j.xcrm.2021.100500`, PMCID `PMC8861826`.
- **Deposited code & archive:** https://github.com/getzlab/CPB_melanoma_code and Zenodo 5528497.
- **Staged files:** `figure12_inputs/dna_clin.rds`, `Supplementary_Table_3.xlsx` (sheets `2. TCR-Ig_TCB-BCB_DNA`, `6. TCGA_clinical_and_genomics`, `7. TCGA_stage3-4_genomics`), `figure4_inputs/{primary_clin,secondary_clin}.rds`, `gencode_coding_withentrez.txt`, `cpb_primary_154_combat_corrected_log2TPM.rds`, and `val_secondary_180_combat_corrected_log2TPM.rds`.

### 2. Model Specifications & Deterministic Methods
- **DNA survival & response (`evaluate_dna_tmb_tcb_biomarker`):** `lifelines.CoxPHFitter` (penalizer fallback `[0.0, 0.01, 0.1]`) and `logrank_test` compare **other patients vs. `TMBhigh + TCBhigh`** for **overall survival only** (accounting for follow-up and censoring; cohort-median TCB split, global-median TMB split; including depth+cohort adjusted HR 2.2054, nonzero-TCR HR 2.2597 on N = 170, and TCGA HR 1.7568 on N = 191 of 193). Separately, `scipy.stats.fisher_exact` compares **`TMBhigh + TCBhigh` vs. other patients** for binary CPB response (OR = 2.1852, p = 0.028354).
- **Locked vs. refit RNA validation (`evaluate_secondary_rna_validation`):** Discovery Cox (`cp_mt`) and Logit (`lgp_mt`) fitted on primary n = 154 (`G_MAP4K1`, `G_TBX3`) and applied untouched to secondary n = 180; contrasted against in-sample secondary refits (`cs_mt`, `lgs_mt`) mirroring `Figure4.Rmd` lines 1208/1319 and 1418/1424. Locked OS C = 0.6228 accompanies a Cox score-covariate Wald test (p = 2.1 × 10⁻⁵) and refit C = 0.6268 accompanies a refit likelihood-ratio test (p = 6.2 × 10⁻⁵), not tests of C itself. Response AUROCs use separate two-sided Mann–Whitney U tests against 0.50 (which do not test the refit-to-locked drop); paired AUROC comparison of locked pair vs. `MAP4K1` alone uses exact analytical DeLong (`delong_p`, p = 0.488705, which does not establish equivalence); `-TBX3` uses negated expression (`-G_TBX3`).

### 3. Reproducible Commands
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_09
uv run --frozen python case_09/reproduce_audit.py
uv run --frozen python case_09/make_figures.py
```

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Dataset | Source File | Unit & Count | Role in Audit |
| --- | --- | --- | --- |
| Primary melanoma WES | `dna_clin.rds` | 189 total; 187 non-cell-line; 170 non-zero TCR | `TMBhigh + TCBhigh` OS HR, response OR, depth+cohort control |
| TCGA Stage III–IV non-CPB | `Supplementary_Table_3.xlsx` | 191 of 193 eligible (2 missing OS/event) | Non-immunotherapy prognostic OS-only baseline check |
| Primary RNA discovery | `primary_clin.rds` + log2TPM | 154 patients | Fit frozen `MAP4K1 + TBX3` Cox & Logit weights |
| Secondary RNA validation | `secondary_clin.rds` + log2TPM | 180 patients | Locked-weight vs. in-sample refit OS/response & ablations |

### Table 3.2 · DNA Biomarker & TCGA Control Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Primary `TMBhigh + TCBhigh` OS (n = 187) | `dna_tmb_tcb_n187_hr` / `dna_tmb_tcb_n187_lr_p` | 2.2806 / 0.000364 | Other vs. double-high; `dna_tmb_n189_hr` = 1.5621 (p = 0.015381) |
| Primary `TMBhigh + TCBhigh` response | `dna_tmb_tcb_n187_or` / `dna_tmb_tcb_n187_fisher_p` | 2.1852 / 0.028354 | Double-high vs. other patients; two-sided Fisher exact test |
| Depth + cohort stratified Cox (OS only) | `dna_tmb_tcb_depth_cohort_hr` / `dna_tmb_tcb_depth_cohort_p` | 2.2054 / 0.001121 | Other vs. double-high (OS only); `log10(aligned reads)` + `strata=['cohort']` |
| Excluding 17 zero-TCR samples (N = 170, OS only) | `dna_nonzero_tcr_hr` / `dna_zero_tcr_n` | 2.2597 / 17 | Other vs. double-high (OS only) without zero-TCR pseudocounts |
| TCGA Stage III–IV non-CPB (N = 191 of 193, OS only) | `tcga_stg34_tmb_tcb_hr` / `tcga_stg34_tmb_tcb_lr_p` | 1.7568 / 0.024903 | Other vs. double-high (OS only); prognostic baseline without CPB |

### Table 3.3 · Secondary RNA Locked vs. Refit & Ablation Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Secondary `MAP4K1+TBX3` OS (refit vs. locked) | `rna_sec_mt_refit_c` → `rna_sec_mt_locked_c` | 0.6268 → 0.6228 | Refit LRT p = 6.2 × 10⁻⁵; locked Cox score Wald p = 2.1 × 10⁻⁵ (not tests of C); immune HR = 0.5585 (p = 0.0496) |
| Secondary `MAP4K1+TBX3` response (refit vs. locked) | `rna_sec_mt_refit_auc` → `rna_sec_mt_locked_auc` | 0.6085 → 0.5766 | Separate MW vs. chance: refit p = 0.012058, locked 2-sided p = 0.076410 (1-sided Bonferroni p_adj ≈ 0.1146); do not test drop |
| Single-gene `MAP4K1` vs. locked pair | `rna_sec_map4k1_only_resp_auc` / `rna_sec_delong_mt_vs_map4k1_p` | 0.6054 / 0.488705 | Single-gene `MAP4K1` numerically exceeds locked 0.5766; DeLong NS (does not establish equivalence) |
| Negative `TBX3` (`-TBX3`) & secondary `AGER` | `rna_sec_tbx3_only_resp_auc` (`rna_sec_tbx3_only_resp_p`) / `rna_sec_ager_refit_beta` (`rna_sec_ager_refit_p`) | 0.5088 (0.838947) / +0.0983 (0.419972) | `-TBX3` alone shows no detectable separation above 0.50; `AGER` attenuates to NS |
