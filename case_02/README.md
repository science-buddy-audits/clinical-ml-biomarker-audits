# A prognostic neural epigenetic signature in high-grade glioma

**Independent Audit Brief · `CASE_02`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Drexler et al., Nature Medicine (2024)
- **Published:** Nature Medicine (2024)
- **DOI:** [10.1038/s41591-024-02969-w](https://doi.org/10.1038/s41591-024-02969-w)
- **Full Text:** [PMC11186787](https://pmc.ncbi.nlm.nih.gov/articles/PMC11186787/)
- **Audit Date:** 2026-12-28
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
| **TCGA Survival Proxy** | `Insufficient (N=84)` | Full N=187 censoring unstaged; age/sex HR 1.80 (p=0.012), cont. CI 0.70–1.43 |
| **Proteomics RTKI/II** | `OR = 42.0 (n=28)` | p = 0.0015; WGCNA MEblue BH q = 0.279; 0/11 TCGA mutations sig. |
| **NNLS Ref Sensitivity** | `0.287 → 0.058` | Single-profile sensitivity check: neuron fraction with brain/GBM-aware ref |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Drexler et al.* (*Nature Medicine*, 2024, `PMC11186787`, `imsb-uke/epigenetic-neural-glioblastoma`), which defines a DNA-methylation neural epigenetic signature in glioblastoma. *Scope disclosure:* the primary clinical discovery cohort (n = 363 `GSE240704` IDATs + survival table), H3K27-altered DMG cohort (n = 72), and right-censored survivor follow-up times of full TCGA-GBM (n = 187/178 vs. staged N = 121 with N = 84 deceased and 36 alive without follow-up) are unstaged.
>
> - **Layer 1 (Plain English):** Audits the staged TCGA-GBM tables, mutation calls, FFPE proteomics/WGCNA inputs, and deconvolution signatures—separating the age/sex-adjusted binary survival signal from four verified fragilities.
> - **Layer 2 (Methodological Walkthrough):** Exact deceased-only TCGA Cox models, mutation/proteomics confounding checks, and NNLS deconvolution sensitivity.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_02/reproduce_audit.py` (`audit_metrics.json`) on `imsb-uke/epigenetic-neural-glioblastoma`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Drexler et al. (2024) proposed a DNA-methylation signature capturing 'high-neural' glioblastoma tumors associated with worse survival, distinct mutations, and specific proteomic modules. Auditing the authors' public GitHub repository (`imsb-uke/epigenetic-neural-glioblastoma`) confirms an age/sex-adjusted binary survival association among deceased TCGA patients while uncovering four methodological fragilities (see Figure 1). *(Scope disclosure: the primary n = 363 discovery cohort `GSE240704`, n = 72 DMG cohort, and right-censored follow-up times for 36 alive TCGA patients are unstaged; TCGA survival analyses represent an exact repository audit plus deceased-only N = 84 proxy.)*

Four findings define the scope of fragility on the staged repository artifacts:

1. **Published TCGA survival validation is insufficient evidence without full censoring:** The paper reports TCGA-GBM survival on N = 187, whereas the staged repository table contains N = 121 (84 deceased and 36 alive lacking follow-up times). Within this deceased-only N = 84 proxy, binary high- vs. low-neural survival is significant adjusted for age and sex (HR **1.80**, p = 0.012) and exhibits a nonlinear quadratic IDH-WT term (HR **1.54**, p = **0.018**), whereas unadjusted log-rank is borderline (p = **0.077**, median OS 8.3 vs. 12.4 months), complete-case full methylation-subclass + diagnosis-year adjustment (N = 76) attenuates to p = **0.090**, and the continuous linear neural score is null (HR **1.000** per 10%, 95% CI **0.700–1.431**, p = **0.998**).
2. **Zero of 11 TCGA somatic mutations replicate significantly:** None of the 11 tested mutations reach significance (`PIK3CA` OR = 0.58, p = 0.404, q = 0.810; `TP53` OR = 2.22, p = 0.146, q = 0.529).
3. **FFPE proteomics (n = 28) strongly overlaps methylation subclass:** High- vs. low-neural status in the 28-patient proteomics cohort aligns closely with `RTKI/RTKII` methylation subclasses (classification OR = **42.0**, p = 0.0015; 19.5% missingness—indicating strong collinearity rather than established causal confounding), and the highlighted synaptic WGCNA module `MEblue` fails multiple-testing correction (BH q = **0.279**).
4. **Single-profile NNLS deconvolution sensitivity check:** On the repository's single example GBM beta profile, estimated neuron fraction shifts from **28.7%** under the Moss pan-tissue atlas to **5.8%** under a brain- and GBM-aware reference (a single-profile sensitivity check rather than a cohort-level estimate).

### Figure 1 · Plain-English Summary: TCGA Survival Depends on Binary Dichotomization

![Figure 1 · Plain-English Summary: TCGA Survival Depends on Binary Dichotomization](./figures/fig1_layer1_plain_english.png)

*In the staged TCGA-GBM deceased-only proxy (N=84), binary age/sex-adjusted HR=1.80 (p=0.012) attenuates under full methylation adjustment (p=0.090) and vanishes entirely as a continuous score (HR=1.000, p=0.998).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because the primary n = 363 discovery cohort is unstaged and the deceased-TCGA binary age/sex-adjusted Cox signal reproduces (HR 1.80, p = 0.012), while continuous-score survival is null (HR 1.000, p = 0.998), 0/11 TCGA mutations are significant, proteomics is confounded by RTKI/RTKII (OR = 42.0, `MEblue` q = 0.279), and deconvolution is 4.9× reference-dependent.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_02/reproduce_audit.py` (`audit_metrics.json`) on `imsb-uke/epigenetic-neural-glioblastoma` (exact repo audit + deceased-only N = 84 TCGA proxy; see Figure 2).

| Audit Check | Staged Cohort / Artifact | Audit Result | Sensitivity / Adjustment | Status |
| --- | --- | --- | --- | --- |
| **TCGA-GBM Survival (Insufficient FU)** | Paper N=187; staged 121 / dec 84 / adj 76 | Unadj HR **1.50** (LR p=**0.077**); Age+Sex **1.80** (p=0.012) | Full meth+year (N=76) **p=0.090**; Quad IDH-WT **p=0.0179** | Insufficient |
| **TCGA Continuous Neural Score** | N=84 deceased (per 10%) | Adj HR = **1.0004** (95% CI **0.700–1.431**, p=**0.998**) | Linear continuous term null (quadratic IDH-WT p=0.0179) | Null |
| **TCGA Somatic Mutations** | 11 driver genes (staged TCGA) | **0 / 11** significant | `PIK3CA` OR **0.58** (q=0.81); `TP53` OR **2.22** (q=0.53) | Null |
| **FFPE Proteomics & WGCNA** | n = 28 (19.5% missingness) | RTKI/II subclass overlap **OR = 42.0** (p=0.0015) | `MEblue` r=0.419 (BH q=**0.279**); `MEbrown` q=0.046 | Collinear |
| **NNLS Single-Profile Check** | 1 example GBM beta profile | Moss atlas: **0.2866** (28.7%) | Brain/GBM-aware ref: **0.0584** (**4.9× drop**) | Sensitive |

### Figure 2 · 4.9× NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity

![Figure 2 · 4.9× NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity](./figures/fig2_layer2_confounding_and_deconv.png)

*Left: Single-sample GBM neuron deconvolution drops 4.9× (28.7% → 5.8%) under a GBM-aware reference. Right: 0/11 TCGA mutations pass FDR and WGCNA MEblue fails FDR (q=0.279) amid RTKI/II confounding (OR=42.0).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_02/reproduce_audit.py` (`audit_metrics.json`) using `imsb-uke/epigenetic-neural-glioblastoma` in `data/case_02/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_02/reproduce_audit.py` → `audit_metrics.json`)
- **TCGA-GBM Deceased-Only Proxy (`tcga_staged_n = 121`, `tcga_deceased_n = 84`, `tcga_alive_no_followup_n = 36`):** Median OS Low = 12.39 mo vs. High = 8.35 mo (log-rank p = 0.0772; unadjusted binary Cox HR = 1.4952, p = 0.0782; age+sex adjusted HR = 1.8009, p = 0.0119; complete-case full methylation-subclass + diagnosis-year (N = 76) HR = 1.5334, p = 0.0902; quadratic IDH-WT HR = 1.5363, p = 0.0179; continuous per-10% adjusted HR = 1.0004 (95% CI 0.700–1.431, p = 0.9982); PH min p = 0.4064).
- **Mutations, Proteomics & Deconvolution:** `PIK3CA` OR = 0.5758 (p = 0.4036, q = 0.8101); `TP53` OR = 2.2167 (p = 0.1460, q = 0.5289); FFPE proteomics missingness = 19.5%, RTKI/RTKII OR = 42.0 (p = 0.0015), `MEblue` r = 0.4194 (p = 0.0294, BH q = 0.2795), `MEbrown` r = −0.5596 (q = 0.0457); DMP Moss overlap = 79 (4.25× fold), LogReg L1 Moss share = 7.93%; NNLS neuron fraction = 0.2866 (Moss) vs. 0.0584 (GBM-aware).
