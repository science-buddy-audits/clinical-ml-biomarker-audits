# Combined tumor and immune signals from genomes or transcriptomes predict outcomes of checkpoint inhibition in melanoma

**Independent Audit Brief · `CASE_09`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Freeman et al., Cell Reports Medicine (2022)
- **Published:** Cell Reports Medicine (2022)
- **DOI:** [10.1016/j.xcrm.2021.100500](https://doi.org/10.1016/j.xcrm.2021.100500)
- **Full Text:** [PMC8861826](https://pmc.ncbi.nlm.nih.gov/articles/PMC8861826/)
- **Audit Date:** 2026-12-28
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
| **DNA TMB+TCB (n=187)** | `HR 2.28 (p=3.6e-4)` | OR = 2.19 (p=0.028); survives depth/cohort adj. (HR 2.21, p=0.0011) |
| **Locked Val. Response** | `AUC 0.609 → 0.577` | Figure4.Rmd refits on n=180; locked 2-sided p=0.076 (1-sided p_adj=0.115) |
| **Single-Gene MAP4K1** | `AUC 0.605 vs 0.577` | MAP4K1 alone AUC 0.605 vs locked pair 0.577 (DeLong p=0.489, NS); TBX3 0.509 |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Freeman et al.* (*Cell Reports Medicine*, 2022, `PMC8861826`, `getzlab/CPB_melanoma_code` + Zenodo 5528497), which combines tumor mutational burden (TMB) and immune signals from WES or RNA-seq to predict melanoma checkpoint-blockade (CPB) outcomes.
>
> - **Layer 1 (Plain English):** Credits the robust DNA `TMBhigh + TCBhigh` survival/response signal (n = 187) and locked-weight `MAP4K1 + TBX3` overall survival (C = 0.623), while pinpointing in-sample refitting in `Figure4.Rmd` (lines 1208/1319) that inflates secondary validation response performance.
> - **Layer 2 (Methodological Walkthrough):** Exact comparison of in-sample refit vs. locked-weight transfer on the n = 180 secondary cohort, single-gene `MAP4K1`/`TBX3` ablations, and `AGER` covariate attenuation.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_09/reproduce_audit.py` (`audit_metrics.json`) on Zenodo 5528497.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Freeman et al. (2022) showed that combining tumor mutation burden with T-cell infiltration (`TMBhigh + TCBhigh` from DNA, or a two-gene `MAP4K1 + TBX3` RNA signature) predicts melanoma survival and response to checkpoint blockade. Auditing the authors' public Zenodo archive (`CPB_melanoma_code`) confirms the DNA biomarker and locked-weight RNA survival prediction, but uncovers an in-sample validation refitting defect in `Figure4.Rmd` that makes the RNA response validation claim fragile (see Figure 1).

Four verified findings separate robust DNA/survival results from the fragile locked RNA response prediction:

1. **What genuinely holds — DNA `TMBhigh + TCBhigh` and locked-weight RNA OS:** On the primary WES cohort (n = 187), `TMBhigh + TCBhigh` cleanly reproduces longer survival (**HR = 2.28**, reference group: other patients vs. `TMBhigh + TCBhigh`, p = 3.6 × 10⁻⁴) and higher CPB response (**OR = 2.19**, p = 0.028), surviving sequencing-depth and cohort adjustment (**HR = 2.21**, p = 0.0011) and replicating in TCGA stage III–IV melanoma (n = 191, HR = 1.76, p = 0.025). Locked discovery weights for `MAP4K1 + TBX3` also predict secondary-cohort overall survival cleanly (**C = 0.623**, p = 2.1 × 10⁻⁵).
2. **`Figure4.Rmd` refits regression weights in-sample on the n = 180 validation cohort:** In `Figure4.Rmd`, helper functions defined at lines 1208 and 1319 and invoked at lines 1418 and 1424 re-estimate `coxph` and `glm` coefficients directly on the n = 180 secondary cohort (AUC = 0.609, p = 0.0121)—testing in-sample gene-pair association replication rather than locked out-of-sample prediction.
3. **Locked-weight validation response fails the paper's Bonferroni threshold:** Applying locked discovery weights drops secondary-cohort response discrimination to **AUC = 0.577**—non-significant under two-sided Mann–Whitney (**p = 0.076**) and exceeding the paper's 3-model Bonferroni threshold (0.0167) even under a derived one-sided p-value (`p_two_sided / 2 = 0.0382`, Bonferroni `p_adj = 0.115`).
4. **Single-gene ablations & `AGER` attenuation:** On the secondary cohort, single-gene `MAP4K1` alone achieves **AUC = 0.605** (numerically above the locked two-gene pair's 0.577, though not statistically different: DeLong p = 0.489), while `TBX3` alone is null (**AUC = 0.509**, p = 0.839), and secondary `AGER` attenuates to non-significance (β = +0.098, p = 0.420).

### Figure 1 · Plain-English Summary: Locked Validation Response Drops Below Single-Gene MAP4K1

![Figure 1 · Plain-English Summary: Locked Validation Response Drops Below Single-Gene MAP4K1](./figures/fig1_layer1_plain_english.png)

*Replacing Figure4.Rmd's in-sample refitting on n=180 with locked discovery weights drops MAP4K1+TBX3 response AUC from 0.609 to 0.577 (2-sided p=0.076; 1-sided Bonferroni p_adj=0.115), trailing single-gene MAP4K1 (0.605).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because DNA `TMBhigh + TCBhigh` survival/response (HR 2.28, p = 3.6 × 10⁻⁴) and locked-weight `MAP4K1 + TBX3` overall survival (C = 0.623, p = 2.1 × 10⁻⁵) genuinely hold, whereas the secondary RNA response validation relies on in-sample refitting in `Figure4.Rmd` (locked AUC = 0.577, two-sided p = 0.076, one-sided Bonferroni `p_adj = 0.115`) and trails single-gene `MAP4K1` (0.605).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_09/reproduce_audit.py` (`audit_metrics.json`) on Zenodo 5528497 (`CPB_melanoma_code`; see Figure 2).

| Audit Check | Cohort / Script | Audit Result | Locked / Ablation Control | Status |
| --- | --- | --- | --- | --- |
| **DNA TMBhigh + TCBhigh** | Primary WES (n=187) | OS **HR 2.281** (other vs hi, p=3.6×10⁻⁴); **OR 2.185** | Depth+cohort adj **HR 2.205** (p=0.0011); TCGA **1.76** | Holds |
| **RNA MAP4K1+TBX3 OS** | Secondary cohort (n=180) | Refit **C = 0.6268** (p=6.2×10⁻⁵) | Locked discovery weights **C = 0.6228** (p=2.1×10⁻⁵) | Holds |
| **RNA MAP4K1+TBX3 Response** | `Figure4.Rmd` defs L1208/1319, calls L1418/1424 | In-sample refit **AUC 0.6085** (p=0.0121) | Locked **AUC 0.5766** (2-sided **p=0.076**; derived 1-sided **p_adj=0.115**) | Fragile |
| **Single-Gene Ablations** | Secondary cohort (n=180) | `MAP4K1` alone **AUC 0.6054** (DeLong vs locked p=0.489, NS) | `TBX3` alone **AUC 0.5088** (p=0.839); `AGER` β=+0.098 (p=0.420) | No Gain |

### Figure 2 · DNA TMB+TCB Replication & Secondary Cohort OS vs. Response Lock-In

![Figure 2 · DNA TMB+TCB Replication & Secondary Cohort OS vs. Response Lock-In](./figures/fig2_layer2_dna_and_survival.png)

*Left: DNA TMBhigh+TCBhigh survival holds across primary (HR 2.28), depth/cohort-adjusted (HR 2.21), and TCGA stage III–IV (HR 1.76). Right: Locked MAP4K1+TBX3 preserves OS (C=0.623) while response drops to 0.577.*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_09/reproduce_audit.py` (`audit_metrics.json`) using Zenodo 5528497 in `data/case_09/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_09/reproduce_audit.py` → `audit_metrics.json`)
- **DNA Biomarker (Holds):** `TMBhigh + TCBhigh` (n = 187) OS HR = 2.2806 (log-rank p = 0.000364), response OR = 2.1852 (Fisher p = 0.0284); depth+cohort adjusted HR = 2.2054 (p = 0.00112); non-zero TCR subset (n = 170; 17 zero-TCR) HR = 2.2597; TMB alone (n = 189) HR = 1.5621 (p = 0.0154); TCGA stage III–IV (n = 191) HR = 1.7568 (p = 0.0249).
- **Secondary RNA Cohort (n = 180, `Figure4.Rmd`):** In-sample refit `MAP4K1 + TBX3` OS C = 0.6268 (p = 6.2 × 10⁻⁵), response AUC = 0.6085 (p = 0.0121); locked discovery weights OS C = 0.6228 (p = 2.1 × 10⁻⁵), response AUC = 0.5766 (two-sided Mann–Whitney p = 0.0764; derived one-sided p = `0.0764 / 2 = 0.0382` > 0.0167 Bonferroni threshold, `p_adj = 0.1146`; `Figure4.Rmd` defs L1208/1319 & calls L1418/1424). Single-gene response: `MAP4K1` AUC = 0.6054 (DeLong vs. locked pair p = 0.4887), `TBX3` AUC = 0.5088 (p = 0.8389); secondary `AGER` refit β = +0.0983 (p = 0.4200, attenuated, not sign-reversed).
