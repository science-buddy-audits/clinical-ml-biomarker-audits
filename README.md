# Prospective Clinical Oncology ML Biomarker Audits (Unretracted Literature)

Prospective computational reproducibility audit of 10 high-impact, unretracted clinical oncology machine-learning biomarker studies (2021–2024) with open-access full text and public code/data artifacts (Rev. 2 — post-independent adversarial review).

## Preregistered Prospective Audit Scorecard

- **Registered slate:** **10** unretracted open-access studies registered prior to execution ([Methodology](./METHODOLOGY.md) · [Original Registration](./PREREGISTRATION.md) · [Revision History](./REVISION_HISTORY.md)).
- **Adjudicated outcomes:** **9 / 10** substantive dossiers (**1 `HOLDS`** · **7 `FRAGILE`** · **1 `INVALIDATED`**) · **1 Abstained** (documented transparently below).

## Certified Audit Dossiers

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_01` | [Kong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-31535-6) | Nature Communications | 14.7 | **FRAGILE** | Kim PD1-NetBio reproduces (in-fold AUC 0.806) & beats random pathways (p=0.012), but Nadeau–Bengio CV correction cuts Monte Carlo wins 76.4% → 29.2% (13.9% FDR) & overlaps T_exhaust_Pos (p=0.78) | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Evidence](./case_01/evidence.json) · [Intermediates](./case_01/intermediate_results.json) · [Claims](./case_01/claims_metadata.json) · [Analysis](./case_01/analysis.ipynb) · [Explore](./case_01/explore.ipynb) |
| `case_02` | [Drexler et al., Nature Medicine (2024)](https://doi.org/10.1038/s41591-024-02969-w) | Nature Medicine | 58.7 | **FRAGILE** | Published TCGA survival validation is insufficient evidence without full censoring (N=187 paper vs 121 staged / 84 deceased / 76 adj); deceased-only cont. HR 1.00 (95% CI 0.70–1.43), quad IDH-WT p=0.018, 0/11 mutations sig, proteomics overlaps RTKI/II (OR 42) | [Brief](./case_02/README.md) · [PDF](./case_02/case_02_audit_brief.pdf) · [Code](./case_02/reproduce_audit.py) · [Metrics](./case_02/audit_metrics.json) · [Evidence](./case_02/evidence.json) · [Intermediates](./case_02/intermediate_results.json) · [Claims](./case_02/claims_metadata.json) · [Analysis](./case_02/analysis.ipynb) · [Explore](./case_02/explore.ipynb) |
| `case_03` | [Doebley et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-35076-w) | Nature Communications | 14.7 | **HOLDS** | Qualified HOLDS: Griffin GC fix improves 93.1% of 377 TFs (RMSE) / 96.8% (MAD), leak-free MBC ER CV (0.901) & balanced ext. val (TF≥0.05, n=22: 0.917; TF<0.05 n=35: 0.394), & DELFI/LUCAS (0.941/0.856) hold (CRPC untested) | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Evidence](./case_03/evidence.json) · [Intermediates](./case_03/intermediate_results.json) · [Claims](./case_03/claims_metadata.json) · [Analysis](./case_03/analysis.ipynb) · [Explore](./case_03/explore.ipynb) |
| `case_04` | [Chen et al., Nature Communications (2024)](https://doi.org/10.1038/s41467-024-46043-y) | Nature Communications | 14.7 | **INVALIDATED** | External 10-DM diagnostic discrimination reproduces (AUROC 0.920; fixed-panel no-B1 0.912–0.925), but co-equal 28-PM prognostic validation is invalidated by test-outcome permutation selection in RSF_final.ipynb (matched FastRSF paired gain +0.102 in 18/20 splits; Gaussian null 0.692 vs 0.487) | [Brief](./case_04/README.md) · [PDF](./case_04/case_04_audit_brief.pdf) · [Code](./case_04/reproduce_audit.py) · [Metrics](./case_04/audit_metrics.json) · [Evidence](./case_04/evidence.json) · [Intermediates](./case_04/intermediate_results.json) · [Claims](./case_04/claims_metadata.json) · [Analysis](./case_04/analysis.ipynb) · [Explore](./case_04/explore.ipynb) |
| `case_05` | [Cheong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-28437-y) | Nature Communications | 14.7 | **FRAGILE** | 32-gene prognostic score (N=955, p=2.2e-7) & full adj G3 5-FU+Pt (HR 0.275, p=0.043; int p=0.014) reproduce, but Table 1 MSI Pearson χ² (N=177/567) is p=0.0014 vs printed 0.36, ACRG conditional SVM31 p=0.942, & Stage II-III G3 p=0.087 | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Evidence](./case_05/evidence.json) · [Intermediates](./case_05/intermediate_results.json) · [Claims](./case_05/claims_metadata.json) · [Analysis](./case_05/analysis.ipynb) · [Explore](./case_05/explore.ipynb) |
| `case_06` | [Denkert et al., Cell Reports Medicine (2024)](https://doi.org/10.1016/j.xcrm.2024.101825) | Cell Reports Medicine | 11.7 | **FRAGILE** | Exploratory GeparNuevo counts, GSEA/immune pathways & adj. MEDI4736 stromal OR (0.472, p=0.030) hold, while 0/2,543 genes pass DDFS BH-FDR, 76.2% durva genes have HR<1, & gene-level compartment proxy residualization yields Stromal p=0.407 | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Evidence](./case_06/evidence.json) · [Intermediates](./case_06/intermediate_results.json) · [Claims](./case_06/claims_metadata.json) · [Analysis](./case_06/analysis.ipynb) · [Explore](./case_06/explore.ipynb) |
| `case_07` | [Lehmann et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26502-6) | Nature Communications | 14.7 | **FRAGILE** | Mesenchymal TNBC immune-cold phenotype (90.7%, p=4e-10) & cell-line PRC2 HLA-B induction (9/9) hold, but DepMap CRISPR (2,245 < 3,236 null; 0 FDR<0.10) & PDTX (0 FDR<0.05) fail multiplicity, CPTAC MHC-I collapses after leukocyte adjustment, & Cox script duplicates 356 rows | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Evidence](./case_07/evidence.json) · [Intermediates](./case_07/intermediate_results.json) · [Claims](./case_07/claims_metadata.json) · [Analysis](./case_07/analysis.ipynb) · [Explore](./case_07/explore.ipynb) |
| `case_09` | [Freeman et al., Cell Reports Medicine (2022)](https://doi.org/10.1016/j.xcrm.2021.100500) | Cell Reports Medicine | 11.7 | **FRAGILE** | DNA TMBhigh+TCBhigh (OS HR 2.28 other vs double-high, p=3.6e-4) & locked MAP4K1+TBX3 OS (C=0.623) hold, but Figure4.Rmd (defs L1208/1319, calls L1418/1424) refits on n=180 validation; locked response AUC 0.577 (2-sided p=0.076; derived 1-sided p_adj=0.115) | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Evidence](./case_09/evidence.json) · [Intermediates](./case_09/intermediate_results.json) · [Claims](./case_09/claims_metadata.json) · [Analysis](./case_09/analysis.ipynb) · [Explore](./case_09/explore.ipynb) |
| `case_10` | [Li et al., Cell Reports Medicine (2023)](https://doi.org/10.1016/j.xcrm.2023.101121) | Cell Reports Medicine | 11.7 | **FRAGILE** | TCGA-SKCM TimiGP Cox pipeline reproduces identically (2,773/2,773 pairs, 54/54 edges), but housekeeping/null genes are misclassified as 'unfavorable' (Out=0, In=2), Table S5 ranks MDSC #3 & Treg #5 favorable while CD56dim NK is #28/28, & GMNorm=FALSE drops edge recovery to 31.5% | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Evidence](./case_10/evidence.json) · [Intermediates](./case_10/intermediate_results.json) · [Claims](./case_10/claims_metadata.json) · [Analysis](./case_10/analysis.ipynb) · [Explore](./case_10/explore.ipynb) |

*Impact Factors reflect 2024 Clarivate Journal Citation Reports (JCR) 2-year JIFs.*

## Preregistered Abstentions & Staging Log

The remaining preregistered studies were not issued a substantive paper verdict (`HOLDS`/`FRAGILE`/`INVALIDATED`) by the blind harness and are documented here for full transparency (no 3-layer verdict PDFs are generated for abstained/unverified cases):

| Case | Paper | Blind Harness Verdict | Root Cause |
| --- | --- | --- | --- |
| `case_08` | [Phillips et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26974-6) | **UNDERSPECIFIED_CANNOT_DECIDE** | Author GitHub ships only a 10-spot unlabelled demo CSV; primary CITN-10 CTCL trial supplements (MOESM3–8_ESM.xlsx) are omitted by NCBI BioC and gated behind Springer WAF / PMC JS challenges. ([Abstention Dossier](./case_08/README.md)) |

## Quickstart (Reproduce Everything with `uv`)

This repository stores **no raw third-party datasets** in Git. All public source datasets are fetched deterministically with SHA-256 verification via `download_data.py` + `data_manifest.json`, and executed in a locked [`uv`](https://docs.astral.sh/uv/) environment. Downloads are deduplicated via SHA-256 hardlinks and verified against `data_manifest.json`.

```bash
# 1. Sync the exact locked Python environment
uv sync --frozen

# 2. Download & SHA-256 verify public raw datasets into ./data/ (gitignored)
uv run python download_data.py

# 3. Reproduce any case deterministically
uv run python case_01/reproduce_audit.py
```

To verify existing local datasets without re-downloading:

```bash
uv run python download_data.py --verify-only
```

### Pinned Environment & Determinism

- **Python:** `3.11.11` (`.python-version` defaults to `3.11`; `requires-python = ">=3.11,<3.14"`)
- **Pinned packages:** `lifelines==0.30.3`, `matplotlib==3.11.2`, `numpy==1.26.4`, `openpyxl==3.1.5`, `pandas==2.2.0`, `pillow==11.2.1`, `pypdf==6.1.1`, `pyreadr==0.5.9`, `rdata==1.1.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism:** All `audit_metrics.json` outputs are deterministic and byte-identical on the locked Python 3.11 `arm64` environment (within floating-point tolerance across CPU architectures).

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
