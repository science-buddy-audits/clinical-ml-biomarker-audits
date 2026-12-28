# Prospective Clinical Oncology ML Biomarker Audits (Unretracted Literature)

Prospective computational reproducibility audit of 10 high-impact, unretracted clinical oncology machine-learning biomarker studies (2021–2024) with open-access full text and public code/data artifacts (Rev. 2 — post-independent adversarial review).

## Prospective Audit Scorecard

- **Internally locked pre-execution slate:** **10** unretracted open-access studies registered prior to execution ([Methodology](./METHODOLOGY.md) · [Original Registration](./PREREGISTRATION.md) · [Revision History](./REVISION_HISTORY.md)). *(Registration commits were locked in an internal repository prior to execution; future clusters will use a publicly timestamped archival deposit.)*
- **Adjudicated outcomes:** **10 / 10** substantive dossiers (**2 `HOLDS`** · **7 `FRAGILE`** · **1 `INVALIDATED`**) · **0 Abstained** (all 10 registered studies substantively adjudicated; see [Revision History](./REVISION_HISTORY.md) for the post-registration reopening of `case_08`).

## Substantive Audit Dossiers

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_01` | [Kong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-31535-6) | Nature Communications | 14.7 | **FRAGILE** | Kim PD1-NetBio reproduces (outer-fold tuned AUC 0.806; fixed C=0.1 AUC 0.818 beats random pathways, 80-draw empirical p=0.012), but Nadeau–Bengio CV correction cuts Monte Carlo wins 76.4% → 29.2% (13.9% FDR) & overlaps T_exhaust_Pos (fixed C=0.1, p=0.778) | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Evidence](./case_01/evidence.json) · [Intermediates](./case_01/intermediate_results.json) · [Claims](./case_01/claims_metadata.json) · [Analysis](./case_01/analysis.ipynb) · [Explore](./case_01/explore.ipynb) |
| `case_02` | [Drexler et al., Nature Medicine (2024)](https://doi.org/10.1038/s41591-024-02969-w) | Nature Medicine | 58.7 | **FRAGILE** | Published TCGA survival validation is insufficient evidence without full censoring (N=187 paper vs 121 staged / 84 deceased / 76 adj); deceased-only cont. HR 1.00 (95% CI 0.70–1.43), quad IDH-WT p=0.018, 0/11 mutations sig, proteomics overlaps RTKI/II (OR 42) | [Brief](./case_02/README.md) · [PDF](./case_02/case_02_audit_brief.pdf) · [Code](./case_02/reproduce_audit.py) · [Metrics](./case_02/audit_metrics.json) · [Evidence](./case_02/evidence.json) · [Intermediates](./case_02/intermediate_results.json) · [Claims](./case_02/claims_metadata.json) · [Analysis](./case_02/analysis.ipynb) · [Explore](./case_02/explore.ipynb) |
| `case_03` | [Doebley et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-35076-w) | Nature Communications | 14.7 | **HOLDS** | Qualified HOLDS: Griffin GC fix improves 93.1% of 377 TFs (RMSE) / 96.8% (MAD), leak-free MBC ER CV (0.901) & balanced ext. val (TF≥0.05, n=22: 0.917; TF<0.05 n=35: 0.394), & DELFI/LUCAS (0.941/0.856) hold (CRPC untested) | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Evidence](./case_03/evidence.json) · [Intermediates](./case_03/intermediate_results.json) · [Claims](./case_03/claims_metadata.json) · [Analysis](./case_03/analysis.ipynb) · [Explore](./case_03/explore.ipynb) |
| `case_04` | [Chen et al., Nature Communications (2024)](https://doi.org/10.1038/s41467-024-46043-y) | Nature Communications | 14.7 | **MIXED EVIDENCE — PROGNOSTIC VALIDATION INVALIDATED** | External 10-DM diagnostic discrimination reproduces (AUROC 0.920; fixed-panel no-B1 0.912–0.925), but co-equal 28-PM prognostic validation is invalidated by test-outcome permutation selection in RSF_final.ipynb (matched FastRSF paired gain +0.102 in 18/20 splits; Gaussian null 0.692 vs 0.487) | [Brief](./case_04/README.md) · [PDF](./case_04/case_04_audit_brief.pdf) · [Code](./case_04/reproduce_audit.py) · [Metrics](./case_04/audit_metrics.json) · [Evidence](./case_04/evidence.json) · [Intermediates](./case_04/intermediate_results.json) · [Claims](./case_04/claims_metadata.json) · [Analysis](./case_04/analysis.ipynb) · [Explore](./case_04/explore.ipynb) |
| `case_05` | [Cheong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-28437-y) | Nature Communications | 14.7 | **FRAGILE** | 32-gene prognostic score (N=955, p=2.2e-7) & full adj G3 5-FU+Pt (HR 0.275, p=0.043; int p=0.014) reproduce, but Table 1 MSI Pearson χ² (N=177/567) is p=0.0014 vs printed 0.36, ACRG conditional SVM31 p=0.942, & Stage II-III G3 p=0.087 | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Evidence](./case_05/evidence.json) · [Intermediates](./case_05/intermediate_results.json) · [Claims](./case_05/claims_metadata.json) · [Analysis](./case_05/analysis.ipynb) · [Explore](./case_05/explore.ipynb) |
| `case_06` | [Denkert et al., Cell Reports Medicine (2024)](https://doi.org/10.1016/j.xcrm.2024.101825) | Cell Reports Medicine | 11.7 | **FRAGILE** | Exploratory GeparNuevo counts, GSEA/immune pathways & adj. MEDI4736 stromal OR (0.472, p=0.030) hold, while 0/2,543 genes pass DDFS BH-FDR, 76.2% durva genes have HR<1, & gene-level compartment proxy residualization yields Stromal p=0.407 | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Evidence](./case_06/evidence.json) · [Intermediates](./case_06/intermediate_results.json) · [Claims](./case_06/claims_metadata.json) · [Analysis](./case_06/analysis.ipynb) · [Explore](./case_06/explore.ipynb) |
| `case_07` | [Lehmann et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26502-6) | Nature Communications | 14.7 | **FRAGILE** | Mesenchymal TNBC immune-cold phenotype (90.7%, p=4e-10) & cell-line PRC2 HLA-B induction (9/9) hold, but DepMap CRISPR (2,245 < 3,236 null; 0 FDR<0.10) & PDTX (0 FDR<0.05) fail multiplicity, CPTAC MHC-I collapses after leukocyte adjustment, & Cox script duplicates 356 rows | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Evidence](./case_07/evidence.json) · [Intermediates](./case_07/intermediate_results.json) · [Claims](./case_07/claims_metadata.json) · [Analysis](./case_07/analysis.ipynb) · [Explore](./case_07/explore.ipynb) |
| `case_08` | [Phillips et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26974-6) | Nature Communications | — | **HOLDS** | Qualified HOLDS (reopened via PMC Open Data MOESM5-7): Vectra pre-treatment patient AUROC=0.9388 (MWU p=0.0041; median/log-mean 0.9592; 14/14 LOPO p<0.05) & CODEX all-CD4+ AUROC=0.9167 (CD8+ control null p=0.234), with N=14 serial-section TMA and LOO-CV cutoff (11/14 vs 13/14) caveats | [Brief](./case_08/README.md) · [PDF](./case_08/case_08_audit_brief.pdf) · [Code](./case_08/reproduce_audit.py) · [Metrics](./case_08/audit_metrics.json) · [Evidence](./case_08/evidence.json) · [Intermediates](./case_08/intermediate_results.json) · [Claims](./case_08/claims_metadata.json) · [Analysis](./case_08/analysis.ipynb) · [Explore](./case_08/explore.ipynb) |
| `case_09` | [Freeman et al., Cell Reports Medicine (2022)](https://doi.org/10.1016/j.xcrm.2021.100500) | Cell Reports Medicine | 11.7 | **FRAGILE** | DNA TMBhigh+TCBhigh (OS HR 2.28 other vs double-high, p=3.6e-4) & locked MAP4K1+TBX3 OS (C=0.623) hold, but Figure4.Rmd (defs L1208/1319, calls L1418/1424) refits on n=180 validation; locked response AUC 0.577 (2-sided p=0.076; derived 1-sided p_adj=0.115) | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Evidence](./case_09/evidence.json) · [Intermediates](./case_09/intermediate_results.json) · [Claims](./case_09/claims_metadata.json) · [Analysis](./case_09/analysis.ipynb) · [Explore](./case_09/explore.ipynb) |
| `case_10` | [Li et al., Cell Reports Medicine (2023)](https://doi.org/10.1016/j.xcrm.2023.101121) | Cell Reports Medicine | 11.7 | **FRAGILE** | TCGA-SKCM TimiGP Cox pipeline reproduces identically (2,773/2,773 pairs, 54/54 edges), but biological-role and normalization-free interpretations are sensitive: housekeeping & low-marginal-association controls receive unfavorable relative rankings (Out=0, In=2, -3.57% joint; -5.36%/-3.64% solo), Table S5 shows counterintuitive MDSC #3 / Treg #5 vs CD56dim NK #28 ranks, & GMNorm=FALSE recovers 17/54 (31.5%) edges | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Evidence](./case_10/evidence.json) · [Intermediates](./case_10/intermediate_results.json) · [Claims](./case_10/claims_metadata.json) · [Analysis](./case_10/analysis.ipynb) · [Explore](./case_10/explore.ipynb) |

*Impact Factors reflect 2024 Clarivate Journal Citation Reports (JCR) 2-year JIFs; study-level machine-readable enum for `case_04` remains `INVALIDATED` under the mixed-evidence combination policy in `METHODOLOGY.md`.*

## Quickstart (Verify & Reproduce with `uv`)

**Prerequisites:** [`git`](https://git-scm.com/), [`uv`](https://docs.astral.sh/uv/), and Python `3.11` (`.python-version` selects `3.11`; tested on `3.11.11` and `3.11.12`). This repository stores **no raw third-party datasets** in Git. Downloads are deduplicated via SHA-256 hardlinks and verified against `data_manifest.json` (single-case downloads range from ~5 MB to ~200 MB; already-verified files are preserved so interrupted downloads resume cleanly on re-run).

### 1. Offline Static Verification (Fastest — No Raw Data Download Required)

Validates lockfile consistency, recursive public schemas, claim-to-metric bindings, figure manifests, and PDF/notebook hygiene in seconds:

```bash
uv lock --check
uv sync --frozen
uv run --frozen python verify_publication.py
```

### 2. Single-Case Online Reproduction (Downloads Upstream Data + Isolated Replay)

Requires internet access to fetch SHA-256 verified upstream datasets into `./data/` (gitignored), then executes `reproduce_audit.py`, notebooks, and `make_figures.py` inside a temporary isolated copy (leaving your tracked checkout untouched):

```bash
uv run --frozen python download_data.py --case case_04
uv run --frozen python verify_publication.py --case case_04 --with-data
```

To fetch all cases, resume an interrupted download, verify local checksums without re-downloading, or regenerate a case script directly in-place:

```bash
# Download all cases (or resume after transient HTTP/network errors)
uv run --frozen python download_data.py

# Verify existing local datasets against SHA-256 manifest without re-downloading
uv run --frozen python download_data.py --verify-only

# Optional: execute a case script directly (regenerates tracked JSON outputs in-place)
uv run --frozen python case_01/reproduce_audit.py
```

### Pinned Environment & Determinism

- **Python:** `3.11` (`.python-version` specifies `3.11`; `requires-python = ">=3.11,<3.14"`; verified on Python `3.11.11` and `3.11.12` on macOS `arm64`).
- **Pinned packages:** `lifelines==0.30.3`, `matplotlib==3.11.2`, `numpy==1.26.4`, `openpyxl==3.1.5`, `pandas==2.2.0`, `pillow==11.2.1`, `pypdf==6.1.1`, `pyreadr==0.5.9`, `rdata==1.1.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism & tolerances:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on the reference Python 3.11 `arm64` environment (or when `--strict-tol` is passed) and `cross_platform_abs_tol` (`1e-4`) across other CPU/BLAS architectures, with exact equality on integer counts.

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
