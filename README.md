# Prospective Clinical Oncology ML Biomarker Audits (Unretracted Literature)

Prospective computational reproducibility audit of 10 high-impact, unretracted clinical oncology machine-learning biomarker studies (2021–2024) with open-access full text and public code/data artifacts (Rev. 2 — post-independent adversarial review).

## Prospective Audit Scorecard

- **Internally locked pre-execution slate:** **10** unretracted open-access studies registered prior to execution ([Methodology](./METHODOLOGY.md) · [Original Registration](./PREREGISTRATION.md) · [Revision History](./REVISION_HISTORY.md)). *(Registration commits were locked in an internal repository prior to execution; future clusters will use a publicly timestamped archival deposit.)*
- **Adjudicated outcomes:** **10 / 10** substantive dossiers (**2 `HOLDS`** · **7 `FRAGILE`** · **1 `INVALIDATED`**) · **0 Abstained** (all 10 registered studies substantively adjudicated; see [Revision History](./REVISION_HISTORY.md) for the post-registration reopening of `case_08`).

## Substantive Audit Dossiers

| Case | Paper | Journal | Impact Factor | Verdict | Key Finding | Artifacts |
| --- | --- | --- | ---: | --- | --- | --- |
| `case_01` | [Kong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-31535-6) | Nature Communications | 14.7 | **FRAGILE** | The rebuilt 45-patient gastric cancer model reproduces cleanly and beats 80 random pathway draws, but correcting overlapping splits and multiple comparisons cuts claimed wins from 55/72 (76.4%) to 21/72 (29.2%) and 10/72 (13.9%), with no clear evidence of superiority or equivalence over an existing exhaustion signature. | [Brief](./case_01/README.md) · [PDF](./case_01/case_01_audit_brief.pdf) · [Code](./case_01/reproduce_audit.py) · [Metrics](./case_01/audit_metrics.json) · [Evidence](./case_01/evidence.json) · [Intermediates](./case_01/intermediate_results.json) · [Claims](./case_01/claims_metadata.json) · [Analysis](./case_01/analysis.ipynb) · [Explore](./case_01/explore.ipynb) |
| `case_02` | [Drexler et al., Nature Medicine (2024)](https://doi.org/10.1038/s41591-024-02969-w) | Nature Medicine | 58.7 | **FRAGILE** | The public glioblastoma repository omits the 363-patient discovery cohort and follow-up times for 36 living validation patients (plus 1 row missing vital status and duration), shows wide uncertainty around a flat continuous linear survival estimate in 84 deceased cases, detects 0/11 adjusted mutation differences, shows strong RTKI/II overlap across 22 proteomics samples with MEblue failing 19-module FDR across 27 WGCNA samples, and exhibits 4.9-fold reference sensitivity on 1 example tumor profile. | [Brief](./case_02/README.md) · [PDF](./case_02/case_02_audit_brief.pdf) · [Code](./case_02/reproduce_audit.py) · [Metrics](./case_02/audit_metrics.json) · [Evidence](./case_02/evidence.json) · [Intermediates](./case_02/intermediate_results.json) · [Claims](./case_02/claims_metadata.json) · [Analysis](./case_02/analysis.ipynb) · [Explore](./case_02/explore.ipynb) |
| `case_03` | [Doebley et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-35076-w) | Nature Communications | 14.7 | **HOLDS** | Griffin's GC-bias correction across 377 transcription-factor profiles, in-fold scaled breast-cancer ER subtyping, balanced external validation above the 5% tumor-fraction cutoff, and low-coverage cancer detection all hold across adversarial checks, with prostate subtyping unstaged. | [Brief](./case_03/README.md) · [PDF](./case_03/case_03_audit_brief.pdf) · [Code](./case_03/reproduce_audit.py) · [Metrics](./case_03/audit_metrics.json) · [Evidence](./case_03/evidence.json) · [Intermediates](./case_03/intermediate_results.json) · [Claims](./case_03/claims_metadata.json) · [Analysis](./case_03/analysis.ipynb) · [Explore](./case_03/explore.ipynb) |
| `case_04` | [Chen et al., Nature Communications (2024)](https://doi.org/10.1038/s41467-024-46043-y) | Nature Communications | 14.7 | **MIXED EVIDENCE — PROGNOSTIC VALIDATION INVALIDATED** | External 10-metabolite gastric cancer diagnosis reproduces on 95 external patients (AUROC 0.920), whereas the reported 28-metabolite survival validation is invalidated because test-patient outcomes were used to select markers; true survival performance in new patients remains unknown. | [Brief](./case_04/README.md) · [PDF](./case_04/case_04_audit_brief.pdf) · [Code](./case_04/reproduce_audit.py) · [Metrics](./case_04/audit_metrics.json) · [Evidence](./case_04/evidence.json) · [Intermediates](./case_04/intermediate_results.json) · [Claims](./case_04/claims_metadata.json) · [Analysis](./case_04/analysis.ipynb) · [Explore](./case_04/explore.ipynb) |
| `case_05` | [Cheong et al., Nature Communications (2022)](https://doi.org/10.1038/s41467-022-28437-y) | Nature Communications | 14.7 | **FRAGILE** | The 32-gene gastric cancer prognostic gradient reproduces across 955 external validation patients (425 deaths), but Table 1 misreports microsatellite-instability enrichment (28.6% vs 2.7%, OR = 14.6), the remaining 31 genes add no clear survival association beyond ACTA2 in one 300-patient cohort, and Group 3 chemotherapy benefit fails unadjusted and Stage II–III sensitivity checks. | [Brief](./case_05/README.md) · [PDF](./case_05/case_05_audit_brief.pdf) · [Code](./case_05/reproduce_audit.py) · [Metrics](./case_05/audit_metrics.json) · [Evidence](./case_05/evidence.json) · [Intermediates](./case_05/intermediate_results.json) · [Claims](./case_05/claims_metadata.json) · [Analysis](./case_05/analysis.ipynb) · [Explore](./case_05/explore.ipynb) |
| `case_06` | [Denkert et al., Cell Reports Medicine (2024)](https://doi.org/10.1016/j.xcrm.2024.101825) | Cell Reports Medicine | 11.7 | **FRAGILE** | Immune-pathway survival (91 events/326 patients) and external immunotherapy response groupings (11/15 vs. 2/15) reproduce cleanly, but 0/2,543 genes pass BH-FDR for durvalumab survival (0/2,523 for arm interaction), 76.2% (1,932/2,535) shift below HR 1.0 (vs. 2,537 valid placebo genes, median 1.13), and stromal changes fade after spatial-compartment proxy adjustment. | [Brief](./case_06/README.md) · [PDF](./case_06/case_06_audit_brief.pdf) · [Code](./case_06/reproduce_audit.py) · [Metrics](./case_06/audit_metrics.json) · [Evidence](./case_06/evidence.json) · [Intermediates](./case_06/intermediate_results.json) · [Claims](./case_06/claims_metadata.json) · [Analysis](./case_06/analysis.ipynb) · [Explore](./case_06/explore.ipynb) |
| `case_07` | [Lehmann et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26502-6) | Nature Communications | 14.7 | **FRAGILE** | Mesenchymal TNBC immune-cold biology (49/54 vs 55/129; 183 tumors) and cell-line PRC2-inhibitor HLA-B induction (9/9 contrasts, mean log2FC +3.5703) hold cleanly, but DepMap/PDTX vulnerability screens yield 0 BH-FDR < 0.05 hits (with CRISPR below its 50-shuffle null mean), bulk CPTAC MHC-I associations attenuate and lose significance after 9-gene leukocyte-proxy adjustment, and three repository code/data defects affect survival and genomics files. | [Brief](./case_07/README.md) · [PDF](./case_07/case_07_audit_brief.pdf) · [Code](./case_07/reproduce_audit.py) · [Metrics](./case_07/audit_metrics.json) · [Evidence](./case_07/evidence.json) · [Intermediates](./case_07/intermediate_results.json) · [Claims](./case_07/claims_metadata.json) · [Analysis](./case_07/analysis.ipynb) · [Explore](./case_07/explore.ipynb) |
| `case_08` | [Phillips et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-26974-6) | Nature Communications | — | **HOLDS** | Pre-treatment CD4+ SpatialScore holds at the patient level across Vectra mIHC (AUROC 0.939, median/log-mean 0.959, 14/14 leave-one-out significance checks) and CODEX on the same cohort (AUROC 0.917; CD8+ control non-significant without direct contrast testing), qualified by the 14-patient serial-section TMA design and different threshold rules (13/14 vs. 11/14). | [Brief](./case_08/README.md) · [PDF](./case_08/case_08_audit_brief.pdf) · [Code](./case_08/reproduce_audit.py) · [Metrics](./case_08/audit_metrics.json) · [Evidence](./case_08/evidence.json) · [Intermediates](./case_08/intermediate_results.json) · [Claims](./case_08/claims_metadata.json) · [Analysis](./case_08/analysis.ipynb) · [Explore](./case_08/explore.ipynb) |
| `case_09` | [Freeman et al., Cell Reports Medicine (2022)](https://doi.org/10.1016/j.xcrm.2021.100500) | Cell Reports Medicine | 11.7 | **FRAGILE** | DNA TMBhigh+TCBhigh survival/response and locked MAP4K1+TBX3 overall survival hold cleanly, but Figure4.Rmd refits regression weights in-sample on the 180-patient validation cohort; applying locked weights yields response AUROC 0.577 (2-sided MW p = 0.076; derived 1-sided Bonferroni p_adj = 0.115) vs 0.609 refit and 0.605 for MAP4K1 alone (DeLong p = 0.489). | [Brief](./case_09/README.md) · [PDF](./case_09/case_09_audit_brief.pdf) · [Code](./case_09/reproduce_audit.py) · [Metrics](./case_09/audit_metrics.json) · [Evidence](./case_09/evidence.json) · [Intermediates](./case_09/intermediate_results.json) · [Claims](./case_09/claims_metadata.json) · [Analysis](./case_09/analysis.ipynb) · [Explore](./case_09/explore.ipynb) |
| `case_10` | [Li et al., Cell Reports Medicine (2023)](https://doi.org/10.1016/j.xcrm.2023.101121) | Cell Reports Medicine | 11.7 | **FRAGILE** | An independent Breslow re-run of the melanoma gene-pair pipeline matches the exact significant sets (2,773/2,773 gene pairs, 54/54 directed links), but housekeeping and low-association control genes receive unfavorable relative scores, the published 28-cell immune network ranks two immune-suppressing cell groups (#3 and #5) above cancer-killing cells (#28), and removing cohort median centering retains only 17 of 54 reference links (31.5%) among 23 selected. | [Brief](./case_10/README.md) · [PDF](./case_10/case_10_audit_brief.pdf) · [Code](./case_10/reproduce_audit.py) · [Metrics](./case_10/audit_metrics.json) · [Evidence](./case_10/evidence.json) · [Intermediates](./case_10/intermediate_results.json) · [Claims](./case_10/claims_metadata.json) · [Analysis](./case_10/analysis.ipynb) · [Explore](./case_10/explore.ipynb) |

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
- **Pinned packages:** `lifelines==0.30.3`, `matplotlib==3.11.2`, `numpy==2.4.6`, `openpyxl==3.1.5`, `pandas==2.3.3`, `pillow==11.2.1`, `pypdf==6.1.1`, `pyreadr==0.5.9`, `rdata==1.1.0`, `scikit-learn==1.7.0`, `scipy==1.16.0`, `statsmodels==0.15.0`
- **Determinism & tolerances:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`) on the reference Python 3.11 `arm64` environment (or when `--strict-tol` is passed) and `cross_platform_abs_tol` (`1e-4`) across other CPU/BLAS architectures, with exact equality on integer counts.

## Scope & Corrections

- **Independent computational reproducibility audit:** All analyses in this repository are independent, non-commercial computational reproducibility checks executed solely on publicly available datasets, published supplementary tables, and public author code repositories. Findings evaluate specific methodological claims and computational outputs as published; they do not allege intent or misconduct.
- **Errata & author right-of-reply:** If you are an author, editor, or reader who identifies a factual error, alternative preprocessing convention, missing covariate, or newly released data/code that changes any result above, please open a **GitHub Issue** (or Pull Request) in this repository. Verified corrections and author responses are incorporated transparently and logged in Git history.
- **License:** Code is licensed under **MIT** and audit briefs/figures under **CC-BY-4.0** (see [`LICENSE`](./LICENSE)).
