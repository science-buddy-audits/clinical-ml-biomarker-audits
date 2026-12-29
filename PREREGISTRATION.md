# Original Pre-Execution Registration Record (`clinical_ml_biomarkers_v1`)

This document preserves the **original registration slate and pre-flight screening criteria** recorded prior to dossier generation (redacted on `2026-12-29` to remove private build-repository identifiers while preserving all scientific eligibility rules, selection rationale, dates, and limitations; see [`REVISION_HISTORY.md`](./REVISION_HISTORY.md)). Post-execution deviations, Rev. 2 scope/decision-rule clarifications, and traceable-publication amendments are recorded separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) and are **not** retroactively folded into this registration record.

## 1. Registration Chronology & Disclosure
- **Cluster ID:** `clinical_ml_biomarkers_v1`
- **Recorded Curation Cutoff (UTC):** `2026-12-27T09:00:00Z`
- **Internal Registration Lock (UTC, author-reported):** `2026-12-27T09:58:44Z` (pre-dossier snapshot retained unchanged at `2026-12-27T20:22:06Z`)
- **Chronology & Verification Limitation:** The pre-execution registration was locked in an internal development repository prior to public release and is not independently timestamp-verified by a public third-party registry. Future clusters will use a publicly timestamped archival deposit prior to execution.

## 2. Search Frame & Ranking Order
- **Database & Query String (Europe PMC):**
  ```text
  (JOURNAL:"Nature Medicine" OR JOURNAL:"Nature Communications" OR JOURNAL:"Nature Cancer" OR JOURNAL:"Genome Medicine" OR JOURNAL:"NPJ precision oncology" OR JOURNAL:"Cell Reports Medicine") AND ("cancer" OR "tumor" OR "tumour" OR "oncology" OR "carcinoma" OR "melanoma" OR "leukemia" OR "glioblastoma") AND ("machine learning" OR "random forest" OR "LASSO" OR "XGBoost" OR "logistic regression" OR "Cox") AND ("biomarker" OR "signature" OR "prognostic" OR "immunotherapy" OR "liquid biopsy" OR "cfDNA" OR "proteomic") AND ("github.com") AND ("zenodo.org" OR "figshare.com") AND OPEN_ACCESS:Y AND FIRST_PDATE:[2021-01-01 TO 2025-12-31]
  ```
- **Ranking Order:** `CITED desc` (citation-ranked at curation cutoff; because 2025 publications had fewer accumulated citations at the query cutoff, all 10 top-ranked eligible studies selected were published in 2021–2024).

## 3. Original Pre-Flight Screening Rules (Redacted Copy)
1. Unretracted only, zero analytical errata, zero overlap with `poore-2020-tcga-microbiome-audits` or `calibration-negative-controls`.
2. Primary analysis matrices and clinical outcome labels verified present and CPU-loadable prior to audit execution.
3. Zero Git LFS pointer files, zero `.h5`/`.h5ad`/`.dcm` files, and passing CPU environment pre-flight checks across all 10 cases.

*(Note: Subsequent audit execution revealed that several registered studies lacked universal public access to all patient-level discovery/validation cohorts or clinical outcome labels referenced in the paper — e.g., `case_08` initially abstained in Rev. 1 before being reopened in Rev. 2 via PMC Open Data, and other cases relied partially on saved predictions or controlled-access cohorts. Those post-execution findings and scope clarifications are documented separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) rather than altering the original rules above.)*

## 4. Original Registered 10-Study Slate (Locked `2026-12-27`)
| Case | Citation | Journal | DOI | PMCID |
| --- | --- | --- | --- | --- |
| `case_01` | Kong et al., *Nature Communications* (2022) | Nature Communications | `10.1038/s41467-022-31535-6` | `PMC9240063` |
| `case_02` | Drexler et al., *Nature Medicine* (2024) | Nature Medicine | `10.1038/s41591-024-02969-w` | `PMC11186787` |
| `case_03` | Doebley et al., *Nature Communications* (2022) | Nature Communications | `10.1038/s41467-022-35076-w` | `PMC9719521` |
| `case_04` | Chen et al., *Nature Communications* (2024) | Nature Communications | `10.1038/s41467-024-46043-y` | `PMC10891053` |
| `case_05` | Cheong et al., *Nature Communications* (2022) | Nature Communications | `10.1038/s41467-022-28437-y` | `PMC8828873` |
| `case_06` | Denkert et al., *Cell Reports Medicine* (2024) | Cell Reports Medicine | `10.1016/j.xcrm.2024.101825` | `PMC11604547` |
| `case_07` | Lehmann et al., *Nature Communications* (2021) | Nature Communications | `10.1038/s41467-021-26502-6` | `PMC8560912` |
| `case_08` | Phillips et al., *Nature Communications* (2021) | Nature Communications | `10.1038/s41467-021-26974-6` | `PMC8602403` |
| `case_09` | Freeman et al., *Cell Reports Medicine* (2022) | Cell Reports Medicine | `10.1016/j.xcrm.2021.100500` | `PMC8861826` |
| `case_10` | Li et al., *Cell Reports Medicine* (2023) | Cell Reports Medicine | `10.1016/j.xcrm.2023.101121` | `PMC10394258` |

## 5. Pre-Flight Exclusion Log (Recorded `2026-12-27`)
| PMCID | Exclusion Reason Code | Pre-Flight Finding |
| --- | --- | --- |
| `PMC7994645` | `dead_repo_404` | `CutillasLab/DRUML-publication-datasets` returned HTTP 404. |
| `PMC11922770` | `archive_size_exceeds_limit` | Zenodo `13236097` is 4.0 GB of raw PacBio/ONT nanopore tarballs. |
| `PMC10847113` | `missing_primary_matrices` | Zenodo `10481241` is a 0 MB code-only zip with no primary data. |
| `PMC10447467` | `gpu_imaging_and_dta_restricted` | Toy CT `.dcm` slices only; clinical cohorts DTA-restricted; requires TF 1.10 GPU. |
| `PMC10475049` | `non_cancer_missing_deps_and_cohorts` | Non-oncology (COVID/sepsis); requires `torch`/`shap`; raw PRIDE MS cohorts unstaged. |
| `PMC8397708` | `controlled_access_missing_data` | Nested zip contains HTML/Rmd only; MMRF CoMMpass (`phs000748`) controlled-access. |
| `PMC9758830` | `missing_survival_cohort_and_retired_icgc` | Missing `HCC_cohorts_survival.rds` (N=1,189); ICGC LIRI-JP portal retired. |
| `PMC10695830` | `missing_github_sample_matrices` | GitHub omits `data/granges/*.RDS` and `data/peaks/*.narrowPeak.bed`. |
| `PMC10902356` | `missing_primary_matrices_hardcoded_paths` | GitHub has 0 data files and hardcoded author paths; Zenodo record is a different dataset. |
| `PMC8379179` | `prior_published_critique` | Excluded to preserve prospective blindness (prior 2022 *Matters Arising* `PMID:35803904`). |
| `PMC11384724` | `git_lfs_pointers_only` | Primary data files in repository are 133-byte Git LFS pointer stubs. |
