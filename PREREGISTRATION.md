# Original Pre-Execution Registration Record (`clinical_ml_biomarkers_v1`)

This document preserves the **original registration slate and pre-flight screening criteria** as recorded in the private `science-buddy` source repository prior to dossier generation. Post-execution deviations, Rev. 2 scope/decision-rule clarifications, and Issue #32 amendments are recorded separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) and are **not** retroactively folded into this registration record.

## 1. Registration Chronology & Commit Provenance
- **Cluster ID:** `clinical_ml_biomarkers_v1`
- **Recorded Curation Cutoff (UTC):** `2026-12-27T09:00:00Z` (value recorded in `preregistration.cutoff_utc`)
- **Original Registration Lock Commit (private `science-buddy` repo):** `02b7c3c` (committed `2026-12-27T09:58:44Z`, `"Lock clinical_ml_biomarkers_v1 preregistration, add prospective_sweep mode, and add Stage 0 pack builder"`)
- **Later Pre-Dossier Snapshot Commit (private `science-buddy` repo):** `e52d5f1` (committed `2026-12-27T20:22:06Z`, retaining the unchanged `configs/clusters/clinical_ml_biomarkers_v1.json` slate prior to dossier generation)
- **Chronology & Accessibility Disclosure:** The commits `02b7c3c` and `e52d5f1` reside in the private `science-buddy` development repository and are not publicly accessible as remote links. The recorded cutoff (`09:00:00Z`), lock commit (`09:58:44Z`), and later snapshot (`20:22:06Z`) are distinct events; commit timestamps alone do not independently prove the exact wall-clock start time of downstream audit execution.

## 2. Search Frame & Ranking Order
- **Database & Query String (Europe PMC):**
  ```text
  (JOURNAL:"Nature Medicine" OR JOURNAL:"Nature Communications" OR JOURNAL:"Nature Cancer" OR JOURNAL:"Genome Medicine" OR JOURNAL:"NPJ precision oncology" OR JOURNAL:"Cell Reports Medicine") AND ("cancer" OR "tumor" OR "tumour" OR "oncology" OR "carcinoma" OR "melanoma" OR "leukemia" OR "glioblastoma") AND ("machine learning" OR "random forest" OR "LASSO" OR "XGBoost" OR "logistic regression" OR "Cox") AND ("biomarker" OR "signature" OR "prognostic" OR "immunotherapy" OR "liquid biopsy" OR "cfDNA" OR "proteomic") AND ("github.com") AND ("zenodo.org" OR "figshare.com") AND OPEN_ACCESS:Y AND FIRST_PDATE:[2021-01-01 TO 2025-12-31]
  ```
- **Ranking Order:** `CITED desc` (citation-ranked at curation cutoff; because 2025 publications had fewer accumulated citations at the query cutoff, all 10 top-ranked eligible studies selected were published in 2021–2024).

## 3. Original Pre-Flight Screening Rules (Verbatim from `02b7c3c`)
1. Unretracted only, zero analytical errata, zero overlap with `poore_2020` or `negative_controls_v1`.
2. Primary analysis matrices and clinical outcome labels verified present and CPU-loadable before Cloud Run execution.
3. Zero Git LFS pointer files, zero `.h5`/`.h5ad`/`.dcm` files, and `run_runtime_env_preflight() == True` across all 10 cases.

*(Note: Subsequent audit execution revealed that several registered studies lacked universal public access to all patient-level discovery/validation cohorts or clinical outcome labels referenced in the paper — e.g., `case_08` abstained due to Springer WAF / PMC JS-gated trial supplements, and other cases relied partially on saved predictions or controlled-access cohorts. Those post-execution findings and scope clarifications are documented separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) rather than altering the original rules above.)*

## 4. Original Registered 10-Study Slate (Locked at `02b7c3c`)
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

## 5. Pre-Flight Exclusion Log (Recorded at `02b7c3c`)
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
